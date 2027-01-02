/*
amg.c

代数的マルチグリッド (平滑化集約法、Vaněk・Mandel・Brezina) の前処理 (`multigrid = 1`)。

対角の前処理の CG は、格子を 2 倍に細かくすると反復回数も 2 倍になる。滑らかな誤差を粗い系で消すと、
反復回数が格子の細かさにほとんど依らなくなる。

1. 強くつながった未知数を束ねる (集約)。強いとは、負の結合 -a_ij がどちらかの行の最大の θ 倍を越えること。
   **|a_ij| と対角の比 (教科書の判定) を使わないこと** : 薄い層の要素では薄い方向と斜めの結合が同じくらい大きく、
   正の結合も混ざるので、場が滑らかでない向きにまで束ねてしまう (縦横比 100 の板で 22 回 -> 171 回、実測)
2. 束ごとに 1 の区分的に一定な補間を、減衰 Jacobi 1 回で滑らかにして P とする
3. 粗い系 Pᵀ A P を作り、小さくなるまで繰り返す。いちばん粗い系は密な分解で解く
4. 前処理 1 回 = V サイクル 1 回。平滑化は Chebyshev 多項式 (前後で同じものを使うので前処理は対称正定値)

節点の未知数の実対称正定値の系 (C / L / R / M、熱伝導) と、断面 2 次元の渦電流 K + jω M (実の K + ω M の
前処理を実部と虚部に掛ける) に使う。辺要素の系は勾配の零空間が集約で表せないので、A-φ の系だけを、
節点の補助の系に写して使う (下の Hiptmair・Xu の前処理)。

**束ね方は直列の走査で決め、行列の積は 1 行を 1 つのスレッドが計算するので、前処理はスレッド数に依らない。**
前処理の誤りは答えを変えず反復回数だけを変えるので、反復回数を assert する (rlc_check.sh の [multigrid])。
*/

#include "fem.h"
#include "fem_prototype.h"

// 強さの判定。1 層だけ押し出した格子では斜めの結合がちょうど最大の 1/2 になるので、丸めで割れないように 0.5 を避ける
#define AMG_THETA 0.51
#define AMG_NDENSE 400		// これ以下の系は密な分解で解く
#define AMG_LEVMAX 20
#define AMG_DEG 3			// Chebyshev の次数
#define AMG_RATIO 15.0		// 平滑化で消す固有値の範囲 [λmax / AMG_RATIO, λmax]
#define AMG_NPAR 2000		// これより小さい段は並列にしない
#define AMG_BDEG 4			// 高次の辺要素のブロックの平滑化 : Chebyshev の次数、固有値の範囲、べき乗法の回数
#define AMG_BRATIO 20.0
#define AMG_BPOWER 20
#define AMG_BSMALL 4			// 行数がこれ以下のブロックは small_mul で掛ける
#define AMG_BREG 1e-2		// ブロックの対角に足す割合

// 行列 (行数 n、列数は使う側が知っている)
typedef struct {
	int n;
	int64_t *rp;
	int32_t *ci;
	double *v;
} csr_t;

typedef struct {
	csr_t A, P, R;				// この段の行列、次の段からの補間と、その転置
	double *dinv;				// 1 / 対角
	double lam;					// D⁻¹A の最大固有値の上界
	double *x, *b, *r, *d, *w;	// 作業配列
} amg_level_t;

typedef struct {
	int on;						// 階層がある
	int n0;						// もとの系の未知数の数
	int nlev;
	int nv;						// 同時に解く右辺の数 (作業配列は [未知数][右辺] の順)
	uint64_t key;				// 作ったときの行列の指紋
	int32_t *id;				// 自由な未知数の番号 -> もとの番号
	amg_level_t L[AMG_LEVMAX];
	double *dense;				// いちばん粗い系の LDLᵀ (NULL なら平滑化だけ)
} hier_t;

// 節点の系・辺要素の系の補助の節点の系 (ベクトル Laplacian、ψ)。熱連成の A は節点の系 (熱) と交互に解くので別に持つ
static hier_t Hier[3];
#define H_NODE (&Hier[0])
#define H_VEC (&Hier[1])
#define H_PSI (&Hier[2])


// 使った回数の集計。非線形や熱の反復の内側はログに 1 行ずつ出さないので、効いているかどうかはここで見る
static int NSetup, NSolve;
static int64_t NIter;

void amg_count(int iter)
{
	NSolve++;
	NIter += iter;
}

void amg_report(FILE *fp_log)
{
	if (NSolve > 0) {
		fprintf(fp_log, "\nmultigrid : %d hierarchies, %d solves, %.1f iterations on average\n",
			NSetup, NSolve, (double)NIter / NSolve);
	}
}


static void csr_free(csr_t *A)
{
	free(A->rp);
	free(A->ci);
	free(A->v);
	memset(A, 0, sizeof(csr_t));
}


static void level_free(amg_level_t *L)
{
	csr_free(&L->A);
	csr_free(&L->P);
	csr_free(&L->R);
	free(L->dinv);
	free(L->x); free(L->b); free(L->r); free(L->d); free(L->w);
	memset(L, 0, sizeof(amg_level_t));
}

static void hier_close(hier_t *G)
{
	for (int l = 0; l < G->nlev; l++) level_free(&G->L[l]);
	free(G->id);
	free(G->dense);
	memset(G, 0, sizeof(hier_t));
}


#define AMG_NVMAX 6			// 同時に解く右辺の数の上限 (A-φ の補助の系 : 3 成分 x 実部・虚部)

// 1 行の積。nv を定数にして呼ぶと内側のループが展開される
static inline void row_mul(const csr_t *A, int i, const double *x, double *y, const int nv)
{
	double s[AMG_NVMAX];
	for (int c = 0; c < nv; c++) s[c] = 0;
	for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
		const double a = A->v[p];
		const double *xj = &x[(int64_t)A->ci[p] * nv];
		for (int c = 0; c < nv; c++) s[c] += a * xj[c];
	}
	for (int c = 0; c < nv; c++) y[((int64_t)i * nv) + c] = s[c];
}

// y = A x (右辺 nv 本をまとめて。行列を読むのは 1 回で済む。1 本ずつ掛けるのとビット単位で同じ)
static void csr_mul(const csr_t *A, int nv, const double *x, double *y)
{
	const int n = A->n;
	int i;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) {
		switch (nv) {
			case 1:  row_mul(A, i, x, y, 1); break;
			case 2:  row_mul(A, i, x, y, 2); break;
			case 3:  row_mul(A, i, x, y, 3); break;
			case 6:  row_mul(A, i, x, y, 6); break;
			default: row_mul(A, i, x, y, nv); break;
		}
	}
}


// 転置 (m = A の列数)
static void csr_transpose(const csr_t *A, int m, csr_t *T)
{
	const int64_t nz = A->rp[A->n];
	T->n = m;
	T->rp = (int64_t *)calloc((size_t)m + 1, sizeof(int64_t));
	T->ci = (int32_t *)malloc((size_t)(nz + 1) * sizeof(int32_t));
	T->v = (double *)malloc((size_t)(nz + 1) * sizeof(double));
	for (int64_t p = 0; p < nz; p++) T->rp[A->ci[p] + 1]++;
	for (int i = 0; i < m; i++) T->rp[i + 1] += T->rp[i];
	int64_t *pos = (int64_t *)malloc((size_t)(m + 1) * sizeof(int64_t));
	memcpy(pos, T->rp, (size_t)(m + 1) * sizeof(int64_t));
	for (int i = 0; i < A->n; i++) {
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
			const int64_t q = pos[A->ci[p]]++;
			T->ci[q] = i;
			T->v[q] = A->v[p];
		}
	}
	free(pos);
}


// C = A B (m = B の列数)。1 行を 1 つのスレッドが計算し、列は現れた順に並べる (答えはスレッド数に依らない)
static void csr_product(const csr_t *A, const csr_t *B, int m, csr_t *C)
{
	const int n = A->n;
	C->n = n;
	C->rp = (int64_t *)calloc((size_t)n + 1, sizeof(int64_t));
	for (int pass = 0; pass < 2; pass++) {
		if (pass) {
			for (int i = 0; i < n; i++) C->rp[i + 1] += C->rp[i];
			C->ci = (int32_t *)malloc((size_t)(C->rp[n] + 1) * sizeof(int32_t));
			C->v = (double *)malloc((size_t)(C->rp[n] + 1) * sizeof(double));
		}
#ifdef _OPENMP
#pragma omp parallel if (n > AMG_NPAR)
#endif
		{
			int64_t *mk = (int64_t *)malloc((size_t)(m + 1) * sizeof(int64_t));
			for (int j = 0; j < m; j++) mk[j] = -1;
			int i;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 256)
#endif
			for (i = 0; i < n; i++) {
				const int64_t s = (pass ? C->rp[i] : 0);
				int64_t e = s;
				// 印 : 数えるときは行の番号、書くときは置き場所 (この行の先頭より前なら未登録)
				for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
					const int k = A->ci[p];
					const double a = A->v[p];
					for (int64_t q = B->rp[k]; q < B->rp[k + 1]; q++) {
						const int j = B->ci[q];
						if (!pass) {
							if (mk[j] != i) { mk[j] = i; e++; }
						}
						else if ((mk[j] < s) || (mk[j] >= e) || (C->ci[mk[j]] != j)) {
							mk[j] = e;
							C->ci[e] = j;
							C->v[e++] = a * B->v[q];
						}
						else C->v[mk[j]] += a * B->v[q];
					}
				}
				if (!pass) C->rp[i + 1] = e;
			}
			free(mk);
		}
	}
}


// 強くつながった未知数の束ね方 (Vaněk の 3 段の走査、直列)。戻り値 : 束の数。ag[i] = -1 はどことも強くつながらない
static int aggregate(const csr_t *A, const double *dg, const double *mx, int32_t *ag)
{
	const int n = A->n;
	int na = 0;
#define STRONG(i, p) ((A->ci[p] != (i)) && (-A->v[p] > (AMG_THETA * fmin(mx[i], mx[A->ci[p]]))))
	for (int i = 0; i < n; i++) ag[i] = -1;
	// 1 : 強い隣が全部まだ空いている未知数を中心に束を作る
	for (int i = 0; i < n; i++) {
		if (ag[i] >= 0) continue;
		int ok = 0;
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
			if (!STRONG(i, p)) continue;
			ok = 1;
			if (ag[A->ci[p]] >= 0) { ok = 0; break; }
		}
		if (!ok) continue;
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
			if (STRONG(i, p)) ag[A->ci[p]] = na;
		}
		ag[i] = na++;
	}
	// 2 : 残りは、いちばん強くつながった束に入れる (この段で入れたものは見ない : -2 - 束)
	for (int i = 0; i < n; i++) {
		if (ag[i] != -1) continue;
		double best = 0;
		int to = -1;
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
			const int j = A->ci[p];
			if (!STRONG(i, p) || (ag[j] < 0)) continue;
			const double s = A->v[p] * A->v[p] / dg[j];
			if (s > best) { best = s; to = ag[j]; }
		}
		if (to >= 0) ag[i] = -2 - to;
	}
	for (int i = 0; i < n; i++) if (ag[i] <= -2) ag[i] = -2 - ag[i];
	// 3 : まだ残っているものどうしで束を作る
	for (int i = 0; i < n; i++) {
		if (ag[i] >= 0) continue;
		int ns = 0;
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
			if (STRONG(i, p) && (ag[A->ci[p]] < 0)) { ag[A->ci[p]] = na; ns++; }
		}
		if (ns) ag[i] = na++;
	}
	return na;
}


// 補間 P = (I - ω D⁻¹ A_F) P0。A_F は弱いつながりを対角に足した行列 (行の和を保つ)
static void smooth_prolongator(const csr_t *A, const double *dg, const double *mx, const int32_t *ag, csr_t *P)
{
	const int n = A->n;
	csr_t S;
	S.n = n;
	S.rp = (int64_t *)malloc((size_t)(n + 1) * sizeof(int64_t));
	S.ci = (int32_t *)malloc((size_t)(A->rp[n] + 1) * sizeof(int32_t));
	S.v = (double *)malloc((size_t)(A->rp[n] + 1) * sizeof(double));
	int64_t nz = 0;
	double lam = 0;
	S.rp[0] = 0;
	for (int i = 0; i < n; i++) {
		const int64_t s = nz++;
		double d = dg[i], sum = 0;
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) {
			if (A->ci[p] == i) continue;
			if (STRONG(i, p)) {
				S.ci[nz] = A->ci[p];
				S.v[nz++] = A->v[p];
				sum += fabs(A->v[p]);
			}
			else d += A->v[p];
		}
		if (d < (0.1 * dg[i])) d = dg[i];
		for (int64_t p = s + 1; p < nz; p++) S.v[p] /= d;
		S.ci[s] = i;
		S.v[s] = 1;
		if ((1 + (sum / d)) > lam) lam = 1 + (sum / d);
		S.rp[i + 1] = nz;
	}
	const double om = (4.0 / 3) / lam;
	csr_t P0;
	P0.n = n;
	P0.rp = (int64_t *)malloc((size_t)(n + 1) * sizeof(int64_t));
	P0.ci = (int32_t *)malloc((size_t)(n + 1) * sizeof(int32_t));
	P0.v = (double *)malloc((size_t)(n + 1) * sizeof(double));
	int na = 0;
	P0.rp[0] = 0;
	for (int i = 0; i < n; i++) {
		P0.rp[i + 1] = P0.rp[i];
		if (ag[i] >= 0) {
			P0.ci[P0.rp[i]] = ag[i];
			P0.v[P0.rp[i + 1]++] = 1;
			if (ag[i] >= na) na = ag[i] + 1;
		}
		for (int64_t p = S.rp[i]; p < S.rp[i + 1]; p++) S.v[p] *= -om;
		S.v[S.rp[i]] += 1;
	}
	csr_product(&S, &P0, na, P);
	csr_free(&S);
	csr_free(&P0);
}


// 段の作業配列・対角・固有値の上界。戻り値 0 以外 = 対角が正でない
static int level_setup(amg_level_t *L, int nv)
{
	const int n = L->A.n;
	const size_t nb = ((size_t)n + 1) * (size_t)nv * sizeof(double);
	L->dinv = (double *)malloc(((size_t)n + 1) * sizeof(double));
	L->x = (double *)malloc(nb);
	L->b = (double *)malloc(nb);
	L->r = (double *)malloc(nb);
	L->d = (double *)malloc(nb);
	L->w = (double *)malloc(nb);
	L->lam = 0;
	for (int i = 0; i < n; i++) {
		double d = 0, s = 0;
		for (int64_t p = L->A.rp[i]; p < L->A.rp[i + 1]; p++) {
			if (L->A.ci[p] == i) d = L->A.v[p];
			s += fabs(L->A.v[p]);
		}
		// 行が丸ごと 0 (高次の辺要素で、導電率 0 の領域の勾配の自由度) : 残差も 0 なので触らない
		if ((d == 0) && (s == 0)) {
			L->dinv[i] = 0;
			continue;
		}
		if (!(d > 0) || !isfinite(s)) return 1;
		L->dinv[i] = 1 / d;
		if ((s / d) > L->lam) L->lam = s / d;
	}
	return 0;
}


// いちばん粗い系の密な LDLᵀ。特異な方向 (どこにも固定した節点が無い島) のピボットは 0 と印を付けて飛ばす
static double *dense_factor(const csr_t *A)
{
	const int n = A->n;
	double *a = (double *)calloc((size_t)n * n + 1, sizeof(double));
	for (int i = 0; i < n; i++) {
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) a[((size_t)i * n) + A->ci[p]] = A->v[p];
	}
	for (int i = 0; i < n; i++) {
		double *ai = &a[(size_t)i * n];
		const double d0 = ai[i];
		for (int j = 0; j < i; j++) {
			const double *aj = &a[(size_t)j * n];
			double s = ai[j];
			for (int k = 0; k < j; k++) s -= ai[k] * aj[k];
			ai[j] = s;			// L_ij D_j
		}
		double d = d0;
		for (int j = 0; j < i; j++) {
			const double dj = a[((size_t)j * n) + j];
			const double l = ((dj > 0) ? (ai[j] / dj) : 0);
			d -= l * ai[j];
			ai[j] = l;
		}
		ai[i] = ((d > (1e-12 * d0)) ? d : 0);
	}
	return a;
}

static void dense_solve(int n, const double *a, int nv, const double *b, double *x)
{
	for (int c = 0; c < nv; c++) {
		for (int i = 0; i < n; i++) {
			double s = b[(i * nv) + c];
			for (int j = 0; j < i; j++) s -= a[((size_t)i * n) + j] * x[(j * nv) + c];
			x[(i * nv) + c] = s;
		}
		for (int i = 0; i < n; i++) {
			const double d = a[((size_t)i * n) + i];
			x[(i * nv) + c] = ((d > 0) ? (x[(i * nv) + c] / d) : 0);
		}
		for (int i = n - 1; i >= 0; i--) {
			for (int j = 0; j < i; j++) x[(j * nv) + c] -= a[((size_t)i * n) + j] * x[(i * nv) + c];
		}
	}
}


static uint64_t mix(uint64_t h, const void *p, size_t n8)
{
	const char *c = (const char *)p;
	for (size_t i = 0; i < n8; i++) {
		uint64_t u;
		memcpy(&u, c + (8 * i), 8);
		h = (h ^ u) * 0x9E3779B97F4A7C15ULL;
		h ^= h >> 29;
	}
	return h;
}


// G->L[0].A に入れた行列から粗い段を作る。戻り値 0 = 使える、それ以外 = 対角の前処理に戻す
static int hier_build(hier_t *G, int nv, FILE *fp_log, const char *label)
{
	const int64_t nz = G->L[0].A.rp[G->L[0].A.n];
	double total = (double)nz;
	G->nlev = 1;
	G->nv = nv;
	for (;;) {
		amg_level_t *L = &G->L[G->nlev - 1];
		if (level_setup(L, nv)) {
			if (fp_log != NULL) fprintf(fp_log, "  %-10s multigrid : the matrix has a non-positive diagonal; Jacobi is used\n", label);
			hier_close(G);
			return 1;
		}
		const int nl = L->A.n;
		if (nl <= AMG_NDENSE) { G->dense = dense_factor(&L->A); break; }
		if (G->nlev == AMG_LEVMAX) break;
		double *dg = L->d, *mx = L->w;		// 対角と、行の中でいちばん大きい負の結合
		for (int i = 0; i < nl; i++) {
			dg[i] = 1 / L->dinv[i];
			mx[i] = 0;
			for (int64_t p = L->A.rp[i]; p < L->A.rp[i + 1]; p++) {
				if ((L->A.ci[p] != i) && (-L->A.v[p] > mx[i])) mx[i] = -L->A.v[p];
			}
		}
		int32_t *ag = (int32_t *)malloc((size_t)nl * sizeof(int32_t));
		const int na = aggregate(&L->A, dg, mx, ag);
		if ((na == 0) || (na > (0.8 * nl))) { free(ag); break; }
		smooth_prolongator(&L->A, dg, mx, ag, &L->P);
		free(ag);
		csr_transpose(&L->P, na, &L->R);
		csr_t T;
		csr_product(&L->A, &L->P, na, &T);
		csr_product(&L->R, &T, na, &G->L[G->nlev].A);
		csr_free(&T);
		total += (double)G->L[G->nlev].A.rp[na];
		G->nlev++;
	}
	G->on = 1;
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s multigrid : %d levels, %d -> %d unknowns, operator complexity = %.2f\n", label,
			G->nlev, G->L[0].A.n, G->L[G->nlev - 1].A.n, ((nz > 0) ? (total / (double)nz) : 1.0));
		fflush(fp_log);
	}
	return 0;
}


// 行列の指紋。同じなら前の階層を使い回す
static uint64_t matrix_key(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix)
{
	uint64_t key = mix(1469598103934665603ULL, K->val, (size_t)K->nnz);
	key = mix(key, K->col, (size_t)(K->nnz / 2));
	if (M != NULL) {
		key = mix(key, M->val, (size_t)K->nnz);
		key = mix(key, &omega, 1);
	}
	for (int64_t i = 0; i < K->n; i++) if (fix[i]) key = (key ^ (uint64_t)i) * 0x9E3779B97F4A7C15ULL;
	return key;
}


// 階層を作る (M == NULL なら K、そうでなければ K + ω M)。同じ行列なら前のものを使う (ポートごとの右辺など)。
// 戻り値 0 = 使える、それ以外 = 対角の前処理に戻す
static int amg_build(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix, FILE *fp_log, const char *label)
{
	const int n0 = (int)K->n;
	const uint64_t key = matrix_key(K, M, omega, fix);
	hier_t *G = H_NODE;
	if (G->on && (G->n0 == n0) && (G->key == key)) return 0;
	hier_close(G);
	G->n0 = n0;

	// 自由な未知数だけの行列
	int32_t *no = (int32_t *)malloc((size_t)(n0 + 1) * sizeof(int32_t));
	G->id = (int32_t *)malloc((size_t)(n0 + 1) * sizeof(int32_t));
	int n = 0;
	for (int i = 0; i < n0; i++) {
		no[i] = -1;
		if (!fix[i]) { G->id[n] = i; no[i] = n++; }
	}
	csr_t *A = &G->L[0].A;
	G->nlev = 1;
	A->n = n;
	A->rp = (int64_t *)malloc((size_t)(n + 1) * sizeof(int64_t));
	A->ci = (int32_t *)malloc((size_t)(K->nnz + 1) * sizeof(int32_t));
	A->v = (double *)malloc((size_t)(K->nnz + 1) * sizeof(double));
	int64_t nz = 0;
	A->rp[0] = 0;
	for (int k = 0; k < n; k++) {
		const int i = G->id[k];
		for (int64_t p = K->rowptr[i]; p < K->rowptr[i + 1]; p++) {
			const int j = no[K->col[p]];
			const double v = K->val[p] + ((M != NULL) ? (omega * M->val[p]) : 0);
			if ((j < 0) || ((v == 0) && (j != k))) continue;
			A->ci[nz] = j;
			A->v[nz++] = v;
		}
		A->rp[k + 1] = nz;
	}
	free(no);

	if (hier_build(G, ((M != NULL) ? 2 : 1), fp_log, label)) return 1;
	G->key = key;
	NSetup++;
	return 0;
}


// Chebyshev の平滑化 : x += p(D⁻¹A) D⁻¹ r。r は残差で、壊される。D⁻¹A について対称な多項式なので前後に使ってよい
static void chebyshev(amg_level_t *L, int nv, double *x, double *r)
{
	const int n = L->A.n;
	const double *di = L->dinv;
	double *d = L->d, *w = L->w;
	const double hi = L->lam, lo = L->lam / AMG_RATIO;
	const double th = (hi + lo) / 2, de = (hi - lo) / 2, sg = th / de;
	double rho = 1 / sg;
	int i;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) {
		for (int64_t k = (int64_t)i * nv; k < ((int64_t)i + 1) * nv; k++) {
			d[k] = di[i] * r[k] / th;
			x[k] += d[k];
		}
	}
	for (int q = 1; q < AMG_DEG; q++) {
		csr_mul(&L->A, nv, d, w);
		const double rn = 1 / ((2 * sg) - rho);
		const double c1 = rn * rho, c2 = 2 * rn / de;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
		for (i = 0; i < n; i++) {
			for (int64_t k = (int64_t)i * nv; k < ((int64_t)i + 1) * nv; k++) {
				r[k] -= w[k];
				d[k] = (c1 * d[k]) + (c2 * di[i] * r[k]);
				x[k] += d[k];
			}
		}
		rho = rn;
	}
}


// r = b - A x
static void level_resid(amg_level_t *L, int nv)
{
	const int64_t m = (int64_t)L->A.n * nv;
	const int n = (int)m;
	int i;
	csr_mul(&L->A, nv, L->x, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->r[i] = L->b[i] - L->w[i];
}


// V サイクル 1 回 : G->L[l].b -> G->L[l].x
static void vcycle(hier_t *G, int l)
{
	amg_level_t *L = &G->L[l];
	const int nv = G->nv, n = L->A.n * nv;
	const int last = (l == (G->nlev - 1));
	if (last && (G->dense != NULL)) {
		dense_solve(L->A.n, G->dense, nv, L->b, L->x);
		return;
	}
	int i;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) {
		L->x[i] = 0;
		L->r[i] = L->b[i];
	}
	chebyshev(L, nv, L->x, L->r);
	if (last) return;
	level_resid(L, nv);
	csr_mul(&L->R, nv, L->r, G->L[l + 1].b);
	vcycle(G, l + 1);
	csr_mul(&L->P, nv, G->L[l + 1].x, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->x[i] += L->w[i];
	level_resid(L, nv);
	chebyshev(L, nv, L->x, L->r);
}


// ---- 辺要素の A-φ の系 (eddy3d.c / eddy3d_p2.c / eddy3d_pr.c) : Hiptmair・Xu の補助空間の前処理 ----
//
// 辺の系は ∇×A のエネルギーに勾配の零空間があるので、集約では粗くできない。A = (滑らかなベクトル場の補間) + ∇p + (短い波長)
// と分け、滑らかな部分を節点の系で消す :
//
//	x = V r (節点のベクトル場の 3 成分) + Ψ r (スカラーポテンシャル)   ... 補助の補正
//	x += (辺と節点を合わせた系の Chebyshev の平滑化)
//	x += 補助の補正
//
// ∇p の成分は要らない : (A, φ) → (A + ∇p, φ − jωp) の零空間があるので、ψ の補正が兼ねる (gauge = 1 では木で切れるので使えない)。
// どちらの補助の系も節点の実対称正定値の系で、上の平滑化集約法で解く。組み立ては要らない — 行列から作る :
//	V : L = Σ_d Π_dᵀ A_ee Π_d (Π_d は節点の値 z e_d の辺の線積分)。Σ_d |∇×(z e_d)|² = 2|∇z|² なので、等方性の ν なら
//	    Laplacian 2∫ν|∇z|² + 3ω∫σz² に厳密に等しい。|∇×z|² ≤ 2|∇z|² なので補正は大きくなりすぎず (Ψ と合わせて 2 以下)、
//	    前処理は正定値。半分にすると 1 割速いが、awall の無い格子で発散した (実測)
//	Ψ : ω∫σ|∇ψ|² (φφ のブロック)
//
// 周波数領域の系は φ = jωψ と置くと K + jωM (どちらも半正定値) になるので、断面 2 次元と同じく実の K + ωM の前処理を使う。
// 過渡解析の系 (χ = Δtφ) は初めから実の半正定値
//
// **高次の要素も同じ形** で、違うのは次の 2 つだけ (格子の頂点の 1 次のベクトル場だけを補助に使う) :
//	Π_d : 頂点の関数 λ_v e_d を高次の基底で表した係数。1 次の場は高次の空間に入るので写像は厳密 (呼び出し側が表で渡す)
//	平滑化 : 同じ辺・面・要素の内部の自由度をまとめたブロックで割る。対角で割るだけだと次数とともに回数が増える
//	    (3 次の四面体で 69 回が 185 回、実測)。ブロックは「行列で列の組が同じ行」として見つける。A と ψ は分ける
//	    (合わせると (∇p, −p) の零空間でブロックが特異になる)。**対角を 1% 重くしてから逆行列にすること** : 勾配の方向は ωT しか無いので、
//	    低い周波数 (1 Hz や刻みの長い過渡解析) と空気の中ではブロックがほぼ特異で、丸めが増幅されて収束しない (実測)。勾配の成分は
//	    Ψ が受け持つので、抑えても回数は変わらない
// Ψ は φ の高次の空間の全体で解く。2 次の階層的な基底 (頂点 + 泡) は定数が (1, 0) なので集約に向かず、節点の値の
// 基底に直してから渡す (頂点だけで解くと 85 回が 121 回、実測)

static struct {
	int on;
	int n0;						// もとの系の未知数の数
	int nv;						// 右辺の数 (複素数なら 2)
	uint64_t key;
	double sc;					// ψ と φ の比 ω (過渡解析は 1)
	int32_t *id;				// 自由な未知数の番号 -> もとの番号
	int nef;					// そのうち辺の数 (先頭に並ぶ)
	amg_level_t F;				// もとの系 (自由な未知数、ψ の変数)
	csr_t P, R;					// 補助の節点のベクトル場 -> 辺の自由度の補間と、その転置 (値は 3 成分ずつ)
	csr_t Q, Qt;				// 節点の値の基底 -> ψ の基底とその転置 (同じなら空)
	double *t;					// Q の作業配列
	// 高次の要素の平滑化のブロック
	int nblk;					// 0 なら対角で割る
	int *bptr;					// ブロック b の未知数は bmem[bptr[b] .. bptr[b + 1])
	int32_t *bmem;
	int64_t *bcp, *bvp;			// 行列 (F.A の代わり) : 列は bci[bcp[b] .. bcp[b + 1])、値は bv[bvp[b] ..] に列ごとに並べる
	int32_t *bci;
	double *bv, *bw;			// bw は積の作業配列
	int64_t *boff;
	double *binv;				// 対角ブロックの逆行列 (列ごと)
	double blam;				// ブロックで割った行列の最大固有値
} X;

// 解いている A-φ の系。組み立てのときに登録する
static double HxOmega = -1;		// ω (負なら無し)
static int64_t HxN = -1;		// 系の未知数の数
static int HxHigh;				// 高次の要素 (写像は呼び出し側が渡したもの)
static hxmap_t HxMap;

static void hx_map_free(void)
{
	free(HxMap.rp); free(HxMap.ci); free(HxMap.h);
	free(HxMap.qrp); free(HxMap.qci); free(HxMap.qv);
	memset(&HxMap, 0, sizeof(HxMap));
	HxHigh = 0;
	HxN = -1;
}

// 1 次の要素 : 写像は辺の両端の節点から作る (hx_build)。負なら登録を消す
void hx_register(double omega)
{
	hx_map_free();
	HxOmega = omega;
	if (omega >= 0) HxN = (int64_t)NEdge + NNode;
}

// 高次の要素 : 未知数 n 個 (先頭の map->na 個が A)。map の配列はここが引き取る (map は空になる)
void hx_register_high(double omega, int64_t n, hxmap_t *map)
{
	hx_map_free();
	HxOmega = omega;
	HxN = n;
	HxHigh = 1;
	HxMap = *map;
	memset(map, 0, sizeof(hxmap_t));
}


// 1 次の要素の写像 : 辺の線積分 = 辺のベクトル・両端の平均
static void hx_map_edges(void)
{
	const int ne = NEdge;
	HxMap.na = ne;
	HxMap.rp = (int64_t *)malloc(((size_t)ne + 1) * sizeof(int64_t));
	HxMap.ci = (int32_t *)malloc(((size_t)ne + 1) * 2 * sizeof(int32_t));
	HxMap.h = (double *)malloc(((size_t)ne + 1) * 6 * sizeof(double));
	HxMap.rp[0] = 0;
	for (int e = 0; e < ne; e++) {
		const int a = EdgeFrom[e], b = EdgeTo[e];
		double *h = &HxMap.h[6 * (int64_t)e];
		HxMap.ci[(2 * (int64_t)e) + 0] = a;
		HxMap.ci[(2 * (int64_t)e) + 1] = b;
		h[0] = h[3] = 0.5 * (Xp[b] - Xp[a]);
		h[1] = h[4] = 0.5 * (Yp[b] - Yp[a]);
		h[2] = h[5] = 0.5 * (Zp[b] - Zp[a]);
		HxMap.rp[e + 1] = 2 * ((int64_t)e + 1);
	}
}


static void hx_close(void)
{
	level_free(&X.F);
	csr_free(&X.P);
	csr_free(&X.R);
	csr_free(&X.Q);
	csr_free(&X.Qt);
	free(X.id); free(X.t);
	free(X.bptr); free(X.bmem); free(X.boff); free(X.binv);
	free(X.bcp); free(X.bvp); free(X.bci); free(X.bv); free(X.bw);
	memset(&X, 0, sizeof(X));
	hier_close(H_VEC);
	hier_close(H_PSI);
}


void amg_close(void)
{
	hier_close(H_NODE);
	hx_close();
}


// 対角ブロック [lo, hi) を取り出す
static void csr_block(const csr_t *A, int lo, int hi, csr_t *B)
{
	int64_t nz = 0;
	for (int64_t p = A->rp[lo]; p < A->rp[hi]; p++) nz += ((A->ci[p] >= lo) && (A->ci[p] < hi));
	B->n = hi - lo;
	B->rp = (int64_t *)calloc((size_t)(hi - lo) + 1, sizeof(int64_t));
	B->ci = (int32_t *)malloc((size_t)(nz + 1) * sizeof(int32_t));
	B->v = (double *)malloc((size_t)(nz + 1) * sizeof(double));
	int64_t m = 0;
	for (int k = lo; k < hi; k++) {
		for (int64_t p = A->rp[k]; p < A->rp[k + 1]; p++) {
			if ((A->ci[p] < lo) || (A->ci[p] >= hi)) continue;
			B->ci[m] = A->ci[p] - lo;
			B->v[m++] = A->v[p];
		}
		B->rp[k - lo + 1] = m;
	}
}


// 節点のベクトル場の補助の系 Σ_d Π_dᵀ E Π_d と、節点と辺の対応
static void hx_vector_space(const csr_t *E, const unsigned char *fix)
{
	const int nef = X.nef;
	int32_t *nv = (int32_t *)calloc((size_t)NNode + 1, sizeof(int32_t));
	for (int k = 0; k < nef; k++) {
		for (int64_t p = HxMap.rp[X.id[k]]; p < HxMap.rp[X.id[k] + 1]; p++) nv[HxMap.ci[p]] = 1;
	}
	for (int e = 0; e < HxMap.na; e++) {
		if (!fix[e]) continue;			// awall の上では 0
		for (int64_t p = HxMap.rp[e]; p < HxMap.rp[e + 1]; p++) nv[HxMap.ci[p]] = 0;
	}
	int m = 0;
	for (int a = 0; a < NNode; a++) nv[a] = (nv[a] ? m++ : -1);
	const size_t nz = (size_t)HxMap.rp[HxMap.na] + 1;
	csr_t *P = &X.P;
	P->n = nef;
	P->rp = (int64_t *)calloc((size_t)nef + 1, sizeof(int64_t));
	P->ci = (int32_t *)malloc(nz * sizeof(int32_t));
	P->v = (double *)malloc(nz * 3 * sizeof(double));
	int64_t q = 0;
	for (int k = 0; k < nef; k++) {
		for (int64_t p = HxMap.rp[X.id[k]]; p < HxMap.rp[X.id[k] + 1]; p++) {
			const int a = nv[HxMap.ci[p]];
			if (a < 0) continue;
			P->ci[q] = a;
			for (int d = 0; d < 3; d++) P->v[(3 * q) + d] = HxMap.h[(3 * p) + d];
			q++;
		}
		P->rp[k + 1] = q;
	}
	free(nv);
	csr_t *V = &H_VEC->L[0].A;
	csr_t D = *P;						// 1 成分ずつ
	D.v = (double *)malloc(nz * sizeof(double));
	double *rv = (double *)malloc(nz * 3 * sizeof(double));
	for (int d = 0; d < 3; d++) {
		csr_t T1, T2, R;
		for (int64_t p = 0; p < q; p++) D.v[p] = P->v[(3 * p) + d];
		csr_transpose(&D, m, &R);
		csr_product(E, &D, m, &T1);
		csr_product(&R, &T1, m, &T2);
		csr_free(&T1);
		if (d == 0) *V = T2;
		else {
			// 値に依らず同じ形なので位置が揃う
			for (int64_t p = 0; p < V->rp[m]; p++) V->v[p] += T2.v[p];
			csr_free(&T2);
		}
		for (int64_t p = 0; p < q; p++) rv[(3 * p) + d] = R.v[p];
		if (d == 2) {
			free(R.v);
			R.v = rv;
			X.R = R;
		}
		else csr_free(&R);
	}
	free(D.v);
}


// ψ の補助の系 : φφ のブロック B。基底が節点の値でなければ Qᵀ B Q (Q の行は ψ の自由度、列は節点の値の番号)
static void hx_scalar_space(csr_t *B, const int32_t *no)
{
	csr_t *A = &H_PSI->L[0].A;
	if (HxMap.qrp == NULL) {
		*A = *B;
		memset(B, 0, sizeof(csr_t));
		return;
	}
	const int m = B->n, na = HxMap.na;
	const size_t nz = (size_t)HxMap.qrp[HxN - na] + 1;
	csr_t *Q = &X.Q, T;
	Q->n = m;
	Q->rp = (int64_t *)calloc((size_t)m + 1, sizeof(int64_t));
	Q->ci = (int32_t *)malloc(nz * sizeof(int32_t));
	Q->v = (double *)malloc(nz * sizeof(double));
	int64_t q = 0;
	for (int k = 0; k < m; k++) {
		const int i = X.id[X.nef + k] - na;
		for (int64_t p = HxMap.qrp[i]; p < HxMap.qrp[i + 1]; p++) {
			const int j = no[na + HxMap.qci[p]];
			if (j < 0) continue;			// 固定した節点の値は 0
			Q->ci[q] = j - X.nef;
			Q->v[q++] = HxMap.qv[p];
		}
		Q->rp[k + 1] = q;
	}
	csr_transpose(Q, m, &X.Qt);
	csr_product(B, Q, m, &T);
	csr_product(&X.Qt, &T, m, A);
	csr_free(&T);
	X.t = (double *)malloc(((size_t)m + 1) * (size_t)X.nv * sizeof(double));
}


typedef struct {
	uint64_t h;					// 列の組の指紋 (A と ψ を混ぜない)
	int i;
} hxrow_t;

static int cmp_hxrow(const void *a, const void *b)
{
	const hxrow_t *x = (const hxrow_t *)a, *y = (const hxrow_t *)b;
	if (x->h != y->h) return ((x->h < y->h) ? -1 : 1);
	return ((x->i < y->i) ? -1 : (x->i > y->i));
}

// 小さいブロック : 和をレジスタに置いたまま列を進める (m と nv を定数で呼んで展開させる)
static inline void small_mul(int m, int nc, const double *a, const int32_t *ci, int nv, const double *x, double *s)
{
	double t[AMG_BSMALL * 2];
	for (int k = 0; k < (m * nv); k++) t[k] = 0;
	for (int j = 0; j < nc; j++) {
		const double *aj = &a[(int64_t)j * m], *xj = &x[(int64_t)ci[j] * nv];
		for (int c = 0; c < nv; c++) {
			for (int i = 0; i < m; i++) t[(c * m) + i] += aj[i] * xj[c];
		}
	}
	for (int k = 0; k < (m * nv); k++) s[k] = t[k];
}

// s = A x : m 行 nc 列の密な行列 (列ごとに並べる)。列 j は x の ci[j] 番目の未知数。s は成分ごとに m 個ずつ。
// 列の順に足すので、行ごとに足すのと同じ答えで、行の向きに SIMD が効く
static void dense_mul(int m, int nc, const double *a, const int32_t *ci, int nv, const double *x, double *s)
{
	if ((m <= AMG_BSMALL) && (nv <= 2)) {
		switch ((m * 2) + nv) {
			case 3:  small_mul(1, nc, a, ci, 1, x, s); return;
			case 4:  small_mul(1, nc, a, ci, 2, x, s); return;
			case 5:  small_mul(2, nc, a, ci, 1, x, s); return;
			case 6:  small_mul(2, nc, a, ci, 2, x, s); return;
			case 7:  small_mul(3, nc, a, ci, 1, x, s); return;
			case 8:  small_mul(3, nc, a, ci, 2, x, s); return;
			case 9:  small_mul(4, nc, a, ci, 1, x, s); return;
			default: small_mul(4, nc, a, ci, 2, x, s); return;
		}
	}
	for (int i = 0; i < (m * nv); i++) s[i] = 0;
	for (int c = 0; c < nv; c++) {
		double *sc = &s[c * m];
		int j = 0;
		for (; (j + 3) < nc; j += 4) {
			const double *a0 = &a[(int64_t)j * m], *a1 = a0 + m, *a2 = a1 + m, *a3 = a2 + m;
			const double x0 = x[((int64_t)ci[j] * nv) + c], x1 = x[((int64_t)ci[j + 1] * nv) + c];
			const double x2 = x[((int64_t)ci[j + 2] * nv) + c], x3 = x[((int64_t)ci[j + 3] * nv) + c];
			for (int i = 0; i < m; i++) sc[i] = sc[i] + (a0[i] * x0) + (a1[i] * x1) + (a2[i] * x2) + (a3[i] * x3);
		}
		for (; j < nc; j++) {
			const double *a0 = &a[(int64_t)j * m];
			const double x0 = x[((int64_t)ci[j] * nv) + c];
			for (int i = 0; i < m; i++) sc[i] += a0[i] * x0;
		}
	}
}

// d = c1 d + c2 D⁻¹ r、x += d (D は対角ブロック)
static void block_step(int nv, const double *r, double c1, double c2, double *d, double *x)
{
	const int nb = X.nblk, chunk = 1 + (nb / 256);
	int b;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, chunk) if (X.F.A.n > AMG_NPAR)
#endif
	for (b = 0; b < nb; b++) {
		const int m = X.bptr[b + 1] - X.bptr[b];
		const int32_t *g = &X.bmem[X.bptr[b]];
		double *s = &X.bw[(int64_t)X.bptr[b] * nv];
		dense_mul(m, m, &X.binv[X.boff[b]], g, nv, r, s);
		for (int i = 0; i < m; i++) {
			const int64_t k = (int64_t)g[i] * nv;
			for (int c = 0; c < nv; c++) {
				d[k + c] = (c1 * d[k + c]) + (c2 * s[(c * m) + i]);
				x[k + c] += d[k + c];
			}
		}
	}
}

// y = A x (高次の要素。ブロックの行は列の組が同じなので、列番号はブロックに 1 組だけ持つ)
static void block_mul(int nv, const double *x, double *y)
{
	const int nb = X.nblk, chunk = 1 + (nb / 256);
	int b;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, chunk) if (X.F.A.n > AMG_NPAR)
#endif
	for (b = 0; b < nb; b++) {
		const int m = X.bptr[b + 1] - X.bptr[b];
		const int32_t *g = &X.bmem[X.bptr[b]];
		double *s = &X.bw[(int64_t)X.bptr[b] * nv];
		dense_mul(m, (int)(X.bcp[b + 1] - X.bcp[b]), &X.bv[X.bvp[b]], &X.bci[X.bcp[b]], nv, x, s);
		for (int i = 0; i < m; i++) {
			for (int c = 0; c < nv; c++) y[((int64_t)g[i] * nv) + c] = s[(c * m) + i];
		}
	}
}

// r = b - A x (辺と節点を合わせた系)
static void hx_resid(void)
{
	if (X.nblk == 0) {
		level_resid(&X.F, X.nv);
		return;
	}
	amg_level_t *L = &X.F;
	const int n = L->A.n * X.nv;
	int i;
	block_mul(X.nv, L->x, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->r[i] = L->b[i] - L->w[i];
}

typedef struct {
	int first, k;				// ブロックの最初の未知数と、その位置
} hxblk_t;

static int cmp_hxblk(const void *a, const void *b)
{
	const hxblk_t *x = (const hxblk_t *)a, *y = (const hxblk_t *)b;
	return ((x->first > y->first) - (x->first < y->first));
}

// ブロックの未知数の対角ブロックの逆行列 (dense_factor の三角行列 f から、右辺 m 個をまとめて解く)。u は m x m
static void dense_inverse(int m, const double *f, double *u)
{
	for (int i = 0; i < (m * m); i++) u[i] = 0;
	for (int i = 0; i < m; i++) {
		double *ui = &u[(size_t)i * m];
		ui[i] = 1;
		for (int j = 0; j < i; j++) {
			const double l = f[((size_t)i * m) + j], *uj = &u[(size_t)j * m];
			for (int c = 0; c <= j; c++) ui[c] -= l * uj[c];
		}
	}
	for (int i = 0; i < m; i++) {
		const double d = f[((size_t)i * m) + i];
		for (int c = 0; c <= i; c++) u[((size_t)i * m) + c] = ((d > 0) ? (u[((size_t)i * m) + c] / d) : 0);
	}
	for (int i = m - 1; i >= 0; i--) {
		const double *ui = &u[(size_t)i * m];
		for (int j = 0; j < i; j++) {
			const double l = f[((size_t)i * m) + j];
			double *uj = &u[(size_t)j * m];
			for (int c = 0; c < m; c++) uj[c] -= l * ui[c];
		}
	}
}

// 平滑化のブロック : もとの行列 K で列の組が同じ行を集め、対角ブロックの逆行列を作る
// no[i] は K の未知数 i の番号 (-1 は固定)
static void hx_blocks(const crs_t *K, const int32_t *no)
{
	csr_t *A = &X.F.A;
	const int n = A->n;
	int i, b;
	hxrow_t *w = (hxrow_t *)malloc(((size_t)n + 1) * sizeof(hxrow_t));
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		uint64_t h = ((i < X.nef) ? 1469598103934665603ULL : 7809847782465536322ULL);
		for (int64_t p = K->rowptr[X.id[i]]; p < K->rowptr[X.id[i] + 1]; p++) {
			h = (h ^ (uint64_t)K->col[p]) * 1099511628211ULL;
			h ^= (h >> 29);
		}
		w[i].h = h;
		w[i].i = i;
	}
	qsort(w, (size_t)n, sizeof(hxrow_t), cmp_hxrow);
	X.bptr = (int *)malloc(((size_t)n + 1) * sizeof(int));
	X.bmem = (int32_t *)malloc(((size_t)n + 1) * sizeof(int32_t));
	X.boff = (int64_t *)malloc(((size_t)n + 1) * sizeof(int64_t));
	// 指紋の順は場所と無関係なので、最初の未知数の順に並べ直す (積のときにキャッシュに乗る)
	hxblk_t *o = (hxblk_t *)malloc(((size_t)n + 1) * sizeof(hxblk_t));
	int nb = 0, nm = 0;
	for (int k = 0; k < n; k++) {
		if ((k > 0) && (w[k].h == w[k - 1].h)) continue;
		o[nb].first = w[k].i;
		o[nb++].k = k;
	}
	qsort(o, (size_t)nb, sizeof(hxblk_t), cmp_hxblk);
	for (int k = 0; k < nb; k++) {
		X.bptr[k] = nm;
		for (int p = o[k].k; (p < n) && (w[p].h == w[o[k].k].h); p++) X.bmem[nm++] = w[p].i;
	}
	free(w); free(o);
	X.bptr[nb] = n;
	X.nblk = nb;
	int64_t t = 0;
	for (int k = 0; k < nb; k++) {
		const int64_t m = X.bptr[k + 1] - X.bptr[k];
		X.boff[k] = t;
		t += m * m;
	}
	X.binv = (double *)malloc(((size_t)t + 1) * sizeof(double));
	// 列の組 : もとの行列の行から、固定した未知数と、ブロックのどの行でも 0 の列を除く
	X.bcp = (int64_t *)malloc(((size_t)nb + 1) * sizeof(int64_t));
	X.bvp = (int64_t *)malloc(((size_t)nb + 1) * sizeof(int64_t));
	int32_t *mark = (int32_t *)malloc(((size_t)n + 1) * sizeof(int32_t));
	for (int k = 0; k < n; k++) mark[k] = -1;
	for (int pass = 0; pass < 2; pass++) {
		int64_t nc = 0, nz = 0;
		for (int k = 0; k < nb; k++) {
			X.bcp[k] = nc;
			X.bvp[k] = nz;
			const int id = k + (pass * nb);
			for (int q = X.bptr[k]; q < X.bptr[k + 1]; q++) {
				for (int64_t p = A->rp[X.bmem[q]]; p < A->rp[X.bmem[q] + 1]; p++) mark[A->ci[p]] = id;
			}
			const int i0 = X.id[X.bmem[X.bptr[k]]];
			for (int64_t p = K->rowptr[i0]; p < K->rowptr[i0 + 1]; p++) {
				const int c = no[K->col[p]];
				if ((c < 0) || (mark[c] != id)) continue;
				if (pass) X.bci[nc] = c;
				nc++;
			}
			nz += (nc - X.bcp[k]) * (X.bptr[k + 1] - X.bptr[k]);
		}
		X.bcp[nb] = nc;
		X.bvp[nb] = nz;
		if (pass == 0) {
			X.bci = (int32_t *)malloc(((size_t)nc + 1) * sizeof(int32_t));
			X.bv = (double *)calloc((size_t)nz + 1, sizeof(double));
		}
	}
	free(mark);
	X.bw = (double *)malloc(((size_t)n + 1) * (size_t)X.nv * sizeof(double));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
	for (b = 0; b < nb; b++) {
		const int m = X.bptr[b + 1] - X.bptr[b];
		const int32_t *g = &X.bmem[X.bptr[b]], *ci = &X.bci[X.bcp[b]];
		double *v = &X.bv[X.bvp[b]];
		csr_t B;
		B.n = m;
		B.rp = (int64_t *)malloc(((size_t)m + 1) * sizeof(int64_t));
		B.ci = (int32_t *)malloc((size_t)m * m * sizeof(int32_t));
		B.v = (double *)malloc((size_t)m * m * sizeof(double));
		int64_t q = 0;
		B.rp[0] = 0;
		for (int k = 0; k < m; k++) {
			// 列もブロックの未知数も昇順
			int j = 0;
			for (int64_t p = A->rp[g[k]], c = 0; p < A->rp[g[k] + 1]; p++, c++) {
				while (ci[c] != A->ci[p]) c++;
				v[(c * m) + k] = A->v[p];
			}
			for (int64_t p = A->rp[g[k]]; p < A->rp[g[k] + 1]; p++) {
				while ((j < m) && (g[j] < A->ci[p])) j++;
				if (j == m) break;
				if (g[j] != A->ci[p]) continue;
				B.ci[q] = j;
				B.v[q++] = A->v[p] * ((j == k) ? (1 + AMG_BREG) : 1);
			}
			B.rp[k + 1] = q;
		}
		double *f = dense_factor(&B);
		double *u = (double *)malloc((size_t)m * m * sizeof(double));
		dense_inverse(m, f, u);
		for (int k = 0; k < m; k++) {
			for (int j = 0; j < m; j++) X.binv[X.boff[b] + ((int64_t)k * m) + j] = u[((size_t)j * m) + k];
		}
		free(f); free(u);
		csr_free(&B);
	}
	// ここから先は行列をブロックの形だけで使う
	free(A->ci); free(A->v); free(A->rp);
	A->ci = NULL; A->v = NULL; A->rp = NULL;
	// 最大固有値はべき乗法で (和は直列に取るのでスレッド数に依らない)。Chebyshev の多項式は上界の 1.05 倍まで正なので、
	// 1 割の余裕と合わせて 15% 低く見積もっても前処理は正定値
	double *x = X.F.x, *z = X.F.b, *y = X.F.w, *d = X.F.d, lam = 1;
	for (int k = 0; k < n; k++) x[k] = 1 + (0.5 * sin(1.7 * k));
	for (int it = 0; it < AMG_BPOWER; it++) {
		block_mul(1, x, y);
		for (int k = 0; k < n; k++) z[k] = d[k] = 0;
		block_step(1, y, 0, 1, d, z);
		double s0 = 0, s1 = 0;
		for (int k = 0; k < n; k++) {
			s0 += x[k] * x[k];
			s1 += z[k] * z[k];
		}
		if (!(s1 > 0) || !(s0 > 0)) break;
		lam = sqrt(s1 / s0);
		for (int k = 0; k < n; k++) x[k] = z[k] / sqrt(s1);
	}
	X.blam = 1.1 * lam;
}


// ブロックで割る Chebyshev の平滑化 (高次の要素) : X.F.x += p(D⁻¹A) D⁻¹ X.F.r。X.F.r は壊される
static void hx_smooth_blocks(void)
{
	amg_level_t *L = &X.F;
	const int nv = X.nv, n = L->A.n * nv;
	const double hi = X.blam, lo = X.blam / AMG_BRATIO;
	const double th = (hi + lo) / 2, de = (hi - lo) / 2, sg = th / de;
	double rho = 1 / sg;
	int i;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->d[i] = 0;
	block_step(nv, L->r, 0, 1 / th, L->d, L->x);
	for (int q = 1; q < AMG_BDEG; q++) {
		block_mul(nv, L->d, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
		for (i = 0; i < n; i++) L->r[i] -= L->w[i];
		const double rn = 1 / ((2 * sg) - rho);
		block_step(nv, L->r, rn * rho, 2 * rn / de, L->d, L->x);
		rho = rn;
	}
}


// 高次の写像の検査 : ∇(x_j x_k) = x_j e_k + x_k e_j は 1 次の場なので (曲がっていない 2 次以上の要素では) 写像で厳密に表せ、
// 回転が 0 なので S u = 0、(A, φ) -> (A + ∇p, φ - jωp) の零空間から T u = (TG) p (p は節点の値 x_j x_k を φ の基底に直したもの。
// 泡の勾配の係数の誤りは回転に出ず、こちらでだけ見える)。写像の誤りは回数しか変えず、粗い格子ではほとんど見えないので、ずれをログに出す
// (K は周波数領域の実部で、辺 x 辺 は S、辺 x 節点 は TG。omega M の辺 x 辺 は ωT、ω は登録した値)
static double hx_map_defect(const crs_t *K, const crs_t *M, double omega)
{
	const int na = HxMap.na, np = (int)(HxN - na), nv = NNode;
	const double *c[3] = {Xp, Yp, Zp};
	double *u = (double *)malloc(((size_t)na + 1) * sizeof(double)), worst = 0;
	double *y = (double *)malloc(((size_t)np + 1) * sizeof(double));
	double *g = (double *)malloc(((size_t)np + 1) * sizeof(double));
	for (int j = 0; j < 3; j++) {
		for (int k = j; k < 3; k++) {
			double um = 0, sm = 0, rm = 0, tm = 0, qm = 0;
			// 節点の後ろは、2 次の階層的な基底では辺の中点、種別の混在の格子では詰め物の未知数 (値を使わない)
			for (int i = 0; i < np; i++) {
				y[i] = 0;
				if ((i >= nv) && (HxMap.qrp == NULL)) continue;
				const int a = ((i < nv) ? i : EdgeFrom[i - nv]), b = ((i < nv) ? i : EdgeTo[i - nv]);
				y[i] = 0.25 * (c[j][a] + c[j][b]) * (c[k][a] + c[k][b]);
			}
			for (int i = 0; i < np; i++) {
				g[i] = y[i];
				if (HxMap.qrp == NULL) continue;
				g[i] = 0;
				for (int64_t p = HxMap.qrp[i]; p < HxMap.qrp[i + 1]; p++) g[i] += HxMap.qv[p] * y[HxMap.qci[p]];
			}
			for (int i = 0; i < na; i++) {
				u[i] = 0;
				for (int64_t p = HxMap.rp[i]; p < HxMap.rp[i + 1]; p++) {
					const int a = HxMap.ci[p];
					u[i] += (c[j][a] * HxMap.h[(3 * p) + k]) + (c[k][a] * HxMap.h[(3 * p) + j]);
				}
				if (fabs(u[i]) > um) um = fabs(u[i]);
			}
			for (int i = 0; i < na; i++) {
				double t = 0, w = 0;
				for (int64_t p = K->rowptr[i]; p < K->rowptr[i + 1]; p++) {
					if (K->col[p] >= na) {
						w -= HxOmega * K->val[p] * g[K->col[p] - na];
						continue;
					}
					w += omega * M->val[p] * u[K->col[p]];
					if (fabs(omega * M->val[p]) > tm) tm = fabs(omega * M->val[p]);
					t += K->val[p] * u[K->col[p]];
					if (fabs(K->val[p]) > sm) sm = fabs(K->val[p]);
				}
				if (fabs(t) > rm) rm = fabs(t);
				if (fabs(w) > qm) qm = fabs(w);
			}
			const double d = (rm / ((sm * um) + 1e-300)) + (qm / ((tm * um) + 1e-300));
			if (d > worst) worst = d;
		}
	}
	free(u); free(y); free(g);
	return worst;
}


static int hx_build(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix, FILE *fp_log, const char *label)
{
	if (HxMap.rp == NULL) hx_map_edges();
	const int n0 = (int)K->n, ne = HxMap.na;
	const double sc = ((M != NULL) ? HxOmega : 1);
	uint64_t key = matrix_key(K, M, omega, fix);
	key = mix(key, &sc, 1);
	if (X.on && (X.n0 == n0) && (X.key == key)) return 0;
	hx_close();
	X.n0 = n0;
	X.sc = sc;
	X.nv = ((M != NULL) ? 2 : 1);

	// 自由な未知数だけの行列。複素の系は ψ = φ / jω の変数で K + ωM にする :
	// 辺 x 辺 = S + ωT、辺 x 節点 = ω TG、節点 x 節点 = ω GᵀTG (もとの行列では -GᵀTG / ω)
	int32_t *no = (int32_t *)malloc((size_t)(n0 + 1) * sizeof(int32_t));
	X.id = (int32_t *)malloc((size_t)(n0 + 1) * sizeof(int32_t));
	int n = 0;
	for (int i = 0; i < n0; i++) {
		if (i == ne) X.nef = n;
		no[i] = -1;
		if (!fix[i]) { X.id[n] = i; no[i] = n++; }
	}
	csr_t *A = &X.F.A;
	A->n = n;
	A->rp = (int64_t *)calloc((size_t)n + 1, sizeof(int64_t));
	A->ci = (int32_t *)malloc((size_t)(K->nnz + 1) * sizeof(int32_t));
	A->v = (double *)malloc((size_t)(K->nnz + 1) * sizeof(double));
	int64_t nz = 0;
	for (int k = 0; k < n; k++) {
		const int i = X.id[k];
		for (int64_t p = K->rowptr[i]; p < K->rowptr[i + 1]; p++) {
			const int j = no[K->col[p]];
			if (j < 0) continue;
			double v = K->val[p];
			if (M != NULL) {
				const int nd = (i >= ne) + (K->col[p] >= ne);
				if (nd == 0) v += omega * M->val[p];
				else if (nd == 1) v *= sc;
				else v = -sc * sc * omega * M->val[p];
			}
			if ((v == 0) && (j != k)) continue;
			A->ci[nz] = j;
			A->v[nz++] = v;
		}
		A->rp[k + 1] = nz;
	}
	int bad = level_setup(&X.F, X.nv);
	if (!bad) {
		csr_t E, B;
		csr_block(A, 0, X.nef, &E);
		hx_vector_space(&E, fix);
		csr_free(&E);
		csr_block(A, X.nef, n, &B);
		hx_scalar_space(&B, no);
		csr_free(&B);
		if (HxHigh) hx_blocks(K, no);
		bad = (hier_build(H_VEC, 3 * X.nv, NULL, label) || hier_build(H_PSI, X.nv, NULL, label));
	}
	free(no);
	if (bad) {
		if (fp_log != NULL) fprintf(fp_log, "  %-10s multigrid : the matrix has a non-positive diagonal; Jacobi is used\n", label);
		hx_close();
		return 1;
	}
	X.key = key;
	X.on = 1;
	NSetup++;
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s multigrid : %d unknowns (A-phi), auxiliary nodal systems %d x 3 (%d levels) and %d (%d levels)",
			label, n, H_VEC->L[0].A.n, H_VEC->nlev, H_PSI->L[0].A.n, H_PSI->nlev);
		if (X.nblk > 0) fprintf(fp_log, ", %d smoothing blocks (%.1f values per column index)", X.nblk, (double)X.bvp[X.nblk] / ((double)X.bcp[X.nblk] + 1e-300));
		if (HxHigh && (M != NULL)) fprintf(fp_log, ", vertex map defect %.1e", hx_map_defect(K, M, omega));
		fprintf(fp_log, "\n");
		fflush(fp_log);
	}
	return 0;
}


// 補助の補正 : X.F.x += (V + Ψ) X.F.r
static void hx_aux(void)
{
	const int nv = X.nv, nef = X.nef, m = H_VEC->L[0].A.n, ms = H_PSI->L[0].A.n * nv;
	const double *r = X.F.r;
	double *x = X.F.x;
	int i;
	if (m > 0) {
		double *b = H_VEC->L[0].b;
		const double *z = H_VEC->L[0].x;
#ifdef _OPENMP
#pragma omp parallel for if (m > AMG_NPAR)
#endif
		for (i = 0; i < m; i++) {
			double s[AMG_NVMAX] = {0, 0, 0, 0, 0, 0};
			for (int64_t p = X.R.rp[i]; p < X.R.rp[i + 1]; p++) {
				const int64_t k = X.R.ci[p];
				const double *h = &X.R.v[3 * p];
				for (int c = 0; c < nv; c++) {
					for (int d = 0; d < 3; d++) s[(3 * c) + d] += h[d] * r[(k * nv) + c];
				}
			}
			for (int c = 0; c < (3 * nv); c++) b[((int64_t)i * 3 * nv) + c] = s[c];
		}
		vcycle(H_VEC, 0);
#ifdef _OPENMP
#pragma omp parallel for if (nef > AMG_NPAR)
#endif
		for (i = 0; i < nef; i++) {
			for (int64_t p = X.P.rp[i]; p < X.P.rp[i + 1]; p++) {
				const int64_t a = X.P.ci[p];
				const double *h = &X.P.v[3 * p];
				for (int c = 0; c < nv; c++) {
					const double *za = &z[((a * nv) + c) * 3];
					x[((int64_t)i * nv) + c] += (h[0] * za[0]) + (h[1] * za[1]) + (h[2] * za[2]);
				}
			}
		}
	}
	if (ms > 0) {
		double *b = H_PSI->L[0].b;
		const double *z = H_PSI->L[0].x;
		const int64_t o = (int64_t)nef * nv;
#ifdef _OPENMP
#pragma omp parallel for if (ms > AMG_NPAR)
#endif
		for (i = 0; i < ms; i++) b[i] = r[o + i];
		if (X.Q.n > 0) csr_mul(&X.Qt, nv, &r[o], b);
		vcycle(H_PSI, 0);
		if (X.Q.n > 0) {
			csr_mul(&X.Q, nv, z, X.t);
			z = X.t;
		}
#ifdef _OPENMP
#pragma omp parallel for if (ms > AMG_NPAR)
#endif
		for (i = 0; i < ms; i++) x[o + i] += z[i];
	}
}


// X.F.b -> X.F.x
static void hx_cycle(void)
{
	const int n = X.F.A.n * X.nv;
	int i;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) {
		X.F.x[i] = 0;
		X.F.r[i] = X.F.b[i];
	}
	hx_aux();
	hx_resid();
	if (X.nblk > 0) hx_smooth_blocks();
	else chebyshev(&X.F, X.nv, X.F.x, X.F.r);
	hx_resid();
	hx_aux();
}


// z = B r (B は対称正定値)。固定した未知数の z は 0。n は系の未知数の数
void amg_apply(int64_t n0, const double *r, double *z)
{
	const int node = (n0 == num_node());
	amg_level_t *L = (node ? &H_NODE->L[0] : &X.F);
	const int32_t *id = (node ? H_NODE->id : X.id);
	const int n = L->A.n, nt = (int)n0;
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) L->b[i] = r[id[i]];
	if (node) vcycle(H_NODE, 0);
	else hx_cycle();
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < nt; i++) z[i] = 0;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) z[id[i]] = L->x[i];
}


// 複素数の残差 (COCG) : 実の前処理を実部と虚部に掛ける
void amg_apply_c(int64_t n0, const double *rr, const double *ri, double *zr, double *zi)
{
	const int node = (n0 == num_node());
	amg_level_t *L = (node ? &H_NODE->L[0] : &X.F);
	const int32_t *id = (node ? H_NODE->id : X.id);
	const int n = L->A.n, nt = (int)n0, nef = (node ? n : X.nef);
	const double w = (node ? 1 : X.sc);
	int i;
	// φ の行は jω 倍して ψ の行に、解の ψ は jω 倍して φ に戻す
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		const double a = rr[id[i]], b = ri[id[i]];
		L->b[(2 * (int64_t)i) + 0] = ((i < nef) ? a : (-w * b));
		L->b[(2 * (int64_t)i) + 1] = ((i < nef) ? b : (w * a));
	}
	if (node) vcycle(H_NODE, 0);
	else hx_cycle();
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < nt; i++) zr[i] = zi[i] = 0;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		const double a = L->x[(2 * (int64_t)i) + 0], b = L->x[(2 * (int64_t)i) + 1];
		zr[id[i]] = ((i < nef) ? a : (-w * b));
		zi[id[i]] = ((i < nef) ? b : (w * a));
	}
}


// 行列を行ブロックで分散しているとき (mpisolve = 2) は、直接解法と同じく全体を全 rank に集めて同じ階層を作る
int amg_setup(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix, FILE *fp_log, const char *label)
{
	const int node = (K->n == num_node());
	crs_t FK, FM;
	if (!crs_gather_full(K, &FK)) {
		return (node ? amg_build(K, M, omega, fix, fp_log, label) : hx_build(K, M, omega, fix, fp_log, label));
	}
	const int m = ((M != NULL) && crs_gather_full(M, &FM));
	const crs_t *M1 = (m ? &FM : M);
	const int ierr = (node ? amg_build(&FK, M1, omega, fix, fp_log, label) : hx_build(&FK, M1, omega, fix, fp_log, label));
	crs_free(&FK);
	if (m) crs_free(&FM);
	return ierr;
}


// この系に使うか : 未知数が節点の系と、登録された辺要素の A-φ の系
int amg_use(int64_t n)
{
	if (!Multigrid || Direct) return 0;
	return ((n == num_node()) || ((HxOmega >= 0) && !GaugeTree && (n == HxN)));
}
