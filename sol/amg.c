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
前処理を実部と虚部に掛ける) に使う。辺要素の系は勾配の零空間が集約で表せないので、1 次の要素の A-φ の系だけ、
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


// ---- 辺要素の A-φ の系 (1 次、eddy3d.c) : Hiptmair・Xu の補助空間の前処理 ----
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

static struct {
	int on;
	int n0;						// もとの系の未知数の数
	int nv;						// 右辺の数 (複素数なら 2)
	uint64_t key;
	double sc;					// ψ と φ の比 ω (過渡解析は 1)
	int32_t *id;				// 自由な未知数の番号 -> もとの番号
	int nef;					// そのうち辺の数 (先頭に並ぶ)
	amg_level_t F;				// もとの系 (自由な未知数、ψ の変数)
	int32_t *ea, *eb;			// 辺の両端の補助の節点 (-1 は固定)
	double *h;					// [nef][3] 辺のベクトルの半分
	csr_t R;					// 補助の節点に集まる辺 (値は使わない)
} X;

static double HxOmega = -1;		// 解いている A-φ の系の ω (負なら無し)。組み立てのときに登録する

void hx_register(double omega)
{
	HxOmega = omega;
}


static void hx_close(void)
{
	level_free(&X.F);
	csr_free(&X.R);
	free(X.id); free(X.ea); free(X.eb); free(X.h);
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
	for (int k = 0; k < nef; k++) nv[EdgeFrom[X.id[k]]] = nv[EdgeTo[X.id[k]]] = 1;
	for (int e = 0; e < NEdge; e++) if (fix[e]) nv[EdgeFrom[e]] = nv[EdgeTo[e]] = 0;	// awall の上では 0
	int m = 0;
	for (int a = 0; a < NNode; a++) nv[a] = (nv[a] ? m++ : -1);
	X.ea = (int32_t *)malloc(((size_t)nef + 1) * sizeof(int32_t));
	X.eb = (int32_t *)malloc(((size_t)nef + 1) * sizeof(int32_t));
	X.h = (double *)malloc(((size_t)nef + 1) * 3 * sizeof(double));
	csr_t P;
	P.n = nef;
	P.rp = (int64_t *)calloc((size_t)nef + 1, sizeof(int64_t));
	P.ci = (int32_t *)malloc(((size_t)nef + 1) * 2 * sizeof(int32_t));
	P.v = (double *)malloc(((size_t)nef + 1) * 2 * sizeof(double));
	int64_t q = 0;
	for (int k = 0; k < nef; k++) {
		const int a = EdgeFrom[X.id[k]], b = EdgeTo[X.id[k]];
		X.ea[k] = nv[a];
		X.eb[k] = nv[b];
		X.h[(3 * (int64_t)k) + 0] = 0.5 * (Xp[b] - Xp[a]);
		X.h[(3 * (int64_t)k) + 1] = 0.5 * (Yp[b] - Yp[a]);
		X.h[(3 * (int64_t)k) + 2] = 0.5 * (Zp[b] - Zp[a]);
		if (nv[a] >= 0) P.ci[q++] = nv[a];
		if (nv[b] >= 0) P.ci[q++] = nv[b];
		P.rp[k + 1] = q;
	}
	free(nv);
	csr_t *V = &H_VEC->L[0].A;
	for (int d = 0; d < 3; d++) {
		csr_t T1, T2, R;
		for (int k = 0; k < nef; k++) {
			for (int64_t p = P.rp[k]; p < P.rp[k + 1]; p++) P.v[p] = X.h[(3 * (int64_t)k) + d];
		}
		csr_transpose(&P, m, &R);
		csr_product(E, &P, m, &T1);
		csr_product(&R, &T1, m, &T2);
		csr_free(&T1);
		if (d == 0) *V = T2;
		else {
			// 値に依らず同じ形なので位置が揃う
			for (int64_t p = 0; p < V->rp[m]; p++) V->v[p] += T2.v[p];
			csr_free(&T2);
		}
		if (d == 2) X.R = R;
		else csr_free(&R);
	}
	csr_free(&P);
}


static int hx_build(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix, FILE *fp_log, const char *label)
{
	const int n0 = (int)K->n, ne = NEdge;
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
	free(no);
	int bad = level_setup(&X.F, X.nv);
	if (!bad) {
		csr_t E;
		csr_block(A, 0, X.nef, &E);
		hx_vector_space(&E, fix);
		csr_free(&E);
		csr_block(A, X.nef, n, &H_PSI->L[0].A);
		bad = (hier_build(H_VEC, 3 * X.nv, NULL, label) || hier_build(H_PSI, X.nv, NULL, label));
	}
	if (bad) {
		if (fp_log != NULL) fprintf(fp_log, "  %-10s multigrid : the matrix has a non-positive diagonal; Jacobi is used\n", label);
		hx_close();
		return 1;
	}
	X.key = key;
	X.on = 1;
	NSetup++;
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s multigrid : %d unknowns (A-phi), auxiliary nodal systems %d x 3 (%d levels) and %d (%d levels)\n",
			label, n, H_VEC->L[0].A.n, H_VEC->nlev, H_PSI->L[0].A.n, H_PSI->nlev);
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
				const double *h = &X.h[3 * k];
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
			const double *h = &X.h[3 * (int64_t)i];
			for (int side = 0; side < 2; side++) {
				const int64_t a = (side ? X.eb[i] : X.ea[i]);
				if (a < 0) continue;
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
		vcycle(H_PSI, 0);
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
	level_resid(&X.F, X.nv);
	chebyshev(&X.F, X.nv, X.F.x, X.F.r);
	level_resid(&X.F, X.nv);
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


// この系に使うか : 未知数が節点の系と、eddy3d.c が登録した 1 次の辺要素の A-φ の系
int amg_use(int64_t n)
{
	if (!Multigrid || Direct) return 0;
	return ((n == num_node()) || ((HxOmega >= 0) && !GaugeTree && (n == ((int64_t)NEdge + NNode))));
}
