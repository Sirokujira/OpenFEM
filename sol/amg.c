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
前処理を実部と虚部に掛ける) に使う。辺要素の系 (A / E) には使えない (勾配の零空間が集約で表せない)。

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

static struct {
	int on;						// 階層がある
	int n0;						// もとの系の未知数の数
	int nlev;
	uint64_t key;				// 作ったときの行列の指紋
	int32_t *id;				// 自由な未知数の番号 -> もとの番号
	amg_level_t L[AMG_LEVMAX];
	double *dense;				// いちばん粗い系の LDLᵀ (NULL なら平滑化だけ)
} G;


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


void amg_close(void)
{
	for (int l = 0; l < G.nlev; l++) {
		amg_level_t *L = &G.L[l];
		csr_free(&L->A);
		csr_free(&L->P);
		csr_free(&L->R);
		free(L->dinv);
		free(L->x); free(L->b); free(L->r); free(L->d); free(L->w);
	}
	free(G.id);
	free(G.dense);
	memset(&G, 0, sizeof(G));
}


// y = A x
static void csr_mul(const csr_t *A, const double *x, double *y)
{
	const int n = A->n;
	int i;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) {
		double s = 0;
		for (int64_t p = A->rp[i]; p < A->rp[i + 1]; p++) s += A->v[p] * x[A->ci[p]];
		y[i] = s;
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
static int level_setup(amg_level_t *L)
{
	const int n = L->A.n;
	const size_t nb = (size_t)(n + 1) * sizeof(double);
	L->dinv = (double *)malloc(nb);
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
static void dense_factor(const csr_t *A)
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
	G.dense = a;
}

static void dense_solve(int n, const double *b, double *x)
{
	const double *a = G.dense;
	for (int i = 0; i < n; i++) {
		double s = b[i];
		for (int j = 0; j < i; j++) s -= a[((size_t)i * n) + j] * x[j];
		x[i] = s;
	}
	for (int i = 0; i < n; i++) {
		const double d = a[((size_t)i * n) + i];
		x[i] = ((d > 0) ? (x[i] / d) : 0);
	}
	for (int i = n - 1; i >= 0; i--) {
		for (int j = 0; j < i; j++) x[j] -= a[((size_t)i * n) + j] * x[i];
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


// 階層を作る (M == NULL なら K、そうでなければ K + ω M)。同じ行列なら前のものを使う (ポートごとの右辺など)。
// 戻り値 0 = 使える、それ以外 = 対角の前処理に戻す
static int amg_build(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix, FILE *fp_log, const char *label)
{
	const int n0 = (int)K->n;
	uint64_t key = mix(1469598103934665603ULL, K->val, (size_t)K->nnz);
	key = mix(key, K->col, (size_t)(K->nnz / 2));
	if (M != NULL) {
		key = mix(key, M->val, (size_t)K->nnz);
		key = mix(key, &omega, 1);
	}
	for (int i = 0; i < n0; i++) if (fix[i]) key = (key ^ (uint64_t)i) * 0x9E3779B97F4A7C15ULL;
	if (G.on && (G.n0 == n0) && (G.key == key)) return 0;
	amg_close();
	G.n0 = n0;

	// 自由な未知数だけの行列
	int32_t *no = (int32_t *)malloc((size_t)(n0 + 1) * sizeof(int32_t));
	G.id = (int32_t *)malloc((size_t)(n0 + 1) * sizeof(int32_t));
	int n = 0;
	for (int i = 0; i < n0; i++) {
		no[i] = -1;
		if (!fix[i]) { G.id[n] = i; no[i] = n++; }
	}
	csr_t *A = &G.L[0].A;
	G.nlev = 1;
	A->n = n;
	A->rp = (int64_t *)malloc((size_t)(n + 1) * sizeof(int64_t));
	A->ci = (int32_t *)malloc((size_t)(K->nnz + 1) * sizeof(int32_t));
	A->v = (double *)malloc((size_t)(K->nnz + 1) * sizeof(double));
	int64_t nz = 0;
	A->rp[0] = 0;
	for (int k = 0; k < n; k++) {
		const int i = G.id[k];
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

	double total = (double)nz;
	for (;;) {
		amg_level_t *L = &G.L[G.nlev - 1];
		if (level_setup(L)) {
			if (fp_log != NULL) fprintf(fp_log, "  %-10s multigrid : the matrix has a non-positive diagonal; Jacobi is used\n", label);
			amg_close();
			return 1;
		}
		const int nl = L->A.n;
		if (nl <= AMG_NDENSE) { dense_factor(&L->A); break; }
		if (G.nlev == AMG_LEVMAX) break;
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
		csr_product(&L->R, &T, na, &G.L[G.nlev].A);
		csr_free(&T);
		total += (double)G.L[G.nlev].A.rp[na];
		G.nlev++;
	}
	G.key = key;
	G.on = 1;
	NSetup++;
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s multigrid : %d levels, %d -> %d unknowns, operator complexity = %.2f\n", label,
			G.nlev, n, G.L[G.nlev - 1].A.n, ((nz > 0) ? (total / (double)nz) : 1.0));
		fflush(fp_log);
	}
	return 0;
}


// 行列を行ブロックで分散しているとき (mpisolve = 2) は、直接解法と同じく全体を全 rank に集めて同じ階層を作る
int amg_setup(const crs_t *K, const crs_t *M, double omega, const unsigned char *fix, FILE *fp_log, const char *label)
{
	crs_t FK, FM;
	if (!crs_gather_full(K, &FK)) return amg_build(K, M, omega, fix, fp_log, label);
	const int m = ((M != NULL) && crs_gather_full(M, &FM));
	const int ierr = amg_build(&FK, (m ? &FM : M), omega, fix, fp_log, label);
	crs_free(&FK);
	if (m) crs_free(&FM);
	return ierr;
}


// Chebyshev の平滑化 : x += p(D⁻¹A) D⁻¹ r。r は残差で、壊される。D⁻¹A について対称な多項式なので前後に使ってよい
static void chebyshev(amg_level_t *L, double *x, double *r)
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
		d[i] = di[i] * r[i] / th;
		x[i] += d[i];
	}
	for (int k = 1; k < AMG_DEG; k++) {
		csr_mul(&L->A, d, w);
		const double rn = 1 / ((2 * sg) - rho);
		const double c1 = rn * rho, c2 = 2 * rn / de;
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
		for (i = 0; i < n; i++) {
			r[i] -= w[i];
			d[i] = (c1 * d[i]) + (c2 * di[i] * r[i]);
			x[i] += d[i];
		}
		rho = rn;
	}
}


static void vcycle(int l)
{
	amg_level_t *L = &G.L[l];
	const int n = L->A.n;
	const int last = (l == (G.nlev - 1));
	if (last && (G.dense != NULL)) {
		dense_solve(n, L->b, L->x);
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
	chebyshev(L, L->x, L->r);
	if (last) return;
	csr_mul(&L->A, L->x, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->r[i] = L->b[i] - L->w[i];
	csr_mul(&L->R, L->r, G.L[l + 1].b);
	vcycle(l + 1);
	csr_mul(&L->P, G.L[l + 1].x, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->x[i] += L->w[i];
	csr_mul(&L->A, L->x, L->w);
#ifdef _OPENMP
#pragma omp parallel for if (n > AMG_NPAR)
#endif
	for (i = 0; i < n; i++) L->r[i] = L->b[i] - L->w[i];
	chebyshev(L, L->x, L->r);
}


// z = B r (B は対称正定値)。固定した未知数の z は 0
void amg_apply(const double *r, double *z)
{
	const int n = G.L[0].A.n, n0 = G.n0;
	double *b = G.L[0].b;
	const double *x = G.L[0].x;
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) b[i] = r[G.id[i]];
	vcycle(0);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n0; i++) z[i] = 0;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) z[G.id[i]] = x[i];
}


// この系に使うか : 未知数が節点の系だけ (辺要素の系は辺の数だけ大きい)
int amg_use(int64_t n)
{
	return (Multigrid && !Direct && (n == num_node()));
}
