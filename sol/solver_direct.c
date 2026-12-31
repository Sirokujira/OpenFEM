/*
solver_direct.c

直接解法 (`direct = 1`)。

反復解法しか無いと、悪条件な問題 (高コントラストな材料、扁平な要素、次数の高い要素) で
収束しないときに逃げ道が無い。分解そのものは sparse_ldl.c (近似最小次数 + マルチフロンタル LDL^T)。

2 つの系に対応する:
  solver_direct   : 実対称正定値 (C / L / R / M と、非線形反復の内側)
  solver_direct_c : 複素対称 K + jω M (渦電流 F / A)。共役は取らない (Hermite ではない)

ピボット選択はしない: 選択すると先に決めた充填の形が崩れる。F の系は K が半正定値、
ω M も半正定値で、両者の零空間が交わらないため主小行列式が全て非零になり、
ピボット無しの LDL^T が破綻しないことが示せる。A (A-φ 連成) はそこまで
言えないので、**分解後に真の残差 ‖b − A x‖/‖b‖ を計算してログに出す**
(COCG の残差と同じ意味の数字が並ぶので、破綻すればそこで分かる)。

Dirichlet の扱いは反復解法と完全に同じにする:
固定節点は恒等行 (x_i = b_i = 0) なので、行も列も落とす。
列を落としてよいのは固定節点の解が 0 だから (右辺は持ち上げ済み)。
**行列そのものは書き換えない** (解いた後に反作用を元の行列から取るため)。

L が大きすぎるときは黙って落ちずに**見積もりを出して断る**。
*/

#include "fem.h"
#include "fem_prototype.h"

// L とフロントの置き場所の合計の上限 (バイト)。超えたら反復解法を使うよう促す
#define MAXFACTBYTE (2048.0 * 1024 * 1024)


// 並べ替え・見積もり・分解 (M == NULL なら実対称正定値)。戻り値 0 = 成功
static int direct_factor(sldl_t *S, const crs_t *K, const crs_t *M, double omega,
	const unsigned char *fix, double *pmin, FILE *fp_log, const char *label)
{
	const int cplx = (M != NULL);
	sldl_analyze(S, K, fix);
	const double byte = ((double)S->nnz + S->peak) * (cplx ? 2 : 1) * sizeof(double);
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s direct : sparse LDL^T, nonzeros = %lld (%.1f MB), fronts = %d, flops = %.3e\n",
			label, (long long)S->nnz, byte / (1024 * 1024), S->ns, S->flops * (cplx ? 4 : 1));
		fflush(fp_log);
	}
	if (byte > MAXFACTBYTE) {
		const double gb = byte / (1024.0 * 1024 * 1024);
		if (fp_log != NULL) {
			fprintf(fp_log, "*** the direct solver needs %.1f GB for this mesh; "
				"use the iterative solver (remove 'direct = 1')\n", gb);
		}
		printf("*** direct solver : the factor is too large (%.1f GB); remove 'direct = 1'\n", gb);
		sldl_free(S);
		return -1;
	}

	const int e = sldl_factor(S, K, M, omega, pmin);
	if (e < 0) printf("%s\n", "*** direct solver : out of memory");
	if ((e > 0) && cplx) {
		// 主小行列が特異 (ゲージ固定なしの A-φ 等)
		printf("*** direct solver : the matrix is singular (pivot %d = 0)\n", e - 1);
		if (fp_log != NULL) fprintf(fp_log, "*** direct solver : singular pivot at row %d\n", e - 1);
	}
	if ((e > 0) && !cplx) {
		// 正定値でない (材料が負、境界条件が足りない、等)
		printf("*** direct solver : the matrix is not positive definite (pivot %d = %.4e)\n", e - 1, S->dr[e - 1]);
		if (fp_log != NULL) fprintf(fp_log, "*** direct solver : not positive definite at row %d\n", e - 1);
	}
	if (e) {
		sldl_free(S);
		return -1;
	}
	return 0;
}


static int solver_direct_core(const crs_t *A, const double *b, double *x,
	const unsigned char *fix, FILE *fp_log, const char *label)
{
	sldl_t S;
	double pmin;
	if (direct_factor(&S, A, NULL, 0, fix, &pmin, fp_log, label)) return -1;
	sldl_solve(&S, b, NULL, x, NULL);
	sldl_free(&S);
	return 0;
}


/*
**真の残差を取る。** ピボット選択をしないので、A (A-φ 連成) のように
主小行列の非特異性が保証できない系では分解が破綻し得る。反復解法と同じ
意味の数字 ‖b − A x‖/‖b‖ をログに残せば、壊れたときに黙って通らない。

機械精度までは落ちない。この系は ν ~ 1/μ0 (1e6) と ωσ が桁で違って
‖A‖‖x‖ >> ‖b‖ になるため、後退安定な分解でも相対残差はそこで頭打ちに
なる (実測: plate_line_ac で 5.9e-11、bar_eddy で 4.7e-14。反復改良を
足しても 3.6e-11 までしか下がらず、条件数で決まっていることが分かる)。
そのため判定は 1e-6 と緩くしてある。分解が破綻すれば残差は O(1) になる
ので、この緩さでも検出は効く
*/
static int direct_residual_c(const crs_t *K, const crs_t *M, double omega,
	const double *br, const double *bi, const double *xr, const double *xi,
	const unsigned char *fix, FILE *fp_log, const char *label)
{
	const int n = (int)K->n;
	double *zr = (double *)malloc((size_t)n * sizeof(double));
	double *zi = (double *)malloc((size_t)n * sizeof(double));
	double *w1 = (double *)malloc((size_t)n * sizeof(double));
	double *w2 = (double *)malloc((size_t)n * sizeof(double));
	double *w3 = (double *)malloc((size_t)n * sizeof(double));
	double *w4 = (double *)malloc((size_t)n * sizeof(double));

	crs_spmv_c(K, M, omega, xr, xi, zr, zi, fix, w1, w2, w3, w4);
	double bn = 0, rn = 0;
	for (int i = 0; i < n; i++) {
		const double er = br[i] - zr[i], ei = bi[i] - zi[i];
		bn += (br[i] * br[i]) + (bi[i] * bi[i]);
		rn += (er * er) + (ei * ei);
	}
	const double resid = ((bn > 0) ? sqrt(rn / bn) : 0);

	free(zr); free(zi); free(w1); free(w2); free(w3); free(w4);

	DirectResid = resid;
	const int ok = (resid < 1e-6);
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s %8d %13.5e %s\n", label, 0, resid,
			(ok ? "direct" : "*** direct solver : inaccurate factorization"));
		fflush(fp_log);
	}
	if (!ok) {
		printf("*** direct solver : the residual is %.3e; use the iterative solver\n", resid);
	}

	return (ok ? 0 : -1);
}


static int solver_direct_c_core(const crs_t *K, const crs_t *M, double omega,
	const double *br, const double *bi, double *xr, double *xi,
	const unsigned char *fix, FILE *fp_log, const char *label)
{
	// K と M は同じ CRS パターンを共有する前提 (虚部を K の格納位置に重ねる)。
	// 崩れていたら黙って誤答を出さずにここで落とす
	if ((M->n != K->n) || (M->nnz != K->nnz)) {
		printf("%s\n", "*** direct solver : K and M must share the CRS pattern");
		return -1;
	}

	sldl_t S;
	double pmin;
	if (direct_factor(&S, K, M, omega, fix, &pmin, fp_log, label)) return -1;
	/*
	**ピボットの桁落ち (|d_i| / |a_ii| の最小) をログに出す。** 特異な系は丸めで厳密な 0 のピボットに
	ならないことがある (3 次の Nedelec でゲージの面の自由度を固定し忘れると 2e-17 で、右辺が値域に
	入るので残差も解も正しいまま通る、実測)。正しく固定した系は 5e-2 なので桁で分かれる。判定は
	しない (低周波の F は ωM ≪ K で正当に小さくなり得る) — 検証が値を見る
	*/
	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s direct : smallest pivot / diagonal = %.3e\n", label, pmin);
	}
	sldl_solve(&S, br, bi, xr, xi);
	sldl_free(&S);

	return direct_residual_c(K, M, omega, br, bi, xr, xi, fix, fp_log, label);
}


/*
行列を分散したとき (mpisolve = 2) の直接解法 : 分解は全体の行列を要るので、各 rank の行ブロックを全 rank に
集めて (crs_gather_full) から、全 rank が同じ分解を重複して行う (演算は直列と同じなので答えは直列とビット単位で同じ、全 rank の
解も同じ)。分解の間だけ行列は全体を持つ (組み立てと反復の部分は 1/np のまま)。分散していない行列はそのまま
*/
int solver_direct(const crs_t *A, const double *b, double *x,
	const unsigned char *fix, FILE *fp_log, const char *label)
{
	crs_t F;
	if (!crs_gather_full(A, &F)) return solver_direct_core(A, b, x, fix, fp_log, label);
	const int ierr = solver_direct_core(&F, b, x, fix, fp_log, label);
	crs_free(&F);
	return ierr;
}


int solver_direct_c(const crs_t *K, const crs_t *M, double omega,
	const double *br, const double *bi, double *xr, double *xi,
	const unsigned char *fix, FILE *fp_log, const char *label)
{
	crs_t FK, FM;
	if (!crs_gather_full(K, &FK)) return solver_direct_c_core(K, M, omega, br, bi, xr, xi, fix, fp_log, label);
	if (!crs_gather_full(M, &FM)) {
		crs_free(&FK);
		printf("%s\n", "*** direct solver : K is distributed (mpisolve = 2) but M is not");
		return -1;
	}
	const int ierr = solver_direct_c_core(&FK, &FM, omega, br, bi, xr, xi, fix, fp_log, label);
	crs_free(&FK);
	crs_free(&FM);
	return ierr;
}


/*
係数行列が変わらない系 (線形の過渡解析) : 分解を 1 回だけ行い、刻みごとに代入だけで解く。
ピボットの桁落ちをログに出す (ゲージを固定し忘れると 0 か負になる。複素側と同じ)
*/
int solver_direct_open(chol_t *F, const crs_t *A, const unsigned char *fix, FILE *fp_log, const char *label)
{
	crs_t G;
	int ierr;
	memset(F, 0, sizeof(chol_t));
	if (crs_gather_full(A, &G)) {
		ierr = direct_factor(&F->S, &G, NULL, 0, fix, &F->pmin, fp_log, label);
		crs_free(&G);
	}
	else {
		ierr = direct_factor(&F->S, A, NULL, 0, fix, &F->pmin, fp_log, label);
	}
	if (!ierr && (fp_log != NULL)) {
		fprintf(fp_log, "  %-10s direct : smallest pivot / diagonal = %.3e\n", label, F->pmin);
	}
	return ierr;
}


void solver_direct_close(chol_t *F)
{
	sldl_free(&F->S);
	memset(F, 0, sizeof(chol_t));
}


// 分解済みの系を解いて真の相対残差 ‖b − A x‖/‖b‖ を返す (w は長さ n の作業配列)
double solver_direct_step(const chol_t *F, const crs_t *A, const double *b, double *x,
	const unsigned char *fix, double *w)
{
	sldl_solve(&F->S, b, NULL, x, NULL);
	crs_spmv(A, x, w, fix);
	double bn = 0, rn = 0;
	for (int i = 0; i < F->S.n; i++) {
		const double e = b[i] - w[i];
		bn += b[i] * b[i];
		rn += e * e;
	}
	return ((bn > 0) ? sqrt(rn / bn) : 0);
}
