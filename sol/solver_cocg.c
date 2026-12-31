/*
solver_cocg.c

複素対称行列 A = K + jω M に対する COCG 法
(Conjugate Orthogonal Conjugate Gradient、対角前処理付き)。

時間調和渦電流問題 ∫ν∇w・∇Az + jω∫σ w Az = ∫σ w V' の係数行列は
複素**対称** (Hermite ではない) なので、内積に共役を取らない双一次形式
(x, y) = Σ x_i y_i を使う COCG が使える。

複素数は実部・虚部の配列を別に持つ (MSVC の C99 complex 依存を避ける)。
K と M は同じ CRS パターンを共有する。

戻り値 : 反復回数 (収束しなかった場合は負)
*/

#include "fem.h"
#include "fem_prototype.h"

// 複素数の積・商 (スカラー)
static void cmul(double ar, double ai, double br, double bi, double *cr, double *ci)
{
	*cr = (ar * br) - (ai * bi);
	*ci = (ar * bi) + (ai * br);
}

static void cdiv(double ar, double ai, double br, double bi, double *cr, double *ci)
{
	const double d = (br * br) + (bi * bi);
	*cr = ((ar * br) + (ai * bi)) / d;
	*ci = ((ai * br) - (ar * bi)) / d;
}


// 双一次形式 (共役を取らない) の内積
static void cdot(const double *ar, const double *ai, const double *br, const double *bi,
	int n, double *sr, double *si)
{
	double xr = 0, xi = 0;
	int i;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:xr) reduction(+:xi)
#endif
	for (i = 0; i < n; i++) {
		xr += (ar[i] * br[i]) - (ai[i] * bi[i]);
		xi += (ar[i] * bi[i]) + (ai[i] * br[i]);
	}
	*sr = xr;
	*si = xi;
}


// 2 ノルム
static double cnorm(const double *ar, const double *ai, int n)
{
	double s = 0;
	int i;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:s)
#endif
	for (i = 0; i < n; i++) {
		s += (ar[i] * ar[i]) + (ai[i] * ai[i]);
	}

	return sqrt(s);
}


// 続けて解いた COCG の反復回数の集計 (反復解法だけ)。前の解から始める処理が働いているかどうかは
// 答えに出ない (遅くなるだけ) ので、最初の 1 回と全体の平均をログに出して検査で見る
static int64_t CgTotal;
static int CgSolves, CgFirst, CgWarm;

void cocg_count_reset(void)
{
	CgTotal = 0;
	CgSolves = CgFirst = CgWarm = 0;
}

void cocg_count_log(FILE *fp_log)
{
	if (CgSolves < 2) return;
	fprintf(fp_log, "  COCG : %d solves, %d iterations in the first, %.1f on average%s\n",
		CgSolves, CgFirst, (double)CgTotal / CgSolves, (CgWarm ? " (warm start)" : ""));
}


// 前の解から反復を始めるための準備 : 端子電流に合わせて s 倍した解 x を励振電圧の尺度に戻し、
// Dirichlet の成分 (持ち上げ x_D が別に持つ) を 0 にする
static void cocg_unscale(int n, double sr, double si, double *xr, double *xi, const unsigned char *fix)
{
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		if (fix[i]) xr[i] = xi[i] = 0;
		else {
			const double ar = xr[i], ai = xi[i];
			cdiv(ar, ai, sr, si, &xr[i], &xi[i]);
		}
	}
}


int solver_cocg(const crs_t *K, const crs_t *M, double omega,
	const double *br, const double *bi, double *xr, double *xi,
	const unsigned char *fix, int maxiter, int nout, double converg,
	FILE *fp_log, const char *label)
{
	return solver_cocg_from(K, M, omega, br, bi, xr, xi, 0, fix, maxiter, nout, converg, fp_log, label);
}


// warm = 1 : xr / xi に入っている値を初期値にする (fix の成分は 0 であること)。温度や ν の反復のように、
// 少しだけ違う系を続けて解くときに使う。収束の判定は 0 から始めるときと同じ |r| / |b| なので精度は変わらない。
// 直接解法は初期値を使わない。
// **実効磁気抵抗率 (B-H) の反復には使わないこと** : 0 から始めると打ち切りの誤差が毎回ほぼ同じで ν の差から
// 打ち消し合うが、前の解から始めると誤差が履歴に依って揺れ、dν/ν が内側の許容の数百倍で止まる
// (bar_air_bh で 38 回 -> 100 回でも終わらない、実測)
int solver_cocg_from(const crs_t *K, const crs_t *M, double omega,
	const double *br, const double *bi, double *xr, double *xi, int warm,
	const unsigned char *fix, int maxiter, int nout, double converg,
	FILE *fp_log, const char *label)
{
	const int n = (int)K->n;

	// direct = 1 のときは直接解法 (LDL^T) に回す。
	// 反復回数の代わりに 0 を返す (実対称系の solver_cg と同じ約束)
	if (Direct) {
		return ((solver_direct_c(K, M, omega, br, bi, xr, xi, fix, fp_log, label) == 0)
			? 0 : -1);
	}

	double *rr = (double *)malloc(n * sizeof(double));
	double *ri = (double *)malloc(n * sizeof(double));
	double *pr = (double *)malloc(n * sizeof(double));
	double *pi = (double *)malloc(n * sizeof(double));
	double *qr = (double *)malloc(n * sizeof(double));
	double *qi = (double *)malloc(n * sizeof(double));
	double *zr = (double *)malloc(n * sizeof(double));
	double *zi = (double *)malloc(n * sizeof(double));
	double *dr = (double *)malloc(n * sizeof(double));
	double *di = (double *)malloc(n * sizeof(double));
	double *w1 = (double *)malloc(n * sizeof(double));
	double *w2 = (double *)malloc(n * sizeof(double));
	double *w3 = (double *)malloc(n * sizeof(double));
	double *w4 = (double *)malloc(n * sizeof(double));

	// 対角前処理 (K + jωM の対角)
	crs_diag(K, dr);
	crs_diag(M, di);
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		if (fix[i]) {
			dr[i] = 1;
			di[i] = 0;
		}
		else {
			di[i] *= omega;
			if ((dr[i] == 0) && (di[i] == 0)) dr[i] = 1;
		}
	}

#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		if (!warm) xr[i] = xi[i] = 0;
		rr[i] = br[i];
		ri[i] = bi[i];
	}

	const double bnorm = cnorm(br, bi, n);
	int done = 0;
	if (warm && (bnorm > 0)) {
		// r = b - A x0。0 から始めるより悪い初期値は捨てる
		crs_spmv_c(K, M, omega, xr, xi, qr, qi, fix, w1, w2, w3, w4);
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < n; i++) {
			rr[i] = br[i] - qr[i];
			ri[i] = bi[i] - qi[i];
		}
		const double r0 = cnorm(rr, ri, n);
		if (!(r0 < bnorm)) {
#ifdef _OPENMP
#pragma omp parallel for
#endif
			for (i = 0; i < n; i++) {
				xr[i] = xi[i] = 0;
				rr[i] = br[i];
				ri[i] = bi[i];
			}
		}
		else if (r0 < (converg * bnorm)) {
			if (fp_log != NULL) {
				fprintf(fp_log, "  %-10s %8d %13.5e %s\n", label, 0, r0 / bnorm, "converged");
				fflush(fp_log);
			}
			done = 1;
			CgSolves++;
		}
	}
	if ((bnorm <= 0) || done) {
		if (bnorm <= 0) for (i = 0; i < n; i++) xr[i] = xi[i] = 0;
		free(rr); free(ri); free(pr); free(pi); free(qr); free(qi);
		free(zr); free(zi); free(dr); free(di);
		free(w1); free(w2); free(w3); free(w4);
		return 0;
	}

#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		cdiv(rr[i], ri[i], dr[i], di[i], &zr[i], &zi[i]);
		pr[i] = zr[i];
		pi[i] = zi[i];
	}
	double rzr, rzi;
	cdot(rr, ri, zr, zi, n, &rzr, &rzi);

	// 断面 2 次元の渦電流 (節点の系) : 実の K + ωM のマルチグリッドを実部と虚部に掛ける。実対称なので
	// 共役を取らない双一次形式の COCG にそのまま使える
	const int amg = (amg_use(n) && (amg_setup(K, M, omega, fix, fp_log, label) == 0));
	if (amg) {
		amg_apply_c(n, rr, ri, zr, zi);
		memcpy(pr, zr, n * sizeof(double));
		memcpy(pi, zi, n * sizeof(double));
		cdot(rr, ri, zr, zi, n, &rzr, &rzi);
	}

	int iter = 0;
	double resid = 1;
	int converged = 0;

	for (iter = 1; iter <= maxiter; iter++) {
		crs_spmv_c(K, M, omega, pr, pi, qr, qi, fix, w1, w2, w3, w4);

		double pqr, pqi;
		cdot(pr, pi, qr, qi, n, &pqr, &pqi);
		if ((pqr == 0) && (pqi == 0)) break;
		double ar, ai;
		cdiv(rzr, rzi, pqr, pqi, &ar, &ai);

#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < n; i++) {
			double tr, ti;
			cmul(ar, ai, pr[i], pi[i], &tr, &ti);
			xr[i] += tr;
			xi[i] += ti;
			cmul(ar, ai, qr[i], qi[i], &tr, &ti);
			rr[i] -= tr;
			ri[i] -= ti;
		}

		resid = cnorm(rr, ri, n) / bnorm;
		if ((fp_log != NULL) && ((iter % nout) == 0)) {
			fprintf(fp_log, "  %-10s %8d %13.5e\n", label, iter, resid);
			fflush(fp_log);
		}
		if (!isfinite(resid)) break;	// NaN / 桁あふれ。続けても戻らないので上限まで回さない (小さい格子で分単位かかっていた)
		if (resid < converg) {
			converged = 1;
			break;
		}

		if (amg) {
			amg_apply_c(n, rr, ri, zr, zi);
		}
		else {
#ifdef _OPENMP
#pragma omp parallel for
#endif
			for (i = 0; i < n; i++) {
				cdiv(rr[i], ri[i], dr[i], di[i], &zr[i], &zi[i]);
			}
		}
		double nr, ni;
		cdot(rr, ri, zr, zi, n, &nr, &ni);
		double betar, betai;
		cdiv(nr, ni, rzr, rzi, &betar, &betai);
		rzr = nr;
		rzi = ni;

#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < n; i++) {
			double tr, ti;
			cmul(betar, betai, pr[i], pi[i], &tr, &ti);
			pr[i] = zr[i] + tr;
			pi[i] = zi[i] + ti;
		}
	}

	if (fp_log != NULL) {
		fprintf(fp_log, "  %-10s %8d %13.5e %s\n", label, iter, resid,
			(converged ? "converged" : "*** NOT converged"));
		fflush(fp_log);
	}

	free(rr); free(ri); free(pr); free(pi); free(qr); free(qi);
	free(zr); free(zi); free(dr); free(di);
	free(w1); free(w2); free(w3); free(w4);

	if (amg) amg_count(iter);
	if (CgSolves == 0) CgFirst = iter;
	CgSolves++;
	CgTotal += iter;

	return (converged ? iter : -iter);
}


// 熱連成の反復の 2 回目以降 : 前の解 (端子電流に合わせて wsr + j wsi 倍してある) から解く。
// 0 から始めるときと違って打ち切りの誤差が履歴に依って揺れ、R の差で打ち消し合わない。内側の許容を熱の許容
// (ThermalTol) より 1 桁小さくしておかないと dR/R がその揺れで止まり、「熱暴走」と誤って止まる
// (既定の 1e-9 / 1e-10、10 MHz・940 A で 26 回 -> 200 回でも終わらない、実測)。
// 下限は 1e-12 (丸めで届かない許容を求めない)。それでも収束しなければ従来どおり 0 から Solver.converg で解き直す
int solver_cocg_warm(const crs_t *K, const crs_t *M, const double *br, const double *bi,
	double *xr, double *xi, double wsr, double wsi, const unsigned char *fix, FILE *fp_log, const char *label)
{
	// マルチグリッドの前処理では、同じ残差でも滑らかな誤差が多めに残って R が揺れるので、もう 1 桁詰める
	// (既定の許容、10 MHz・940 A で外側が 27 回 -> 38 回に増えていた、実測。内側は数回増えるだけ)
	double tol = (amg_use(K->n) ? 0.01 : 0.1) * ThermalTol;
	if (tol < 1e-12) tol = 1e-12;
	if (tol > Solver.converg) tol = Solver.converg;
	cocg_unscale((int)K->n, wsr, wsi, xr, xi, fix);
	CgWarm = 1;
	const int iter = solver_cocg_from(K, M, 1.0, br, bi, xr, xi, 1, fix,
		Solver.maxiter, Solver.nout, tol, fp_log, label);
	if (iter >= 0) return iter;
	return solver_cocg(K, M, 1.0, br, bi, xr, xi, fix, Solver.maxiter, Solver.nout, Solver.converg, fp_log, label);
}
