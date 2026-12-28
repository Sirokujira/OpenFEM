/*
crs.c

CRS 形式の疎行列。

格子が構造格子 (6 面体要素) なので、節点 (i,j,k) の非ゼロ列は
3x3x3 ステンシルを領域内に切り詰めたものに一致する。列は昇順に並ぶので
探索なしに格納位置を計算できる (crs_offset)。
*/

#include "fem.h"
#include "fem_prototype.h"

// 節点 (i,j,k) の隣接範囲
static void stencil_range(int i, int j, int k,
	int *dilo, int *dihi, int *djlo, int *djhi, int *dklo, int *dkhi)
{
	*dilo = (i > 0)  ? -1 : 0;
	*dihi = (i < Nx) ? +1 : 0;
	*djlo = (j > 0)  ? -1 : 0;
	*djhi = (j < Ny) ? +1 : 0;
	*dklo = (k > 0)  ? -1 : 0;
	*dkhi = (k < Nz) ? +1 : 0;
}


// 行 row (= 節点 (i,j,k)) の中で隣接節点 (i+di, j+dj, k+dk) が入る位置
int64_t crs_offset(int64_t rowstart, int i, int j, int k, int di, int dj, int dk)
{
	int dilo, dihi, djlo, djhi, dklo, dkhi;
	stencil_range(i, j, k, &dilo, &dihi, &djlo, &djhi, &dklo, &dkhi);

	const int ndj = djhi - djlo + 1;
	const int ndk = dkhi - dklo + 1;

	return rowstart + ((((int64_t)(di - dilo) * ndj) + (dj - djlo)) * ndk) + (dk - dklo);
}


void crs_alloc(crs_t *A)
{
	if (MeshMode) {
		if (MeshDim == 2) {
			crs_alloc_tri(A);
			return;
		}
		crs_alloc_elem3d(A);		// 四面体・六面体・角柱・ピラミッド (混在可)
		return;
	}

	const int64_t n = num_node();

	A->n = n;
	A->rowptr = (int64_t *)malloc((n + 1) * sizeof(int64_t));

	// 行毎の非ゼロ数 -> rowptr
	A->rowptr[0] = 0;
	for (int i = 0; i <= Nx; i++) {
	for (int j = 0; j <= Ny; j++) {
	for (int k = 0; k <= Nz; k++) {
		int dilo, dihi, djlo, djhi, dklo, dkhi;
		stencil_range(i, j, k, &dilo, &dihi, &djlo, &djhi, &dklo, &dkhi);
		const int64_t nz = (int64_t)(dihi - dilo + 1) * (djhi - djlo + 1) * (dkhi - dklo + 1);
		const int64_t row = node_index(i, j, k);
		A->rowptr[row + 1] = nz;
	}
	}
	}
	for (int64_t row = 0; row < n; row++) {
		A->rowptr[row + 1] += A->rowptr[row];
	}
	A->nnz = A->rowptr[n];

	A->col = (int32_t *)malloc(A->nnz * sizeof(int32_t));
	A->val = (double *)malloc(A->nnz * sizeof(double));

	// 列番号 (昇順)
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i <= Nx; i++) {
	for (int j = 0; j <= Ny; j++) {
	for (int k = 0; k <= Nz; k++) {
		int dilo, dihi, djlo, djhi, dklo, dkhi;
		stencil_range(i, j, k, &dilo, &dihi, &djlo, &djhi, &dklo, &dkhi);
		int64_t p = A->rowptr[node_index(i, j, k)];
		for (int di = dilo; di <= dihi; di++) {
		for (int dj = djlo; dj <= djhi; dj++) {
		for (int dk = dklo; dk <= dkhi; dk++) {
			A->col[p++] = (int32_t)node_index(i + di, j + dj, k + dk);
		}
		}
		}
	}
	}
	}

	crs_zero(A);
}


/*
行列の分散 (mpisolve = 2、C / L / R)。rank は行ブロック [r0, r1) (mpisolve = 1 の行列ベクトル積と
同じ分け方。構造格子の節点は k が最も速く変わる並びなので、x 方向に切った板状の領域。非構造格子は gmsh の
節点番号の連続ブロック) の**行だけ**を持ち、組み立ても自分の行にしか足さない (構造格子は assemble_core が
crs_owns で飛ばし、非構造格子は crs_find が空の行で -1 を返すので p >= 0 の検査で飛ぶ)。rowptr は n + 1 個のまま持ち、
他の rank の行は空 (p0 == p1) にするので、行を引く既存のコードは自分の行についてそのまま動く。
行ごとの和の順序は直列と同じなので、行列ベクトル積・対角・反作用は直列と**ビット単位で同じ**になる。
分散する行列は crs_distribute で登録したもの (DIST_MAX 個まで) だけなので、他の行列の扱いは一切変わらない。
*/
#define DIST_MAX (8)		// 分散する行列の数の上限 (A-φ の実部・虚部、熱連成の電気・熱・熱容量など)
static const crs_t *DistM[DIST_MAX];
static int64_t DistR0[DIST_MAX], DistR1[DIST_MAX];
static int NDist = 0;

static int dist_slot(const crs_t *A)
{
	for (int k = 0; k < NDist; k++) {
		if (DistM[k] == A) return k;
	}
	return -1;
}


// 確保済み (組み立て前) の行列を自分の行ブロックだけに詰め直して登録する (mpisolve = 2 で mpirun のときだけ。
// それ以外は何もしない)。戻り値は 1 なら分散した
int crs_distribute(crs_t *A)
{
	if ((MpiSolve != 2) || (mpi_size() < 2) || (NDist >= DIST_MAX)) return 0;
	const int n = (int)A->n;
	int r0, r1;
	mpi_row_range(n, &r0, &r1);
	const int64_t q0 = A->rowptr[r0], q1 = A->rowptr[r1];
	const int64_t nl = q1 - q0;
	int32_t *col = (int32_t *)malloc((size_t)(nl > 0 ? nl : 1) * sizeof(int32_t));
	memcpy(col, &A->col[q0], (size_t)nl * sizeof(int32_t));
	free(A->col);
	free(A->val);
	A->col = col;
	A->val = (double *)calloc((size_t)(nl > 0 ? nl : 1), sizeof(double));
	for (int row = 0; row <= n; row++) {
		const int64_t p = A->rowptr[row];
		A->rowptr[row] = ((row <= r0) ? 0 : (row >= r1) ? nl : (p - q0));
	}
	A->nnz = nl;
	DistM[NDist] = A;
	DistR0[NDist] = r0;
	DistR1[NDist] = r1;
	NDist++;
	return 1;
}


// A-φ の実部・虚部 (同じパターン) を同じ分け方で分散してログに出す。b は NULL でもよい
int crs_distribute_pair(FILE *fp_log, crs_t *a, crs_t *b)
{
	if (!crs_distribute(a)) return 0;
	if (b != NULL) crs_distribute(b);
	if (fp_log != NULL) {
		fprintf(fp_log, "\n=== MPI : the matrix is distributed by rows (mpisolve = 2) : rank %d holds rows %lld..%lld "
			"of %lld (%lld nonzeros) ===\n", mpi_rank(), (long long)DistR0[NDist - 1], (long long)(DistR1[NDist - 1] - 1),
			(long long)a->n, (long long)a->nnz);
	}
	return 1;
}


void crs_alloc_dist(crs_t *A)
{
	crs_alloc(A);
	crs_distribute(A);
}


// 行 row がこの rank の持ち分か (分散していない行列は常に 1)
int crs_owns(const crs_t *A, int64_t row)
{
	const int k = dist_slot(A);
	return ((k < 0) || ((row >= DistR0[k]) && (row < DistR1[k])));
}


// 分散した行列なら 1 (ログ用に持ち分の行範囲も返す)
int crs_dist_info(const crs_t *A, int64_t *r0, int64_t *r1)
{
	const int k = dist_slot(A);
	if (k < 0) return 0;
	*r0 = DistR0[k];
	*r1 = DistR1[k];
	return 1;
}


// 分散した行列 (mpisolve = 2) の全体を全 rank に集めて F に作る (直接解法の分解のため)。戻り値 0 なら分散していない (F は触らない)。
// 行の長さを行ブロックの分け方で Allgatherv し (mpi_allgather_rows)、列番号 (double に載せる、2^31 未満なので厳密) と値を
// rank ごとの非零の数で Allgatherv する。行の中の並びは組み立てたときのまま (直列と同じ)
int crs_gather_full(const crs_t *A, crs_t *F)
{
	const int k = dist_slot(A);
	if (k < 0) return 0;
	const int n = (int)A->n;
	double *len = (double *)calloc((size_t)n + 1, sizeof(double));
	for (int64_t row = DistR0[k]; row < DistR1[k]; row++) len[row] = (double)(A->rowptr[row + 1] - A->rowptr[row]);
	mpi_allgather_rows(len, n);
	F->n = n;
	F->rowptr = (int64_t *)malloc(((size_t)n + 1) * sizeof(int64_t));
	F->rowptr[0] = 0;
	for (int row = 0; row < n; row++) F->rowptr[row + 1] = F->rowptr[row] + (int64_t)len[row];
	F->nnz = F->rowptr[n];
	free(len);
	const int64_t nz = (F->nnz > 0) ? F->nnz : 1;
	F->col = (int32_t *)malloc((size_t)nz * sizeof(int32_t));
	F->val = (double *)malloc((size_t)nz * sizeof(double));
	double *cd = (double *)malloc((size_t)((A->nnz > 0) ? A->nnz : 1) * sizeof(double));
	double *ca = (double *)malloc((size_t)nz * sizeof(double));
	for (int64_t q = 0; q < A->nnz; q++) cd[q] = (double)A->col[q];
	mpi_allgather_nnz(cd, A->nnz, ca, F->rowptr, n);
	for (int64_t q = 0; q < F->nnz; q++) F->col[q] = (int32_t)ca[q];
	mpi_allgather_nnz(A->val, A->nnz, F->val, F->rowptr, n);
	free(cd); free(ca);
	return 1;
}


void crs_zero(crs_t *A)
{
	// IEEE754 の 0.0 は全ビット 0 なので memset で足りる
	memset(A->val, 0, (size_t)A->nnz * sizeof(double));
}


void crs_free(crs_t *A)
{
	{
		const int k = dist_slot(A);
		if (k >= 0) {
			for (int m = k; m < NDist - 1; m++) {
				DistM[m] = DistM[m + 1];
				DistR0[m] = DistR0[m + 1];
				DistR1[m] = DistR1[m + 1];
			}
			NDist--;
		}
	}
	free(A->rowptr);
	free(A->col);
	free(A->val);
	A->rowptr = NULL;
	A->col = NULL;
	A->val = NULL;
	A->n = A->nnz = 0;
}


// y = A x (fix[row] != 0 の行は y = x : Dirichlet 節点の恒等行)
void crs_spmv(const crs_t *A, const double *x, double *y, const unsigned char *fix)
{
	// MSVC の OpenMP 2.0 は 64bit のループ変数を受け付けないので int を使う
	// (節点数が INT32_MAX 未満であることは setup() で確認済み)
	const int n = (int)A->n;
	// mpisolve : この rank の行ブロックだけ計算して全 rank で揃える (行ごとの和の順序は分け方に
	// 依らないので直列とビット単位で同じ。無効のときは r0 = 0, r1 = n で従来どおり)
	int r0, r1;
	mpi_row_range(n, &r0, &r1);

	int row;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (row = r0; row < r1; row++) {
		if ((fix != NULL) && fix[row]) {
			y[row] = x[row];
			continue;
		}
		double s = 0;
		const int64_t p0 = A->rowptr[row];
		const int64_t p1 = A->rowptr[row + 1];
		for (int64_t p = p0; p < p1; p++) {
			s += A->val[p] * x[A->col[p]];
		}
		y[row] = s;
	}
	mpi_allgather_rows(y, n);
}


/*
複素対称行列の積 y = (K + jω M) x  (fix[row] != 0 の行は恒等行 y = x)。

COCG (反復) と直接解法の**両方**がこれを使う。同じ関数を通しておかないと、
直接解法が最後に計算する残差が「自分の思う行列」に対する残差になってしまい、
検査として意味を失う。w1..w4 は長さ n の作業配列 (パターンが違うときだけ使う)。

K と M は同じ CRS パターンなので 1 回の走査で 4 つの和を作る (crs_spmv を 4 回呼ぶと列番号と
xr / xi を 2 度ずつ読み直す)。和の順序は crs_spmv と同じなので、答えはビット単位で同じ。
mpisolve のときも行ブロックの分け方は crs_spmv と同じで、揃えるのは yr / yi の 2 本で済む
*/
void crs_spmv_c(const crs_t *K, const crs_t *M, double omega,
	const double *xr, const double *xi, double *yr, double *yi,
	const unsigned char *fix, double *w1, double *w2, double *w3, double *w4)
{
	const int n = (int)K->n;

	if ((K->n == M->n) && (K->nnz == M->nnz)) {
		int r0, r1;
		mpi_row_range(n, &r0, &r1);
		int row;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (row = r0; row < r1; row++) {
			if ((fix != NULL) && fix[row]) {
				yr[row] = xr[row];
				yi[row] = xi[row];
				continue;
			}
			double krr = 0, kri = 0, mrr = 0, mri = 0;
			const int64_t p0 = K->rowptr[row];
			const int64_t p1 = K->rowptr[row + 1];
			for (int64_t p = p0; p < p1; p++) {
				const int32_t c = K->col[p];
				const double vr = xr[c], vi = xi[c];
				krr += K->val[p] * vr;
				kri += K->val[p] * vi;
				mrr += M->val[p] * vr;
				mri += M->val[p] * vi;
			}
			yr[row] = krr - (omega * mri);
			yi[row] = kri + (omega * mrr);
		}
		mpi_allgather_rows(yr, n);
		mpi_allgather_rows(yi, n);
		return;
	}

	crs_spmv(K, xr, w1, fix);		// 固定行は w1 = xr
	crs_spmv(K, xi, w2, fix);
	crs_spmv(M, xr, w3, NULL);
	crs_spmv(M, xi, w4, NULL);

	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		if ((fix != NULL) && fix[i]) {
			yr[i] = w1[i];
			yi[i] = w2[i];
		}
		else {
			yr[i] = w1[i] - (omega * w4[i]);
			yi[i] = w2[i] + (omega * w3[i]);
		}
	}
}


// 対角成分
void crs_diag(const crs_t *A, double *d)
{
	const int n = (int)A->n;

	int row;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (row = 0; row < n; row++) {
		double s = 0;
		const int64_t p0 = A->rowptr[row];
		const int64_t p1 = A->rowptr[row + 1];
		for (int64_t p = p0; p < p1; p++) {
			if (A->col[p] == (int32_t)row) {
				s = A->val[p];
				break;
			}
		}
		d[row] = s;
	}
	// 分散した行列 : 他の rank の行は空なので 0 が入っている。持ち主の値で揃える
	if (dist_slot(A) >= 0) mpi_allgather_rows(d, n);
}


// 1 行分の内積 (A x)_row : 反作用 (電荷・電流) の計算に使う
double crs_row_dot(const crs_t *A, int64_t row, const double *x)
{
	double s = 0;
	const int64_t p0 = A->rowptr[row];
	const int64_t p1 = A->rowptr[row + 1];
	for (int64_t p = p0; p < p1; p++) {
		s += A->val[p] * x[A->col[p]];
	}
	// 分散した行列 : 行の持ち主が計算した値を配る (全 rank が同じ順に呼ぶので集団通信が揃う)
	if (dist_slot(A) >= 0) mpi_bcast_dbl(&s, 1, mpi_row_owner((int)A->n, (int)row));

	return s;
}
