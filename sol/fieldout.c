/*
fieldout.c

解いた場を可視化用に書き出す (VTK legacy ASCII、`fieldout = 1`)。

これまで出力は集中定数 (R/L/C 行列、rlc.csv、SPICE) だけで、解いた場そのものを
見る手段が無かった。外部ライブラリに依存せずに ParaView / VisIt で開ける形式が
要るので、レガシー VTK の ASCII を選ぶ (書式が単純で、読み手が最も多い)。

  構造格子   -> DATASET RECTILINEAR_GRID
  非構造格子 -> DATASET UNSTRUCTURED_GRID (高次の要素は曲がったまま高次のセルで書く)

**節点の並びに注意。** VTK の構造格子は x が最内 (x, y, z の順に遅くなる) だが、
本コードの node_index() は z が最内なので、書き出しでは並べ替える。
セルも同じ (VTK は i が最内、CellMaterial は k が最内)。

解は solve() の途中でしか手元に無いので、その場で field_add_* に渡して溜め、
最後に field_write() で一度に書く。fieldout = 0 (既定) なら何も溜めず何も書かない。
*/

#include "fem.h"
#include "fem_prototype.h"


int64_t num_cell(void)
{
	if (MeshMode) {
		if (MeshDim == 2) return (int64_t)NTri;

		return (int64_t)elem3d_count();		// 四面体 -> 六面体 -> 角柱 -> ピラミッド の連番
	}

	return ((int64_t)Nx * Ny * Nz);
}


// 構造格子のセル番号 (k が最内)
static int64_t cell_index(int i, int j, int k)
{
	return (((int64_t)i * Ny) + j) * Nz + k;
}


// ---- 蓄積 ----

static void name_copy(char *dst, const char *src)
{
	// VTK の配列名に空白は使えないので '_' に落とす
	int n = 0;
	for (; (src[n] != '\0') && (n < 62); n++) {
		dst[n] = ((src[n] == ' ') ? '_' : src[n]);
	}
	dst[n] = '\0';
}


// 一覧の末尾に n 個の値 u を写して足す (本数はポート数 x 解析で決まるので、固定長にせず伸ばす。以前は 16 本を
// 越えた分が黙って捨てられ、6 ポートの C L R で後ろのポートの場がファイルに無かった)
static void field_push(int *num, int *cap, double ***list, char (**names)[64],
	const char *name, const double *u, int64_t n)
{
	if (*num == *cap) {
		const int c = ((*cap > 0) ? (2 * (*cap)) : 16);
		double **l = (double **)try_realloc(*list, (size_t)c * sizeof(double *));
		if (l != NULL) *list = l;
		char (*s)[64] = (char (*)[64])try_realloc(*names, (size_t)c * sizeof(*s));
		if (s != NULL) *names = s;
		if ((l == NULL) || (s == NULL)) {
			printf("*** field output : not enough memory, %s is not written\n", name);
			return;
		}
		*cap = c;
	}
	double *d = (double *)try_malloc((size_t)n * sizeof(double));
	if (d == NULL) {
		printf("*** field output : not enough memory, %s is not written\n", name);
		return;
	}
	memcpy(d, u, (size_t)n * sizeof(double));
	(*list)[*num] = d;
	name_copy((*names)[*num], name);
	(*num)++;
}

static int CapN = 0, CapC = 0;


void field_add_node(const char *name, const double *u)
{
	if (!FieldOut) return;

	field_push(&NFieldN, &CapN, &FieldN, &FieldNName, name, u, num_node());
}


void field_add_cellvec(const char *name, const double *v)
{
	if (!FieldOut) return;

	field_push(&NFieldC, &CapC, &FieldC, &FieldCName, name, v, 3 * num_cell());
}


// 節点スカラー u からセル中心の -∇u (kind 0) または
// 2 次元断面の回転 B = ∇×(u ẑ) (kind 1、伝送線路軸 Tline に垂直な 2 軸) を作る。
// 構造格子では中心での 3 重線形補間の微分 = 各方向 4 本の辺差分の平均 (厳密)、
// 四面体では ∇λ が要素内一定なので厳密。
void field_add_grad(const char *name, const double *u, int kind)
{
	if (!FieldOut) return;

	const int64_t nc = num_cell();
	double *v = (double *)malloc((size_t)nc * 3 * sizeof(double));

	field_cell_grad(u, kind, v);
	field_add_cellvec(name, v);
	free(v);
}


// 上と同じ計算を、溜めずに呼び出し側の配列 v[3*num_cell()] に書く。
// 鉄損 (bertotti) が B を要素毎に必要とするので分離した (fieldout = 0 でも使う)
void field_cell_grad(const double *u, int kind, double *v)
{
	const int64_t nc = num_cell();

	if (MeshMode && (MeshDim == 2)) {
		// 断面 2 次元 : 面内 2 軸だけが微分に効く
		int p, q;
		tri_axes(&p, &q);
		for (int e = 0; e < NTri; e++) {
			double gn[TRI_NMAX][2], d[3] = {0, 0, 0};
			int nen = 0;
			if (!tri_grad_center(e, gn, &nen)) {
				int32_t nd[TRI_NMAX];
				tri_nodes(e, nd);
				for (int a = 0; a < nen; a++) {
					d[p] += u[nd[a]] * gn[a][0];
					d[q] += u[nd[a]] * gn[a][1];
				}
			}
			for (int c = 0; c < 3; c++) v[(e * 3) + c] = -d[c];
		}
	}
	else if (MeshMode) {
		// 種別が混ざっていてもよいよう、統一した番号で走査する
		const int ne = elem3d_count();
		for (int e = 0; e < ne; e++) {
			const int kind = elem3d_kind(e);
			double d[3] = {0, 0, 0};
			if (kind == MESHELEM_HEX) {
				if (HexNen > 8) {
					double gn[HEXP_NMAX][3];
					int nen = 0;
					if (!hex2_grad_center(e - NTet, gn, &nen)) {
						int32_t nd[ELEM_NMAX];
						hex_nodes(e - NTet, nd);
						for (int a = 0; a < nen; a++) {
							const double ua = u[nd[a]];
							for (int c = 0; c < 3; c++) d[c] += ua * gn[a][c];
						}
					}
				}
				else {
					double gn[8][3];
					if (!hex_grad_center(e - NTet, gn)) {
						const int32_t *nd = &Hex[(e - NTet) * 8];
						for (int a = 0; a < 8; a++) {
							const double ua = u[nd[a]];
							for (int c = 0; c < 3; c++) d[c] += ua * gn[a][c];
						}
					}
				}
			}
			else if (kind == MESHELEM_PRISM) {
				if (PrismNen > 6) {
					double gn[PRISMP_NMAX][3];
					int nen = 0;
					if (!prism2_grad_center(e - NTet - NHex, gn, &nen)) {
						int32_t nd[PRISMP_NMAX];
						prism_nodes(e - NTet - NHex, nd);
						for (int a = 0; a < nen; a++) {
							const double ua = u[nd[a]];
							for (int c = 0; c < 3; c++) d[c] += ua * gn[a][c];
						}
					}
				}
				else {
					double gn[6][3];
					if (!prism_grad_center(e - NTet - NHex, gn)) {
						const int32_t *nd = &Prism[(e - NTet - NHex) * 6];
						for (int a = 0; a < 6; a++) {
							const double ua = u[nd[a]];
							for (int c = 0; c < 3; c++) d[c] += ua * gn[a][c];
						}
					}
				}
			}
			else if (kind == MESHELEM_PYR) {
				double gn[5][3];
				if (!pyr_grad_center(e - NTet - NHex - NPrism, gn)) {
					const int32_t *nd = &Pyr[(e - NTet - NHex - NPrism) * 5];
					for (int a = 0; a < 5; a++) {
						const double ua = u[nd[a]];
						for (int c = 0; c < 3; c++) d[c] += ua * gn[a][c];
					}
				}
			}
			else {
				double gn[TET_NMAX][3];
				int nen = 0;
				if (!tet_grad_center(e, gn, &nen)) {
					int32_t nd[TET_NMAX];
					tet_nodes(e, nd);
					for (int a = 0; a < nen; a++) {
						const double ua = u[nd[a]];
						for (int c = 0; c < 3; c++) d[c] += ua * gn[a][c];
					}
				}
			}
			for (int c = 0; c < 3; c++) v[(e * 3) + c] = -d[c];
		}
	}
	else {
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < Nx; i++) {
		for (int j = 0; j < Ny; j++) {
		for (int k = 0; k < Nz; k++) {
			const double dx = Xn[i + 1] - Xn[i];
			const double dy = Yn[j + 1] - Yn[j];
			const double dz = Zn[k + 1] - Zn[k];
			double p[8];
			for (int l = 0; l < 8; l++) {
				p[l] = u[node_index(i + ((l >> 2) & 1), j + ((l >> 1) & 1), k + (l & 1))];
			}
			// 中心での偏微分 (各方向 4 本の辺差分の平均)
			const double gx = ((p[4] - p[0]) + (p[5] - p[1]) + (p[6] - p[2]) + (p[7] - p[3])) / (4 * dx);
			const double gy = ((p[2] - p[0]) + (p[3] - p[1]) + (p[6] - p[4]) + (p[7] - p[5])) / (4 * dy);
			const double gz = ((p[1] - p[0]) + (p[3] - p[2]) + (p[5] - p[4]) + (p[7] - p[6])) / (4 * dz);
			const int64_t c = cell_index(i, j, k);
			v[(c * 3) + 0] = -gx;
			v[(c * 3) + 1] = -gy;
			v[(c * 3) + 2] = -gz;
		}
		}
		}
	}

	if (kind == 1) {
		// B = ∇×(u ẑ_t)。伝送線路軸 t に対し B_p = ∂u/∂q, B_q = -∂u/∂p
		// (v には -∇u が入っているので符号に注意)
		const int t = ((Tline == 'X') ? 0 : (Tline == 'Y') ? 1 : 2);
		const int p = (t + 1) % 3, q = (t + 2) % 3;
		for (int64_t c = 0; c < nc; c++) {
			const double gp = -v[(c * 3) + p];		// ∂u/∂p
			const double gq = -v[(c * 3) + q];		// ∂u/∂q
			v[(c * 3) + t] = 0;
			v[(c * 3) + p] = gq;
			v[(c * 3) + q] = -gp;
		}
	}
}


void field_free(void)
{
	for (int i = 0; i < NFieldN; i++) free(FieldN[i]);
	for (int i = 0; i < NFieldC; i++) free(FieldC[i]);
	NFieldN = 0;
	NFieldC = 0;
}


// ---- 高次の要素のセル ----
//
// 2 次は専用のセル型 (VTK_QUADRATIC_* / VTK_TRIQUADRATIC_HEXAHEDRON / VTK_BIQUADRATIC_QUADRATIC_WEDGE)、
// 3〜7 次は VTK の Lagrange のセル型で、曲がった形と中間節点の値をそのまま書く。
// VTK の節点の並びは Gmsh と違う (三角形だけは全次数で同じ)。下の規則は VTK 9.7.3 のセルが返す節点の
// 局所座標 (GetParametricCoords) から読み取ったもの (data/sample/vtk_read_check.py が本物の VTK で確かめる)。
// 2 次の専用のセルの並びも同じ規則の p = 2 (serendipity の 20 / 15 節点はその先頭) になっている。

static int vtk_tri_rule(int p, int (*out)[3])
{
	if (p == 0) { out[0][0] = out[0][1] = out[0][2] = 0; return 1; }
	int n = 0;
	for (int v = 0; v < 3; v++) {
		for (int c = 0; c < 3; c++) out[n][c] = ((c == v) ? p : 0);
		n++;
	}
	for (int e = 0; e < 3; e++) {
		for (int k = 1; k < p; k++) {
			out[n][e] = p - k;
			out[n][(e + 1) % 3] = k;
			out[n][(e + 2) % 3] = 0;
			n++;
		}
	}
	if (p >= 3) {
		const int m = vtk_tri_rule(p - 3, &out[n]);
		for (int s = 0; s < m; s++) {
			for (int c = 0; c < 3; c++) out[n + s][c] += 1;
		}
		n += m;
	}
	return n;
}

// 四面体 : 頂点、辺 (0,1) (1,2) (2,0) (0,3) (1,3) (2,3)、面 (0,1,3) (2,3,1) (0,3,2) (0,2,1) に次数 p−3 の三角形、
// 内部に次数 p−4 の四面体。out は重心座標の多重指数
static int vtk_tet_rule(int p, int (*out)[4])
{
	static const int ed[6][2] = {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}};
	static const int fc[4][3] = {{0, 1, 3}, {2, 3, 1}, {0, 3, 2}, {0, 2, 1}};
	for (int c = 0; c < 4; c++) out[0][c] = 0;
	if (p == 0) return 1;
	int n = 0;
	for (int v = 0; v < 4; v++) {
		for (int c = 0; c < 4; c++) out[n][c] = ((c == v) ? p : 0);
		n++;
	}
	for (int e = 0; e < 6; e++) {
		for (int k = 1; k < p; k++) {
			for (int c = 0; c < 4; c++) out[n][c] = 0;
			out[n][ed[e][0]] = p - k;
			out[n][ed[e][1]] = k;
			n++;
		}
	}
	if (p >= 3) {
		int sub[TRI_NMAX][3];
		const int m = vtk_tri_rule(p - 3, sub);
		for (int f = 0; f < 4; f++) {
			for (int s = 0; s < m; s++) {
				for (int c = 0; c < 4; c++) out[n][c] = 0;
				for (int c = 0; c < 3; c++) out[n][fc[f][c]] = sub[s][c] + 1;
				n++;
			}
		}
	}
	if (p >= 4) {
		const int m = vtk_tet_rule(p - 4, &out[n]);
		for (int s = 0; s < m; s++) {
			for (int c = 0; c < 4; c++) out[n + s][c] += 1;
		}
		n += m;
	}
	return n;
}

static void put3(int (*out)[4], int *n, int a, int b, int c)
{
	out[*n][0] = a;
	out[*n][1] = b;
	out[*n][2] = c;
	out[*n][3] = 0;
	(*n)++;
}

// 六面体 : out は各方向の格子位置 (0..p)。鉛直の辺の最後の 2 本の順は**ファイルの版で違う** : 旧形式の 5.1 より前の
// ファイルの Lagrange の六面体は (0,p) (p,p) の順と決まっていて、新しい VTK は読むときに入れ替える (実測)。ここのヘッダは
// 3.0 なのでその旧い順で書く。2 次の専用のセルは版によらず (p,p) (0,p) の順
static int vtk_hex_rule(int p, int (*out)[4])
{
	static const int xy[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
	int n = 0;
	for (int k = 0; k < 2; k++) {
		for (int v = 0; v < 4; v++) put3(out, &n, p * xy[v][0], p * xy[v][1], p * k);
	}
	for (int k = 0; k < 2; k++) {
		for (int i = 1; i < p; i++) put3(out, &n, i, 0, p * k);
		for (int j = 1; j < p; j++) put3(out, &n, p, j, p * k);
		for (int i = 1; i < p; i++) put3(out, &n, i, p, p * k);
		for (int j = 1; j < p; j++) put3(out, &n, 0, j, p * k);
	}
	for (int e = 0; e < 4; e++) {
		const int v = (((p >= 3) && (e >= 2)) ? (5 - e) : e);
		for (int k = 1; k < p; k++) put3(out, &n, p * xy[v][0], p * xy[v][1], k);
	}
	for (int f = 0; f < 6; f++) {
		const int w = p * (f & 1);
		for (int b = 1; b < p; b++) {
			for (int a = 1; a < p; a++) {
				if (f < 2) put3(out, &n, w, a, b);
				else if (f < 4) put3(out, &n, a, w, b);
				else put3(out, &n, a, b, w);
			}
		}
	}
	for (int k = 1; k < p; k++) {
		for (int j = 1; j < p; j++) {
			for (int i = 1; i < p; i++) put3(out, &n, i, j, k);
		}
	}
	return n;
}

// 角柱 : out は (λ1, λ2, ζ) の格子位置
static int vtk_prism_rule(int p, int (*out)[4])
{
	static const int tv[3][2] = {{0, 0}, {1, 0}, {0, 1}};
	int n = 0;
	for (int k = 0; k < 2; k++) {
		for (int v = 0; v < 3; v++) put3(out, &n, p * tv[v][0], p * tv[v][1], p * k);
	}
	for (int k = 0; k < 2; k++) {
		for (int i = 1; i < p; i++) put3(out, &n, i, 0, p * k);
		for (int i = 1; i < p; i++) put3(out, &n, p - i, i, p * k);
		for (int i = 1; i < p; i++) put3(out, &n, 0, p - i, p * k);
	}
	for (int v = 0; v < 3; v++) {
		for (int k = 1; k < p; k++) put3(out, &n, p * tv[v][0], p * tv[v][1], k);
	}
	for (int k = 0; k < 2; k++) {
		for (int j = 1; j < p; j++) {
			for (int i = 1; (i + j) < p; i++) put3(out, &n, i, j, p * k);
		}
	}
	for (int f = 0; f < 3; f++) {
		for (int k = 1; k < p; k++) {
			for (int i = 1; i < p; i++) {
				if (f == 0) put3(out, &n, i, 0, k);
				else if (f == 1) put3(out, &n, p - i, i, k);
				else put3(out, &n, 0, p - i, k);
			}
		}
	}
	for (int k = 1; k < p; k++) {
		for (int j = 1; j < p; j++) {
			for (int i = 1; (i + j) < p; i++) put3(out, &n, i, j, k);
		}
	}
	return n;
}


// 種別 kind・節点数 nen の要素の VTK のセル型を返し、perm[VTK の順] = 局所節点の番号 を作る
// (1 次の要素は並びが Gmsh と同じ)。全部の節点が 1 対 1 に対応しなければ 0 (内部エラー)
static int vtk_cell(int kind, int nen, int *perm)
{
	static int v[ELEM_NMAX][4], g[ELEM_NMAX][4];		// 直列でだけ呼ぶ
	const int hex = (kind == MESHELEM_HEX);
	int type, n, p = 0;

	for (int a = 0; a < nen; a++) perm[a] = a;
	if (kind == MESHELEM_PYR) return 14;
	if (nen == ((kind == MESHELEM_TET) ? 4 : hex ? 8 : 6)) return ((kind == MESHELEM_TET) ? 10 : hex ? 12 : 13);

	if (kind == MESHELEM_TET) {
		p = TetOrder;
		type = ((p == 2) ? 24 : 71);
		n = vtk_tet_rule(p, v);
		for (int a = 0; a < nen; a++) {
			const int *ix = tet_ho_index(a);
			for (int c = 0; c < 4; c++) g[a][c] = ix[c];
		}
	}
	else {
		for (int a = 0; a < nen; a++) {
			int ix[4] = {0, 0, 0, 0};
			p = (hex ? hex_lattice2(a, ix) : prism_lattice2(a, ix));
			if (p == 0) return 0;
			for (int c = 0; c < 3; c++) g[a][c] = ix[hex ? c : (c + 1)];		// 角柱は (λ1, λ2, ζ)
			g[a][3] = 0;
		}
		n = (hex ? vtk_hex_rule(p, v) : vtk_prism_rule(p, v));
		if (p >= 3) type = (hex ? 72 : 73);
		else type = (hex ? ((nen == 20) ? 25 : 29) : ((nen == 15) ? 26 : 32));
	}
	if ((nen > n) || ((p >= 3) && (nen != n))) return 0;
	for (int i = 0; i < nen; i++) {
		int hit = -1;
		for (int a = 0; a < nen; a++) {
			if ((g[a][0] == v[i][0]) && (g[a][1] == v[i][1]) && (g[a][2] == v[i][2]) && (g[a][3] == v[i][3])) hit = a;
		}
		if (hit < 0) return 0;
		perm[i] = hit;
	}
	return type;
}


// ---- 書き出し ----

static int kind_slot(int kind)
{
	return ((kind == MESHELEM_TET) ? 0 : (kind == MESHELEM_HEX) ? 1 : (kind == MESHELEM_PRISM) ? 2 : 3);
}


// 戻り値は 0 : 正常、1 : 内部エラー (セルの節点の対応が作れない)
static int write_grid(FILE *fp)
{
	if (MeshMode && (MeshDim == 2)) {
		fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
		fprintf(fp, "POINTS %d double\n", NNode);
		for (int i = 0; i < NNode; i++) {
			fprintf(fp, "%.9e %.9e %.9e\n", Xp[i], Yp[i], Zp[i]);
		}
		// 三角形の節点の並びは全次数で Gmsh と VTK が同じ (頂点、辺 (0,1) (1,2) (2,0)、内部は次数 p−3 の三角形)。
		// VTK_TRIANGLE 5 / VTK_QUADRATIC_TRIANGLE 22 / VTK_LAGRANGE_TRIANGLE 69
		const int nen = ((TetOrder < 2) ? 3 : (((TetOrder + 1) * (TetOrder + 2)) / 2));
		fprintf(fp, "\nCELLS %d %d\n", NTri, (nen + 1) * NTri);
		for (int e = 0; e < NTri; e++) {
			int32_t nd[TRI_NMAX];
			tri_nodes(e, nd);
			fprintf(fp, "%d", nen);
			for (int l = 0; l < nen; l++) fprintf(fp, " %d", nd[l]);
			fprintf(fp, "\n");
		}
		fprintf(fp, "\nCELL_TYPES %d\n", NTri);
		for (int e = 0; e < NTri; e++) fprintf(fp, "%d\n", ((nen == 3) ? 5 : (nen == 6) ? 22 : 69));
	}
	else if (MeshMode) {
		/*
		3 次元の非構造格子 (四面体・六面体・角柱・ピラミッド、混在可)。
		VTK の CELLS は要素ごとに節点数を書けるので、種別が混ざっていても
		そのまま並べられる。1 次の節点の並びは Gmsh と VTK で同じ、高次は vtk_cell() で並べ替える
		*/
		static int perm[4][ELEM_NMAX];		// 種別ごと (次数は格子で 1 つ)
		int type[4] = {0, 0, 0, 0};
		const int ne = elem3d_count();
		fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
		fprintf(fp, "POINTS %d double\n", NNode);
		for (int i = 0; i < NNode; i++) {
			fprintf(fp, "%.9e %.9e %.9e\n", Xp[i], Yp[i], Zp[i]);
		}
		int64_t total = 0;
		for (int e = 0; e < ne; e++) {
			int32_t nd[ELEM_NMAX];
			const int nen = elem3d_nodes(e, nd);
			const int k = kind_slot(elem3d_kind(e));
			if (type[k] == 0) type[k] = vtk_cell(elem3d_kind(e), nen, perm[k]);
			if (type[k] == 0) return 1;
			total += nen + 1;
		}
		fprintf(fp, "\nCELLS %d %lld\n", ne, (long long)total);
		for (int e = 0; e < ne; e++) {
			int32_t nd[ELEM_NMAX];
			const int nen = elem3d_nodes(e, nd);
			const int *pm = perm[kind_slot(elem3d_kind(e))];
			fprintf(fp, "%d", nen);
			for (int l = 0; l < nen; l++) fprintf(fp, " %d", nd[pm[l]]);
			fprintf(fp, "\n");
		}
		fprintf(fp, "\nCELL_TYPES %d\n", ne);
		for (int e = 0; e < ne; e++) fprintf(fp, "%d\n", type[kind_slot(elem3d_kind(e))]);
	}
	else {
		fprintf(fp, "DATASET RECTILINEAR_GRID\n");
		fprintf(fp, "DIMENSIONS %d %d %d\n", Nx + 1, Ny + 1, Nz + 1);
		fprintf(fp, "X_COORDINATES %d double\n", Nx + 1);
		for (int i = 0; i <= Nx; i++) fprintf(fp, "%.9e\n", Xn[i]);
		fprintf(fp, "Y_COORDINATES %d double\n", Ny + 1);
		for (int j = 0; j <= Ny; j++) fprintf(fp, "%.9e\n", Yn[j]);
		fprintf(fp, "Z_COORDINATES %d double\n", Nz + 1);
		for (int k = 0; k <= Nz; k++) fprintf(fp, "%.9e\n", Zn[k]);
	}
	return 0;
}


// 節点データ 1 本 (構造格子は VTK の並び x 最内に直す)
static void write_node_array(FILE *fp, const char *name, const double *u)
{
	fprintf(fp, "SCALARS %s double 1\nLOOKUP_TABLE default\n", name);
	if (MeshMode) {
		for (int i = 0; i < NNode; i++) fprintf(fp, "%.9e\n", u[i]);
	}
	else {
		for (int k = 0; k <= Nz; k++) {
		for (int j = 0; j <= Ny; j++) {
		for (int i = 0; i <= Nx; i++) {
			fprintf(fp, "%.9e\n", u[node_index(i, j, k)]);
		}
		}
		}
	}
}


static void write_cell_vec(FILE *fp, const char *name, const double *v)
{
	fprintf(fp, "VECTORS %s double\n", name);
	if (MeshMode) {
		const int64_t ne = num_cell();
		for (int64_t e = 0; e < ne; e++) {
			fprintf(fp, "%.9e %.9e %.9e\n", v[e * 3], v[(e * 3) + 1], v[(e * 3) + 2]);
		}
	}
	else {
		for (int k = 0; k < Nz; k++) {
		for (int j = 0; j < Ny; j++) {
		for (int i = 0; i < Nx; i++) {
			const int64_t c = cell_index(i, j, k);
			fprintf(fp, "%.9e %.9e %.9e\n", v[c * 3], v[(c * 3) + 1], v[(c * 3) + 2]);
		}
		}
		}
	}
}


static void write_cell_int(FILE *fp, const char *name, int structured_from_cell)
{
	fprintf(fp, "SCALARS %s int 1\nLOOKUP_TABLE default\n", name);
	if (MeshMode && (MeshDim == 2)) {
		// 2 次元格子では導体番号も要素データとして持っている
		for (int e = 0; e < NTri; e++) {
			fprintf(fp, "%d\n", (structured_from_cell ? (int)TriCond[e] : (int)TriMat[e]));
		}
	}
	else if (MeshMode) {
		const int ne = elem3d_count();
		for (int e = 0; e < ne; e++) fprintf(fp, "%d\n", elem3d_mat(e));
	}
	else {
		for (int k = 0; k < Nz; k++) {
		for (int j = 0; j < Ny; j++) {
		for (int i = 0; i < Nx; i++) {
			const int64_t c = cell_index(i, j, k);
			fprintf(fp, "%d\n", (structured_from_cell
				? (int)CellConductor[c] : (int)CellMaterial[c]));
		}
		}
		}
	}
}


int field_write(FILE *fp_log)
{
	if (!FieldOut) return 0;
	if ((NFieldN == 0) && (NFieldC == 0)) {
		fprintf(fp_log, "*** warning : fieldout = 1 but the selected analysis "
			"produced no field to write\n");
		return 0;
	}

	FILE *fp = mpi_fopen_out(FN_field, "w");
	if (fp == NULL) {
		fprintf(fp_log, "*** %s open error\n", FN_field);
		return 1;
	}

	fprintf(fp, "# vtk DataFile Version 3.0\n");
	fprintf(fp, "%s (%s)\n", ((Title[0] != '\0') ? Title : PROGRAM), PROGRAM);
	fprintf(fp, "ASCII\n");
	if (write_grid(fp)) {
		fprintf(fp_log, "*** internal error : no VTK cell for this element order, %s is incomplete\n", FN_field);
		fclose(fp);
		return 1;
	}

	if (NFieldN > 0) {
		fprintf(fp, "\nPOINT_DATA %lld\n", (long long)num_node());
		for (int i = 0; i < NFieldN; i++) {
			write_node_array(fp, FieldNName[i], FieldN[i]);
		}
	}

	fprintf(fp, "\nCELL_DATA %lld\n", (long long)num_cell());
	write_cell_int(fp, "material", 0);
	if (MeshMode ? (MeshDim == 2) : (CellConductor != NULL)) {
		write_cell_int(fp, "conductor", 1);
	}
	for (int i = 0; i < NFieldC; i++) {
		write_cell_vec(fp, FieldCName[i], FieldC[i]);
	}

	fclose(fp);
	fprintf(fp_log, "  field output : %s (%lld points, %lld cells, "
		"%d node arrays, %d cell vectors)\n",
		FN_field, (long long)num_node(), (long long)num_cell(), NFieldN, NFieldC);

	return 0;
}
