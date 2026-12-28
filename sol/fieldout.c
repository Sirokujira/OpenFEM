/*
fieldout.c

解いた場を可視化用に書き出す (VTK legacy ASCII、`fieldout = 1`)。

これまで出力は集中定数 (R/L/C 行列、rlc.csv、SPICE) だけで、解いた場そのものを
見る手段が無かった。外部ライブラリに依存せずに ParaView / VisIt で開ける形式が
要るので、レガシー VTK の ASCII を選ぶ (書式が単純で、読み手が最も多い)。

  構造格子   -> DATASET RECTILINEAR_GRID
  非構造格子 -> DATASET UNSTRUCTURED_GRID (VTK_TETRA = 10)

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
		double **l = (double **)realloc(*list, (size_t)c * sizeof(double *));
		if (l != NULL) *list = l;
		char (*s)[64] = (char (*)[64])realloc(*names, (size_t)c * sizeof(*s));
		if (s != NULL) *names = s;
		if ((l == NULL) || (s == NULL)) {
			printf("*** field output : not enough memory, %s is not written\n", name);
			return;
		}
		*cap = c;
	}
	double *d = (double *)malloc((size_t)n * sizeof(double));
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


// ---- 書き出し ----

static void write_grid(FILE *fp)
{
	if (MeshMode && (MeshDim == 2)) {
		fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
		fprintf(fp, "POINTS %d double\n", NNode);
		for (int i = 0; i < NNode; i++) {
			fprintf(fp, "%.9e %.9e %.9e\n", Xp[i], Yp[i], Zp[i]);
		}
		// VTK_QUADRATIC_TRIANGLE (22) の中間節点の並びは Gmsh の tri6 と同じ
		// ((0,1) (1,2) (2,0))。四面体と違い並べ替えは要らない。3 次 (tri10) は 3 次四面体と
		// 同じく頂点だけの 1 次セルで書く (VTK の Lagrange 三角形の並びは検証できないので)
		const int nen = ((TetOrder == 2) ? 6 : 3);
		fprintf(fp, "\nCELLS %d %d\n", NTri, (nen + 1) * NTri);
		for (int e = 0; e < NTri; e++) {
			int32_t nd[TRI_NMAX];
			tri_nodes(e, nd);
			fprintf(fp, "%d", nen);
			for (int l = 0; l < nen; l++) fprintf(fp, " %d", nd[l]);
			fprintf(fp, "\n");
		}
		fprintf(fp, "\nCELL_TYPES %d\n", NTri);
		// VTK_TRIANGLE = 5, VTK_QUADRATIC_TRIANGLE = 22
		for (int e = 0; e < NTri; e++) fprintf(fp, "%d\n", ((nen == 6) ? 22 : 5));
	}
	else if (MeshMode) {
		/*
		3 次元の非構造格子 (四面体・六面体・角柱・ピラミッド、混在可)。
		VTK の CELLS は要素ごとに節点数を書けるので、種別が混ざっていても
		そのまま並べられる。**節点の並びは Gmsh と VTK で同じ**なので
		入れ替えは要らない (2 次四面体だけは中間節点の並びが違う)。
		  VTK_TETRA 10 / VTK_QUADRATIC_TETRA 24 / VTK_HEXAHEDRON 12 / VTK_WEDGE 13
		  / VTK_PYRAMID 14
		*/
		static const int g2v[6] = {0, 1, 2, 3, 5, 4};
		const int p2 = (TetOrder == 2);
		const int ne = elem3d_count();
		fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
		fprintf(fp, "POINTS %d double\n", NNode);
		for (int i = 0; i < NNode; i++) {
			fprintf(fp, "%.9e %.9e %.9e\n", Xp[i], Yp[i], Zp[i]);
		}
		/*
		2 次の六面体・角柱は**頂点だけの 1 次セル**として書く。VTK の
		QUADRATIC_HEXAHEDRON (25) / TRIQUADRATIC_HEXAHEDRON (29) /
		QUADRATIC_WEDGE (26) は中間節点の並びが Gmsh と違ううえ、手元の
		ツールで検証できない並べ替え表を書いても「動くつもりのコード」に
		しかならない。頂点セルなら並びは 1 次と同一で、CELL_DATA の対応
		(要素あたり 1 セル) も変わらない。中間節点は POINT_DATA に含まれるが
		セルから参照されないだけで、VTK として正しいファイルになる
		*/
		int64_t total = 0;
		for (int e = 0; e < ne; e++) {
			int32_t nd[ELEM_NMAX];
			int nen = elem3d_nodes(e, nd);
			const int kind = elem3d_kind(e);
			if ((kind == MESHELEM_HEX) && (nen > 8)) nen = 8;
			if ((kind == MESHELEM_PRISM) && (nen > 6)) nen = 6;
			if ((kind == MESHELEM_TET) && (nen > 10)) nen = 4;	// 3 次は頂点セル
			total += nen + 1;
		}
		fprintf(fp, "\nCELLS %d %lld\n", ne, (long long)total);
		for (int e = 0; e < ne; e++) {
			int32_t nd[ELEM_NMAX];
			int nen = elem3d_nodes(e, nd);
			const int kind = elem3d_kind(e);
			if ((kind == MESHELEM_HEX) && (nen > 8)) nen = 8;
			if ((kind == MESHELEM_PRISM) && (nen > 6)) nen = 6;
			// 3 次 (20 節点) の四面体も頂点だけの 1 次セルにする (2 次の六面体と同じ理由 :
			// VTK_LAGRANGE_TETRAHEDRON の節点の並びを手元のツールで検証できない)
			if ((kind == MESHELEM_TET) && (nen > 10)) nen = 4;
			fprintf(fp, "%d", nen);
			if ((kind == MESHELEM_TET) && (nen == 10)) {
				// VTK_QUADRATIC_TETRA は中間節点の最後の 2 つが Gmsh と逆
				for (int l = 0; l < 4; l++) fprintf(fp, " %d", nd[l]);
				for (int l = 4; l < 10; l++) fprintf(fp, " %d", nd[4 + g2v[l - 4]]);
			}
			else {
				for (int l = 0; l < nen; l++) fprintf(fp, " %d", nd[l]);
			}
			fprintf(fp, "\n");
		}
		fprintf(fp, "\nCELL_TYPES %d\n", ne);
		for (int e = 0; e < ne; e++) {
			const int kind = elem3d_kind(e);
			const int ty = ((kind == MESHELEM_HEX) ? 12 : (kind == MESHELEM_PRISM) ? 13
			              : (kind == MESHELEM_PYR) ? 14 : (p2 ? 24 : 10));
			fprintf(fp, "%d\n", ty);
		}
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
	write_grid(fp);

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
