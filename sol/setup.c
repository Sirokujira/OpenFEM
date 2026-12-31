/*
setup.c

格子・材料分布・導体 (電極) 節点の設定。

・セル中心が形状の内部にあれば、そのセルに材料番号を与える (後の geometry が優先)。
・節点が conductor 形状の内部にあれば、その節点を導体番号で固定する
  (Dirichlet 境界)。厚さ 0 の指定は電極面として扱える。
*/

#include "fem.h"
#include "fem_prototype.h"

int64_t node_index(int i, int j, int k)
{
	return (((int64_t)i * (Ny + 1)) + j) * (Nz + 1) + k;
}


int64_t num_node(void)
{
	return (MeshMode ? (int64_t)NNode : ((int64_t)(Nx + 1) * (Ny + 1) * (Nz + 1)));
}


// 結果行列の確保 (格子の種類に依らない)
static void alloc_matrices(void)
{
	const size_t msize = (size_t)NPort * NPort * sizeof(double);

	Cmat = (double *)malloc(msize);
	Lmat = (double *)malloc(msize);
	Gmat = (double *)malloc(msize);
	Rmat = (double *)malloc(msize);
	Mmat = (double *)malloc(msize);
	Smat = (double *)malloc(msize);
	Rfmat = (double *)malloc(msize);
	Lfmat = (double *)malloc(msize);
	Pfemat = (double *)malloc(msize);
	memset(Cmat, 0, msize);
	memset(Lmat, 0, msize);
	memset(Gmat, 0, msize);
	memset(Rmat, 0, msize);
	memset(Mmat, 0, msize);
	memset(Smat, 0, msize);
	memset(Rfmat, 0, msize);
	memset(Lfmat, 0, msize);
	memset(Pfemat, 0, msize);
	HaveC = HaveL = HaveR = HaveM = HaveS = HaveF = HavePfe = HaveT = 0;
}


// 断面 2 次元の非構造格子 (三角形) のセットアップ
//
// M / F は伝送線路軸 t に垂直な断面での 2 次元問題なので、四面体ではなく
// 三角形で切った格子に載る。三角形が体積要素になり、`region` が材料、
// `electrode` が**導体断面**の物理タグを指す (3 次元格子の「電極面」に
// あたるものは 2 次元では存在しない)。
//
// 単位長あたりの量として扱うので TlineLength = 1 とし、以降の
// 「体積」はすべて面積になる。
// Jiles-Atherton の状態 (Gauss 点毎、セル / 三角形あたり 8 個の枠。1 次の三角形は先頭の 1 個だけを使う)
static void ja_alloc(int hysteresis, int64_t ncell)
{
	JaB = JaH = JaM = JaBn = JaHn = JaMn = JaD = JaDn = NULL;
	JaVB = JaVH = JaVM = JaVBn = JaVHn = JaVMn = NULL;
	JaNu6 = NULL;
	if (hysteresis) {
		const size_t njasz = (size_t)ncell * 8 * sizeof(double);
		JaB  = (double *)malloc(njasz);
		JaH  = (double *)malloc(njasz);
		JaM  = (double *)malloc(njasz);
		JaBn = (double *)malloc(njasz);
		JaHn = (double *)malloc(njasz);
		JaMn = (double *)malloc(njasz);
		memset(JaB,  0, njasz);		// 初期状態 : 処女 (B = H = M = 0)
		memset(JaH,  0, njasz);
		memset(JaM,  0, njasz);
		memset(JaBn, 0, njasz);
		memset(JaHn, 0, njasz);
		memset(JaMn, 0, njasz);
		JaD  = (double *)malloc(njasz * 3);
		JaDn = (double *)malloc(njasz * 3);
		memset(JaD,  0, njasz * 3);		// 0 : 方向未確定 (未磁化)
		memset(JaDn, 0, njasz * 3);
		if (JaVector || !MeshMode) {
			// ベクトル J-A と構造格子のスカラーの J-A は固定点の行列がテンソル (三角形は積分点ごとの JqTen を使う)
			JaNu6 = (double *)calloc((size_t)ncell * 6, sizeof(double));
		}
		if (JaVector) {
			JaVB  = (double *)calloc((size_t)ncell * 16, sizeof(double));
			JaVH  = (double *)calloc((size_t)ncell * 16, sizeof(double));
			JaVM  = (double *)calloc((size_t)ncell * 16, sizeof(double));
			JaVBn = (double *)calloc((size_t)ncell * 16, sizeof(double));
			JaVHn = (double *)calloc((size_t)ncell * 16, sizeof(double));
			JaVMn = (double *)calloc((size_t)ncell * 16, sizeof(double));
		}
	}

}


/*
region の物理タグと格子のタグの突き合わせ。region の無い要素は真空 (材料 0) になるだけなので、綴り違いのタグに
気づけるよう両方向に知らせる (真空のまま残すのは正しい使い方なので止めない)。断面 2 次元では電極 (導体の断面) の
三角形は region が無くてよい
*/
static void region_tag_warn(int ne, int (*tag)(int))
{
	int used[MAXTAGMAP], utag[MAXTAGMAP], ucnt[MAXTAGMAP];
	int nu = 0, nother = 0;
	for (int q = 0; q < NRegion; q++) used[q] = 0;
	for (int e = 0; e < ne; e++) {
		const int t = tag(e);
		int hit = 0;
		for (int q = 0; q < NRegion; q++) {
			if (t == RegionTag[q]) hit = used[q] = 1;
		}
		for (int q = 0; (MeshDim == 2) && (q < NElectrode); q++) {
			if (t == ElecTag[q]) hit = 1;
		}
		if (hit) continue;
		int u = 0;
		while ((u < nu) && (utag[u] != t)) u++;
		if (u < nu) ucnt[u]++;
		else if (nu < MAXTAGMAP) { utag[nu] = t; ucnt[nu++] = 1; }
		else nother++;
	}
	for (int q = 0; q < NRegion; q++) {
		if (!used[q]) {
			input_warn("region : no element of the mesh has the physical tag %d", RegionTag[q]);
		}
	}
	// 1 件ずつ出すのは 4 つまで
	for (int u = 0; u < nu; u++) {
		if (u < 4) {
			input_warn("%d elements with the physical tag %d have no region line and are treated as "
				"vacuum (write \"region = %d 0\" if this is intended)", ucnt[u], utag[u], utag[u]);
		}
		else nother += ucnt[u];
	}
	if (nother > 0) {
		input_warn("%d more elements with other physical tags have no region line and are treated as vacuum", nother);
	}
}


static int tri_tag(int e)
{
	return TriTag[e];
}


static int setup_tri2d(void)
{
	// 断面 2 次元の格子で解けるのは M / F だけ
	if (Analysis & ~(ANALYSIS_M | ANALYSIS_F)) {
		printf("%s\n", "*** a 2-D (cross-section) mesh supports only analysis M and F "
			"(C / L / R / E / A / P need a 3-D tetrahedral mesh)");
		return 1;
	}
	// 面は伝送線路軸に垂直でなければならない (その軸の座標が一定)
	if (!Tline) {
		printf("%s\n", "*** a 2-D (cross-section) mesh needs the tline key");
		return 1;
	}
	// ヒステリシス (J-A) と静磁場の過渡解析は 1 次 / 高次の三角形で解く (状態は積分点ごと、assemble_ja_tri)。
	// B-H 曲線は M (Newton、積分点ごとの ν、assemble_newton_tri) も F (実効磁気抵抗率法、要素ごとの ν) も三角形の 1 次 / 高次で解く
	int hysteresis = 0;
	for (int m = 0; m < NMaterial; m++) {
		if (Material[m].ja.on) hysteresis = 1;
	}
	{
		const double *c = ((Tline == 'X') ? Xp : (Tline == 'Y') ? Yp : Zp);
		double lo = c[0], hi = c[0], span = 0;
		for (int i = 1; i < NNode; i++) {
			if (c[i] < lo) lo = c[i];
			if (c[i] > hi) hi = c[i];
		}
		int p, q;
		tri_axes(&p, &q);
		const double *cp = ((p == 0) ? Xp : (p == 1) ? Yp : Zp);
		const double *cq = ((q == 0) ? Xp : (q == 1) ? Yp : Zp);
		double plo = cp[0], phi = cp[0], qlo = cq[0], qhi = cq[0];
		for (int i = 1; i < NNode; i++) {
			if (cp[i] < plo) plo = cp[i];
			if (cp[i] > phi) phi = cp[i];
			if (cq[i] < qlo) qlo = cq[i];
			if (cq[i] > qhi) qhi = cq[i];
		}
		span = (phi - plo) + (qhi - qlo);
		if ((hi - lo) > (EPS * span)) {
			printf("*** a 2-D mesh must lie in a plane normal to tline = %c "
				"(the %c coordinate spans %.4e [m])\n", Tline, Tline, hi - lo);
			return 1;
		}
	}

	// 物理タグ -> 材料番号 / 導体番号 (どちらも三角形のタグ)
	TriMat = (unsigned char *)malloc((size_t)NTri * sizeof(unsigned char));
	TriCond = (signed char *)malloc((size_t)NTri * sizeof(signed char));
	TriArea = (double *)malloc((size_t)NTri * sizeof(double));
	for (int e = 0; e < NTri; e++) {
		int m = 0, id = -1;
		for (int q = 0; q < NRegion; q++) {
			if (TriTag[e] == RegionTag[q]) m = RegionMat[q];
		}
		for (int q = 0; q < NElectrode; q++) {
			if (TriTag[e] == ElecTag[q]) id = ElecCond[q];
		}
		TriMat[e] = (unsigned char)m;
		TriCond[e] = (signed char)id;

		double g[3][2], area;
		if (tri_grad(&Tri[e * 3], g, &area)) {
			printf("*** triangle %d is degenerate (zero area)\n", e + 1);
			return 1;
		}
		// 2 次要素では等パラメトリック写像で積分した面積を使う
		// (頂点 3 個から作る面積は曲がった要素では内接多角形の値になる)
		if (TetOrder >= 2) {
			area = tri6_area(e);
			if (area <= 0) {
				printf("*** triangle %d is degenerate or inverted\n", e + 1);
				return 1;
			}
		}
		TriArea[e] = area;
	}
	region_tag_warn(NTri, tri_tag);

	// 導体の断面積。2 次元では線路長 1 m あたりで扱う
	for (int p = 0; p < MAXPORT; p++) CondArea[p] = 0;
	for (int e = 0; e < NTri; e++) {
		const int id = TriCond[e];
		if (id >= 0) CondArea[id] += TriArea[e];
	}
	for (int p = 0; p <= NPort; p++) {
		if (CondArea[p] <= 0) {
			printf("*** conductor %d has no triangle (check the physical tags)\n", p);
			return 1;
		}
	}

	// 節点の Dirichlet は使わない (M / F は自然境界条件)
	NodeConductor = (signed char *)malloc((size_t)NNode * sizeof(signed char));
	memset(NodeConductor, -1, (size_t)NNode * sizeof(signed char));

	TlineLength = 1;
	if (LineLength <= 0) LineLength = 1;

	// J-A の状態 (1 次の三角形は要素に 1 つで枠は構造格子と同じ 8 個の先頭だけを使う。高次は積分点ごとで、三角形あたり
	// tri_ja_stride() 個 = 8 個の枠 x tri_ja_stride() / 8)
	ja_alloc(hysteresis, (int64_t)NTri * (tri_ja_stride() / 8));

	alloc_matrices();

	// 導体の DC 直列抵抗 [ohm/m] (3 次元格子と同じ式。面積は単位長あたり)
	{
		int have = 0;
		for (int p = 0; p <= NPort; p++) {
			if (CondSigma[p] > 0) have = 1;
		}
		if (have) {
			const double r0 = ((CondSigma[0] > 0) ? (1 / (CondSigma[0] * CondArea[0])) : 0);
			for (int k = 1; k <= NPort; k++) {
				const double rk = ((CondSigma[k] > 0) ? (1 / (CondSigma[k] * CondArea[k])) : 0);
				for (int j = 1; j <= NPort; j++) {
					Smat[((k - 1) * NPort) + (j - 1)] = r0 + ((k == j) ? rk : 0);
				}
			}
			HaveS = 1;
		}
	}

	return 0;
}


// 非構造格子のセットアップ
static int setup_unstruct(void)
{
	if (mesh_read(MeshFile)) return 1;

	// 辺要素 (E / A) は 1 次四面体の Whitney 形状関数に基づくので、2 次格子を
	// 渡されると辺上の中間節点がどの要素にも現れず、節点ブロックが特異になる。
	// 黙って誤答を出すより弾く
	// 辺要素 (Whitney) も節点要素の自己検証も四面体の形状関数に基づく。
	// 六面体格子を渡されたら黙って誤答を出さずに弾く
	// 辺要素は 1 次の四面体・六面体・角柱で使える (**種別の混在も可**)。
	// 最低次 Nedelec の接線トレースは三角形面・四角形面のどちらでも面の辺の
	// 自由度だけで決まるので、面を共有する要素の種別が違っても接線連続性は
	// 保たれる (solve_edge_test の (g) が直接検査する)。
	// ピラミッドは有理関数の Nedelec 基底 (edge.c の epyr_basis、ND1 ⊕ ∇(ξη/(1−ζ)) ⊕ 1) で 1 次の格子だけ解く。
	// 高次の格子にピラミッドがあると高次の経路 (eddy3d_p2.c / eddy3d_pr.c) が扱えないので弾く
	if ((NPyr > 0) && (TetOrder >= 2) && (Analysis & (ANALYSIS_E | ANALYSIS_A))) {
		printf("%s\n", "*** analysis E / A (edge elements) support pyramids only on first-order meshes "
			"(the rational pyramid Nedelec basis is the lowest order)");
		return 1;
	}
	// 2 次の四面体 (10 節点) の A は 2 次の Nedelec 要素 (eddy3d_p2.c) で解く。ゲージ固定と直接解法は A だけで、
	// 自己検証の E は弾く
	// (2 次の六面体・角柱の格子も TetOrder = 2 になるので、四面体だけの格子に限る)
	if ((TetOrder == 2) && ((NHex + NPrism + NPyr) == 0) && (Analysis & (ANALYSIS_A | ANALYSIS_E))) {
		// B-H 曲線は A の周波数領域 (実効磁気抵抗率法) と過渡解析 (固定点反復)、J-A は A の過渡解析だけ。
		// 交流の発熱と E は線形のみ
		int nl = 0;
		for (int m = 0; m < NMaterial; m++) {
			const int nonl = (Material[m].ja.on || (Material[m].nbh[0] > 0));
			if (nonl && (Analysis & ANALYSIS_E)) nl = 1;
			if (Material[m].ja.on && (ThermalOn || !TransientOn)) nl = 1;
		}
		const char *why = NULL;
		if (nl) why = "linear materials with analysis E (bh : A, also with thermal; ja : A with transient, no thermal)";
		else if ((GaugeTree || Direct) && (Analysis & ANALYSIS_E))
			why = "gauge = 0 and the iterative solver with analysis E";
		if (why != NULL) {
			printf("*** analysis A / E on a second-order (10-node) mesh supports %s only\n", why);
			return 1;
		}
	}
	// 3 次以上の四面体 (20 / 35 / 56 / 84 / 120 節点) の A / E は次数 r の Nedelec 要素 (eddy3d_pr.c) で解く。
	// ゲージ固定と直接解法は A だけ (2 次と同じ)
	else if ((TetOrder >= 3) && ((NHex + NPrism + NPyr) == 0) && (Analysis & (ANALYSIS_A | ANALYSIS_E))) {
		// B-H 曲線は A の周波数領域 (実効磁気抵抗率法) と過渡解析 (固定点反復)、J-A は A の過渡解析だけ。
		// 交流の発熱と E は線形のみ (2 次と同じ範囲)
		int nl = 0;
		for (int m = 0; m < NMaterial; m++) {
			const int nonl = (Material[m].ja.on || (Material[m].nbh[0] > 0));
			if (nonl && (Analysis & ANALYSIS_E)) nl = 1;
			if (Material[m].ja.on && (ThermalOn || !TransientOn)) nl = 1;
		}
		const char *why = NULL;
		if (nl) why = "linear materials with analysis E (bh : A, also with thermal; ja : A with transient, no thermal)";
		else if ((GaugeTree || Direct) && (Analysis & ANALYSIS_E))
			why = "gauge = 0 and the iterative solver with analysis E";
		if (why != NULL) {
			printf("*** analysis A / E on a mesh of order 3 and up (order-%d Nedelec) supports %s only\n", TetOrder, why);
			return 1;
		}
	}
	// 高次の六面体 (27 / 64 / 125 / 216 節点、完全 Lagrange) だけの格子の A は部分辺の Nedelec 要素 (eddy3d_pr.c の六面体)。
	// 四面体の 3 次以上と同じ範囲 (周波数領域・過渡解析・交流の発熱、B-H 曲線、過渡解析の J-A、周波数領域のゲージ固定・直接解法・
	// 場の出力)。serendipity は ho_raise が 27 節点に上げてある
	else if ((TetOrder >= 2) && (NHex > 0) && ((NTet + NPrism + NPyr) == 0) && (HexNen != 20)
		&& (Analysis & (ANALYSIS_A | ANALYSIS_E))) {
		int ja = 0, nl = 0;
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].ja.on) ja = 1;
			if (Material[m].ja.on || (Material[m].nbh[0] > 0)) nl = 1;
		}
		if (nl && (Analysis & ANALYSIS_E)) {
			printf("*** analysis E (edge self test) on a high-order hexahedral mesh supports linear materials only\n");
			return 1;
		}
		if (ja && (ThermalOn || !TransientOn)) {
			printf("*** analysis A on a high-order hexahedral mesh (order-%d sub-edge Nedelec) supports ja (hysteresis) "
				"materials only in the time domain without thermal\n", TetOrder);
			return 1;
		}
	}
	// 高次の角柱 (18 / 40 / 75 / 126 節点、完全 Lagrange) だけの格子の A は層ごとの三角形の Nedelec と ζ 方向の部分辺 (eddy3d_pr.c の
	// 角柱)。六面体と同じ範囲
	else if ((TetOrder >= 2) && (NPrism > 0) && ((NTet + NHex + NPyr) == 0) && (PrismNen != 15)
		&& (Analysis & (ANALYSIS_A | ANALYSIS_E))) {
		int ja = 0, nl = 0;
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].ja.on) ja = 1;
			if (Material[m].ja.on || (Material[m].nbh[0] > 0)) nl = 1;
		}
		if (nl && (Analysis & ANALYSIS_E)) {
			printf("*** analysis E (edge self test) on a high-order prism mesh supports linear materials only\n");
			return 1;
		}
		if (ja && (ThermalOn || !TransientOn)) {
			printf("*** analysis A on a high-order prism mesh (order-%d Nedelec) supports ja (hysteresis) "
				"materials only in the time domain without thermal\n", TetOrder);
			return 1;
		}
	}
	// 種別の混在した高次の格子 (四面体・六面体・角柱、同じ次数 2〜7、完全 Lagrange) も eddy3d_pr.c (辺の自由度をすべて部分辺にそろえる)
	else if ((TetOrder >= 2) && (TetOrder <= 7) && (NPyr == 0) && (((NTet > 0) + (NHex > 0) + (NPrism > 0)) >= 2)
		&& ((NHex == 0) || (HexNen != 20)) && ((NPrism == 0) || (PrismNen != 15)) && (Analysis & (ANALYSIS_A | ANALYSIS_E))) {
		int ja = 0, nl = 0;
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].ja.on) ja = 1;
			if (Material[m].ja.on || (Material[m].nbh[0] > 0)) nl = 1;
		}
		if (nl && (Analysis & ANALYSIS_E)) {
			printf("*** analysis E (edge self test) on a mixed high-order mesh supports linear materials only\n");
			return 1;
		}
		if (ja && (ThermalOn || !TransientOn)) {
			printf("*** analysis A on a mixed high-order mesh supports ja (hysteresis) materials only in the time domain "
				"without thermal\n");
			return 1;
		}
	}
	else if ((TetOrder >= 2) && (Analysis & (ANALYSIS_E | ANALYSIS_A))) {
		// serendipity (20 / 15 節点) は ho_raise が完全形に上げるので、ここに来るのはピラミッドのある高次の格子だけ
		printf("%s\n", "*** analysis E / A (edge elements) need a first-order mesh "
			"(or, for a high order, tetrahedra / full Lagrange hexahedra / prisms of one order, mixed kinds allowed, "
			"no pyramids)");
		return 1;
	}
	// 1 次の格子の自己検証 (E) も線形の材料だけ (高次は上で弾いている)
	if ((Analysis & ANALYSIS_E) && !(Analysis & ANALYSIS_A)) {
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].ja.on || (Material[m].nbh[0] > 0)) {
				printf("*** analysis E (edge self test) supports linear materials only (bh / ja on material %d)\n", m);
				return 1;
			}
		}
	}
	// 10 節点の四面体も組み立てで積分点の det J の符号が揃わない要素を飛ばす (tet10_element が 1 を
	// 返す) ので、同じく先に全要素を見て弾く。**内部の中間節点を要素の大きさの 1/4 ずらした格子で、
	// 裏返った要素が黙って飛ばされ R が +8.7% になった** (実測。曲がった要素の 2 次の A の検査で踏んだ)
	if ((MeshDim == 3) && (TetOrder == 2)) {
		const double c1[6] = {1, 1, 1, 0, 0, 0};
		for (int e = 0; e < NTet; e++) {
			double ke[10][10], vol;
			if (tet10_element(e, c1, ke, &vol)) {
				printf("*** tetrahedron %d (10-node) is degenerate or inverted (det J changes "
					"sign inside the element)\n", e + 1);
				return 1;
			}
		}
	}
	// 20 節点の四面体は、組み立てで積分点の det J の符号が揃わない要素を飛ばすので
	// (2 次と同じ経路)、黙って誤答にしないよう先に全要素を見て弾く
	if ((MeshDim == 3) && (TetOrder >= 3)) {
		const double c1[6] = {1, 1, 1, 0, 0, 0};
		for (int e = 0; e < NTet; e++) {
			double ke[TET_NMAX][TET_NMAX], vol;
			if (tet20_element(e, c1, ke, &vol)) {
				printf("*** tetrahedron %d (%d-node) is degenerate or inverted (det J changes "
					"sign inside the element)\n", e + 1, tet_nen());
				return 1;
			}
		}
	}

	if (MeshDim == 2) return setup_tri2d();

	// 物理タグ -> 材料番号
	if (NHex > 0) {
		HexMat = (unsigned char *)malloc((size_t)NHex * sizeof(unsigned char));
		for (int e = 0; e < NHex; e++) {
			int m = 0;
			for (int q = 0; q < NRegion; q++) {
				if (HexTag[e] == RegionTag[q]) m = RegionMat[q];
			}
			HexMat[e] = (unsigned char)m;
		}
	}
	if (NPrism > 0) {
		PrismMat = (unsigned char *)malloc((size_t)NPrism * sizeof(unsigned char));
		for (int e = 0; e < NPrism; e++) {
			int m = 0;
			for (int q = 0; q < NRegion; q++) {
				if (PrismTag[e] == RegionTag[q]) m = RegionMat[q];
			}
			PrismMat[e] = (unsigned char)m;
		}
	}
	if (NPyr > 0) {
		PyrMat = (unsigned char *)malloc((size_t)NPyr * sizeof(unsigned char));
		for (int e = 0; e < NPyr; e++) {
			int m = 0;
			for (int q = 0; q < NRegion; q++) {
				if (PyrTag[e] == RegionTag[q]) m = RegionMat[q];
			}
			PyrMat[e] = (unsigned char)m;
		}
	}
	if (NTet > 0) {
		TetMat = (unsigned char *)malloc((size_t)NTet * sizeof(unsigned char));
		for (int e = 0; e < NTet; e++) {
			int m = 0;
			for (int q = 0; q < NRegion; q++) {
				if (TetTag[e] == RegionTag[q]) m = RegionMat[q];
			}
			TetMat[e] = (unsigned char)m;
		}
	}

	region_tag_warn(elem3d_count(), elem3d_tag);
	// 辺要素の前処理は 1 次の要素だけ、A はゲージを固定しない系だけ (amg.c)。熱連成なら熱の系では効くので知らせない
	if (Multigrid && !ThermalOn && ((Analysis == ANALYSIS_A) || (Analysis == ANALYSIS_E))) {
		const int a = (Analysis == ANALYSIS_A);
		const char *why = ((TetOrder >= 2) ? "on a mesh of order 2 or higher"
			: (a && GaugeTree) ? "+ gauge = 1"
			: (a && pr_p1_nonlinear()) ? "+ transient with B-H / J-A on a mesh of hexahedra and prisms only" : NULL);
		if (why != NULL) input_warn("multigrid has no effect with analysis %s %s", (a ? "A" : "E"), why);
	}


	// 物理タグ -> 電極 (三角形の節点を Dirichlet にする)
	// 2 次格子では辺上の中間節点も固定する。1 次では Tri2 に頂点が入っているので
	// 同じ値を二度塗るだけになり無害
	NodeConductor = (signed char *)malloc((size_t)NNode * sizeof(signed char));
	memset(NodeConductor, -1, (size_t)NNode * sizeof(signed char));
	// 六面体格子の境界面は四角形になる。2 次格子では中間節点 (辺 4 + 中心) も
	// 固定する (Quad2 の -1 は「その位置に節点が無い」)
	for (int t = 0; t < NQuad; t++) {
		for (int q = 0; q < NElectrode; q++) {
			if (QuadTag[t] != ElecTag[q]) continue;
			for (int l = 0; l < 4; l++) {
				NodeConductor[Quad[(t * 4) + l]] = (signed char)ElecCond[q];
			}
			if (Quad2 != NULL) {
				for (int l = 0; l < QUAD2_W; l++) {
					const int32_t n = Quad2[(t * QUAD2_W) + l];
					if (n >= 0) NodeConductor[n] = (signed char)ElecCond[q];
				}
			}
		}
	}
	for (int t = 0; t < NTri; t++) {
		for (int q = 0; q < NElectrode; q++) {
			if (TriTag[t] != ElecTag[q]) continue;
			for (int l = 0; l < 3; l++) {
				NodeConductor[Tri[(t * 3) + l]] = (signed char)ElecCond[q];
				NodeConductor[Tri2[(t * 3) + l]] = (signed char)ElecCond[q];
			}
			// 3 次 (10 節点) の三角形は辺の 6 節点と面心も固定する (-1 は「無い」)
			for (int l = 0; l < TRI_HO_MAX; l++) {
				const int32_t n3 = Tri3[(t * TRI_HO_MAX) + l];
				if (n3 >= 0) NodeConductor[n3] = (signed char)ElecCond[q];
			}
		}
	}

	int64_t count[MAXPORT];
	for (int p = 0; p < MAXPORT; p++) count[p] = 0;
	for (int i = 0; i < NNode; i++) {
		const int id = NodeConductor[i];
		if (id >= 0) count[id]++;
	}
	for (int p = 0; p <= NPort; p++) {
		if (count[p] == 0) {
			printf("*** electrode %d has no node (check the physical tags)\n", p);
			return 1;
		}
	}

	// 伝送線路長 (節点の外接直方体から取る)
	TlineLength = 0;
	if (Tline) {
		const double *c = ((Tline == 'X') ? Xp : (Tline == 'Y') ? Yp : Zp);
		double lo = c[0], hi = c[0];
		for (int i = 1; i < NNode; i++) {
			if (c[i] < lo) lo = c[i];
			if (c[i] > hi) hi = c[i];
		}
		TlineLength = hi - lo;
	}
	if (LineLength <= 0) LineLength = TlineLength;

	for (int p = 0; p < MAXPORT; p++) CondArea[p] = 0;
	alloc_matrices();

	return 0;
}


int setup(void)
{
	if (MeshMode) return setup_unstruct();

	// 節点番号は int32 で扱う (CRS の列番号・OpenMP のループ変数)
	if (num_node() >= INT_MAX) {
		printf("*** too many nodes (%lld); reduce the mesh division\n", (long long)num_node());
		return 1;
	}

	// セル中心

	Xc = (double *)malloc(Nx * sizeof(double));
	Yc = (double *)malloc(Ny * sizeof(double));
	Zc = (double *)malloc(Nz * sizeof(double));
	for (int i = 0; i < Nx; i++) Xc[i] = (Xn[i] + Xn[i + 1]) / 2;
	for (int j = 0; j < Ny; j++) Yc[j] = (Yn[j] + Yn[j + 1]) / 2;
	for (int k = 0; k < Nz; k++) Zc[k] = (Zn[k] + Zn[k + 1]) / 2;

	// 形状判定の許容幅 (解析領域の大きさに対する相対値)
	const double size = fabs(Xn[Nx] - Xn[0]) + fabs(Yn[Ny] - Yn[0]) + fabs(Zn[Nz] - Zn[0]);
	const double eps = EPS * size;

	// セル材料

	const int64_t ncell = (int64_t)Nx * Ny * Nz;
	CellMaterial = (unsigned char *)malloc(ncell * sizeof(unsigned char));
	memset(CellMaterial, 0, ncell * sizeof(unsigned char));

	for (int n = 0; n < NGeometry; n++) {
		const int    m     = Geometry[n].m;
		const int    shape = Geometry[n].shape;
		const double *g    = Geometry[n].g;
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < Nx; i++) {
		for (int j = 0; j < Ny; j++) {
		for (int k = 0; k < Nz; k++) {
			if (ingeometry(Xc[i], Yc[j], Zc[k], shape, g, eps)) {
				CellMaterial[((int64_t)i * Ny + j) * Nz + k] = (unsigned char)m;
			}
		}
		}
		}
	}

	// 導体セル (断面積・電流密度の計算に使う。節点と同じ順序で重ね塗りする)

	CellConductor = (signed char *)malloc(ncell * sizeof(signed char));
	memset(CellConductor, -1, ncell * sizeof(signed char));

	for (int n = 0; n < NConductor; n++) {
		const int    id    = Conductor[n].id;
		const int    shape = Conductor[n].shape;
		const double *g    = Conductor[n].g;
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < Nx; i++) {
		for (int j = 0; j < Ny; j++) {
		for (int k = 0; k < Nz; k++) {
			if (ingeometry(Xc[i], Yc[j], Zc[k], shape, g, eps)) {
				CellConductor[((int64_t)i * Ny + j) * Nz + k] = (signed char)id;
			}
		}
		}
		}
	}

	// 導体節点

	const int64_t nnode = num_node();
	NodeConductor = (signed char *)malloc(nnode * sizeof(signed char));
	memset(NodeConductor, -1, nnode * sizeof(signed char));

	for (int n = 0; n < NConductor; n++) {
		const int    id    = Conductor[n].id;
		const int    shape = Conductor[n].shape;
		const double *g    = Conductor[n].g;
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i <= Nx; i++) {
		for (int j = 0; j <= Ny; j++) {
		for (int k = 0; k <= Nz; k++) {
			if (ingeometry(Xn[i], Yn[j], Zn[k], shape, g, eps)) {
				NodeConductor[node_index(i, j, k)] = (signed char)id;
			}
		}
		}
		}
	}

	// 導体毎の節点数を数え、空の導体があればエラーにする

	int64_t count[MAXPORT];
	for (int p = 0; p < MAXPORT; p++) count[p] = 0;
	for (int64_t n = 0; n < nnode; n++) {
		const int id = NodeConductor[n];
		if (id >= 0) count[id]++;
	}
	for (int p = 0; p <= NPort; p++) {
		if (count[p] == 0) {
			printf("*** conductor %d has no node (check its position and the mesh)\n", p);
			return 1;
		}
	}

	// 伝送線路長 (単位長あたりの出力に使う)

	TlineLength = 0;
	if      (Tline == 'X') TlineLength = Xn[Nx] - Xn[0];
	else if (Tline == 'Y') TlineLength = Yn[Ny] - Yn[0];
	else if (Tline == 'Z') TlineLength = Zn[Nz] - Zn[0];

	// 等価回路の線路長 (linelength 省略時は解析領域長)
	if (LineLength <= 0) LineLength = TlineLength;

	// 導体の断面積 (体積 / 線路長)。静磁場の電流密度と DC 直列抵抗に使う
	for (int p = 0; p < MAXPORT; p++) {
		CondArea[p] = 0;
	}
	if (TlineLength > 0) {
		for (int i = 0; i < Nx; i++) {
		for (int j = 0; j < Ny; j++) {
		for (int k = 0; k < Nz; k++) {
			const int id = CellConductor[((int64_t)i * Ny + j) * Nz + k];
			if (id < 0) continue;
			CondArea[id] += (Xn[i + 1] - Xn[i]) * (Yn[j + 1] - Yn[j]) * (Zn[k + 1] - Zn[k]);
		}
		}
		}
		for (int p = 0; p <= NPort; p++) {
			CondArea[p] /= TlineLength;
		}
	}

	// Jiles-Atherton の状態 (Gauss 点毎)

	int hysteresis = 0;
	for (int m = 0; m < NMaterial; m++) {
		if (Material[m].ja.on) hysteresis = 1;
	}
	ja_alloc(hysteresis, ncell);

	// 結果行列

	alloc_matrices();

	// 導体の DC 直列抵抗 [ohm/m] (conductorsigma 指定時)
	// 帰路を基準導体が共有するので Smat[k][j] = R0 + (k==j ? Rk : 0) とする
	if (TlineLength > 0) {
		int have = 0;
		for (int p = 0; p <= NPort; p++) {
			if ((CondSigma[p] > 0) && (CondArea[p] > 0)) have = 1;
		}
		if (have) {
			const double r0 = ((CondSigma[0] > 0) && (CondArea[0] > 0))
				? (1 / (CondSigma[0] * CondArea[0])) : 0;
			for (int k = 1; k <= NPort; k++) {
				const double rk = ((CondSigma[k] > 0) && (CondArea[k] > 0))
					? (1 / (CondSigma[k] * CondArea[k])) : 0;
				for (int j = 1; j <= NPort; j++) {
					Smat[((k - 1) * NPort) + (j - 1)] = r0 + ((k == j) ? rk : 0);
				}
			}
			HaveS = 1;
		}
	}

	return 0;
}


void memfree(void)
{
	amg_close();
	free(Xn); free(Yn); free(Zn);
	free(Xc); free(Yc); free(Zc);
	free(Material);
	free(Geometry);
	free(Conductor);
	free(Xp); free(Yp); free(Zp);
	free(Tet); free(TetTag); free(TetMat); free(Tet2); free(Tet3);
	free(Tri); free(TriTag); free(Tri2); free(Tri3); free(TriMat); free(TriCond); free(TriArea);
	free(Hex); free(HexTag); free(HexMat); free(Hex2);
	free(Quad); free(QuadTag); free(Quad2);
	free(Prism); free(PrismTag); free(PrismMat); free(Prism2);
	free(Pyr); free(PyrTag); free(PyrMat);
	free(CellMaterial);
	free(CellConductor);
	free(NodeConductor);
	free(Cmat); free(Lmat); free(Gmat); free(Rmat); free(Mmat); free(Smat);
	free(Rfmat); free(Lfmat); free(Pfemat);
	free(JaB); free(JaH); free(JaM); free(JaBn); free(JaHn); free(JaMn);
	free(JaD); free(JaDn);
	free(JaVB); free(JaVH); free(JaVM); free(JaVBn); free(JaVHn); free(JaVMn); free(JaNu6);
}
