// fem.h
//
// OpenFEM : 準静的 FEM による回路パラメータ (R/L/C) 抽出ソルバー
// 共有ヘッダ (格子・材料・導体・行列のグローバル)
//
// OpenFDTD (https://github.com/Sirokujira/OpenFDTD) の構成・入力書式に
// 準拠する (mesh/material/geometry の書式は共通)。

#ifndef _FEM_H_
#define _FEM_H_

#ifdef __cplusplus
extern "C" {
#endif

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <ctype.h>
#include <limits.h>

#ifdef _OPENMP
#include <omp.h>
#endif

// メモリの確保は memutil.c を通す。足りなければエラーで止まるので、呼び出し側は NULL を確かめなくてよい。
// 失敗しても続けられる箇所・自分で片付ける箇所だけが try_* を使う
void *mem_malloc(size_t);
void *mem_calloc(size_t, size_t);
void *mem_realloc(void *, size_t);
void *try_malloc(size_t);
void *try_calloc(size_t, size_t);
void *try_realloc(void *, size_t);
#define malloc(n)     mem_malloc(n)
#define calloc(n, s)  mem_calloc(n, s)
#define realloc(p, n) mem_realloc(p, n)

#define PROGRAM "OpenFEM"
#define VERSION_MAJOR (1)
#define VERSION_MINOR (0)
#define VERSION_BUILD (0)

#ifdef MAIN
#define EXTERN
#else
#define EXTERN extern
#endif

#define FN_log   "ofe.log"
#define FN_out   "ofe.out"
#define FN_csv   "rlc.csv"
#define FN_spice "ofe_circuit.sp"
#define FN_field "ofe_field.vtk"
#define FN_sweep "ofe_sweep.csv"
#define FN_series "ofe_series.h5"
#define FN_transient "ofe_transient.csv"

// 数学・物理定数 (OpenFDTD の ofd.h と同じ定義)
#define PI     (4.0 * atan(1.0))
#define C0     (2.99792458e8)
#define MU0    (4 * PI * 1e-7)
#define EPS0   (1 / (C0 * C0 * MU0))
#define ETA0   (C0 * MU0)
#define EPS    (1e-6)
#define STEFAN (5.670374419e-8)	// Stefan-Boltzmann 定数 [W/(m^2 K^4)]
#define KELVIN (273.15)			// 0 degC の絶対温度 [K]

// 解析種別ビット (analysis キー)
#define ANALYSIS_C (1 << 0)		// 静電界 -> 容量行列 C
#define ANALYSIS_L (1 << 1)		// 真空静電界 -> インダクタンス行列 L (TEM 近似)
#define ANALYSIS_R (1 << 2)		// 定常電流界 -> 抵抗/コンダクタンス行列 R, G
#define ANALYSIS_M (1 << 3)		// 静磁場 -> DC インダクタンス行列 (内部インダクタンス込み)
#define ANALYSIS_F (1 << 4)		// 時間調和渦電流 -> 表皮効果を含む R(f), L(f)
#define ANALYSIS_E (1 << 5)		// 辺要素 (Nedelec) の自己検証 (3 次元渦電流の基盤)
#define ANALYSIS_A (1 << 6)		// 3 次元渦電流 (A-φ、辺要素) -> R(f), L(f)
#define ANALYSIS_P (1 << 7)		// 節点要素 (P1/P2) の自己検証 (多項式再現の恒等式)

#define MAXPORT (16)			// 導体 (基準導体 + ポート) の最大数
#define MAXBH   (64)			// B-H 曲線の点数の最大数
#define MAXPOLE (8)				// 分散材料の極の最大数
#define MAXSWEEP (256)			// 電流掃引の点数の最大数

// Jiles-Atherton ヒステリシスモデルのパラメータ
//   M_an(He) = Ms (coth(He/a) - a/He),  He = H + α M
//   dM/dH = [ (1-c) δ_M (M_an-M)/(δk - α(M_an-M)) + c dM_an/dHe ]
//         / [ 1 - α c dM_an/dHe ]
#define MAXTEMPTAB (32)		// 温度係数の表の点数の上限
#define EXPR_MAXOP (256)		// 位置の式 (convectionexpr / radiationexpr) の命令の数の上限
#define EXPR_MAXSTACK (32)		// 位置の式の評価のスタックの深さの上限
#define NAMELEN (8192)			// title と格子のファイル名の最大長 (BUFSIZ は OS で 512〜8192 と違う)
#define EXPR_MAXLEN (1024)		// 位置の式の文字数の上限

// 位置の式 f(x, y, z) を逆ポーランド記法に翻訳したもの (sol/expr.c)
typedef struct {
	int n;
	int op[EXPR_MAXOP];
	double val[EXPR_MAXOP];
} expr_t;

typedef struct {
	int    on;					// 1 : このモデルを使う
	double ms;					// 飽和磁化 Ms [A/m]
	double a;					// 形状パラメータ a [A/m]
	double alpha;				// 磁区間結合 α
	double k;					// ピン止め k [A/m]
	double c;					// 可逆成分の割合 c
	// 異方性 (jaaxis) : 全体の軸 x / y / z ごとの (Ms, a, α, k, c)。指定しない軸は ja の行の値。
	// ベクトル J-A (javector の断面 2 次元と 3 次元の A) だけが読む
	int aniso;					// 1 : 軸ごとのパラメータを使う
	int axset;					// 指定された軸 (bit 0..2)
	double axp[3][5];
	double hd;					// H の刻みの積分 (ja_hpath) の今の刻み [A/m]。材料では常に 0
} ja_t;

// 分散材料の極 (時間因子 e^{jωt}、ε = ε' - jε'')
//   type 1 (Debye)     : Δε / (1 + jωτ)                   a=Δε,  b=τ [s]
//   type 2 (Lorentz)   : Δε ω0^2 / (ω0^2 - ω^2 + jωδ)     a=Δε,  b=f0 [Hz], c=δ [Hz]
//   type 3 (Drude)     : -ωp^2 / (ω^2 - jωΓ)              a=fp [Hz], b=Γ/2π [Hz]
//   type 4 (Cole-Cole) : Δε / (1 + (jωτ)^(1-α))           a=Δε,  b=τ [s],  c=α (0<=α<1)
//     α = 0 の Cole-Cole は Debye に厳密に一致する (検証で使う)
//   type 5 (Havriliak-Negami) : Δε / (1 + (jωτ)^(1-α))^β
//                                                          a=Δε, b=τ, c=α, d=β (0<β<=1)
//     β = 1 で Cole-Cole、α = 0 で Cole-Davidson、両方で Debye に厳密一致する。
//     この 3 つの極限がそのまま検証の恒等式になる
typedef struct {
	int    type;
	double a, b, c, d;
} pole_t;

// 材料 (id=0 : 真空, id=1 : PEC 予約, id>=2 : ユーザー定義)
typedef struct {
	double epsr;				// 比誘電率
	double sigma;				// 導電率 [S/m]
	double mur;					// 比透磁率 (静磁場解析で使う、既定 1)
	double tand;				// 誘電正接 tanδ (frequency 指定時に G へ寄与、既定 0)
	// 鉄損 (Bertotti の損失分離)。bertotti キーで与える。0 なら評価しない
	//   P = kh f B^alpha  +  (pi^2 sigma d^2 / 6) f^2 B^2  +  ke (f B)^1.5   [W/m^3]
	//        ヒステリシス            古典渦電流 (積層厚 d)        異常 (過剰)
	double be_kh, be_alpha, be_ke, be_d;
	int    npole;				// 分散極の数 (0 : 分散なし)
	double einf;				// ε∞
	pole_t pole[MAXPOLE];
	// 異方性テンソル (対称、成分順 xx, yy, zz, xy, yz, zx)。既定は等方性
	int    eps6_given;			// 1 : anisoeps が明示された (周波数掃引で上書きしない)
	double eps6[6];				// 比誘電率テンソル
	double mu6[6];				// 比透磁率テンソル
	// 導電率の温度依存 : σ(T) = σ0 / (1 + α (T - T0))  (金属の標準的な抵抗率モデル)
	double tempco;				// 抵抗率の温度係数 α [1/K] (0 : 温度依存なし)
	double temp0;				// 基準温度 T0 [degC]
	// εr / μr / B-H の温度依存 (いずれも 1 次係数、データシートの ppm/K 相当)
	//   εr(T) = εr0 (1 + αe (T - Te0))     epstempco
	//   μr(T) = μr0 (1 + αm (T - Tm0))     mutempco
	//   B(H; T) = B0(H) (1 + αb (T - Tb0)) bhtempco  (飽和磁束密度の温度低下)
	//
	// **εr / μr は読み出し時 (material_coef_pub) に掛ける。** σ のように入力解釈で
	// 一度だけ掛ける方式が使えないのは、material_freq() が分散材料の εr を
	// 毎回展開し直して上書きするため (周波数掃引で補正が消える)。
	// B-H 曲線は再計算されないので σ と同じく入力解釈で一度だけ掛ける。
	double epstempco, epstemp0;
	double mutempco,  mutemp0;
	double bhtempco,  bhtemp0;
	// 温度係数の表 (epstemptable / mutemptable / bhtemptable / tempcotable)。
	// [0] εr、[1] μr、[2] B-H の倍率、[3] 抵抗率の倍率 ρ(T)/ρ0 (σ = σ0 / f)。
	// 点数 0 なら 1 次係数を使う。キュリー点近傍の非線形な落ち込みを折れ線で書く
	int    ntemp[4];
	double tempT[4][MAXTEMPTAB], tempF[4][MAXTEMPTAB];
	// 熱伝導率 [W/(m K)] (熱連成 thermal で使う。0 : 熱を通さない)
	double kth;
	double cth;					// 体積熱容量 ρc [J/(m^3 K)] (熱連成の過渡解析 transient で使う)
	// B-H 曲線 (軸毎)。bhaniso = 0 なら軸 0 の曲線を |B| に対して等方的に使う
	int    bhaniso;				// 1 : 軸毎に別の曲線 (直交異方性)
	int    nbh[3];				// 各軸の点数 (0 : 線形、mu6 を使う)
	double bh_h[3][MAXBH];		// H [A/m]
	double bh_b[3][MAXBH];		// B [T] (狭義単調増加、B > 0)
	ja_t   ja;					// ヒステリシス (Jiles-Atherton)
} material_t;

// 形状 (shape/g は OpenFDTD の geometry と共通)
typedef struct {
	int    m;					// 材料番号
	int    shape;				// 形状番号 (1:直方体, 2:楕円体, 11/12/13:円柱)
	double g[8];
} geometry_t;

// 導体 (電極)。id=0 が基準導体 (グランド)、id>=1 がポート
typedef struct {
	int    id;					// 導体番号
	int    shape;
	double g[8];
} conductor_t;

typedef struct {
	int    maxiter;				// 最大反復回数
	int    nout;				// 収束履歴の出力間隔
	double converg;				// 収束判定値 (相対残差)
} solver_t;

// CRS 疎行列 (対称だが上下三角とも保持する)
typedef struct {
	int64_t n;					// 次元 (節点数)
	int64_t nnz;				// 非ゼロ要素数
	int64_t *rowptr;			// [n+1]
	int32_t *col;				// [nnz]
	double  *val;				// [nnz]
} crs_t;

// 高次の辺要素のマルチグリッドの写像 (amg.c に渡す)
typedef struct {
	int na;						// A の自由度の数 (未知数の先頭)
	int64_t *rp;				// [na + 1]
	int32_t *ci;				// 頂点の節点番号
	double *h;					// 頂点の 1 次の関数 x 単位ベクトル e_d (d = 0..2) を基底で表したときの係数。3 個ずつ
	int64_t *qrp;				// 節点の値の基底 -> φ の基底 (φ の基底が節点の値そのものなら NULL)
	int32_t *qci;
	double *qv;
} hxmap_t;

// 一般の疎行列の LDL^T (sparse_ldl.c)
typedef struct {
	int      n, nf;		// 未知数の数、固定していない未知数の数
	int32_t *perm, *ip;	// k 番目に消去する未知数、その逆 (固定した未知数は -1)
	int      ns;		// スーパーノードの数
	int32_t *sfirst;	// [ns+1] 最初の列
	int32_t *sch, *ssib;	// 消去木 (最初の子、次の兄弟)
	int64_t *rp;		// [ns+1] ri の範囲
	int32_t *ri;		// 対角ブロックより下の行
	int64_t *lp;		// [ns+1] Lr / Li の範囲 (行優先の長方形)
	double  *Lr, *Li, *dr, *di;
	int64_t  nnz;		// L の要素の数
	double   flops, peak;	// 分解の演算の数、フロントの置き場所の最大 (要素の数)
} sldl_t;

// 実対称の直接解法の分解。係数行列が変わらない過渡解析で刻みごとに使い回す
typedef struct {
	sldl_t   S;
	double   pmin;		// ピボットの桁落ち (d_i / a_ii の最小。特異な系で 0 に近づく)
} chol_t;

// ---- グローバル ----

EXTERN char Title[NAMELEN];

// 格子の種類 (0 : 構造格子, 1 : 非構造格子 (四面体))
EXTERN int MeshMode;

// 非構造格子 (Gmsh ASCII 2.2 を読む)
EXTERN char MeshFile[NAMELEN];
EXTERN int NNode;				// 節点数
EXTERN double *Xp, *Yp, *Zp;	// 節点座標
EXTERN int NTet;				// 四面体数
EXTERN int32_t *Tet;			// [4*NTet] 頂点の節点番号
EXTERN int *TetTag;				// [NTet] 物理タグ
EXTERN unsigned char *TetMat;	// [NTet] 材料番号
// 格子の要素次数 (1 / 2)。名前は四面体由来だが**格子全体の次数**として使う
// (2 次の六面体・角柱でも 2 になる。次数の混在は弾くので格子で 1 つ)。
// 四面体が 2 次のとき Tet2 / Tri2 に辺上の中間節点が入る。局所の辺の並びは
// Gmsh の tet10 / tri6 と同じ
//   Tet2 : (0,1) (1,2) (2,0) (3,0) (3,2) (3,1)
//   Tri2 : (0,1) (1,2) (2,0)
EXTERN int TetOrder;
EXTERN int MeshRaisedElem, MeshRaisedNode, MeshRaisedFrom, MeshRaisedKinds;	// 次数の違う要素を最高次数に上げた数 / 足した節点 / 元の最低次数
EXTERN int32_t *Tet2;			// [6*NTet] 2 次のときのみ (1 次では NULL)
EXTERN int32_t *Tri2;			// [3*NTri] 2 次のときのみ (1 次では NULL)
// 四面体が 3 次 (20 節点) のとき Tet3 に頂点以外の 16 節点 (局所 4..19)、Tri3 に三角形の
// 頂点以外の 7 節点 (局所 3..9) が入る。並びは Gmsh の tet20 / tri10 (unstruct.c の
// TET3_A / TRI3_A、gmsh の出力を分類した実測の表)。3 次でない三角形の Tri3 は -1
EXTERN int32_t *Tet3;			// [TET_HO_MAX*NTet] 3 次・4 次のときのみ (3 次は先頭 16 個)
#define TRI_NMAX (36)		// 三角形 1 個の最大節点数 (7 次の tri36)
#define TET_NMAX (120)		// 四面体 1 個の最大節点数 (7 次の tet120)
#define ELEM_NMAX (512)		// 3 次元要素 1 個の最大節点数 (7 次の hexa512)
#define HEXP_NMAX (512)		// 六面体 1 個の節点数の上限 (7 次の hexa512)
#define PRISMP_NMAX (288)	// 角柱 1 個の節点数の上限 (7 次の prism288)
#define HEX2_W (504)		// Hex2 の 1 要素あたりの欄数 (頂点以外、7 次で 504)
#define PRISM2_W (282)		// Prism2 の 1 要素あたりの欄数 (頂点以外、7 次で 282)
#define QUAD2_W (60)		// Quad2 の 1 面あたりの欄数 (頂点以外、64 節点四角形で 60)
#define TET_HO_MAX (116)		// Tet3 の 1 要素あたりの幅 (頂点以外の節点、3 次 16 / 4 次 31 / 5 次 52 / 6 次 80 / 7 次 116)
#define TRI_HO_MAX (33)		// Tri3 の 1 要素あたりの幅 (頂点以外の節点、3 次 7 / 4 次 12 / 5 次 18 / 6 次 25 / 7 次 33)
#define GL_NMAX (10)		// 1 次元 Gauss-Legendre の最大点数 (7 次の自己検証で 9)
#define QTRI_MAX (100)		// 三角形の Duffy 則の最大点数 (GL_NMAX²)
EXTERN int32_t *Tri3;			// [TRI_HO_MAX*NTri] 常に確保 (3 次は先頭 7 個、使わない欄は -1)
// 辺 (3 次元渦電流の辺要素で使う)。辺は節点番号の小さい方から大きい方へ向ける
EXTERN int NEdge;
EXTERN int64_t *EdgePtr;		// [NNode+1] 節点 i を始点とする辺の範囲
EXTERN int32_t *EdgeTo;			// [NEdge] 終点 (昇順)
EXTERN int32_t *EdgeFrom;		// [NEdge] 始点 (節点番号の小さい方)
// 要素毎の辺番号と向き。要素あたりの辺数は種別で違う (四面体 6 / 六面体 12 /
// 角柱 9) ので、**要素 e の辺は EdgeOff[e] から EdgeOff[e+1] まで**を見る。
// 種別が 1 つの格子では EdgeOff[e] = e * nedge になり、従来の並びと一致する。
// 名前は四面体由来だが六面体・角柱・混在格子でも使う
EXTERN int32_t *TetEdge;		// [EdgeOff[nelem]] 要素の辺番号
EXTERN signed char *TetEdgeSgn;	// [EdgeOff[nelem]] 局所の並びと全体の向きの符号
EXTERN int64_t *EdgeOff;		// [nelem+1] 要素毎の辺の開始位置

EXTERN int NTri;				// 三角形数 (電極面の指定に使う)
EXTERN int32_t *Tri;			// [3*NTri]
EXTERN int *TriTag;				// [NTri] 物理タグ

// 非構造格子の要素種別。混在 (MESHELEM_MIXED) を許すが、**六面体と四面体は
// 面を共有できない** (四角形面のトレースは双 1 次、三角形面は 1 次)。
// 間に角柱かピラミッドを挟むこと。
// 六面体は 8 節点 (三重線形、等パラメトリック) で、局所の並びは
// Gmsh / VTK と同じ「下面を反時計回り、その上に上面」。境界面は四角形。
#define MESHELEM_TET (0)
#define MESHELEM_HEX (1)
#define MESHELEM_PRISM (2)
#define MESHELEM_MIXED (3)		// 複数の種別が同居する格子
#define MESHELEM_PYR (4)
EXTERN int MeshElem;
EXTERN int NHex;				// 六面体数
EXTERN int32_t *Hex;			// [8*NHex] 頂点の節点番号
EXTERN int *HexTag;				// [NHex] 物理タグ
EXTERN unsigned char *HexMat;	// [NHex] 材料番号
// 2 次の六面体 (Gmsh の型 17 = 20 節点 serendipity / 12 = 27 節点完全 2 次)。
// 頂点 8 個は Hex に、残り (辺 12 + 面 6 + 体心 1) は Hex2 に入る。
// 局所の並びは Gmsh の実測 (classify):
//   辺 : (0,1)(0,3)(0,4)(1,2)(1,5)(2,3)(2,6)(3,7)(4,5)(4,7)(5,6)(6,7)
//   面 : z- (0,1,2,3), y- (0,1,5,4), x- (0,3,7,4), x+ (1,2,6,5),
//        y+ (2,3,7,6), z+ (4,5,6,7)、最後に体心
// 次数の混在は弾くので HexNen は格子全体で 1 つ (8 / 20 / 27)
EXTERN int HexNen;				// 六面体 1 個の節点数
EXTERN int32_t *Hex2;			// [HEX2_W*NHex] 2 次以上のときのみ (1 次では NULL)
EXTERN int NQuad;				// 四角形数 (電極面の指定に使う)
EXTERN int32_t *Quad;			// [4*NQuad] 頂点
EXTERN int *QuadTag;			// [NQuad] 物理タグ
// 2 次の四角形 (型 16 = 8 節点 / 10 = 9 節点)。辺 (0,1)(1,2)(2,3)(3,0) の
// 中間節点 4 個 + 中心 (8 節点では -1)。電極の中間節点の固定にだけ使う
EXTERN int32_t *Quad2;			// [QUAD2_W*NQuad] 2 次以上のとき (1 次では -1)

// 角柱 (6 節点、三角形を押し出した形)。局所の並びは Gmsh / VTK と同じ
// 「下面の三角形 (0,1,2)、その真上に上面 (3,4,5)」。境界面は三角形と四角形の
// 両方になる (上下面が三角形、側面が四角形)
EXTERN int NPrism;				// 角柱数
EXTERN int32_t *Prism;			// [6*NPrism] 頂点の節点番号
EXTERN int *PrismTag;			// [NPrism] 物理タグ
EXTERN unsigned char *PrismMat;	// [NPrism] 材料番号
// 2 次の角柱 (Gmsh の型 18 = 15 節点 serendipity / 13 = 18 節点完全 2 次)。
// 頂点 6 個は Prism に、残り (辺 9 + 四角形面 3) は Prism2 に入る。
// 局所の並びは Gmsh の実測 (classify):
//   辺 : (0,1)(0,2)(0,3)(1,2)(1,4)(2,5)(3,4)(3,5)(4,5)
//   四角形面 : (0,1,4,3) (0,2,5,3) (1,2,5,4)
EXTERN int PrismNen;			// 角柱 1 個の節点数 (6 / 15 / 18)
EXTERN int32_t *Prism2;			// [PRISM2_W*NPrism] 2 次以上のときのみ (1 次では NULL)

// ピラミッド (5 節点、四角形の底面 + 頂点)。局所の並びは Gmsh / VTK と同じ
// 「底面を反時計回り (0..3)、最後に頂点 (4)」。四角形面 1 枚と三角形面 4 枚を
// 持つ**遷移要素**で、これを挟むと六面体と四面体が適合してつながる
// (四角形面のトレースは双 1 次、三角形面のトレースは 1 次)
EXTERN int NPyr;				// ピラミッド数
EXTERN int32_t *Pyr;			// [5*NPyr] 節点番号
EXTERN int *PyrTag;				// [NPyr] 物理タグ
EXTERN unsigned char *PyrMat;	// [NPyr] 材料番号

// 格子の次元 (3 : 四面体、2 : 断面 2 次元の三角形)。2 のときは三角形が
// 体積要素になり、M / F (断面 2 次元の定式化) を非構造格子で解ける。
// 面は伝送線路軸 Tline に垂直で、その軸の座標は一定でなければならない
EXTERN int MeshDim;
EXTERN unsigned char *TriMat;	// [NTri] 材料番号 (2 次元格子)
EXTERN signed char *TriCond;	// [NTri] 導体番号 (2 次元格子、-1 = 導体でない)
EXTERN double *TriArea;			// [NTri] 面積 [m^2]

// 物理タグ -> 材料 / 導体の対応
#define MAXTAGMAP (64)
EXTERN int NRegion, RegionTag[MAXTAGMAP], RegionMat[MAXTAGMAP];
EXTERN int NElectrode, ElecTag[MAXTAGMAP], ElecCond[MAXTAGMAP];
// A の接線成分を 0 に固定する面 (B・n = 0 の対称面 / 磁束を通さない境界)
EXTERN int NAWall, AWallTag[MAXTAGMAP];
// 3 次元渦電流のゲージ固定 (tree-cotree)。0 = 固定しない (既定)
EXTERN int GaugeTree;

// 格子 (節点座標)。セル数 Nx x Ny x Nz、節点数 (Nx+1) x (Ny+1) x (Nz+1)
EXTERN int Nx, Ny, Nz;
EXTERN double *Xn, *Yn, *Zn;

// セル中心座標 (形状判定用)
EXTERN double *Xc, *Yc, *Zc;

EXTERN int NMaterial;
EXTERN material_t *Material;

EXTERN int NGeometry;
EXTERN geometry_t *Geometry;

EXTERN int NConductor;			// conductor 行の数
EXTERN conductor_t *Conductor;

EXTERN int NPort;				// ポート数 (= 導体番号の最大値、基準導体 0 を除く)

EXTERN solver_t Solver;
// 直接解法 (solver_direct.c)。1 : 反復解法の代わりに使う (既定 0)。A は gauge = 1 が要る
EXTERN int Direct;
EXTERN int Multigrid;			// 1 : 節点の系の反復解法の前処理に代数的マルチグリッド (amg.c) を使う (既定 0 = 対角)
EXTERN double DirectResid;		// 最後の複素対称の直接解法の真の相対残差 (熱連成の収束判定の下限に使う)

EXTERN int Analysis;			// ANALYSIS_* のビット OR
EXTERN char Tline;				// 'X'/'Y'/'Z' : 単位長あたりで出力、0 : 絶対値
EXTERN double LineLength;		// 等価回路を作るときの線路長 [m] (既定 : 解析領域長)
EXTERN double Volt;				// 励振電圧 [V]
EXTERN double Freq;				// 周波数 [Hz] (tanδ による誘電損の計算に使う、0 = 無効)
EXTERN double Curr;				// 静磁場解析の励振電流 [A]
EXTERN double Temperature;		// 動作温度 [degC] (tempco と併せて σ を補正する)

// 電気-熱連成 (thermal)。定常電流界 (R) の Joule 発熱で温度分布を解き、
// σ(T) を要素ごとに更新して R が収束するまで繰り返す
EXTERN int ThermalOn;			// 1 : 熱連成を行う
EXTERN double ThermalCurrent;	// 駆動電流 [A]
EXTERN int ThermalMaxIter;		// 連成反復の上限
EXTERN double ThermalTol;		// 連成反復の収束判定 (R と T_max の相対変化)
EXTERN int HeatSinkOn[MAXPORT];	// 導体ごと : 1 なら温度を固定する (ヒートシンク)
EXTERN double HeatSinkT[MAXPORT];	// ヒートシンクの温度 [degC]
// 露出面の境界条件 (convection / radiation) の 1 行。box があればその直方体に
// 中心が入る面だけ、無ければすべての露出面。面はあとに書いた行ほど優先する
#define MAXSURF (64)
typedef struct {
	double c;					// h [W/(m^2 K)] (対流) または放射率 ε (輻射)
	double t;					// 周囲温度 [degC]
	int    box;					// 1 : g の直方体に限る
	double g[6];				// x1 x2 y1 y2 z1 z2 [m]
} surfbc_t;
EXTERN int NConv, NRad;
EXTERN surfbc_t ConvBC[MAXSURF], RadBC[MAXSURF];
EXTERN double ConvH;			// 対流の h の最大値 (0 : 対流なし)
EXTERN double RadEps;			// 輻射の ε の最大値 (0 : 輻射なし)
EXTERN int ConvTabN;			// 対流の h の温度依存の折れ線の点数 (0 : h は一定)
EXTERN double ConvTabT[MAXTEMPTAB], ConvTabF[MAXTEMPTAB];	// 面の温度 [degC] と h の倍率
EXTERN int ProfN[2];			// 面の係数の位置の折れ線 (0 : 対流 h、1 : 輻射 ε) の点数 (0 : 位置に依らない)
EXTERN int ProfAxis[2];			// 折れ線の座標軸 (0 = x, 1 = y, 2 = z)
EXTERN double ProfX[2][MAXTEMPTAB], ProfF[2][MAXTEMPTAB];	// 位置 [m] と倍率
EXTERN int MpiSolve;				// 1 : mpirun で行列ベクトル積を行ブロックに分ける (mpisolve)
EXTERN int ExprOn[2];				// 面の係数の位置の式 (0 : 対流 h、1 : 輻射 ε) がある
EXTERN expr_t ExprF[2];				// 位置の式 (面の中心で評価して倍率にする)
EXTERN char ExprStr[2][EXPR_MAXLEN];	// 位置の式の文字列 (ログ用)
EXTERN int ExprT[2];				// 式が面の温度 T を含む (Newton 線形化の経路で面ごと・温度ごとに評価)
EXTERN int ExprBad[2];				// 位置の式が負・非有限 (輻射は ε f > 1 も) になった面の数
EXTERN int RadExchange;			// 1 : 輻射の面どうしの相互放射 (形態係数、構造格子)
EXTERN int RadTabN;				// 輻射の ε の温度依存の折れ線の点数 (0 : ε は一定)
EXTERN double RadTabT[MAXTEMPTAB], RadTabF[MAXTEMPTAB];	// 面の温度 [degC] と ε の倍率
EXTERN int TransientOn;			// 1 : 熱連成を過渡解析にする (電流を t = 0 で入れる)
EXTERN double TransientTime;	// 終了時刻 [s]
EXTERN int TransientSteps;		// 時間刻みの数 (Δt = TransientTime / TransientSteps)
EXTERN double TransientTheta;	// θ 法の θ (1 : 後退 Euler、0.5 : Crank-Nicolson)
EXTERN int WaveN;				// 過渡解析の電流の折れ線の点数 (0 : 一定)
EXTERN double *WaveT, *WaveF;	// その時刻 [s] と電流の倍率 (thermal の I に掛ける)

// 周波数掃引 (frequencysweep)。各点で分散材料を展開し直して解き直す
EXTERN int NFreqSweep;
EXTERN double FreqSweep[MAXSWEEP];
EXTERN int NSection;			// SPICE 等価回路の梯子段数

// 場の出力 (fieldout キー)。solve() の途中でしか手元に無い解を溜めて最後に書く
EXTERN int FieldOut;			// 1 : ofe_field.vtk を書く (既定 0)
EXTERN int NFieldN, NFieldC;	// 本数 (解析とポートの数で決まり上限は無い。一覧は fieldout.c が伸ばす)
EXTERN char (*FieldNName)[64];
EXTERN double **FieldN;			// [NFieldN][num_node()] 節点スカラー
EXTERN char (*FieldCName)[64];
EXTERN double **FieldC;			// [NFieldC][3*num_cell()] 要素ベクトル

// 系列の出力 (hdf5 キー)。掃引・履歴を 1 点ずつ ofe_series.h5 に追記する。
// WITH_HDF5=OFF でビルドすると 1 を指定した時点で入力エラーになる (黙って無視しない)
EXTERN int Hdf5Out;			// 1 : ofe_series.h5 を書く (既定 0)

// 入力解釈で出た警告 (ofe.log を開く前に走るので溜めておき、後でログにも出す)
#define MAXINWARN (64)
#define INWARN_LEN (512)		// 警告 1 件の最大長 (BUFSIZ は MSVC で 512、macOS で 1024 と違う)
EXTERN int NInputWarn;
EXTERN char InputWarn[MAXINWARN][INWARN_LEN];

// 電流掃引 (ヒステリシス解析)。履歴に沿って順に解く
EXTERN int NSweep;
EXTERN double Sweep[MAXSWEEP];

// Jiles-Atherton の状態 (Gauss 点毎、添字 = cell * 8 + g)
EXTERN double *JaB, *JaH, *JaM;		// 収束済みの |B|, H, M
EXTERN int JaSafeSlope;			// 1 : dH/dB に両方向の枝の大きい方を返す (固定点の安定化)
EXTERN int JaHstep;				// 1 : J-A を B の等分割でなく H の変化を抑えた刻みで積分する (1 刻みの ΔB が大きいとき)
EXTERN int JaCoarse;			// 直前の評価で B の等分割が粗すぎた積分点の数 (JaHstep = 0 のとき)
EXTERN int JaHfail;				// 直前の評価で H の刻みが上限の歩数で終わらなかった積分点の数 (その解は収束と認めない)
EXTERN int JaNoTangent;			// 1 : 残差だけが要る (直線探索の途中。JaHstep の差分の傾きを省く)
EXTERN int JaHcount;			// JaHstep で解き直した刻みの数 (ログ用)
EXTERN int JaReuse;				// 1 : 積分点の H, M は同じ x で積分済み (直線探索の最後の試行)。JaHstep の差分の傾きだけを足す
EXTERN int64_t JaNeval, JaNreuse;	// 直線探索の次の評価の回数と、そのうち直線探索の状態を使い回した回数 (ログ用)
EXTERN int64_t JaNzero;			// ΔB = 0 で部分刻みの積分を省いた積分点の延べ数 (ログ用)
EXTERN double *JaBn, *JaHn, *JaMn;	// 反復中の |B|, H, M
EXTERN double *JaD, *JaDn;		// 磁化方向の基準ベクトル (符号付き B を取るため)
EXTERN int JaSub;				// 1 ステップあたりの部分積分数
EXTERN int JaVector;			// 1 : ベクトル J-A (等方性、面内 2 成分。回転磁界)
EXTERN double *JaVB, *JaVH, *JaVM;		// ベクトル J-A の収束済みの B, H, M (面内 2 成分、添字 = id * 2)
EXTERN double *JaVBn, *JaVHn, *JaVMn;	// 反復中の B, H, M
EXTERN double *JaNu6;			// ベクトル J-A の固定点行列のテンソル (セル毎 6 成分)
EXTERN int NSweep2;				// 2 番目のポートの電流掃引の点数 (0 : 1 ポートだけ)
EXTERN double Sweep2[MAXSWEEP];
EXTERN int JaProbeOn;			// 1 : 指定点に近い Gauss 点の H, B (ベクトル) を掃引の各点でログに出す
EXTERN double JaProbe[3];

// 非線形 (B-H) 反復の設定
EXTERN int NlMaxiter;			// 最大反復回数
EXTERN double NlTol;			// 収束判定 (ν の最大相対変化)
EXTERN double NlRelax;			// 緩和係数 (0 < w <= 1)

// セル毎の材料番号
EXTERN unsigned char *CellMaterial;

// 節点毎の導体番号 (-1 : 導体でない、0.. : 導体番号)
EXTERN signed char *NodeConductor;

// セル毎の導体番号 (断面積・電流密度の計算に使う)
EXTERN signed char *CellConductor;

// 導体毎の量 ([0] = 基準導体、[1..NPort] = ポート)
EXTERN double CondSigma[MAXPORT];	// 導電率 [S/m] (0 = 未指定)
EXTERN double CondTempco[MAXPORT];	// 抵抗率の温度係数 α [1/K] (0 = 温度依存なし)
EXTERN double CondTemp0[MAXPORT];	// 基準温度 T0 [degC]
EXTERN int CondNTemp[MAXPORT];		// conductortempcotable の点数 (0 : 1 次係数)
EXTERN double CondTempT[MAXPORT][MAXTEMPTAB], CondTempF[MAXPORT][MAXTEMPTAB];
EXTERN double CondArea[MAXPORT];	// 断面積 [m^2] (tline 指定時)

// 抽出結果 (行列は [NPort][NPort]、単位は Tline 指定時 F/m, H/m, S/m)
EXTERN double *Cmat;			// 短絡容量行列 (Maxwell 行列)
EXTERN double *Lmat;			// インダクタンス行列 (TEM 近似)
EXTERN double *Gmat;			// コンダクタンス行列
EXTERN double *Rmat;			// 並列抵抗行列 (= inv(G))
EXTERN double *Mmat;			// DC インダクタンス行列 (静磁場、内部インダクタンス込み)
EXTERN double *Smat;			// 直列抵抗行列 (導体の DC 抵抗) [ohm/m]
EXTERN double *Rfmat;			// 直列抵抗行列 R(f) (渦電流、表皮効果込み) [ohm/m]
EXTERN double *Lfmat;			// 直列インダクタンス行列 L(f) (渦電流) [H/m]
EXTERN int HaveC, HaveL, HaveR, HaveM, HaveS, HaveF;	// 各行列が計算済みか
// 鉄損 (bertotti)。ポート k を励振したときの損失を対角 [k][k] に入れる。
// 鉄損は B の非線形関数なので重ね合わせが効かず、非対角は定義できない
EXTERN double *Pfemat;			// 鉄損 [W/m] (単位長あたり) または [W]
EXTERN int HavePfe;
EXTERN int HaveT;			// 熱連成の定常解の温度がある (周波数掃引の列)
EXTERN double ThTmax, ThTmean;	// 最高温度・導体の平均温度 [degC]
EXTERN double TlineLength;		// 伝送線路長 [m] (Tline 指定時)

#ifdef __cplusplus
}
#endif

#endif		// _FEM_H_
