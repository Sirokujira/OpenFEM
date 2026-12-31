/*
input_data.c

.ofe 入力ファイルの読み込み。

書式は OpenFDTD の .ofd に準拠する (1 行 1 キー、"key = value..."、
先頭行がプログラム名 + バージョン、"end" で終端、'#' 以降はコメント)。
mesh / material / geometry の書式は .ofd からそのまま流用できる。
*/

#include "fem.h"
#include "fem_prototype.h"

#include <stdarg.h>

#define INPUT_LINE (32768)		// 入力の 1 行の最大長 (電流掃引の 256 点 x 2 本が入る)
#define MAXTOKEN (INPUT_LINE / 2)	// 1 行のトークンは 1 文字 + 区切りが最短なので、どの行も途中で切れない
#define ARRAY_INC (1000)

// 空白区切りでトークンに分解する ("str" は破壊される)
static int tokenize(char *str, const char *sep, char *token[], int maxtoken)
{
	int n = 0;

	char *p = strtok(str, sep);
	while ((p != NULL) && (n < maxtoken)) {
		token[n++] = p;
		p = strtok(NULL, sep);
	}

	return n;
}

// 数値のトークンの解釈。余分な文字 ("1GHz") と有限でない値は入力エラー (atof は黙って 1 と読む)。
// 誤りは NumLine の行を添えてその場で出し、呼び出し側には 0 を返す (input_data() が行の処理の後で NumBad を見て止まる)
static const char *NumLine = "";
static int NumBad = 0;

static void num_error(const char *what, const char *tok)
{
	// 1 行につき最初の 1 件だけ
	if (!NumBad) printf("*** invalid %s \"%.80s\" in the line : %.200s\n", what, tok, NumLine);
	NumBad = 1;
}

static double to_d(const char *tok)
{
	char *e = NULL;
	const double v = strtod(tok, &e);
	if ((e == tok) || (*e != '\0') || !isfinite(v)) {
		num_error("number", tok);
		return 0;
	}
	return v;
}

// 整数の欄は 1e4 や 20000.0 も受け付ける (値が整数であること)
static int to_i(const char *tok)
{
	char *e = NULL;
	const double v = strtod(tok, &e);
	if ((e == tok) || (*e != '\0') || !(fabs(v) <= INT_MAX) || (v != floor(v))) {
		num_error("integer", tok);
		return 0;
	}
	return (int)v;
}


// 文字列を UTF-8 の文字の途中で切らずに dst (n バイト) へ写す。戻り値 1 = 切った
int copy_utf8(char *dst, const char *src, size_t n)
{
	size_t len = strlen(src);
	const int cut = (len >= n);
	if (cut) {
		len = n - 1;
		// src[len] が継続バイト (10xxxxxx) なら文字の途中
		while ((len > 0) && (((unsigned char)src[len] & 0xC0) == 0x80)) len--;
	}
	memcpy(dst, src, len);
	dst[len] = '\0';
	return cut;
}


// 形状番号 (ingeometry.c が知っているもの)。未知の番号は「どこにも無い形状」として黙って消える
static int shape_ok(const char *key, int num, int shape)
{
	if ((shape == 1) || (shape == 2) || ((shape >= 11) && (shape <= 13))) return 1;
	printf("*** %s #%d : unsupported shape number %d (1, 2, 11, 12 or 13)\n", key, num, shape);
	return 0;
}


// 1 方向の分割数の合計 (分割数は 1 個ずつなら int に収まるが、合計は桁あふれし得る)
static int64_t mesh_count(int nreg, const int *ndiv)
{
	int64_t n = 0;
	for (int i = 0; i < nreg; i++) {
		n += ndiv[i];
	}

	return n;
}


// 領域境界と分割数から節点座標を作る
static double *mesh_expand(int nreg, const double *pos, const int *ndiv, int *ncell)
{
	const int n = (int)mesh_count(nreg, ndiv);
	double *p = (double *)malloc((n + 1) * sizeof(double));
	int m = 0;
	p[0] = pos[0];
	for (int i = 0; i < nreg; i++) {
		const double d = (pos[i + 1] - pos[i]) / ndiv[i];
		for (int j = 1; j <= ndiv[i]; j++) {
			p[++m] = pos[i] + (d * j);
		}
	}
	*ncell = n;

	return p;
}


// 入力解釈・セットアップの警告。溜めておいて main が ofe.log に写す。標準出力にも出す
void input_warn(const char *fmt, ...)
{
	char buf[INWARN_LEN];
	va_list ap;

	va_start(ap, fmt);
	vsnprintf(buf, sizeof(buf), fmt, ap);
	va_end(ap);

	if (mpi_rank() == 0) printf("*** warning : %s\n", buf);
	if (NInputWarn < MAXINWARN) {
		strcpy(InputWarn[NInputWarn], buf);
		NInputWarn++;
	}
	else {
		// 溢れたことをログにも残す (最後の 1 件を置き換える)
		strcpy(InputWarn[MAXINWARN - 1], "too many warnings; the rest is on the standard output only");
	}
}


// 分散材料を現在の Freq で展開し、異方性が未指定の材料を等方性で埋める。
// **周波数掃引では各点で呼び直す**ので、何度呼んでも結果が同じ (べき等) である
// 必要がある。極 (pole[]) と einf は不変なので epsr/tand は毎回作り直せるし、
// eps6 は anisoeps が明示されていないときだけ epsr から埋め直す。
// 導電率の温度補正はここではやらない (掛け算が累積するので入力解釈で 1 回だけ)。
int material_freq(void)
{
	// 分散材料を frequency の値で展開する
	// (frequency 未指定なら静的な εr(0) = ε∞ + ΣΔε、損失なしとして扱う)

	const double omega_d = 2 * PI * Freq;
	for (int m = 0; m < NMaterial; m++) {
		material_t *mt = &Material[m];
		if (mt->npole <= 0) continue;
		double er = mt->einf, ei = 0;
		for (int q = 0; q < mt->npole; q++) {
			const pole_t *pl = &mt->pole[q];
			if (pl->type == 1) {
				// Debye : Δε / (1 + jωτ)
				const double wt = omega_d * pl->b;
				const double den = 1 + (wt * wt);
				er += pl->a / den;
				ei += pl->a * wt / den;
			}
			else if (pl->type == 2) {
				// Lorentz : Δε ω0^2 / (ω0^2 - ω^2 + jωδ)
				const double w0 = 2 * PI * pl->b;
				const double dl = 2 * PI * pl->c;
				const double d1 = (w0 * w0) - (omega_d * omega_d);
				const double d2 = omega_d * dl;
				const double den = (d1 * d1) + (d2 * d2);
				if (den <= 0) continue;
				er += pl->a * w0 * w0 * d1 / den;
				ei += pl->a * w0 * w0 * d2 / den;
			}
			else if (pl->type == 3) {
				// Drude : -ωp^2/(ω^2 - jωΓ) = -ωp^2/(ω^2+Γ^2) - j ωp^2 Γ/(ω(ω^2+Γ^2))
				// ω << Γ で ε'' -> ωp^2/(ωΓ)、つまり σ = ω ε0 ε'' = ε0 ωp^2/Γ (一定) になる
				const double wp = 2 * PI * pl->a;
				const double gm = 2 * PI * pl->b;
				const double den = (omega_d * omega_d) + (gm * gm);
				if ((den <= 0) || (omega_d <= 0)) continue;
				er -= wp * wp / den;
				ei += wp * wp * gm / (omega_d * den);
			}
			else if (pl->type == 5) {
				// Havriliak-Negami : Δε / (1 + (jωτ)^(1-α))^β
				//   Z = 1 + (ωτ)^(1-α) e^{j(1-α)π/2} を極形式 R e^{jφ} にして
				//   Δε / Z^β = Δε R^-β (cos βφ - j sin βφ)
				// β = 1 で Cole-Cole、α = 0 で Cole-Davidson に厳密一致する
				const double ex = 1 - pl->c;
				const double wt = omega_d * pl->b;
				if (wt <= 0) {
					er += pl->a;					// ω = 0 は静的値
					continue;
				}
				const double x = pow(wt, ex);
				const double d1 = 1 + (x * cos(ex * PI / 2));
				const double d2 = x * sin(ex * PI / 2);
				const double rr = sqrt((d1 * d1) + (d2 * d2));
				if (rr <= 0) continue;
				const double ph = atan2(d2, d1);
				const double rb = pow(rr, -pl->d);
				er += pl->a * rb * cos(pl->d * ph);
				ei += pl->a * rb * sin(pl->d * ph);
			}
			else {
				// Cole-Cole : Δε / (1 + (jωτ)^β),  β = 1-α
				//   (jωτ)^β = (ωτ)^β (cos(βπ/2) + j sin(βπ/2))
				//   α = 0 で β = 1、cos = 0、sin = 1 となり Debye に厳密一致する
				const double beta = 1 - pl->c;
				const double wt = omega_d * pl->b;
				if (wt <= 0) {
					er += pl->a;					// ω = 0 は静的値
					continue;
				}
				const double x = pow(wt, beta);
				const double cs = cos(beta * PI / 2);
				const double sn = sin(beta * PI / 2);
				const double d1 = 1 + (x * cs);
				const double d2 = x * sn;
				const double den = (d1 * d1) + (d2 * d2);
				if (den <= 0) continue;
				er += pl->a * d1 / den;
				ei += pl->a * d2 / den;
			}
		}
		if (er <= 0) {
			// 準静的な定式化は ∇・(ε∇φ) = 0 が正定値であることを前提にしている。
			// Drude 媒質を ω < ωp で使うと ε' < 0 になり、この前提が崩れる
			printf("*** dispersive material %d has a non-positive epsr (%.4e) at %.4e Hz; "
				"the quasi-static formulation needs epsr' > 0 "
				"(a Drude medium below its plasma frequency does not qualify)\n",
				m, er, Freq);
			return 1;
		}
		mt->epsr = er;
		mt->tand = ei / er;
	}

	// 異方性が指定されていない材料は等方性 (epsr / mur) で埋める

	for (int m = 0; m < NMaterial; m++) {
		// **eps6[0] <= 0 で判定してはいけない。** 2 回目以降は既に埋まっていて
		// スキップされ、周波数掃引で epsr(ω) が eps6 に反映されなくなる
		// (実測: 分散材料の C が最初の周波数で凍結した)
		if (!Material[m].eps6_given) {
			Material[m].eps6[0] = Material[m].eps6[1] = Material[m].eps6[2] = Material[m].epsr;
			Material[m].eps6[3] = Material[m].eps6[4] = Material[m].eps6[5] = 0;
		}
		if (Material[m].mu6[0] <= 0) {
			Material[m].mu6[0] = Material[m].mu6[1] = Material[m].mu6[2] = Material[m].mur;
			Material[m].mu6[3] = Material[m].mu6[4] = Material[m].mu6[5] = 0;
		}
	}

	return 0;
}


// 軸ごとの B-H 曲線は 3 軸とも必要 (M / F と、辺要素の A の両方で見る)
static int bh_axis_check(void)
{
	for (int m = 0; m < NMaterial; m++) {
		if (!Material[m].bhaniso) continue;
		for (int d = 0; d < 3; d++) {
			if (Material[m].nbh[d] <= 0) {
				printf("*** bh : material %d needs a curve for all three axes "
					"when axes are specified\n", m);
				return 1;
			}
		}
	}
	return 0;
}


// 鉄損 (bertotti) の行がある
static int have_bertotti(void)
{
	for (int m = 0; m < NMaterial; m++) {
		if ((Material[m].be_kh > 0) || (Material[m].be_ke > 0) || (Material[m].be_d > 0)) return 1;
	}
	return 0;
}


// 鉄損 (bertotti) は静磁場の B と周波数が要る (構造格子と非構造格子の両方で呼ぶ)
static int bertotti_check(void)
{
	if (!have_bertotti()) return 0;
	if (!(Analysis & ANALYSIS_M)) {
		printf("%s\n", "*** bertotti (iron loss) requires analysis M "
			"(the peak flux density comes from the magnetostatic solution)");
		return 1;
	}
	if (Freq <= 0) {
		printf("%s\n", "*** bertotti (iron loss) requires the frequency key");
		return 1;
	}
	return 0;
}


// L 解析は TEM 仮定 (単位長あたり) でのみ意味を持つ
static int tline_check(void)
{
	// A の R(f) + L(f) と DC の R は同じ電流路。tline があると ofe_post は梯子を書き、R を並列の漏れとして入れる
	if (Tline && (Analysis & ANALYSIS_A) && (Analysis & ANALYSIS_R)) {
		input_warn("tline with analysis A and R : ofe_circuit.sp then holds the DC resistance in parallel "
			"with the same current path (remove tline to get the lumped circuit)");
	}
	if ((Analysis & ANALYSIS_L) && !Tline) {
		printf("%s\n", "*** analysis L requires the tline key (TEM per-unit-length)");
		return 1;
	}
	return 0;
}


/*
非構造格子で、選んだ解析が読まない非線形・ヒステリシスのキーを構造格子と同じく入力エラーにする
(M / F は mag_nl_checks() が見る。A は ja を M 無しで解くので mag_nl_checks() は呼べない)
*/
static int mesh_nl_checks(void)
{
	if (Analysis & (ANALYSIS_M | ANALYSIS_F)) return 0;
	for (int m = 0; m < NMaterial; m++) {
		const int bh = (Material[m].nbh[0] > 0) || Material[m].bhaniso;
		const int ja = Material[m].ja.on;
		// E (自己検証) の分は格子の次数ごとの理由と一緒に setup() が弾く
		if (!(Analysis & (ANALYSIS_A | ANALYSIS_E)) && (bh || ja)) {
			printf("*** the %s key needs analysis M%s or A (material %d)\n", (bh ? "bh" : "ja"), (bh ? ", F" : ""), m);
			return 1;
		}
		if (bh && ja) {
			printf("*** material %d cannot have both bh and ja\n", m);
			return 1;
		}
	}
	if ((NSweep > 0) || (NSweep2 > 0)) {
		printf("%s\n", "*** currentsweep / currentsweep2 need analysis M with a hysteretic (ja) material");
		return 1;
	}
	if (JaVector && !(Analysis & ANALYSIS_A)) {
		input_warn("javector has no effect without a hysteretic (ja) material");
	}
	if (JaProbeOn) {
		input_warn("japrobe has no effect without analysis M (it reports the current sweep of a ja material)");
	}
	return 0;
}


/*
磁性体の非線形 (B-H) とヒステリシス (J-A) の入力の検査。構造格子と断面 2 次元の三角形の格子 (M / F) の両方で呼ぶ
(input_data() は非構造格子のとき途中で return するので、そこに置いた検査は三角形の格子に効かない — 単一ポート・
currentsweep の既定値などが三角形の格子で黙って抜けていた)
*/
static int mag_nl_checks(void)
{
	if (bh_axis_check()) return 1;
	// 非線形磁性体 (B-H) は重ね合わせが成り立たないので単一ポートに限る
	int nonlinear = 0;
	for (int m = 0; m < NMaterial; m++) {
		if (Material[m].nbh[0] > 0) nonlinear = 1;
	}
	// ヒステリシス (Jiles-Atherton)
	int hysteresis = 0;
	for (int m = 0; m < NMaterial; m++) {
		if (Material[m].ja.on) hysteresis = 1;
		if (Material[m].ja.on && (Material[m].nbh[0] > 0)) {
			printf("*** material %d cannot have both bh and ja\n", m);
			return 1;
		}
	}
	if (hysteresis) {
		// 異方性の J-A はベクトル J-A だけが読む (スカラーの J-A は場の向きを持たない)
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].ja.aniso && !JaVector) {
				printf("%s\n", "*** jaaxis (anisotropic J-A) needs javector = 1 with analysis M");
				return 1;
			}
		}
		if (!(Analysis & ANALYSIS_M)) {
			printf("%s\n", "*** the ja key needs analysis M (magnetostatic)");
			return 1;
		}
		if (Analysis & ANALYSIS_F) {
			printf("%s\n", "*** the ja key cannot be combined with analysis F");
			return 1;
		}
		if (NSweep2 > 0) {
			// 2 ポートの掃引 (回転磁界) : 2 番目のポートの電流を currentsweep2 で与える
			if (NPort != 2) {
				printf("%s\n", "*** currentsweep2 needs exactly two ports (conductors 1 and 2)");
				return 1;
			}
			if (NSweep2 != NSweep) {
				printf("%s\n", "*** currentsweep2 needs as many points as currentsweep");
				return 1;
			}
			if (TransientOn) {
				printf("%s\n", "*** currentsweep2 cannot be combined with transient");
				return 1;
			}
		}
		else if (NPort != 1) {
			printf("%s\n", "*** a hysteretic (ja) model requires exactly one port "
				"(two ports with currentsweep2)");
			return 1;
		}
		if (NSweep < 1) {
			// 掃引が無いときは current の 1 点だけを処女曲線として解く
			NSweep = 1;
			Sweep[0] = Curr;
		}
	}
	else if (NSweep > 0) {
		printf("%s\n", "*** currentsweep needs a hysteretic (ja) material");
		return 1;
	}
	if ((NSweep2 > 0) && !hysteresis) {
		printf("%s\n", "*** currentsweep2 needs a hysteretic (ja) material and currentsweep");
		return 1;
	}
	if (!hysteresis && JaVector) {
		input_warn("javector has no effect without a hysteretic (ja) material");
	}
	if (!hysteresis && JaProbeOn) {
		input_warn("japrobe has no effect without a hysteretic (ja) material");
	}
	if ((NFreqSweep > 0) && (NSweep > 0)) {
		printf("%s\n", "*** frequencysweep and currentsweep cannot be combined");
		return 1;
	}

	if (nonlinear) {
		// M (静磁場) は Newton、F (渦電流) は実効磁気抵抗率法 (波高値 |B| での ν)
		if (!(Analysis & (ANALYSIS_M | ANALYSIS_F))) {
			printf("%s\n", "*** the bh key needs analysis M (magnetostatic) or F (eddy current)");
			return 1;
		}
		if (NPort != 1) {
			printf("%s\n", "*** a nonlinear (bh) model requires exactly one port "
				"(superposition does not hold)");
			return 1;
		}
	}
	return 0;
}


int input_data(FILE *fp)
{
	int    nline = 0;
	int    nxr = 0, nyr = 0, nzr = 0;
	int    *dxr = NULL, *dyr = NULL, *dzr = NULL;
	double *xr = NULL, *yr = NULL, *zr = NULL;
	// 1 行の長さは BUFSIZ に頼らない (MSVC 512 / macOS 1024 / glibc 8192 で違い、長い掃引の行が
	// Windows と macOS でだけ黙って切れる)
	static char strline[INPUT_LINE], strkey[INPUT_LINE], strsave[INPUT_LINE];
	static char *token[MAXTOKEN];
	const char sep[] = " \t\n\r";
	const char errfmt1[] = "*** too many %s data\n";
	const char errfmt2[] = "*** invalid %s data\n";
	const char errfmt3[] = "*** invalid %s data #%d\n";

	// 既定値 (キー省略時の動作)

	strcpy(Title, "");

	NMaterial = 2;		// 0 : 真空, 1 : PEC (予約)
	Material = (material_t *)malloc(NMaterial * sizeof(material_t));
	for (int m = 0; m < NMaterial; m++) {
		Material[m].epsr  = 1;
		Material[m].sigma = 0;
		Material[m].mur   = 1;
		Material[m].tand  = 0;
		Material[m].npole = 0;
		Material[m].einf  = 1;
		Material[m].be_kh = 0;
		Material[m].be_alpha = 2;
		Material[m].be_ke = 0;
		Material[m].be_d = 0;
		Material[m].tempco = 0;
		Material[m].temp0 = 20;
		Material[m].epstempco = 0;
		Material[m].epstemp0 = 20;
		Material[m].mutempco = 0;
		Material[m].mutemp0 = 20;
		Material[m].bhtempco = 0;
		for (int d = 0; d < 4; d++) Material[m].ntemp[d] = 0;
		Material[m].bhtemp0 = 20;
		Material[m].kth = 0;
		Material[m].cth = 0;
		Material[m].eps6_given = 0;
		Material[m].bhaniso = 0;
		Material[m].ja.on = 0;
		Material[m].ja.aniso = 0;
		Material[m].ja.axset = 0;
		Material[m].ja.hd = 0;
		for (int d = 0; d < 3; d++) Material[m].nbh[d] = 0;
		for (int d = 0; d < 6; d++) {
			Material[m].eps6[d] = 0;	// 0 : anisoeps 未指定 (最後に epsr で埋める)
			Material[m].mu6[d]  = 0;
		}
	}

	NGeometry = 0;
	Geometry = NULL;

	NConductor = 0;
	Conductor = NULL;
	NPort = 0;

	Analysis = ANALYSIS_C;
	Tline = 0;
	LineLength = 0;
	Volt = 1;
	Freq = 0;
	Curr = 1;
	NSection = 1;
	for (int p = 0; p < MAXPORT; p++) {
		CondSigma[p] = 0;
		CondTempco[p] = 0;
		CondTemp0[p] = 20;
		CondNTemp[p] = 0;
	}
	Temperature = 20;
	ThermalOn = 0;
	ThermalCurrent = 0;
	ThermalMaxIter = 200;
	ThermalTol = 1e-10;
	for (int p = 0; p < MAXPORT; p++) {
		HeatSinkOn[p] = 0;
		HeatSinkT[p] = 20;
	}
	ConvH = 0;
	RadEps = 0;
	ConvTabN = 0;
	RadTabN = 0;
	ProfN[0] = ProfN[1] = 0;
	ProfAxis[0] = ProfAxis[1] = 0;
	MpiSolve = 0;
	ExprOn[0] = ExprOn[1] = 0;
	ExprT[0] = ExprT[1] = 0;
	ExprBad[0] = ExprBad[1] = 0;
	ExprStr[0][0] = ExprStr[1][0] = '\0';
	RadExchange = 0;
	NConv = 0;
	NRad = 0;
	TransientOn = 0;
	TransientTime = 0;
	TransientSteps = 0;
	TransientTheta = 1;
	WaveN = 0;
	WaveT = NULL;
	WaveF = NULL;

	MeshMode = 0;
	strcpy(MeshFile, "");
	NRegion = 0;
	NElectrode = 0;
	NAWall = 0;
	GaugeTree = 0;
	NInputWarn = 0;
	FieldOut = 0;
	Hdf5Out = 0;
	NFieldN = 0;
	NFieldC = 0;

	NSweep = 0;
	NFreqSweep = 0;
	JaSub = 20;
	JaHstep = 0;
	JaCoarse = 0;
	JaHcount = 0;
	JaNoTangent = 0;
	JaHfail = 0;
	JaVector = 0;
	NSweep2 = 0;
	JaProbeOn = 0;

	NlMaxiter = 50;
	NlTol = 1e-5;
	NlRelax = 1.0;

	Direct = 0;
	Multigrid = 0;
	Solver.maxiter = 10000;
	Solver.nout = 100;
	Solver.converg = 1e-9;

	// 読み込み

	while (fgets(strline, sizeof(strline), fp) != NULL) {
		// 行が長すぎて切れた (改行が無く、ファイルの終わりでもない) ら黙って誤読せず入力エラー
		if ((strchr(strline, '\n') == NULL) && !feof(fp)) {
			printf("*** input line too long (more than %d characters)\n", INPUT_LINE - 2);
			return 1;
		}
		// コメント
		char *pcomment = strchr(strline, '#');
		if (pcomment != NULL) *pcomment = '\0';

		// 空行
		if (strspn(strline, " \t\n\r") == strlen(strline)) continue;

		// 終端
		if (!strncmp(strline, "end", 3)) break;

		strcpy(strsave, strline);
		strsave[strcspn(strsave, "\r\n")] = '\0';

		const int ntoken = tokenize(strline, sep, token, MAXTOKEN);
		if (ntoken < 1) continue;

		// ヘッダー以外は "key = value..." の形であること ("=" の前後の空白も要る)。違う行は読み飛ばすので知らせる
		// (空の title は書式どおりとみなす)
		if ((nline > 0) && ((ntoken < 3) || strcmp(token[1], "="))) {
			if ((ntoken != 2) || strcmp(token[0], "title") || strcmp(token[1], "=")) {
				copy_utf8(strkey, strsave, 120);
				input_warn("line ignored (not of the form \"key = value\"; spaces are needed "
					"around \"=\") : %s", strkey);
			}
			continue;
		}

		strcpy(strkey, token[0]);
		const int nval = ntoken - 2;		// 値の個数
		NumLine = strsave;
		NumBad = 0;

		if      (nline == 0) {
			if (strcmp(strkey, PROGRAM)) {
				printf("*** not %s data\n", PROGRAM);
				return 1;
			}
			nline++;
		}
		else if (!strcmp(strkey, "title")) {
			char *peq = strchr(strsave, '=');
			if (peq != NULL) {
				// 前後の空白を落とす
				const char *p = peq + 1;
				while ((*p == ' ') || (*p == '\t')) p++;
				if (copy_utf8(Title, p, sizeof(Title))) {
					input_warn("title is too long and was cut to %d bytes", (int)strlen(Title));
				}
				size_t len = strlen(Title);
				while ((len > 0) && (strchr(" \t\n\r", Title[len - 1]) != NULL)) {
					Title[--len] = '\0';
				}
			}
		}
		else if (!strcmp(strkey, "xmesh") || !strcmp(strkey, "ymesh") || !strcmp(strkey, "zmesh")) {
			if ((nval < 3) || (nval % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int nreg = (nval - 1) / 2;
			double *pos = (double *)malloc((nreg + 1) * sizeof(double));
			int   *ndiv = (int *)malloc(nreg * sizeof(int));
			pos[0] = to_d(token[2]);
			for (int i = 0; i < nreg; i++) {
				ndiv[i] = to_i(token[(2 * i) + 3]);
				pos[i + 1] = to_d(token[(2 * i) + 4]);
				if ((ndiv[i] <= 0) || (pos[i + 1] <= pos[i])) {
					printf(errfmt2, strkey);
					free(pos);
					free(ndiv);
					return 1;
				}
			}
			if      (strkey[0] == 'x') { nxr = nreg; xr = pos; dxr = ndiv; }
			else if (strkey[0] == 'y') { nyr = nreg; yr = pos; dyr = ndiv; }
			else                       { nzr = nreg; zr = pos; dzr = ndiv; }
		}
		else if (!strcmp(strkey, "material")) {
			// material = <epsr> <sigma>
			// (.ofd 互換 : material = [type] <epsr> <esgm> <amur> <msgm> も受け付け、
			//  透磁率は準静的解析では使わないため無視する)
			double epsr = 1, sigma = 0;
			if      (nval == 2) {
				epsr  = to_d(token[2]);
				sigma = to_d(token[3]);
			}
			else if (nval == 4) {
				epsr  = to_d(token[2]);
				sigma = to_d(token[3]);
			}
			else if (nval == 5) {
				epsr  = to_d(token[3]);
				sigma = to_d(token[4]);
			}
			else {
				printf(errfmt3, strkey, NMaterial - 1);
				return 1;
			}
			if ((epsr <= 0) || (sigma < 0)) {
				printf(errfmt3, strkey, NMaterial - 1);
				return 1;
			}
			if (NMaterial % ARRAY_INC == 2) {
				Material = (material_t *)realloc(Material, (NMaterial + ARRAY_INC) * sizeof(material_t));
			}
			if (NMaterial >= UCHAR_MAX) {
				printf(errfmt1, strkey);
				return 1;
			}
			Material[NMaterial].epsr  = epsr;
			Material[NMaterial].sigma = sigma;
			Material[NMaterial].mur   = 1;
			Material[NMaterial].tand  = 0;
			Material[NMaterial].npole = 0;
			Material[NMaterial].einf  = 1;
			Material[NMaterial].be_kh = 0;
			Material[NMaterial].be_alpha = 2;
			Material[NMaterial].be_ke = 0;
			Material[NMaterial].be_d = 0;
			Material[NMaterial].tempco = 0;
			Material[NMaterial].epstempco = 0;
			Material[NMaterial].epstemp0 = 20;
			Material[NMaterial].mutempco = 0;
			Material[NMaterial].mutemp0 = 20;
			Material[NMaterial].bhtempco = 0;
			for (int d = 0; d < 4; d++) Material[NMaterial].ntemp[d] = 0;
			Material[NMaterial].bhtemp0 = 20;
			Material[NMaterial].temp0 = 20;
			Material[NMaterial].kth = 0;
			Material[NMaterial].cth = 0;
			Material[NMaterial].eps6_given = 0;
			Material[NMaterial].bhaniso = 0;
			Material[NMaterial].ja.on = 0;
			Material[NMaterial].ja.aniso = 0;
			Material[NMaterial].ja.axset = 0;
			Material[NMaterial].ja.hd = 0;
			for (int d = 0; d < 3; d++) Material[NMaterial].nbh[d] = 0;
			for (int d = 0; d < 6; d++) {
				Material[NMaterial].eps6[d] = 0;
				Material[NMaterial].mu6[d]  = 0;
			}
			NMaterial++;
		}
		else if (!strcmp(strkey, "geometry")) {
			// geometry = <material_id> <shape> <g0> ... <g5>
			if (nval < 8) {
				printf(errfmt3, strkey, NGeometry + 1);
				return 1;
			}
			if (NGeometry % ARRAY_INC == 0) {
				Geometry = (geometry_t *)realloc(Geometry, (NGeometry + ARRAY_INC) * sizeof(geometry_t));
			}
			Geometry[NGeometry].m     = to_i(token[2]);
			Geometry[NGeometry].shape = to_i(token[3]);
			if (!NumBad && !shape_ok(strkey, NGeometry + 1, Geometry[NGeometry].shape)) return 1;
			for (int n = 0; n < 6; n++) {
				Geometry[NGeometry].g[n] = to_d(token[4 + n]);
			}
			Geometry[NGeometry].g[6] = Geometry[NGeometry].g[7] = 0;
			NGeometry++;
		}
		else if (!strcmp(strkey, "conductor")) {
			// conductor = <id> <shape> <g0> ... <g5>   (id = 0 : 基準導体)
			if (nval < 8) {
				printf(errfmt3, strkey, NConductor + 1);
				return 1;
			}
			// id = -1 は「導体を取り消す」指定 (先に置いた導体をくり抜く)
			const int id = to_i(token[2]);
			if ((id < -1) || (id >= MAXPORT)) {
				printf(errfmt3, strkey, NConductor + 1);
				return 1;
			}
			if (NConductor % ARRAY_INC == 0) {
				Conductor = (conductor_t *)realloc(Conductor, (NConductor + ARRAY_INC) * sizeof(conductor_t));
			}
			Conductor[NConductor].id    = id;
			Conductor[NConductor].shape = to_i(token[3]);
			if (!NumBad && !shape_ok(strkey, NConductor + 1, Conductor[NConductor].shape)) return 1;
			for (int n = 0; n < 6; n++) {
				Conductor[NConductor].g[n] = to_d(token[4 + n]);
			}
			Conductor[NConductor].g[6] = Conductor[NConductor].g[7] = 0;
			if (id > NPort) NPort = id;
			NConductor++;
		}
		else if (!strcmp(strkey, "mur") || !strcmp(strkey, "tand")) {
			// mur  = <material_id> <mur>    : 比透磁率 (静磁場解析)
			// tand = <material_id> <tand>   : 誘電正接 (frequency 指定時の誘電損)
			if (nval < 2) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			const double val = to_d(token[3]);
			if ((mid < 0) || (mid >= NMaterial) || (val < 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (strkey[0] == 'm') {
				if (val <= 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				Material[mid].mur = val;
			}
			else {
				Material[mid].tand = val;
			}
		}
		else if (!strcmp(strkey, "debye") || !strcmp(strkey, "lorentz")
		      || !strcmp(strkey, "drude") || !strcmp(strkey, "colecole")
		      || !strcmp(strkey, "havriliak") || !strcmp(strkey, "coledavidson")) {
			// debye    = <material_id> <eps_inf> (<deps> <tau>)...
			// lorentz  = <material_id> <eps_inf> (<deps> <f0> <delta>)...
			// drude    = <material_id> <eps_inf> (<fp> <gamma>)...
			// colecole = <material_id> <eps_inf> (<deps> <tau> <alpha>)...
			//   εr(ω) = eps_inf + Σ Debye    Δε/(1+jωτ)
			//                   + Σ Lorentz  Δε ω0^2/(ω0^2-ω^2+jωδ)
			//                   - Σ Drude    ωp^2/(ω^2-jωΓ)          (ωp=2πfp, Γ=2πgamma)
			//                   + Σ ColeCole Δε/(1+(jωτ)^(1-α))
			//                   + Σ H-N      Δε/(1+(jωτ)^(1-α))^β
			// havriliak    = <material_id> <eps_inf> (<deps> <tau> <alpha> <beta>)...
			// coledavidson = <material_id> <eps_inf> (<deps> <tau> <beta>)...
			//   Cole-Davidson は H-N の α = 0 の場合なので同じ極として持つ
			// frequency の値で epsr (実部) と tand (= εr''/εr') に展開する。
			// 同じ材料に複数行書くと極が追加される (eps_inf は最後の指定が効く)。
			const int cd = !strcmp(strkey, "coledavidson");
			const int ptype = (!strcmp(strkey, "debye")     ? 1 :
			                   !strcmp(strkey, "lorentz")   ? 2 :
			                   !strcmp(strkey, "drude")     ? 3 :
			                   !strcmp(strkey, "colecole")  ? 4 : 5);
			const int nper = ((ptype == 1) ? 2 : (ptype == 3) ? 2
			                : (ptype == 5) ? (cd ? 3 : 4) : 3);
			if ((nval < 2 + nper) || (((nval - 2) % nper) != 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 2) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			material_t *mt = &Material[mid];
			const double einf = to_d(token[3]);
			if (einf <= 0) {
				printf(errfmt2, strkey);
				return 1;
			}
			mt->einf = einf;
			const int npair = (nval - 2) / nper;
			for (int q = 0; q < npair; q++) {
				if (mt->npole >= MAXPOLE) {
					printf(errfmt1, strkey);
					return 1;
				}
				const char **tk = (const char **)&token[4 + (q * nper)];
				pole_t *pl = &mt->pole[mt->npole];
				pl->type = ptype;
				pl->a = to_d(tk[0]);
				pl->b = to_d(tk[1]);
				pl->c = ((nper >= 3) ? to_d(tk[2]) : 0);
				pl->d = 1;
				if (ptype == 5) {
					// Cole-Davidson は α = 0 の H-N なので β を c から d に移す
					if (cd) { pl->d = pl->c; pl->c = 0; }
					else    { pl->d = to_d(tk[3]); }
					if ((pl->c < 0) || (pl->c >= 1)) {
						printf("*** %s : alpha must be 0 <= alpha < 1\n", strkey);
						return 1;
					}
					if ((pl->d <= 0) || (pl->d > 1)) {
						printf("*** %s : beta must be 0 < beta <= 1\n", strkey);
						return 1;
					}
				}
				if ((pl->a < 0) || (pl->b <= 0)) {
					printf(errfmt2, strkey);
					return 1;
				}
				if ((ptype == 2) && (pl->c < 0)) {			// Lorentz の減衰
					printf(errfmt2, strkey);
					return 1;
				}
				if ((ptype == 4) && ((pl->c < 0) || (pl->c >= 1))) {	// Cole-Cole の α
					printf("*** colecole : alpha must be 0 <= alpha < 1\n");
					return 1;
				}
				mt->npole++;
			}
		}
		else if (!strcmp(strkey, "anisoeps") || !strcmp(strkey, "anisomur")) {
			// anisoeps = <material_id> <exx> <eyy> <ezz> [<exy> <eyz> <ezx>]
			// anisomur = <material_id> <mxx> <myy> <mzz> [<mxy> <myz> <mzx>]
			//   3 値なら対角テンソル、6 値なら非対角を含む対称テンソル
			//   (主軸が格子軸と一致しない材料は回転させた 6 成分を与える)
			if ((nval != 4) && (nval != 7)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 0) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			double v[6] = {0, 0, 0, 0, 0, 0};
			for (int d = 0; d < nval - 1; d++) {
				v[d] = to_d(token[3 + d]);
			}
			if (!strcmp(strkey, "anisoeps")) Material[mid].eps6_given = 1;
			// 対角成分は正、テンソルは正定値であること
			if ((v[0] <= 0) || (v[1] <= 0) || (v[2] <= 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			double chk[6];
			if (tensor6_inverse(v, chk)) {
				printf("*** %s : the tensor is singular\n", strkey);
				return 1;
			}
			// 主座小行列式 (Sylvester)。並びは xx yy zz xy yz zx
			const double m2 = (v[0] * v[1]) - (v[3] * v[3]);
			const double m3 = (v[0] * ((v[1] * v[2]) - (v[4] * v[4])))
			                - (v[3] * ((v[3] * v[2]) - (v[4] * v[5])))
			                + (v[5] * ((v[3] * v[4]) - (v[1] * v[5])));
			if ((m2 <= 0) || (m3 <= 0)) {
				printf("*** %s : the tensor of material %d is not positive definite\n", strkey, mid);
				return 1;
			}
			double *dst = ((strkey[5] == 'e') ? Material[mid].eps6 : Material[mid].mu6);
			for (int d = 0; d < 6; d++) dst[d] = v[d];
		}
		else if (!strcmp(strkey, "bh")) {
			// bh = <material_id> <H [A/m]> <B [T]>            等方性 (|B| に対する曲線)
			// bh = <material_id> <X|Y|Z> <H [A/m]> <B [T]>    軸毎 (直交異方性)
			// B は狭義単調増加、B > 0。原点は書かない (B < B1 は初期透磁率で扱う)
			if (nval < 3) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 2) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			material_t *mt = &Material[mid];

			// 軸指定の有無を判定する (数字で始まらないトークンなら軸)
			int ax0 = 0, ax1 = 2, iv = 3;
			const int c0 = toupper((int)token[3][0]);
			if ((c0 == 'X') || (c0 == 'Y') || (c0 == 'Z')) {
				if (nval < 4) {
					printf(errfmt2, strkey);
					return 1;
				}
				ax0 = ax1 = ((c0 == 'X') ? 0 : (c0 == 'Y') ? 1 : 2);
				iv = 4;
				mt->bhaniso = 1;
			}

			const double hh = to_d(token[iv]);
			const double bb = to_d(token[iv + 1]);
			if ((hh <= 0) || (bb <= 0)) {
				printf("*** bh : H and B must be positive (origin is implicit)\n");
				return 1;
			}
			for (int ax = ax0; ax <= ax1; ax++) {
				const int nb = mt->nbh[ax];
				if (nb >= MAXBH) {
					printf(errfmt1, strkey);
					return 1;
				}
				if ((nb > 0) && ((bb <= mt->bh_b[ax][nb - 1]) || (hh <= mt->bh_h[ax][nb - 1]))) {
					printf("*** bh : H and B must increase monotonically (material %d)\n", mid);
					return 1;
				}
				mt->bh_h[ax][nb] = hh;
				mt->bh_b[ax][nb] = bb;
				mt->nbh[ax]++;
			}
		}
		else if (!strcmp(strkey, "direct")) {
			// direct = 0|1  : 直接解法 (sparse_ldl.c) を使う
			Direct = (to_i(token[2]) != 0);
		}
		else if (!strcmp(strkey, "multigrid")) {
			// multigrid = 0|1  : 反復解法の前処理に代数的マルチグリッド (amg.c) を使う
			Multigrid = (to_i(token[2]) != 0);
		}
		else if (!strcmp(strkey, "bertotti")) {
			// bertotti = <material_id> <kh> <alpha> <ke> [<d>]
			//   鉄損の損失分離 (Bertotti)。analysis = M と frequency と併用する
			//     P = kh f B^alpha + (pi^2 sigma d^2/6) f^2 B^2 + ke (f B)^1.5  [W/m^3]
			//   d は積層厚 [m]。省略 (または 0) なら古典渦電流項を評価しない
			if (nval < 4) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 0) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			material_t *mt = &Material[mid];
			mt->be_kh    = to_d(token[3]);
			mt->be_alpha = to_d(token[4]);
			mt->be_ke    = to_d(token[5]);
			mt->be_d     = ((nval >= 5) ? to_d(token[6]) : 0);
			if ((mt->be_kh < 0) || (mt->be_ke < 0) || (mt->be_d < 0) || (mt->be_alpha <= 0)) {
				printf("*** bertotti : kh, ke, d must be >= 0 and alpha > 0 (material %d)\n", mid);
				return 1;
			}
		}
		else if (!strcmp(strkey, "mesh")) {
			// mesh = <file.msh>  : 非構造格子 (Gmsh ASCII 2.2) を読む
			if (strlen(token[2]) >= sizeof(MeshFile)) {
				printf("*** mesh : the file name is too long (more than %d characters)\n",
					(int)sizeof(MeshFile) - 1);
				return 1;
			}
			strcpy(MeshFile, token[2]);
			MeshMode = 1;
		}
		else if (!strcmp(strkey, "region")) {
			// region = <physical_tag> <material_id>  : 体積の物理タグ -> 材料
			if ((nval < 2) || (NRegion >= MAXTAGMAP)) {
				printf(errfmt2, strkey);
				return 1;
			}
			RegionTag[NRegion] = to_i(token[2]);
			RegionMat[NRegion] = to_i(token[3]);
			NRegion++;
		}
		else if (!strcmp(strkey, "electrode")) {
			// electrode = <physical_tag> <conductor_id>  : 面の物理タグ -> 電極
			if ((nval < 2) || (NElectrode >= MAXTAGMAP)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int cid = to_i(token[3]);
			if ((cid < 0) || (cid >= MAXPORT)) {
				printf(errfmt2, strkey);
				return 1;
			}
			ElecTag[NElectrode] = to_i(token[2]);
			ElecCond[NElectrode] = cid;
			if (cid > NPort) NPort = cid;
			NElectrode++;
		}
		else if (!strcmp(strkey, "temperature")) {
			// temperature = <T [degC]>  : 動作温度。tempco / conductortempco と併用する
			if (nval < 1) {
				printf(errfmt2, strkey);
				return 1;
			}
			Temperature = to_d(token[2]);
		}
		else if (!strcmp(strkey, "tempco")) {
			// tempco = <material_id> <alpha> [<T0>]
			//   σ(T) = σ0 / (1 + α (T - T0))  (金属の標準的な抵抗率モデル)
			//   例 : 銅 α = 3.93e-3 [1/K], T0 = 20 [degC]
			if ((nval < 2) || (nval > 3)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 0) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			Material[mid].tempco = to_d(token[3]);
			if (nval == 3) Material[mid].temp0 = to_d(token[4]);
		}
		else if (!strcmp(strkey, "epstempco") || !strcmp(strkey, "mutempco")
		      || !strcmp(strkey, "bhtempco")) {
			// epstempco / mutempco / bhtempco = <material_id> <alpha> [<T0>]
			//   εr(T)   = εr0 (1 + α (T - T0))
			//   μr(T)   = μr0 (1 + α (T - T0))
			//   B(H; T) = B0(H) (1 + α (T - T0))   (飽和磁束密度の温度低下)
			// α はデータシートの温度係数 [1/K] (ppm/K なら 1e-6 倍して書く)
			if (nval < 2) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 0) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const double al = to_d(token[3]);
			const double t0 = ((nval >= 3) ? to_d(token[4]) : 20);
			if      (strkey[0] == 'e') { Material[mid].epstempco = al; Material[mid].epstemp0 = t0; }
			else if (strkey[0] == 'm') { Material[mid].mutempco  = al; Material[mid].mutemp0  = t0; }
			else                       { Material[mid].bhtempco  = al; Material[mid].bhtemp0  = t0; }
		}
		else if (!strcmp(strkey, "epstemptable") || !strcmp(strkey, "mutemptable")
		      || !strcmp(strkey, "bhtemptable") || !strcmp(strkey, "tempcotable")) {
			// epstemptable / mutemptable / bhtemptable = <material_id> <T1> <f1> <T2> <f2> ...
			//   εr / μr / B-H 曲線に掛ける倍率 f(T) を (温度, 倍率) の折れ線で与える
			//   (範囲の外は端の値)。1 次係数 (*tempco) の代わりに使い、キュリー点
			//   近傍の非線形な落ち込みを書く (例 : Tc を越えたら μr -> 1)
			// tempcotable = <material_id> <T1> <f1> ...  : 抵抗率の倍率 ρ(T)/ρ0 の折れ線
			//   (σ(T) = σ0 / f(T)、tempco の 1 + α(T - T0) の代わり)
			const int kind = ((strkey[0] == 'e') ? 0 : (strkey[0] == 'm') ? 1
				: (strkey[0] == 'b') ? 2 : 3);
			if ((nval < 3) || ((nval % 2) == 0) || (((nval - 1) / 2) > MAXTEMPTAB)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 0) || (mid >= NMaterial) || (Material[mid].ntemp[kind] > 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			material_t *mt = &Material[mid];
			const int nt = (nval - 1) / 2;
			for (int k = 0; k < nt; k++) {
				mt->tempT[kind][k] = to_d(token[3 + (2 * k)]);
				mt->tempF[kind][k] = to_d(token[4 + (2 * k)]);
				// 温度は狭義単調増加、倍率は正 (0 以下は εr / μr / B が破綻する)
				if ((mt->tempF[kind][k] <= 0)
				 || ((k > 0) && (mt->tempT[kind][k] <= mt->tempT[kind][k - 1]))) {
					printf(errfmt2, strkey);
					return 1;
				}
			}
			mt->ntemp[kind] = nt;
		}
		else if (!strcmp(strkey, "conductortempco")) {
			// conductortempco = <conductor_id> <alpha> [<T0>]
			//   conductorsigma で与えた導体の σ に同じモデルを適用する
			//   (Rs と analysis = F が使う CondSigma[] は Material[].sigma とは別系統)
			if ((nval < 2) || (nval > 3)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int cid = to_i(token[2]);
			if ((cid < 0) || (cid >= MAXPORT)) {
				printf(errfmt2, strkey);
				return 1;
			}
			CondTempco[cid] = to_d(token[3]);
			if (nval == 3) CondTemp0[cid] = to_d(token[4]);
		}
		else if (!strcmp(strkey, "conductortempcotable")) {
			// conductortempcotable = <conductor_id> <T1> <f1> <T2> <f2> ...
			//   conductortempco の代わりに抵抗率の倍率 ρ(T)/ρ0 = f(T) を折れ線で与える
			//   (CondSigma = σ0 / f、範囲の外は端の値)
			if ((nval < 3) || ((nval % 2) == 0) || (((nval - 1) / 2) > MAXTEMPTAB)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int cid = to_i(token[2]);
			if ((cid < 0) || (cid >= MAXPORT) || (CondNTemp[cid] > 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int nt = (nval - 1) / 2;
			for (int k = 0; k < nt; k++) {
				CondTempT[cid][k] = to_d(token[3 + (2 * k)]);
				CondTempF[cid][k] = to_d(token[4 + (2 * k)]);
				if ((CondTempF[cid][k] <= 0) || ((k > 0) && (CondTempT[cid][k] <= CondTempT[cid][k - 1]))) {
					printf(errfmt2, strkey);
					return 1;
				}
			}
			CondNTemp[cid] = nt;
		}
		else if (!strcmp(strkey, "kthermal")) {
			// kthermal = <material_id> <k [W/(m K)]>  : 熱伝導率 (熱連成 thermal で使う)
			//   material 行より後に書くこと (材料番号を参照するため)
			if (nval != 2) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			const double k = to_d(token[3]);
			if ((mid < 0) || (mid >= NMaterial) || (k < 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			Material[mid].kth = k;
		}
		else if (!strcmp(strkey, "heatcap")) {
			// heatcap = <material_id> <ρc [J/(m^3 K)]>  : 体積熱容量 (密度 x 比熱)
			//   熱連成の過渡解析 (transient) で使う。material 行より後に書くこと
			if (nval != 2) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			const double c = to_d(token[3]);
			if ((mid < 0) || (mid >= NMaterial) || (c < 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			Material[mid].cth = c;
		}
		else if (!strcmp(strkey, "transient")) {
			// transient = <t_end [s]> <nstep> [<theta>]  : 熱連成を過渡解析にする
			//   t = 0 で電流 I を入れ、温度 temperature (一様) から θ 法で
			//   時間発展させる。θ = 1 (既定) は後退 Euler、0.5 は Crank-Nicolson。
			//   θ < 0.5 は条件付き安定なので受け付けない
			if ((nval < 2) || (nval > 3)) {
				printf(errfmt2, strkey);
				return 1;
			}
			TransientOn = 1;
			TransientTime = to_d(token[2]);
			TransientSteps = to_i(token[3]);
			if (nval >= 3) TransientTheta = to_d(token[4]);
			if ((TransientTime <= 0) || (TransientSteps < 1)
			 || (TransientTheta < 0.5) || (TransientTheta > 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "waveform")) {
			// waveform = <t0> <f0> <t1> <f1> ...  : 過渡解析の電流 I(t) = I x f(t)
			//   f は (t, f) の折れ線 (範囲の外は端の値)。時刻は単調非減少で、同じ時刻を
			//   2 回書くと段差になる (その時刻ちょうどではあとの値)。省略時は f = 1
			if ((nval < 2) || (nval % 2) || (WaveN > 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			WaveN = nval / 2;
			WaveT = (double *)malloc((size_t)WaveN * sizeof(double));
			WaveF = (double *)malloc((size_t)WaveN * sizeof(double));
			for (int k = 0; k < WaveN; k++) {
				WaveT[k] = to_d(token[2 + (2 * k)]);
				WaveF[k] = to_d(token[3 + (2 * k)]);
				if ((k > 0) && (WaveT[k] < WaveT[k - 1])) {
					printf(errfmt2, strkey);
					return 1;
				}
			}
		}
		else if (!strcmp(strkey, "heatsink")) {
			// heatsink = <conductor_id> <T [degC]>  : その導体の節点の温度を固定する
			//   熱の逃げ場。少なくとも 1 つ要る (無いと発熱の行き場が無く定常解が無い)
			if (nval != 2) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int cid = to_i(token[2]);
			if ((cid < 0) || (cid >= MAXPORT)) {
				printf(errfmt2, strkey);
				return 1;
			}
			HeatSinkOn[cid] = 1;
			HeatSinkT[cid] = to_d(token[3]);
		}
		else if (!strcmp(strkey, "convection") || !strcmp(strkey, "radiation")) {
			// convection = <h [W/(m^2 K)]> <T_amb [degC]> [<x1> <x2> <y1> <y2> <z1> <z2>]
			//   表面からの対流 -k dT/dn = h (T - T_amb) (熱連成)
			// radiation  = <ε> <T_amb [degC]> [<x1> <x2> <y1> <y2> <z1> <z2>]
			//   表面からの輻射 -k dT/dn = ε σ_SB (T^4 - T_amb^4) (絶対温度)。周囲は
			//   温度 T_amb の黒体の壁とみなす (面どうしの相互放射は扱わない)
			// どちらも熱を通す領域の露出面 (隣が熱を通さないセルか格子の外) に課し、
			// 電極の面は端子に接しているので除く。何行でも書け、直方体を付けると
			// 中心がその中にある面だけに効く。面は**あとに書いた行ほど優先**する
			// (直方体なしの行で既定を決め、あとの行で一部を上書きする)
			const int rad = !strcmp(strkey, "radiation");
			surfbc_t *bc = (rad ? &RadBC[NRad] : &ConvBC[NConv]);
			if (((nval != 2) && (nval != 8)) || ((rad ? NRad : NConv) >= MAXSURF)) {
				printf(errfmt2, strkey);
				return 1;
			}
			bc->c = to_d(token[2]);
			bc->t = to_d(token[3]);
			bc->box = (nval == 8);
			for (int d = 0; d < 6; d++) bc->g[d] = (bc->box ? to_d(token[4 + d]) : 0);
			int bad = (bc->c < 0) || (rad && ((bc->c > 1) || (bc->t <= -KELVIN)));
			for (int d = 0; bc->box && (d < 3); d++) {
				if (bc->g[2 * d] > bc->g[(2 * d) + 1]) bad = 1;
			}
			if (bad) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (rad) {
				if (bc->c > RadEps) RadEps = bc->c;
				NRad++;
			}
			else {
				if (bc->c > ConvH) ConvH = bc->c;
				NConv++;
			}
		}
		else if (!strcmp(strkey, "convectiontemptable") || !strcmp(strkey, "radiationtemptable")) {
			// convectiontemptable = <T1> <f1> <T2> <f2> ...
			// radiationtemptable = <T1> <f1> ...  : 輻射の ε(T) = ε f(T) (同じ折れ線、ε f ≤ 1)
			//   対流の h を面の温度 T の関数にする : h(T) = h f(T) (すべての convection 行に
			//   掛かる、折れ線で範囲の外は端の値)。自然対流 h ∝ (T - T_a)^(1/4) などを書く。
			//   対流が非線形になるので輻射と同じく Picard の各回で Newton 線形化する
			const int isrd = (strkey[0] == 'r');
			int *tn = (isrd ? &RadTabN : &ConvTabN);
			double *tt = (isrd ? RadTabT : ConvTabT);
			double *tf = (isrd ? RadTabF : ConvTabF);
			if ((nval < 2) || ((nval % 2) != 0) || ((nval / 2) > MAXTEMPTAB) || (*tn > 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int nt = nval / 2;
			for (int k = 0; k < nt; k++) {
				tt[k] = to_d(token[2 + (2 * k)]);
				tf[k] = to_d(token[3 + (2 * k)]);
				// 温度は狭義単調増加、倍率は 0 以上 (自然対流は T = T_a で h = 0)
				if ((tf[k] < 0) || ((k > 0) && (tt[k] <= tt[k - 1]))) {
					printf(errfmt2, strkey);
					return 1;
				}
			}
			*tn = nt;
		}
		else if (!strcmp(strkey, "convectionprofile") || !strcmp(strkey, "radiationprofile")) {
			// convectionprofile = <x|y|z> <p1> <f1> <p2> <f2> ...
			// radiationprofile  = <x|y|z> <p1> <f1> ...
			//   h (ε) を位置の連続関数にする : h(r) = h f(r の軸成分) (すべての行に掛かる、折れ線で
			//   範囲の外は端の値)。面の中心で引く (直方体で面を選ぶのと同じ点)。高さで変わる自然対流など
			const int k = ((strkey[0] == 'r') ? 1 : 0);
			const char ax = token[2][0];
			if ((nval < 3) || (((nval - 1) % 2) != 0) || (((nval - 1) / 2) > MAXTEMPTAB) || (ProfN[k] > 0)
			 || (token[2][1] != '\0') || ((ax != 'x') && (ax != 'y') && (ax != 'z'))) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int np = (nval - 1) / 2;
			for (int i = 0; i < np; i++) {
				ProfX[k][i] = to_d(token[3 + (2 * i)]);
				ProfF[k][i] = to_d(token[4 + (2 * i)]);
				// 位置は狭義単調増加、倍率は 0 以上
				if ((ProfF[k][i] < 0) || ((i > 0) && (ProfX[k][i] <= ProfX[k][i - 1]))) {
					printf(errfmt2, strkey);
					return 1;
				}
			}
			ProfAxis[k] = ax - 'x';
			ProfN[k] = np;
		}
		else if (!strcmp(strkey, "mpisolve")) {
			// mpisolve = 0 | 1 : 1 で mpirun の rank に行列ベクトル積を行ブロックで分ける (掃引の点の
			//   分散の代わり。出力は直列とバイト一致)。WITH_MPI=OFF のビルドでは黙って直列に落ちず入力エラー
			// mpisolve = 2 : さらに行列そのものを行ブロックで分散する (各 rank は自分の行だけを組み立てて持つ。
			//   構造格子の C / L / R だけ。出力は同じくバイト一致)
			if ((nval != 1) || (to_i(token[2]) < 0) || (to_i(token[2]) > 2)) {
				printf(errfmt2, strkey);
				return 1;
			}
			MpiSolve = to_i(token[2]);
			if (MpiSolve && !mpi_enabled()) {
				printf("%s\n", "*** mpisolve = 1 / 2 needs a build with -DWITH_MPI=ON (this binary was built without MPI)");
				return 1;
			}
		}
		else if (!strcmp(strkey, "convectionexpr") || !strcmp(strkey, "radiationexpr")) {
			// convectionexpr = <式 f(x, y, z)>   (radiationexpr も同じ)
			//   h (ε) に面の中心での f を掛ける (convectionprofile と併用すれば両方の積)。式は + - * / ^、
			//   括弧、x y z [m]、pi、sin cos tan exp log sqrt abs tanh step min max pow (sol/expr.c)
			const int k = ((strkey[0] == 'r') ? 1 : 0);
			char buf[EXPR_MAXLEN];
			size_t len = 0;
			buf[0] = '\0';
			for (int i = 2; i < ntoken; i++) {
				const size_t l = strlen(token[i]);
				if ((len + l + 2) >= sizeof(buf)) {
					len = sizeof(buf);
					break;
				}
				if (i > 2) buf[len++] = ' ';
				memcpy(&buf[len], token[i], l);
				len += l;
				buf[len] = '\0';
			}
			if ((nval < 1) || ExprOn[k] || (len >= sizeof(buf)) || expr_compile(buf, &ExprF[k])) {
				printf("*** invalid %s (syntax error, unknown name or given twice) : %s\n", strkey,
					((len < sizeof(buf)) ? buf : "(too long)"));
				return 1;
			}
			strcpy(ExprStr[k], buf);
			ExprOn[k] = 1;
			ExprT[k] = expr_uses_t(&ExprF[k]);
		}
		else if (!strcmp(strkey, "radiationexchange")) {
			// radiationexchange = 1 : 輻射を課した露出面どうしの相互放射 (灰色・拡散、形態係数は
			//   閉形式、遮蔽は面の中心どうしの線分で判定)。0 なら各面は周囲 (T_r) とだけ交換する
			if ((nval != 1) || ((to_i(token[2]) != 0) && (to_i(token[2]) != 1))) {
				printf(errfmt2, strkey);
				return 1;
			}
			RadExchange = to_i(token[2]);
		}
		else if (!strcmp(strkey, "thermal")) {
			// thermal = <I [A]> [<maxiter> [<tol>]]  : 電気-熱連成 (定常、analysis = R)
			//   ポートに電流 I を流したときの Joule 発熱で温度分布を解き、
			//   σ(T) = σ0/(1 + α(T - T0)) (tempco) を要素ごとに更新して R が
			//   収束するまで繰り返す
			if ((nval < 1) || (nval > 3)) {
				printf(errfmt2, strkey);
				return 1;
			}
			ThermalOn = 1;
			ThermalCurrent = to_d(token[2]);
			if (nval >= 2) ThermalMaxIter = to_i(token[3]);
			if (nval >= 3) ThermalTol = to_d(token[4]);
			if ((ThermalCurrent <= 0) || (ThermalMaxIter < 1) || (ThermalTol <= 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "frequencysweep")) {
			// frequencysweep = <f1> <f2> ...        : 周波数を明示列挙
			//                = log <fmin> <fmax> <n> : 対数等分 n 点
			//                = lin <fmin> <fmax> <n> : 線形等分 n 点
			//   各点で分散材料を展開し直して解き直し、ofe_sweep.csv に 1 行ずつ出す
			if (nval < 1) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int islog = !strcmp(token[2], "log");
			if (islog || !strcmp(token[2], "lin")) {
				if (nval != 4) {
					printf(errfmt2, strkey);
					return 1;
				}
				const double f0 = to_d(token[3]), f1 = to_d(token[4]);
				const int nf = to_i(token[5]);
				if ((f0 <= 0) || (f1 < f0) || (nf < 1) || (nf > MAXSWEEP)) {
					printf(errfmt2, strkey);
					return 1;
				}
				for (int q = 0; q < nf; q++) {
					const double t = ((nf > 1) ? ((double)q / (nf - 1)) : 0);
					FreqSweep[q] = (islog ? (f0 * pow(f1 / f0, t)) : (f0 + ((f1 - f0) * t)));
				}
				NFreqSweep = nf;
			}
			else {
				if (nval > MAXSWEEP) {
					printf(errfmt1, strkey);
					return 1;
				}
				for (int q = 0; q < nval; q++) {
					FreqSweep[q] = to_d(token[2 + q]);
					if (FreqSweep[q] <= 0) {
						printf(errfmt2, strkey);
						return 1;
					}
				}
				NFreqSweep = nval;
			}
			Freq = FreqSweep[0];
		}
		else if (!strcmp(strkey, "fieldout")) {
			// fieldout = 0|1  : 解いた場を ofe_field.vtk (VTK legacy ASCII) に書く
			//   節点スカラー (φ / Az) と、そこから作った要素ベクトル (E / B)、
			//   要素の材料番号・導体番号を出す。既定 0 で従来と完全に一致する
			if (nval < 1) {
				printf(errfmt2, strkey);
				return 1;
			}
			FieldOut = (to_i(token[2]) != 0);
		}
		else if (!strcmp(strkey, "hdf5")) {
			// hdf5 = 0|1  : 掃引・履歴の系列を ofe_series.h5 に書く
			//   周波数掃引の R/L/C/G、電流掃引 (J-A) の履歴、各点の場を
			//   1 つの自己記述的なファイルにまとめる (表示側で使う)。
			//   既定 0 で従来と完全に一致する。HDF5 は任意依存なので、
			//   -DWITH_HDF5=ON でビルドしていなければ下で入力エラーにする
			if (nval < 1) {
				printf(errfmt2, strkey);
				return 1;
			}
			Hdf5Out = (to_i(token[2]) != 0);
		}
		else if (!strcmp(strkey, "awall")) {
			// awall = <physical_tag>  : その面で A の接線成分を 0 に固定する
			//   B・n = 0 (磁束が面を貫かない) 対称面 / 磁気遮蔽。analysis = A で使う。
			//   省略すると外部境界はすべて自然境界条件 (磁気壁 n×(ν∇×A) = 0) になる
			if ((nval < 1) || (NAWall >= MAXTAGMAP)) {
				printf(errfmt2, strkey);
				return 1;
			}
			AWallTag[NAWall] = to_i(token[2]);
			NAWall++;
		}
		else if (!strcmp(strkey, "gauge")) {
			// gauge = 0|1  : 3 次元渦電流 (analysis = A) のゲージ固定 (tree-cotree)
			//   R(f)/L(f) はゲージ不変なので既定 (0) のままでも結果は変わらない
			//   (7 桁一致を確認済み)。1 にすると A と φ 自体が物理的に意味のある値に
			//   なる代わりに、条件数が悪化して反復回数が約 6 倍になる
			if (nval < 1) {
				printf(errfmt2, strkey);
				return 1;
			}
			GaugeTree = (to_i(token[2]) != 0);
		}
		else if (!strcmp(strkey, "ja")) {
			// ja = <material_id> <Ms> <a> <alpha> <k> <c>
			//   Jiles-Atherton ヒステリシスモデル。currentsweep と併用する
			if (nval < 6) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			if ((mid < 2) || (mid >= NMaterial)) {
				printf(errfmt2, strkey);
				return 1;
			}
			ja_t *ja = &Material[mid].ja;
			ja->ms    = to_d(token[3]);
			ja->a     = to_d(token[4]);
			ja->alpha = to_d(token[5]);
			ja->k     = to_d(token[6]);
			ja->c     = to_d(token[7]);
			if ((ja->ms <= 0) || (ja->a <= 0) || (ja->k <= 0)
			 || (ja->alpha < 0) || (ja->c < 0) || (ja->c >= 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
			ja->on = 1;
		}
		else if (!strcmp(strkey, "jaaxis")) {
			// jaaxis = <material_id> <x|y|z> <Ms> <a> <alpha> <k> <c>
			//   異方性の J-A : その軸の成分のパラメータ (指定しない軸は ja の行の値)。ベクトル J-A 専用
			if (nval < 7) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int mid = to_i(token[2]);
			const char ax = (char)tolower((int)token[3][0]);
			const int d = ((ax == 'x') ? 0 : (ax == 'y') ? 1 : (ax == 'z') ? 2 : -1);
			if ((mid < 2) || (mid >= NMaterial) || (d < 0) || (token[3][1] != '\0')) {
				printf(errfmt2, strkey);
				return 1;
			}
			ja_t *ja = &Material[mid].ja;
			for (int q = 0; q < 5; q++) ja->axp[d][q] = to_d(token[4 + q]);
			const double *pa = ja->axp[d];
			if ((pa[0] <= 0) || (pa[1] <= 0) || (pa[3] <= 0) || (pa[2] < 0) || (pa[4] < 0) || (pa[4] >= 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
			ja->axset |= (1 << d);
		}
		else if (!strcmp(strkey, "currentsweep")) {
			// currentsweep = <I1> <I2> ...  : 履歴に沿って順に解く
			if (nval < 1) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (nval > MAXSWEEP) {
				printf(errfmt1, strkey);
				return 1;
			}
			NSweep = nval;
			for (int q = 0; q < nval; q++) {
				Sweep[q] = to_d(token[2 + q]);
			}
		}
		else if (!strcmp(strkey, "currentsweep2")) {
			// currentsweep2 = <I1> <I2> ...  : 2 番目のポートの電流 (currentsweep と同じ点数)。
			//   2 つのポートの電流の位相をずらすと回転磁界になる (javector と使う)
			if ((nval < 1) || (nval > MAXSWEEP)) {
				printf(errfmt2, strkey);
				return 1;
			}
			NSweep2 = nval;
			for (int q = 0; q < nval; q++) Sweep2[q] = to_d(token[2 + q]);
		}
		else if (!strcmp(strkey, "javector")) {
			// javector = 0 | 1 : 1 でベクトル J-A (等方性、断面 2 次元の面内 2 成分)
			if ((nval != 1) || ((to_i(token[2]) != 0) && (to_i(token[2]) != 1))) {
				printf(errfmt2, strkey);
				return 1;
			}
			JaVector = to_i(token[2]);
		}
		else if (!strcmp(strkey, "japrobe")) {
			// japrobe = <x> <y> <z> : その点に近い Gauss 点の H, B (面内のベクトル) を掃引の各点でログに出す
			if (nval != 3) {
				printf(errfmt2, strkey);
				return 1;
			}
			for (int q = 0; q < 3; q++) JaProbe[q] = to_d(token[2 + q]);
			JaProbeOn = 1;
		}
		else if (!strcmp(strkey, "jasub")) {
			// jasub = <n>  : 1 ステップあたりの J-A 部分積分数
			JaSub = to_i(token[2]);
			if (JaSub < 1) JaSub = 1;
		}
		else if (!strcmp(strkey, "nlsolver")) {
			// nlsolver = <maxiter> <tol> <relax>  : 非線形 (B-H) 反復の設定
			if (nval < 3) {
				printf(errfmt2, strkey);
				return 1;
			}
			NlMaxiter = to_i(token[2]);
			NlTol     = to_d(token[3]);
			NlRelax   = to_d(token[4]);
			if (NlMaxiter < 1) NlMaxiter = 1;
			if (NlTol <= 0) NlTol = 1e-5;
			if ((NlRelax <= 0) || (NlRelax > 1)) NlRelax = 1.0;
		}
		else if (!strcmp(strkey, "conductorsigma")) {
			// conductorsigma = <conductor_id> <sigma>  : 導体の DC 直列抵抗の計算に使う
			if (nval < 2) {
				printf(errfmt2, strkey);
				return 1;
			}
			const int cid = to_i(token[2]);
			const double val = to_d(token[3]);
			if ((cid < 0) || (cid >= MAXPORT) || (val <= 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			CondSigma[cid] = val;
		}
		else if (!strcmp(strkey, "frequency")) {
			// frequency = <f [Hz]>  : tanδ による並列コンダクタンスの計算に使う
			Freq = to_d(token[2]);
			if (Freq < 0) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "current")) {
			// current = <I [A]>  : 静磁場解析の励振電流
			Curr = to_d(token[2]);
			if (Curr == 0) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "analysis")) {
			// analysis = C L R (部分集合)
			Analysis = 0;
			for (int n = 0; n < nval; n++) {
				// **1 トークン 1 文字**。"CL" と続けて書くと先頭の C だけが
				// 読まれて L が黙って落ちる (実際に踏んだ) ので弾く
				if (token[2 + n][1] != '\0') {
					printf("*** analysis : write the letters separated by spaces "
						"(\"C L\", not \"%s\")\n", token[2 + n]);
					return 1;
				}
				const int c = toupper((int)token[2 + n][0]);
				if      (c == 'C') Analysis |= ANALYSIS_C;
				else if (c == 'L') Analysis |= ANALYSIS_L;
				else if (c == 'R') Analysis |= ANALYSIS_R;
				else if (c == 'M') Analysis |= ANALYSIS_M;
				else if (c == 'F') Analysis |= ANALYSIS_F;
				else if (c == 'E') Analysis |= ANALYSIS_E;
				else if (c == 'A') Analysis |= ANALYSIS_A;
				else if (c == 'P') Analysis |= ANALYSIS_P;
				else {
					printf(errfmt2, strkey);
					return 1;
				}
			}
			// L は真空静電界を使うので C の求解と同じ道具立てが要る
			if (Analysis == 0) Analysis = ANALYSIS_C;
		}
		else if (!strcmp(strkey, "tline")) {
			const int c = toupper((int)token[2][0]);
			if ((c != 'X') && (c != 'Y') && (c != 'Z')) {
				printf(errfmt2, strkey);
				return 1;
			}
			Tline = (char)c;
		}
		else if (!strcmp(strkey, "linelength")) {
			// 等価回路 (ofe_post) を作るときの線路長 [m]。省略時は解析領域長
			LineLength = to_d(token[2]);
			if (LineLength <= 0) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "voltage")) {
			Volt = to_d(token[2]);
			if (Volt == 0) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "nsection")) {
			NSection = to_i(token[2]);
			if (NSection < 1) NSection = 1;
		}
		else if (!strcmp(strkey, "solver")) {
			if (nval < 3) {
				printf(errfmt2, strkey);
				return 1;
			}
			Solver.maxiter = to_i(token[2]);
			Solver.nout    = to_i(token[3]);
			Solver.converg = to_d(token[4]);
			if (Solver.maxiter < 1) Solver.maxiter = 1;
			if (Solver.nout    < 1) Solver.nout = 1;
			if (Solver.converg <= 0) Solver.converg = 1e-9;
		}
		else {
			// 未知のキーは無視する (.ofd やポスト処理用キーの共存を許す) が、綴り違いに気づけるよう知らせる
			copy_utf8(strsave, strkey, 80);
			input_warn("unknown key ignored : %s", strsave);
		}
		if (NumBad) return 1;		// 数値の誤り (メッセージは num_error() が出した)
	}

	// 異方性の J-A : 指定しない軸を ja の行の値で埋める (温度補正の Ms の倍率より前に)
	for (int m = 0; m < NMaterial; m++) {
		ja_t *ja = &Material[m].ja;
		if (!ja->axset) continue;
		if (!ja->on) {
			printf("*** jaaxis : material %d has no ja line (give the Jiles-Atherton parameters with ja first)\n", m);
			return 1;
		}
		for (int d = 0; d < 3; d++) {
			if (ja->axset & (1 << d)) continue;
			ja->axp[d][0] = ja->ms; ja->axp[d][1] = ja->a; ja->axp[d][2] = ja->alpha;
			ja->axp[d][3] = ja->k; ja->axp[d][4] = ja->c;
		}
		ja->aniso = 1;
	}
	// anisoeps は周波数に依らないテンソルで εr を置き換えるので、分散の極が黙って消える (R では tanδ だけが
	// 残って食い違う)。行の順はどちらが先でもよいので読み終えてから見る
	for (int m = 0; m < NMaterial; m++) {
		if (Material[m].eps6_given && (Material[m].npole > 0)) {
			printf("*** material %d cannot have both anisoeps and a dispersion model "
				"(debye / lorentz / drude / colecole / havriliak / coledavidson)\n", m);
			return 1;
		}
	}
	// 分散材料の展開と異方性の埋め (周波数掃引では material_freq を呼び直す)
	// 導電率の温度補正 σ(T) = σ0/(1 + α(T-T0))。
	// σ の読み出し箇所は Material[].sigma (R / A / E) と CondSigma[] (Rs / F) の
	// 2 系統あるので、**ここで一度だけ**両方に掛ける。こうすれば下流を触らずに済み、
	// 補正し忘れる箇所が原理的に出ない。α = 0 (既定) なら何も変わらない。
	for (int m = 0; m < NMaterial; m++) {
		material_t *mt = &Material[m];
		if ((mt->tempco == 0) && (mt->ntemp[3] < 1)) continue;
		const double den = temp_factor(mt, 3);
		if (den <= 0) {
			printf("*** tempco : material %d has a non-positive resistivity factor "
				"(1 + alpha (T - T0) = %.4e) at T = %.4e degC\n", m, den, Temperature);
			return 1;
		}
		mt->sigma /= den;
	}
	// B-H 曲線の温度依存は σ と同じく**入力解釈で一度だけ**掛ける
	// (曲線は再計算されないので累積の心配が無い)。εr / μr は material_freq() が
	// 上書きするのでここでは掛けられず、読み出し時 (material_coef_pub) に掛ける
	for (int m = 0; m < NMaterial; m++) {
		material_t *mt = &Material[m];
		if ((mt->bhtempco == 0) && (mt->ntemp[2] < 1)) continue;
		const double fac = temp_factor(mt, 2);
		if (fac <= 0) {
			printf("*** bhtempco : material %d has a non-positive factor "
				"(1 + alpha (T - T0) = %.4e) at T = %.4e degC\n", m, fac, Temperature);
			return 1;
		}
		for (int d = 0; d < 3; d++) {
			for (int i = 0; i < mt->nbh[d]; i++) mt->bh_b[d][i] *= fac;
		}
		if (mt->ja.on) mt->ja.ms *= fac;		// 飽和磁化も同じ割合で動く
		if (mt->ja.aniso) {
			for (int d = 0; d < 3; d++) mt->ja.axp[d][0] *= fac;
		}
	}
	// εr / μr の係数はここでは掛けないが、符号が破綻していないかは見ておく
	for (int m = 0; m < NMaterial; m++) {
		const material_t *mt = &Material[m];
		const double fe = temp_factor(mt, 0);
		const double fm = temp_factor(mt, 1);
		// 1 次係数と表の両方は、どちらを使うかが曖昧なので受け付けない
		static const char *tname[4] = {"epstempco and epstemptable",
			"mutempco and mutemptable", "bhtempco and bhtemptable", "tempco and tempcotable"};
		const double tco[4] = {mt->epstempco, mt->mutempco, mt->bhtempco, mt->tempco};
		for (int d = 0; d < 4; d++) {
			if ((mt->ntemp[d] > 0) && (tco[d] != 0)) {
				printf("*** material %d has both %s; give only one\n", m, tname[d]);
				return 1;
			}
		}
		if ((mt->epstempco != 0) && (fe <= 0)) {
			printf("*** epstempco : material %d has a non-positive factor (%.4e) "
				"at T = %.4e degC\n", m, fe, Temperature);
			return 1;
		}
		if ((mt->mutempco != 0) && (fm <= 0)) {
			printf("*** mutempco : material %d has a non-positive factor (%.4e) "
				"at T = %.4e degC\n", m, fm, Temperature);
			return 1;
		}
	}
	for (int p = 0; p < MAXPORT; p++) {
		if ((CondTempco[p] == 0) && (CondNTemp[p] < 1)) continue;
		if ((CondTempco[p] != 0) && (CondNTemp[p] > 0)) {
			printf("*** conductor %d has both conductortempco and conductortempcotable; "
				"give only one\n", p);
			return 1;
		}
		const double den = ((CondNTemp[p] > 0)
			? table_interp(CondNTemp[p], CondTempT[p], CondTempF[p], Temperature)
			: (1 + (CondTempco[p] * (Temperature - CondTemp0[p]))));
		if (den <= 0) {
			printf("*** conductortempco : conductor %d has a non-positive resistivity "
				"factor (1 + alpha (T - T0) = %.4e) at T = %.4e degC\n", p, den, Temperature);
			return 1;
		}
		CondSigma[p] /= den;
	}

	// ---- 指定されたのに、選んだ解析が読まないキーを知らせる ----
	//
	// 材料係数の読み出しは material_coef_pub() (assemble.c) に集約されていて
	//   mode 0 (C)       : ε0 eps6
	//   mode 1 (L)       : ε0 のみ = **材料を一切読まない**
	//   mode 2 (R)       : ω ε0 eps6 tanδ + sigma
	//   mode 3 (M/F/A/E) : ν = (μ0 mu6)^-1
	// さらに σ の読み出しは 2 系統に分かれている:
	//   Material[].sigma -> R / A / E     (material, tempco)
	//   CondSigma[]      -> Rs / F        (conductorsigma, conductortempco)
	// 取り違えても値が 0 になるだけで黙って通ってしまうので、明示的に警告する。
	{
		const int use_eps  = (Analysis & (ANALYSIS_C | ANALYSIS_R)) != 0;
		// bertotti の古典渦電流項は Material[].sigma を読む (analysis M で)
		int use_bertotti_sigma = 0;
		if (Analysis & ANALYSIS_M) {
			for (int m = 0; m < NMaterial; m++) {
				if (Material[m].be_d > 0) use_bertotti_sigma = 1;
			}
		}
		// M の過渡解析 (渦電流) は導体でない材料の Material[].sigma を読む
		const int use_matsig = ((Analysis & (ANALYSIS_R | ANALYSIS_A | ANALYSIS_E)) != 0)
		                     || use_bertotti_sigma || ((Analysis == ANALYSIS_M) && TransientOn);
		const int use_mu   = (Analysis & (ANALYSIS_M | ANALYSIS_F | ANALYSIS_A | ANALYSIS_E)) != 0;
		int have_condsig = 0;
		for (int p = 0; p < MAXPORT; p++) {
			if (CondSigma[p] > 0) have_condsig = 1;
		}
		// Rs は導体の断面積があるときだけ計算される : 構造格子で tline あり、または断面 2 次元の格子 (M / F だけ)
		const int use_condsig = ((Analysis & ANALYSIS_F) != 0)
			|| (have_condsig && (MeshMode ? ((Analysis & ANALYSIS_M) != 0) : (Tline != 0)));

		for (int m = 0; m < NMaterial; m++) {
			const material_t *mt = &Material[m];
			if (((mt->tempco != 0) || (mt->ntemp[3] > 0)) && !use_matsig) {
				input_warn("tempco / tempcotable (material %d) scales Material.sigma, which only "
					"analysis R / A / E reads; for Rs and analysis F use "
					"conductortempco instead", m);
			}
			if ((mt->sigma > 0) && !use_matsig) {
				input_warn("material %d has sigma = %.4e but no analysis reads it "
					"(R / A / E); analysis F and Rs use conductorsigma instead",
					m, mt->sigma);
			}
			if ((mt->npole > 0) && !use_eps) {
				input_warn("the dispersion of material %d is not read by the selected "
					"analysis (only C and R use epsr)", m);
			}
			if ((mt->tand > 0) && !(Analysis & ANALYSIS_R)) {
				input_warn("tand (material %d) is not read by the selected analysis "
					"(only R uses it, and only when frequency > 0)", m);
			}
			if ((mt->tand > 0) && (Analysis & ANALYSIS_R) && (Freq <= 0)) {
				input_warn("tand (material %d) needs the frequency key; "
					"the dielectric loss is 0 without it", m);
			}
			// mu6[] は下の等方性埋めで初めて設定されるので、ここでは
			// 「mur が既定でない」か「anisomur が与えられた (mu6[0] > 0)」で見る
			if (((fabs(mt->mur - 1) > EPS) || (mt->mu6[0] > 0)) && !use_mu) {
				input_warn("mur / anisomur (material %d) is not read by the selected "
					"analysis (only M / F / A / E use it)", m);
			}
			// 温度係数も「どの解析が読むか」を登録する (読まれない指定は無害に
			// 見えて実は効いていないので、警告が唯一の防波堤になる)
			if (((mt->epstempco != 0) || (mt->ntemp[0] > 0)) && !use_eps) {
				input_warn("epstempco / epstemptable (material %d) scales epsr, which only "
					"analysis C / R read", m);
			}
			if (((mt->mutempco != 0) || (mt->ntemp[1] > 0)) && !use_mu) {
				input_warn("mutempco / mutemptable (material %d) scales mur, which only "
					"analysis M / F / A / E read", m);
			}
			const int bht = ((mt->bhtempco != 0) || (mt->ntemp[2] > 0));
			if (bht && (mt->nbh[0] <= 0) && !mt->ja.on) {
				input_warn("bhtempco / bhtemptable (material %d) has no effect because the "
					"material has no bh curve and no ja model", m);
			}
			if (bht && !(Analysis & (ANALYSIS_M | ANALYSIS_F | ANALYSIS_A))) {
				input_warn("bhtempco / bhtemptable (material %d) scales the B-H curve, which "
					"only analysis M / F / A read", m);
			}
		}
		for (int p = 0; p < MAXPORT; p++) {
			const int ctt = ((CondTempco[p] != 0) || (CondNTemp[p] > 0));
			if ((CondSigma[p] > 0) && !use_condsig) {
				input_warn("conductorsigma (conductor %d) is not read by the selected analysis "
					"(only analysis F and Rs use it; Rs needs tline and the cross-section of the "
					"conductors); for R / A / E give sigma in material instead", p);
			}
			if (ctt && !use_condsig) {
				input_warn("conductortempco / conductortempcotable (conductor %d) scales "
					"CondSigma, which only Rs and analysis F read; for R / A / E use "
					"tempco instead", p);
			}
			if (ctt && (CondSigma[p] <= 0)) {
				input_warn("conductortempco / conductortempcotable (conductor %d) has no "
					"effect because conductorsigma was not given for it", p);
			}
		}
		// 積層厚だけ与えて σ が無いと古典渦電流項が黙って 0 になる
		for (int m = 0; m < NMaterial; m++) {
			if ((Material[m].be_d > 0) && (Material[m].sigma <= 0)) {
				input_warn("bertotti (material %d) has a lamination thickness but "
					"sigma = 0, so the classical eddy-current term is 0", m);
			}
		}
		if (Analysis == ANALYSIS_L) {
			input_warn("analysis L solves the VACUUM electrostatic problem, so no "
				"material property is read at all (use C for the filled problem)");
		}
		if (NFreqSweep > 0) {
			int freqdep = 0;
			if (Analysis & (ANALYSIS_F | ANALYSIS_A)) freqdep = 1;
			for (int m = 0; m < NMaterial; m++) {
				if ((Material[m].npole > 0) || (Material[m].tand > 0)) freqdep = 1;
			}
			if ((Analysis & ANALYSIS_M) && have_bertotti()) freqdep = 1;		// 鉄損
			if (!freqdep) {
				input_warn("frequencysweep has no effect : the selected analysis and "
					"materials do not depend on frequency (F / A, tand, a "
					"dispersive material or bertotti are needed)");
			}
		}
		// 格子の種類が違うと読まれないキー
		if (MeshMode) {
			if ((NGeometry > 0) || (NConductor > 0) || (nxr > 0) || (nyr > 0) || (nzr > 0)) {
				input_warn("xmesh / ymesh / zmesh / geometry / conductor are not read with the mesh key "
					"(use region / electrode)");
			}
		}
		else if ((NRegion > 0) || (NElectrode > 0)) {
			input_warn("region / electrode have no effect without the mesh key (use geometry / conductor)");
		}
		if (((NAWall > 0) || GaugeTree) && !(Analysis & (ANALYSIS_A | ANALYSIS_E))) {
			input_warn("awall / gauge are only read by analysis A (3-D eddy current)");
		}
	}

	if (material_freq()) return 1;

	// HDF5 は任意依存。無いビルドで hdf5 = 1 を**黙って無視しない**
	// (書いたつもりでファイルが無いのが一番困る)。
	// この検査は非構造格子の早期 return より前に置くこと (格子の種類に依らない)
	if (Hdf5Out && !h5_enabled()) {
		printf("%s\n", "*** hdf5 = 1 needs a build with HDF5 "
			"(cmake -DWITH_HDF5=ON); this binary was built without it");
		return 1;
	}

	// 電気-熱連成 (thermal) の前提。**非構造格子の早期 return より前に置くこと**
	// (非構造格子にも効かせるため。要素の種別 (1 次四面体だけ) は格子を読むまで
	// 分からないので solve_thermal() で見る)
	if (ThermalOn) {
		// DC (R) か交流の発熱 (A、3 次元渦電流の損失) のどちらか 1 つ
		if ((Analysis != ANALYSIS_R) && (Analysis != ANALYSIS_A) && (Analysis != ANALYSIS_F)) {
			printf("%s\n", "*** thermal needs analysis = R alone (the coupling is "
				"between DC conduction and heat conduction), analysis = A alone "
				"(AC heating by 3-D eddy currents) or analysis = F alone (AC heating "
				"on a 2-D cross-section, per unit length)");
			return 1;
		}
		// 発熱は電流の 2 乗なので重ね合わせが効かない (bh と同じ理由)
		if (NPort != 1) {
			printf("%s\n", "*** thermal needs exactly one port (Joule heating does "
				"not superpose, so the port matrix cannot be built port by port)");
			return 1;
		}
		if ((Analysis == ANALYSIS_R) && ((Freq > 0) || (NFreqSweep > 0))) {
			printf("%s\n", "*** thermal is a DC coupling; remove frequency / "
				"frequencysweep");
			return 1;
		}
		// 交流の発熱 : 温度場はその周波数での釣り合い (掃引なら点ごと)。非線形 (B-H) は熱連成の各回の σ(T) で
		// 実効磁気抵抗率の反復を収束するまで解く (入れ子。前の回の ν から始める)。J-A は弾く
		if ((Analysis == ANALYSIS_A) || (Analysis == ANALYSIS_F)) {
			// 掃引は各点で熱連成を初めから解く (定常だけ。過渡は時系列のファイルが点ごとに要る)
			if ((NFreqSweep > 0) && TransientOn) {
				printf("%s\n", "*** thermal with transient cannot be combined with "
					"frequencysweep (solve each frequency separately)");
				return 1;
			}
			if (Freq <= 0) {
				printf("%s\n", "*** thermal with analysis A / F needs the frequency key");
				return 1;
			}
			for (int m = 0; m < NMaterial; m++) {
				// J-A (ヒステリシス) は熱連成の交流の発熱では解かない。**この検査が無いと J-A の材料が黙って
				// 線形 (μr = 1) として解かれていた** (thermal + A + transient + ja が normal end になった、実測)
				if (Material[m].ja.on) {
					printf("%s\n", "*** thermal (AC heating) does not support ja (hysteresis) materials; "
						"use a bh curve, or solve the hysteresis without thermal");
					return 1;
				}
			}
		}
		// F は断面 2 次元 (tline が要る)。電流は絶対値で、発熱・R は単位長あたり
		if (Tline && (Analysis != ANALYSIS_F)) {
			printf("%s\n", "*** thermal cannot be combined with tline (the drive "
				"current and the heat are absolute, not per unit length)");
			return 1;
		}
		int nsink = 0;
		for (int p = 0; p < MAXPORT; p++) {
			if (!HeatSinkOn[p]) continue;
			if (p > NPort) {
				printf("*** heatsink : conductor %d does not exist\n", p);
				return 1;
			}
			nsink++;
		}
		// 熱の逃げ場が無いと、発熱し続けるのに温度が定まらない (純 Neumann で
		// 右辺の和が 0 でない) ので定常解が存在しない。逃げ場はヒートシンクか対流。
		// 過渡解析なら有限の時刻までは断熱でも解がある (熱容量が行列を正則にする)
		if (!TransientOn && (nsink < 1) && (ConvH <= 0) && (RadEps <= 0)) {
			printf("%s\n", "*** thermal needs a way for the heat to leave: at least "
				"one heatsink (a conductor with a fixed temperature), convection or "
				"radiation; otherwise there is no steady state");
			return 1;
		}
		// h(T) の表は convection の行に掛かる倍率なので、行が無ければ読まれない
		if ((ConvTabN > 0) && (NConv < 1)) {
			input_warn("convectiontemptable has no effect without convection (it scales "
				"the h of the convection lines)");
		}
		if (RadExchange && (NRad < 1)) {
			input_warn("radiationexchange has no effect without radiation");
		}
		if ((RadTabN > 0) && (NRad < 1)) {
			input_warn("radiationtemptable has no effect without radiation (it scales "
				"the emissivity of the radiation lines)");
		}
		// 位置の折れ線は convection / radiation の行に掛かる倍率なので、行が無ければ読まれない
		if ((ProfN[0] > 0) && (NConv < 1)) {
			input_warn("convectionprofile has no effect without convection (it scales "
				"the h of the convection lines)");
		}
		if ((ProfN[1] > 0) && (NRad < 1)) {
			input_warn("radiationprofile has no effect without radiation (it scales "
				"the emissivity of the radiation lines)");
		}
		if (ExprOn[0] && (NConv < 1)) {
			input_warn("convectionexpr has no effect without convection (it scales "
				"the h of the convection lines)");
		}
		if (ExprOn[1] && (NRad < 1)) {
			input_warn("radiationexpr has no effect without radiation (it scales "
				"the emissivity of the radiation lines)");
		}
		// 倍率が全部 0 なら面から熱が出ない (逃げ場の検査は行の値で見ているので、ここで弾く)
		for (int k = 0; k < 2; k++) {
			double fm = 0;
			for (int i = 0; i < ProfN[k]; i++) fm = ((ProfF[k][i] > fm) ? ProfF[k][i] : fm);
			if ((ProfN[k] > 0) && (fm <= 0)) {
				printf("*** %s : all factors are zero\n", (k ? "radiationprofile" : "convectionprofile"));
				return 1;
			}
			if ((k == 1) && (ProfN[1] > 0) && ((RadEps * fm) > 1)) {
				printf("*** radiationprofile : emissivity %g x factor %g exceeds 1\n", RadEps, fm);
				return 1;
			}
		}
		if ((ProfN[1] > 0) && (RadTabN > 0)) {
			double fm = 0, gm = 0;
			for (int i = 0; i < ProfN[1]; i++) fm = ((ProfF[1][i] > fm) ? ProfF[1][i] : fm);
			for (int i = 0; i < RadTabN; i++) gm = ((RadTabF[i] > gm) ? RadTabF[i] : gm);
			if ((RadEps * fm * gm) > 1) {
				printf("*** radiationprofile x radiationtemptable : emissivity %g x %g x %g exceeds 1\n",
					RadEps, fm, gm);
				return 1;
			}
		}
		// 放射率は 1 を越えられない : 表の最大の倍率 x 最大の ε <= 1
		for (int k = 0; k < RadTabN; k++) {
			if ((RadEps * RadTabF[k]) > 1) {
				printf("*** radiationtemptable : emissivity %g x factor %g exceeds 1\n",
					RadEps, RadTabF[k]);
				return 1;
			}
		}
		// 電流の流れる材料が熱を通さないと、その要素の発熱が逃げられない
		for (int m = 0; m < NMaterial; m++) {
			if ((Material[m].sigma > 0) && (Material[m].kth <= 0)) {
				printf("*** thermal : material %d conducts current (sigma > 0) but "
					"has no thermal conductivity (kthermal)\n", m);
				return 1;
			}
		}
		// 過渡解析では熱を通す材料はすべて熱容量を持つこと (0 なら熱容量の無い
		// 物体になり、物理的に意味が無い)
		for (int m = 0; m < NMaterial; m++) {
			if (TransientOn && (Material[m].kth > 0) && (Material[m].cth <= 0)) {
				printf("*** transient : material %d conducts heat (kthermal) but has "
					"no heat capacity (heatcap)\n", m);
				return 1;
			}
		}
	}
	else if (TransientOn && (Analysis == ANALYSIS_A)) {
		// 3 次元渦電流の過渡解析 (A-φ、後退 Euler、ポート 1 を voltage x waveform で電圧駆動)。
		// 線形・J-A (ヒステリシス)・等方性の B-H 曲線の材料、周波数掃引とは併用しない
		if (NFreqSweep > 0) {
			printf("%s\n", "*** transient with analysis A cannot be combined with frequencysweep");
			return 1;
		}
	}
	else if (TransientOn && (Analysis == ANALYSIS_M)) {
		// 静磁場の過渡解析 (渦電流 σ∂A/∂t + ヒステリシス)。断面 2 次元の構造格子と 1 次の三角形の格子
		// (次数は格子を読んでから setup_tri2d で見る)・単一ポート・後退 Euler に限る (J-A の履歴は刻みの終わりの状態で確定させる)
		if (NPort != 1) {
			printf("%s\n", "*** transient with analysis M needs exactly one port");
			return 1;
		}
		if (NFreqSweep > 0) {
			printf("%s\n", "*** transient with analysis M cannot be combined with frequencysweep");
			return 1;
		}
		if (NSweep > 0) {
			printf("%s\n", "*** transient with analysis M cannot be combined with currentsweep "
				"(use waveform for the current history)");
			return 1;
		}
	}
	else if (TransientOn) {
		printf("%s\n", "*** transient needs thermal or analysis M / A (it is the time-dependent form "
			"of the electro-thermal coupling, of the magnetostatic analysis or of the 3-D eddy current)");
		return 1;
	}
	else {
		// 読む解析が無いのに指定されたキーを知らせる (黙って無視しない)
		int haveK = 0, haveSink = 0;
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].kth > 0) haveK = 1;
		}
		for (int p = 0; p < MAXPORT; p++) {
			if (HeatSinkOn[p]) haveSink = 1;
		}
		if (haveK) {
			input_warn("kthermal has no effect without thermal (it is only read by "
				"the electro-thermal coupling)");
		}
		if (haveSink) {
			input_warn("heatsink has no effect without thermal (it is only read by "
				"the electro-thermal coupling)");
		}
		if (NConv > 0) {
			input_warn("convection has no effect without thermal (it is only read by "
				"the electro-thermal coupling)");
		}
		if (ConvTabN > 0) {
			input_warn("convectiontemptable has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (ProfN[0] > 0) {
			input_warn("convectionprofile has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (ProfN[1] > 0) {
			input_warn("radiationprofile has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (ExprOn[0]) {
			input_warn("convectionexpr has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (ExprOn[1]) {
			input_warn("radiationexpr has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (RadTabN > 0) {
			input_warn("radiationtemptable has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (RadExchange) {
			input_warn("radiationexchange has no effect without thermal (it is only "
				"read by the electro-thermal coupling)");
		}
		if (NRad > 0) {
			input_warn("radiation has no effect without thermal (it is only read by "
				"the electro-thermal coupling)");
		}
	}
	// 反復解法の前処理。直接解法とは両立しない (どちらを使うのか分からない)。節点の系を反復で解かない解析では効かない
	// (構造格子・非構造格子の両方に効くように、非構造格子の早期 return より前に置く)
	if (Multigrid && Direct) {
		printf("%s\n", "*** multigrid = 1 (a preconditioner of the iterative solver) cannot be combined with direct = 1");
		return 1;
	}
	if (Multigrid && !ThermalOn && !(Analysis & (ANALYSIS_C | ANALYSIS_L | ANALYSIS_R | ANALYSIS_M | ANALYSIS_F))) {
		input_warn("multigrid has no effect with analysis A / E / P (it is a preconditioner for systems with nodal unknowns)");
	}
	// 電流の波形は時間発展でしか意味が無い (定常では t が無い)
	if ((WaveN > 0) && !TransientOn) {
		printf("%s\n", "*** waveform needs transient (the current waveform is a "
			"function of time)");
		return 1;
	}
	// 熱容量は過渡解析だけが読む (定常の熱連成でも読まない)
	if (!TransientOn) {
		int haveC = 0;
		for (int m = 0; m < NMaterial; m++) {
			if (Material[m].cth > 0) haveC = 1;
		}
		if (haveC) {
			input_warn("heatcap has no effect without transient (it is only read by "
				"the time-dependent electro-thermal coupling)");
		}
	}

	// 非構造格子のときは xmesh 等も conductor も要らない

	if (MeshMode) {
		if (NElectrode < 1) {
			printf("%s\n", "*** the mesh key needs electrode keys");
			return 1;
		}
		int have_ref0 = 0;
		for (int q = 0; q < NElectrode; q++) {
			if (ElecCond[q] == 0) have_ref0 = 1;
		}
		if (!have_ref0) {
			printf("%s\n", "*** no reference electrode (conductor id = 0)");
			return 1;
		}
		if (NPort < 1) {
			printf("%s\n", "*** no port electrode (conductor id >= 1)");
			return 1;
		}
		for (int q = 0; q < NRegion; q++) {
			if ((RegionMat[q] < 0) || (RegionMat[q] >= NMaterial)) {
				printf("*** invalid region material id (tag %d)\n", RegionTag[q]);
				return 1;
			}
			if (RegionMat[q] == 1) {
				printf("*** region (tag %d) : material 1 (PEC) is reserved and not implemented; "
					"give the surface of the conductor as an electrode\n", RegionTag[q]);
				return 1;
			}
		}
		// 以下は構造格子の側にもある検査 (この分岐は途中で return するので、ここにも要る)
		if (tline_check()) return 1;
		// M / F は断面 2 次元の定式化なので、非構造格子では三角形で切った
		// 断面の格子 (四面体を含まない .msh) でしか解けない。格子の次元は
		// 読み込むまで分からないので、ここでは弾かず setup() で判定する
		if ((Analysis & (ANALYSIS_M | ANALYSIS_F)) && (Analysis & ~(ANALYSIS_M | ANALYSIS_F))) {
			printf("%s\n", "*** on an unstructured mesh, analysis M / F cannot be "
				"combined with other analyses (M / F need a 2-D cross-section mesh)");
			return 1;
		}
		// A 解析 (3 次元渦電流) は周波数と導電材料が要る
		if (Analysis & ANALYSIS_A) {
			if ((Freq <= 0) && !TransientOn) {
				printf("%s\n", "*** analysis A requires the frequency key (or transient)");
				return 1;
			}
			int haveSigma = 0;
			for (int m = 0; m < NMaterial; m++) {
				if (Material[m].sigma > 0) haveSigma = 1;
			}
			if (!haveSigma) {
				printf("%s\n", "*** analysis A requires a conducting material (sigma > 0)");
				return 1;
			}
			if (NPort < 1) {
				printf("%s\n", "*** analysis A requires at least one port (electrode)");
				return 1;
			}
			// A-φ 連成は (A, φ) -> (A + Gψ, φ - jωψ) で不変なので、ゲージを
			// 固定しない既定の系は**特異**。右辺が値域に入るので COCG は解に
			// 収束するが、分解には主小行列の非特異性が要る。丸めのおかげで
			// ピボットが 0 にならず通ってしまうこともあるが、それは
			// コンパイラ・並べ替え依存の運なので、はっきり gauge = 1 を要求する
			// (直接解法にはゲージ固定の反復回数の不利が無いので損もしない)
			if (Direct && !GaugeTree) {
				printf("%s\n", "*** direct = 1 with analysis A requires gauge = 1 "
					"(the ungauged A-phi system is singular)");
				return 1;
			}
			// 非線形 (B-H) の A (実効磁気抵抗率法)。**この分岐は非構造格子の早期 return
			// の手前なので、下の構造格子向けの bh の検査はここには効かない**
			if (bh_axis_check()) return 1;
			int nl3 = 0;
			for (int m = 0; m < NMaterial; m++) {
				if ((Material[m].nbh[0] > 0) || Material[m].ja.on) nl3 = 1;
				if (Material[m].ja.on && !TransientOn) {
					printf("%s\n", "*** the ja key with analysis A needs transient (hysteresis is solved in the time domain)");
					return 1;
				}
			}
			// 3 次元のヒステリシスは常にベクトル J-A (スカラーの射影は 3 次元では停滞するので持たない)
			if (JaVector) {
				input_warn("javector has no effect with analysis A (the 3-D hysteresis is always the vector J-A)");
			}
			if (nl3 && (NPort != 1)) {
				printf("%s\n", "*** a nonlinear (bh / ja) model requires exactly one port "
					"(superposition does not hold)");
				return 1;
			}
		}
		if (mesh_nl_checks() || bertotti_check()) return 1;
		// 断面 2 次元 (M / F) の非線形・ヒステリシスの検査は構造格子と共通
		if ((Analysis & (ANALYSIS_M | ANALYSIS_F)) && mag_nl_checks()) return 1;
		return 0;
	}

	// 格子を展開する

	if ((nxr == 0) || (nyr == 0) || (nzr == 0)) {
		printf("%s\n", "*** no mesh data");
		return 1;
	}
	{
		// 節点数は int に収まること。3 方向の積は int64_t もあふれ得るので double で見る。
		// どの方向も 2 点以上あるので、通れば 1 方向の点数も int に収まる
		const double nn = (double)(mesh_count(nxr, dxr) + 1) * (double)(mesh_count(nyr, dyr) + 1)
			* (double)(mesh_count(nzr, dzr) + 1);
		if (nn >= INT_MAX) {
			printf("*** too many nodes (%.6g); reduce the mesh division\n", nn);
			return 1;
		}
	}
	Xn = mesh_expand(nxr, xr, dxr, &Nx);
	Yn = mesh_expand(nyr, yr, dyr, &Ny);
	Zn = mesh_expand(nzr, zr, dzr, &Nz);
	free(xr); free(yr); free(zr);
	free(dxr); free(dyr); free(dzr);

	// 整合性の確認

	for (int n = 0; n < NGeometry; n++) {
		if ((Geometry[n].m < 0) || (Geometry[n].m >= NMaterial)) {
			printf("*** invalid geometry material id #%d\n", n + 1);
			return 1;
		}
		if (Geometry[n].m == 1) {
			printf("*** geometry #%d : material 1 (PEC) is reserved and not implemented; "
				"use the conductor key for a conductor\n", n + 1);
			return 1;
		}
	}

	if (NConductor < 1) {
		printf("%s\n", "*** no conductor data");
		return 1;
	}
	if (NPort < 1) {
		printf("%s\n", "*** no port conductor (conductor id >= 1) data");
		return 1;
	}
	// 基準導体 (id = 0) が要る
	int have_ref = 0;
	for (int n = 0; n < NConductor; n++) {
		if (Conductor[n].id == 0) have_ref = 1;
	}
	// (実際に節点が残っているかは setup() で確認する)
	if (!have_ref) {
		printf("%s\n", "*** no reference conductor (conductor id = 0) data");
		return 1;
	}
	// ポート番号は 1..NPort が連続していること
	for (int p = 1; p <= NPort; p++) {
		int found = 0;
		for (int n = 0; n < NConductor; n++) {
			if (Conductor[n].id == p) found = 1;
		}
		if (!found) {
			printf("*** conductor id %d is missing\n", p);
			return 1;
		}
	}

	if (tline_check()) return 1;
	// E / A 解析 (辺要素) は非構造格子専用
	if ((Analysis & ANALYSIS_E) && !MeshMode) {
		printf("%s\n", "*** analysis E (edge elements) requires an unstructured mesh");
		return 1;
	}
	if ((Analysis & ANALYSIS_A) && !MeshMode) {
		printf("%s\n", "*** analysis A (3D eddy current) requires an unstructured mesh");
		return 1;
	}
	// P 解析 (節点要素の自己検証) も非構造格子専用
	if ((Analysis & ANALYSIS_P) && !MeshMode) {
		printf("%s\n", "*** analysis P (nodal element self test) requires an unstructured mesh");
		return 1;
	}

	if (bertotti_check()) return 1;

	// M 解析 (静磁場) は断面 2 次元の定式化なので伝送線路軸が要る
	if ((Analysis & ANALYSIS_M) && !Tline) {
		printf("%s\n", "*** analysis M requires the tline key (2D magnetostatic)");
		return 1;
	}
	if (mag_nl_checks()) return 1;
	// F 解析 (渦電流) も断面 2 次元。周波数と導体の導電率が要る
	if (Analysis & ANALYSIS_F) {
		if (!Tline) {
			printf("%s\n", "*** analysis F requires the tline key (2D eddy current)");
			return 1;
		}
		if (Freq <= 0) {
			printf("%s\n", "*** analysis F requires the frequency key");
			return 1;
		}
	}

	return 0;
}
