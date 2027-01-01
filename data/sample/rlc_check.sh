#!/bin/sh
# rlc_check.sh — 解析解との比較による検証 (CI 用)
#
# data/sample/ の検証ケースを実行し、ofe_post が出力する rlc.csv の値を
# 解析解と比較する。
#
#   parallel_plate : C = eps0 * epsr * A / d        (厳密、許容 1%)
#   resistor_bar   : R = d / (sigma * A)            (厳密、許容 1%)
#   coax           : C' = 2 pi eps / ln(b/a)        (階段近似、許容 5%)
#                    L' = mu0 / (2 pi) ln(b/a)      (階段近似、許容 5%)
#   coupled_microstrip : 唯一の多ポートケース。形状の対称性から C11=C22, L11=L22 が
#                    全桁一致すること + Maxwell 行列の符号 + 多ポート SPICE (K, CM)
#   microstrip     : Z0 が 40..60 ohm の範囲にあること (設計値 ~50 ohm)
#   plate_line_dc  : L'dc = mu0(d + 2t/3)/W         (1 次元厳密、許容 1%)
#                    Rs' = 2/(sigma W t)            (厳密、許容 1%)
#   coax_loss      : L'dc (内部インダクタンス込み)  (階段近似、許容 5%)
#                    Rs' (導体 DC 抵抗)             (階段近似、許容 3%)
#                    G' = omega C' tand             (均質誘電体では厳密、許容 0.1%)
#   plate_line_ac  : R(f), L(f) を 1 次元厳密解と比較 (1kHz / 10MHz、許容 2%)
#   plate_line_bh  : 非線形磁性体 L(I) を 1 次元厳密解と比較 (4 電流、許容 1%)
#   dispersive_plate : 多極分散 (Debye+Lorentz) の C, G  (厳密、許容 0.1%)
#   drude_plate    : Drude 媒質の C, G と、低周波で σ = ε0ωp^2/Γ の導体に収束すること
#   colecole_plate : Cole-Cole の C, G。α=0 が Debye に厳密一致することも見る
#   temp_resistor  : σ(T) = σ0/(1+α(T-T0)) で R が厳密に比例すること (4 温度)
#   sweep_plate    : 周波数掃引。各点が閉形式と一致し、かつ個別実行と完全一致すること
#   fieldout       : 書き出した場から集中定数を作り直して元の値と比べる
#                    (∫½ε|E|²dV = ½CV²、∫|J|²/(2σ)dV = ½Re(VI*))
#   input lint     : 選んだ解析が読まないキーを警告すること (5 つの罠) と、
#                    正しい 20 ケースで警告が 1 件も出ないこと
#   aniso_plate    : 異方性誘電体の C = eps0 εz A/d      (厳密、許容 0.1%)
#   aniso_rot      : 非対角テンソル (z 軸 30 度回転) でも同値 (厳密、許容 0.1%)
#   plate_line_bh_aniso : 軸毎 B-H。B は x のみなので X 曲線だけが効くこと
#   plate_line_ja  : Jiles-Atherton の履歴ループを、H 掃引で独立に積分した
#                    ODE 解と比較する (11 点、許容 0.5%)
#   box_tet        : 非構造格子 (四面体) の平行平板 C     (厳密、許容 0.1%)
#   coax_tet       : 円形境界に適合した四面体格子の同軸 C', L' (許容 1%)
#   edge_test      : Whitney 辺要素 (1 次 Nedelec) の自己検証 (機械精度)
#                    + ゲージ固定 (tree-cotree) と Hiptmair 前処理の検証
#   edge_test_aniso : 同じ自己検証を非対角成分まで詰まった異方性 ν で行う
#                    (等方性だけだと異方性項が一度も実行されない)
#   nodal_test_p1/p2 : 節点要素 (P1 / P2) の剛性行列を多項式再現の恒等式と
#                    比較する (φ^T K φ = ∫(∇φ)^T C (∇φ) dV、機械精度)
#   nodal_test_coax : 曲がった 2 次格子で積分した体積を円環の解析値と比較する
#                    (等パラメトリック写像のヤコビアンの検証、許容 0.1%)
#   box_p2         : 2 次要素を通した求解の一式 (平行平板 C、許容 0.1%)
#   coax_p2        : 粗い同軸 (nr=4, nt=12) を曲がった 2 次要素で (許容 0.3%)
#                    + 同じ格子の 1 次要素より 10 倍以上良いこと
#   mesh order     : 次数の混在・2 次格子への analysis=A・1 次三角形を弾くこと
#   direct         : 直接解法 (近似最小次数 + マルチフロンタル LDL^T) が反復解法と
#                    完全一致すること (実対称の 9 ケース) + 充填の量 + スレッド数に
#                    依らずビット一致 + 以前のスカイラインでは解けなかった大きさの箱
#   hdf5           : 系列の HDF5 出力 (任意依存)。既存の出口と同じ数字が入って
#                    いること (ofe_sweep.csv / ofe.log の履歴 / ofe_field.vtk)。
#                    HDF5 無しのビルドでは「弾かれること」だけ見て skip する
#   direct F/A     : 複素対称系の直接解法 (LDL^T)。反復解法と一致すること
#                    (F の構造格子・三角形格子、3 次元 A-φ) + 分解の残差が
#                    小さいこと + ゲージ固定なしの A を弾くこと
#   multigrid      : 反復解法のマルチグリッドの前処理。反復回数が格子の細かさ・薄い層・次数に
#                    ほとんど依らないこと + 答えが対角の前処理と同じこと + 弾く / 警告の両方向
#                    (辺要素の A の Hiptmair-Xu の前処理も)
#   gmsh 4.1       : 同じ形状を Gmsh 2.2 と 4.1 で書いた結果が完全一致すること (3.0 は [gmsh binary] の節)
#                    (+ $Entities 欠落と、ヘッダだけバイナリを名乗る
#                    ファイルを弾くこと)
#   plate2d_p2     : 断面 2 次元の 2 次要素 (6 節点三角形)。導体内の Az が厳密に
#                    2 次なので内部インダクタンスまで厳密に出る (1 次は -0.045%)
#   plate2d        : 断面 2 次元の三角形格子で M / F を解き、構造格子版と同じ
#                    1 次元厳密解と比較する (Ldc / Rs / R(f) / L(f)、許容 0.2%)
#   anisotropic mu : 面内の異方性 ν が **B に掛かる** こと (grad(Az) ではなく)。
#                    等方性では一致するので等方性ケースでは検出できない
#   post sweep     : rlc.csv が「掃引の最後の 1 点」であることを明記すること
#                    (掃引していないときは出ないことも見る)
#   hn_plate       : Havriliak-Negami 分散。β=1 で Cole-Cole、α=0 で Cole-Davidson、
#                    両方で Debye に厳密一致すること (極限が恒等式になる)
#   temp_material  : εr(T) で C が厳密に比例すること (4 温度)
#   temp_mur       : μr(T) で L が動くこと (内部インダクタンスは動かない)
#   bhtempco       : B 軸を k 倍すると (L - L_int) がちょうど k 倍になること
#   bertotti_core  : 鉄損 (Bertotti の損失分離)。1 次元厳密な B に対する閉形式と
#                    機械精度で一致すること + **3 項を指数で分離**して検査する
#   off-diagonal mu : 格子と材料テンソルを同じ角だけ面内で回すと答えが一致する
#                    こと (合同な離散問題なので厳密)。非対角成分を検査できるのは
#                    斜めに回した非対称断面だけ
#   bar_eddy       : 3 次元渦電流 (A-φ)。Z = γL/(2σW tanh(γt/2)) と比較
#                    (1e2 / 1e4 / 1e5 Hz、許容 0.5% / 0.5% / 2%)
#                    + gauge = 1 で Z が変わらないこと (ゲージ不変性)
#                    + 磁性導体 (mur = 50) の Z と、表皮深さ警告が出ること
#   bar_air        : 非導電層 (空気) を含む A-φ。空気層が Robin 条件に潰れる
#                    1 次元閉形式と比較 (1e2/1e4/1e5 Hz + mur=50 + gauge=1)
#
# 使い方 : rlc_check.sh <ofe 実行ファイル> <ofe_post 実行ファイル> [作業ディレクトリ]

set -e

OFE="$1"
OFE_POST="$2"
WORK="${3:-.}"
SRC="$(cd "$(dirname "$0")" && pwd)"

if [ -z "$OFE" ] || [ -z "$OFE_POST" ]; then
	echo "Usage: rlc_check.sh <ofe> <ofe_post> [workdir]" >&2
	exit 2
fi

mkdir -p "$WORK"
status=0

# rlc.csv から行列 <name> の (1,1) 成分を取り出す
value_of() {
	awk -F, -v name="$1" '
		$1 == name && NF == 2 { found = 1; next }
		found && $1 == "1"    { print $2; exit }
	' "$WORK/rlc.csv"
}

# rlc.csv から行列 <name> の (i,j) 成分を取り出す (多ポートの非対角を見るため)
value_ij() {
	awk -F, -v name="$1" -v i="$2" -v j="$3" '
		$1 == name && NF == 2 { found = 1; next }
		found && ($1 == i)    { print $(j + 1); exit }
	' "$WORK/rlc.csv"
}

# スカラー項目 (例 "Z0 [ohm]") を取り出す
scalar_of() {
	awk -F, -v name="$1" '$1 == name { print $2; exit }' "$WORK/rlc.csv"
}

run_case() {
	cp "$SRC/$1.ofe" "$WORK/"
	# 非構造格子のケースはメッシュファイルも要る
	for m in "$SRC"/*.msh; do
		[ -f "$m" ] && cp "$m" "$WORK/"
	done
	(cd "$WORK" && "$OFE" -n 2 "$1.ofe" > /dev/null && "$OFE_POST" > /dev/null)
}

compare() {
	# compare <label> <value> <expected> <tolerance>
	res=$(awk -v v="$2" -v e="$3" -v tol="$4" \
		'BEGIN{ if (v == "") { print "NG (no value)"; exit }
		        d = (v - e) / e; a = (d < 0) ? -d : d;
		        printf "%s %+.2f%%", (a <= tol) ? "OK" : "NG", d * 100 }')
	echo "  $1 : value=$2 expected=$3 -> $res"
	case "$res" in NG*) status=1 ;; esac
}

# ofe_field.vtk から集計値を取り出す (vtkcheck.awk の出力を 1 項目だけ拾う)
vtk() { awk -v arr="$2" -v axis="${3:-0}" -v xcut="${4:-}" -v comp="${5:-}" \
	-f "$SRC/vtkcheck.awk" "$WORK/ofe_field.vtk" | awk -v k="$1" '$1 == k { print $2 }'; }

in_range() {
	# in_range <label> <value> <min> <max>
	res=$(awk -v v="$2" -v lo="$3" -v hi="$4" \
		'BEGIN{ if (v == "") { print "NG (no value)"; exit }
		        printf "%s", ((v >= lo) && (v <= hi)) ? "OK" : "NG" }')
	echo "  $1 : value=$2 range=[$3,$4] -> $res"
	case "$res" in NG*) status=1 ;; esac
}

echo "[parallel_plate] C = eps0 * 4.0 * 1e-6 / 0.2e-3"
run_case parallel_plate
compare "C [F]" "$(value_of C)" 1.7708376e-13 0.01

echo "[resistor_bar] R = 0.2e-3 / (1e3 * 1e-6)"
run_case resistor_bar
compare "R [ohm]" "$(value_of R)" 2.0e-1 0.01

echo "[coax] a = 0.5mm, b = 1.5mm, epsr = 2.1"
run_case coax
compare "C [F/m]" "$(value_of C)" 1.063395e-10 0.05
compare "L [H/m]" "$(value_of L)" 2.1972246e-07 0.05
compare "Z0 [ohm]" "$(scalar_of 'Z0 [ohm]')" 4.545953e+01 0.05

# 結合線路 (2 ポート)。**唯一の多ポートケース**なので、行列の非対角成分・
# 対称化の診断・多ポートの SPICE 出力 (相互インダクタンス K と結合容量 CM) を
# 通すのはここだけ。README に載っているのに検査が無く、壊れても気づけなかった。
#
# 使う恒等式は「形状の対称性」。2 本の線路は x = 0 について対称で xmesh も
# 対称なので、離散問題まで対称になり C11 = C22 と L11 = L22 が**全桁一致**する。
# ポート番号の取り違えはここで落ちる。
echo "[coupled_microstrip] 2-port coupled line (the only multi-port case)"
run_case coupled_microstrip
compare "C11 == C22 (structure is symmetric)" "$(value_ij C 1 1)" "$(value_ij C 2 2)" 1e-9
compare "L11 == L22 (structure is symmetric)" "$(value_ij L 1 1)" "$(value_ij L 2 2)" 1e-9
compare "C12 == C21 (matrix symmetry)" "$(value_ij C 1 2)" "$(value_ij C 2 1)" 1e-9
compare "L12 == L21 (matrix symmetry)" "$(value_ij L 1 2)" "$(value_ij L 2 1)" 1e-9
# Maxwell 容量行列の符号 : 対角 > 0、非対角 < 0、行和 > 0 (対地容量が正)。
# 相互インダクタンスは同方向電流なので正
res=$(awk -v c11="$(value_ij C 1 1)" -v c12="$(value_ij C 1 2)" -v l12="$(value_ij L 1 2)" \
	'BEGIN{ printf "%s", ((c11 > 0) && (c12 < 0) && ((c11 + c12) > 0) && (l12 > 0)) ? "OK" : "NG" }')
echo "  Maxwell signs (C diag>0, C offdiag<0, row sum>0, L offdiag>0) : $res"
case "$res" in NG*) status=1 ;; esac
# TEM の L は真空容量の逆行列 L = mu0 eps0 inv(C0) なので、**inv(L) も Maxwell 行列**
# (非対角が負) でなければならない。2x2 では inv([[a,b],[b,a]]) の非対角が -b/(a^2-b^2)
res=$(awk -v a="$(value_ij L 1 1)" -v b="$(value_ij L 1 2)" \
	'BEGIN{ d = (a * a) - (b * b)
	        printf "%s", ((d > 0) && ((-b / d) < 0)) ? "OK" : "NG" }')
echo "  inv(L) is a Maxwell matrix (L = mu0 eps0 inv(C0)) : $res"
case "$res" in NG*) status=1 ;; esac
# 多ポートの SPICE 出力 : 相互インダクタンス K と結合容量 CM が段数分だけ出ること
res=$(awk -v ns=4 '/^K12_/ { k++ } /^CM12_/ { c++ }
	END { printf "%s (K=%d, CM=%d, sections=%d)", ((k == ns) && (c == ns)) ? "OK" : "NG",
	             k, c, ns }' "$WORK/ofe_circuit.sp")
echo "  SPICE ladder has K and CM per section : $res"
case "$res" in NG*) status=1 ;; esac
# 結合係数 k = L12/L11 が妥当な範囲にあること (w = s = h なので 0.1..0.3)
in_range "coupling k = L12/L11" \
	"$(awk -v a="$(value_ij L 1 1)" -v b="$(value_ij L 1 2)" 'BEGIN{ printf "%.6f", b / a }')" \
	0.1 0.3
# 対称化の診断が出ていて、かつ十分小さいこと (多ポートでしか出ない行)
asym=$(awk '/electrostatic matrix asymmetry/ { print $(NF-1) }' "$WORK/ofe.log")
res=$(awk -v v="$asym" 'BEGIN{ if (v == "") { print "NG (no diagnostic)"; exit }
	                            printf "%s", (v < 1e-9) ? "OK" : "NG" }')
echo "  matrix asymmetry diagnostic = $asym -> $res"
case "$res" in NG*) status=1 ;; esac

echo "[microstrip] w/h = 0.75/0.4, epsr = 4.4"
run_case microstrip
in_range "Z0 [ohm]" "$(scalar_of 'Z0 [ohm]')" 40 60
in_range "eps_eff" "$(scalar_of 'eps_eff')" 2.5 4.0

echo "[plate_line_dc] W=1mm, d=0.2mm, t=0.05mm (magnetostatic, 1-D exact)"
run_case plate_line_dc
compare "Ldc [H/m]" "$(value_of Ldc)" 2.932153e-07 0.01
compare "Rs [ohm/m]" "$(value_of Rs)" 6.896552e-01 0.01

echo "[coax_loss] a=0.5mm, b=1.5mm, c=1.9mm, tand=0.001 @ 1GHz"
run_case coax_loss
compare "Ldc [H/m]" "$(value_of Ldc)" 2.873953e-07 0.05
compare "Rs [ohm/m]" "$(value_of Rs)" 2.598776e-02 0.03
# 均質誘電体では G' = omega * C' * tand が厳密に成り立つ (離散化誤差が相殺する)
gexp=$(awk -v c="$(value_of C)" -v f=1e9 -v td=0.001 \
	'BEGIN{ printf "%.8e", 2 * 3.14159265358979324 * f * c * td }')
compare "G [S/m]" "$(value_of G)" "$gexp" 0.001

# 渦電流 (表皮効果) : 平行平板線路の 1 次元厳密解と比較する
#   Z = 2*gamma/(sigma W) coth(gamma t) + j omega mu0 d/W,  gamma = sqrt(j omega mu0 sigma)
echo "[plate_line_ac] skin effect (1-D exact internal impedance)"
for pair in "1e3 6.896552e-01 2.932153e-07" "1e7 1.624296e+00 2.780550e-07"; do
	set -- $pair
	freq=$1
	rexp=$2
	lexp=$3
	sed "s/^frequency = .*/frequency = $freq/" "$SRC/plate_line_ac.ofe" > "$WORK/plate_line_ac_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 plate_line_ac_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R(f=$freq) [ohm/m]" "$(value_of Rf)" "$rexp" 0.02
	compare "L(f=$freq) [H/m]" "$(value_of Lf)" "$lexp" 0.02
done

echo "[dispersive_plate] Debye + Lorentz multi-pole at 1 GHz"
run_case dispersive_plate
compare "C [F]" "$(value_of C)" 2.123808563e-13 0.001
compare "G [S]" "$(value_of G)" 4.773870170e-04 0.001

# Drude 媒質 : 低周波では σ = ε0 ωp^2/Γ の導体に厳密に収束する
echo "[drude_plate] Drude medium (fp = 2 GHz, gamma = 5 GHz) at 1 GHz"
run_case drude_plate
compare "C [F]" "$(value_of C)" 1.702728426e-13 0.001
compare "G [S]" "$(value_of G)" 2.139711646e-04 0.001
# ω << Γ の極限で G -> σ A/d、σ = ε0 ωp^2/Γ = 4.4506002242e-02 S/m
sed "s/^frequency = .*/frequency = 1e6/" "$SRC/drude_plate.ofe" > "$WORK/drude_lf.ofe"
(cd "$WORK" && "$OFE" -n 2 drude_lf.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "G(f=1MHz) [S] -> sigma A/d" "$(value_of G)" 2.2253001121e-04 0.001
# ω < ωp では εr' < 0 になり準静的定式化が成り立たないので落ちること
sed -e "s/^drude = .*/drude = 2 4.0 2e9 1e8/" -e "s/^frequency = .*/frequency = 5e8/" \
    "$SRC/drude_plate.ofe" > "$WORK/drude_neg.ofe"
if (cd "$WORK" && "$OFE" -n 2 drude_neg.ofe > /dev/null 2>&1); then
	echo "  epsr' < 0 rejected : no -> NG" >&2
	status=1
else
	echo "  epsr' < 0 rejected : yes -> OK"
fi

# Cole-Cole 分散。α = 0 が Debye に厳密一致することと、ωτ = 1 で実部が α に
# 依らないことの 2 つを恒等式として使う
echo "[colecole_plate] Cole-Cole (alpha = 0.3) at 1 GHz"
run_case colecole_plate
compare "C [F]" "$(value_of C)" 1.549482868e-13 0.001
compare "G [S]" "$(value_of G)" 2.556873117e-04 0.001
sed "s/^colecole = .*/colecole = 2 2.0 3.0 1.591549431e-10 0.0/" \
    "$SRC/colecole_plate.ofe" > "$WORK/cc_a0.ofe"
(cd "$WORK" && "$OFE" -n 2 cc_a0.ofe > /dev/null && "$OFE_POST" > /dev/null)
cc0c=$(value_of C); cc0g=$(value_of G)
sed "s/^colecole = .*/debye = 2 2.0 3.0 1.591549431e-10/" \
    "$SRC/colecole_plate.ofe" > "$WORK/cc_db.ofe"
(cd "$WORK" && "$OFE" -n 2 cc_db.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "C (alpha=0) == Debye" "$cc0c" "$(value_of C)" 1e-12
compare "G (alpha=0) == Debye" "$cc0g" "$(value_of G)" 1e-12
# ωτ = 1 では実部が α に依らない (虚部だけ動く)
sed "s/^colecole = .*/colecole = 2 2.0 3.0 1.591549431e-10 0.6/" \
    "$SRC/colecole_plate.ofe" > "$WORK/cc_a6.ofe"
(cd "$WORK" && "$OFE" -n 2 cc_a6.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "C (alpha=0.6) == C (alpha=0)" "$(value_of C)" "$cc0c" 1e-12
compare "G (alpha=0.6) [S]" "$(value_of G)" 1.355707190e-04 0.001

# 導電率の温度依存 σ(T) = σ0/(1+α(T-T0))。R はこの因子にちょうど比例する
echo "[temp_resistor] sigma(T) = sigma0/(1+alpha(T-T0)), copper alpha"
for pair in "20 2.0000000e-01" "85 2.5109000e-01" "-40 1.5284000e-01" "125 2.8253000e-01"; do
	set -- $pair
	sed "s/^temperature = .*/temperature = $1/" "$SRC/temp_resistor.ofe" > "$WORK/temp_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 temp_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R(T=$1 degC) [ohm]" "$(value_of R)" "$2" 0.001
done
# CondSigma[] は Material[].sigma とは別系統なので、Rs 側も温度が効くこと
sed -e "s/^analysis = .*/conductortempco = 0 3.93e-3 20\nconductortempco = 1 3.93e-3 20\ntemperature = 85\n&/" \
    "$SRC/plate_line_dc.ofe" > "$WORK/temp_rs.ofe"
(cd "$WORK" && "$OFE" -n 2 temp_rs.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "Rs(T=85 degC) [ohm/m]" "$(value_of Rs)" 8.658275862e-01 0.001
# conductortempcotable (CondSigma 系統の折れ線)。Rs は抵抗率に厳密に比例するので、
# 直線の表は conductortempco と一致し、折れ線の表では Rs(85) = f(85) Rs(20)
rs_lin=$(value_of Rs)
sed -e "s/^analysis = .*/conductortempcotable = 0 20 1 220 1.786\nconductortempcotable = 1 20 1 220 1.786\ntemperature = 85\n&/" \
    "$SRC/plate_line_dc.ofe" > "$WORK/temp_rs_tab.ofe"
(cd "$WORK" && "$OFE" -n 2 temp_rs_tab.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "conductortempcotable (a straight line) == conductortempco, Rs(85) [ohm/m]" "$(value_of Rs)" "$rs_lin" 1e-12
sed -e "s/^analysis = .*/conductortempcotable = 0 20 1 50 1.2 100 2.0\nconductortempcotable = 1 20 1 50 1.2 100 2.0\ntemperature = 85\n&/" \
    "$SRC/plate_line_dc.ofe" > "$WORK/temp_rs_tab2.ofe"
(cd "$WORK" && "$OFE" -n 2 temp_rs_tab2.ofe > /dev/null && "$OFE_POST" > /dev/null)
rs_tab=$(value_of Rs)
(cd "$WORK" && cp "$SRC/plate_line_dc.ofe" . && "$OFE" -n 2 plate_line_dc.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "conductortempcotable : Rs(85) = 1.76 Rs(20) [ohm/m]" "$rs_tab" \
	"$(awk -v r="$(value_of Rs)" 'BEGIN { printf "%.12e", 1.76 * r }')" 1e-7
sed -e "s/^analysis = .*/conductortempco = 0 3.93e-3 20\nconductortempcotable = 0 20 1 100 1.3\n&/" \
    "$SRC/plate_line_dc.ofe" > "$WORK/temp_rs_both.ofe"
if (cd "$WORK" && "$OFE" -n 2 temp_rs_both.ofe > "$WORK/temp_rs_both.txt" 2>&1); then
	echo "  conductortempco and conductortempcotable together : accepted -> NG" >&2; status=1
elif ! grep -q "both conductortempco and conductortempcotable" "$WORK/temp_rs_both.txt"; then
	echo "  conductortempco and conductortempcotable together : rejected for a different reason -> NG" >&2; status=1
else
	echo "  conductortempco and conductortempcotable together : rejected -> OK"
fi

echo "[aniso_plate] anisotropic eps (10, 5, 2), field along z"
run_case aniso_plate
compare "C [F]" "$(value_of C)" 8.854188e-14 0.001

echo "[aniso_rot] same tensor rotated 30 deg about z (off-diagonal exy)"
run_case aniso_rot
compare "C [F]" "$(value_of C)" 8.854188e-14 0.001

# 非線形磁性体 (B-H) : 平行平板線路の 1 次元厳密解と比較する
#   H = I/W が Ampere の法則から厳密に決まるので L = B(I/W)*d/I + 2*mu0*t/(3W)
echo "[plate_line_bh] nonlinear B-H (1-D exact, secant inductance)"
for pair in "0.5 2.889308e-04" "1.0 2.000419e-04" "2.0 1.022641e-04" "5.0 4.359744e-05"; do
	set -- $pair
	cur=$1
	lexp=$2
	sed "s/^current = .*/current = $cur/" "$SRC/plate_line_bh.ofe" > "$WORK/plate_line_bh_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 plate_line_bh_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "L(I=${cur}A) [H/m]" "$(value_of Ldc)" "$lexp" 0.01
	# 収束しなかった場合はログに警告が出る
	if grep -q "did not converge" "$WORK/ofe.log"; then
		echo "  *** B-H iteration did not converge (I=$cur)" >&2
		status=1
	fi
done

# 直交異方性の非線形磁性体 : B は x 方向のみなので X 軸の曲線だけが効く
# (Y/Z には 10 倍硬い曲線を与えてあるので、軸を取り違えると大きくずれる)
echo "[plate_line_bh_aniso] per-axis B-H (only the X curve must matter)"
for pair in "0.5 2.889308e-04" "1.0 2.000419e-04" "2.0 1.022641e-04" "5.0 4.359744e-05"; do
	set -- $pair
	cur=$1
	lexp=$2
	sed "s/^current = .*/current = $cur/" "$SRC/plate_line_bh_aniso.ofe" > "$WORK/bh_aniso_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 bh_aniso_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "L(I=${cur}A) [H/m]" "$(value_of Ldc)" "$lexp" 0.01
done

# 非構造格子 (四面体)。1 次四面体は 1 次元電界を厳密に表せるので構造格子と同値
echo "[box_tet] parallel plate on a tetrahedral mesh"
run_case box_tet
compare "C [F]" "$(value_of C)" 1.7708376e-13 0.001

# 円形境界に適合するので階段近似の誤差 (構造格子で -2.11%) が消える
echo "[coax_tet] coax on a conforming tetrahedral mesh"
run_case coax_tet
compare "C [F/m]" "$(value_of C)" 1.063417e-10 0.01
compare "L [H/m]" "$(value_of L)" 2.1972246e-07 0.01

# 辺要素 (Nedelec) の自己検証。3 次元渦電流 (A-φ) の基盤
# 勾配の零空間・一様場の質量・回転場の回転回転と質量・対称性を閉形式と比較する
edge_selftest() {
	run_case "$1"
	grad=$(awk  '/gradient null space/ { print $NF }' "$WORK/ofe.log")
	mass=$(awk  '/uniform field mass/  { print $NF }' "$WORK/ofe.log")
	curl0=$(awk '/uniform field curl/  { print $NF }' "$WORK/ofe.log")
	rot=$(awk   '/rotational field/    { print $NF }' "$WORK/ofe.log")
	rotm=$(awk  '/rotational mass/     { print $NF }' "$WORK/ofe.log")
	# (d) の行は S と T の 2 値を持つ ($6 が S、$NF が T)
	syms=$(awk '/symmetry  / { print $6  }' "$WORK/ofe.log")
	symt=$(awk '/symmetry  / { print $NF }' "$WORK/ofe.log")
	for pair in "gradient-null:$grad" "mass:$mass" "uniform-curl:$curl0" \
	            "rotational-curl:$rot" "rotational-mass:$rotm" \
	            "symmetry-S:$syms" "symmetry-T:$symt"; do
		nm=${pair%%:*}
		vv=${pair#*:}
		res=$(awk -v v="$vv" 'BEGIN{ if (v == "") { print "NG (no value)"; exit }
		                             printf "%s", (v < 1e-10) ? "OK" : "NG" }')
		echo "  $nm : $vv -> $res"
		case "$res" in NG*) status=1 ;; esac
	done
	if ! grep -q "edge element self test passed" "$WORK/ofe.log"; then
		echo "  *** edge element self test failed" >&2
		status=1
	fi
}

echo "[edge_test] Nedelec edge element self test"
edge_selftest edge_test
# ゲージ固定と前処理の要約を表示する (合否は自己検証の総合判定で見る)
awk '/\(e\) spanning tree/ { print "  " $0 }
     /gradient energy/       { print "  " $0 }
     /Jacobi   :/            { print "  " $0 }
     /Hiptmair :/            { print "  " $0 }
     /-> .*fewer iterations/ { print "  " $0 }' "$WORK/ofe.log"

# 等方性材料では ν の非対角成分が恒等的に 0 で異方性項が実行されないため、
# 6 成分すべてが非零な μ でもう一度回して成分順序と対称性を検証する
echo "[edge_test_aniso] the same self test with a fully anisotropic nu"
edge_selftest edge_test_aniso

# 節点要素 (P1 / P2) の自己検証。多項式の再現性の恒等式なので機械精度で合う。
# 右辺は要素毎の閉形式で、組み立てとは独立に計算している
nodal_selftest() {	# nodal_selftest <ケース> <2 次の場を検査するか yes|no>
	run_case "$1"
	null=$(awk '/constant null space/ { print $NF }' "$WORK/ofe.log")
	lin=$(awk  '/linear    field/     { print $NF }' "$WORK/ofe.log")
	quad=$(awk '/quadratic field .*err/ { print $NF }' "$WORK/ofe.log")
	sym=$(awk  '/\(d\) symmetry/      { print $NF }' "$WORK/ofe.log")
	# (e) は 1 次と 2 次の φ で 1 行ずつ出るので、悪い方 (最大) を採る
	grd=$(awk  '/centroid gradient/   { if ($NF > m) m = $NF } END { print m + 0 }' "$WORK/ofe.log")
	list="constant-null:$null linear:$lin symmetry:$sym centroid-grad:$grd"
	[ "$2" = yes ] && list="$list quadratic:$quad"
	for pair in $list; do
		nm=${pair%%:*}
		vv=${pair#*:}
		res=$(awk -v v="$vv" 'BEGIN{ if (v == "") { print "NG (no value)"; exit }
		                             printf "%s", (v < 1e-10) ? "OK" : "NG" }')
		echo "  $nm : $vv -> $res"
		case "$res" in NG*) status=1 ;; esac
	done
	if ! grep -q "result : passed" "$WORK/ofe.log"; then
		echo "  *** nodal element self test failed" >&2
		status=1
	fi
}

echo "[nodal_test_p1] P1 stiffness matrix vs the closed-form polynomial identity"
nodal_selftest nodal_test_p1 no
# 2 次の場は 1 次要素では補間が厳密でないので実行されないこと (検査の空回り防止)
if grep -q "quadratic field .*err" "$WORK/ofe.log"; then
	echo "  *** P1 must not run the quadratic identity" >&2
	status=1
fi

echo "[nodal_test_p2] P2 (10-node tetrahedra), including the quadratic field"
nodal_selftest nodal_test_p2 yes

# 曲がった 2 次格子。中間節点を円筒面に載せてあるので、積分した体積が
# 等パラメトリック写像のヤコビアンを直接検証する。頂点だけで積分すると
# 内接多角形の体積 (-4.51e-2) になるので 290 倍ずれて必ず落ちる
echo "[nodal_test_coax] isoparametric Jacobian on a curved P2 mesh"
nodal_selftest nodal_test_coax no
compare "curved volume [m^3]" \
	"$(awk '/integrated volume/ { print $4 }' "$WORK/ofe.log")" 6.283185307e-10 0.001
# 曲がっている格子では 2 次の場の検査を飛ばすこと (飛ばさないと誤検出になる)
if ! grep -q "quadratic field : skipped" "$WORK/ofe.log"; then
	echo "  *** the curved mesh must skip the quadratic identity" >&2
	status=1
fi

# 2 次要素を通した求解の一式。電極面は 6 節点三角形なので、辺上の中間節点まで
# 固定できていないと反作用から出る Q が合わない
echo "[box_p2] parallel plate on a second-order tetrahedral mesh"
run_case box_p2
compare "C [F]" "$(value_of C)" 1.7708376e-13 0.001

# 粗い同軸で 2 次要素の効き目を測る。1 次との対で見ないと「黙って 1 次に
# 退行しても閉形式との比較が通る」状態を検出できない
echo "[coax_p2] coarse coax (nr=4, nt=12), curved second-order elements"
run_case coax_p2
compare "C [F/m]" "$(value_of C)" 1.063417e-10 0.003
compare "L [H/m]" "$(value_of L)" 2.1972246e-07 0.003
cp2=$(value_of C)
echo "[coax_p1c] the same mesh with first-order elements (control)"
run_case coax_p1c
cp1=$(value_of C)
# 1 次の誤差が 2 次の 10 倍以上あること (2 次が実際に効いている証拠)
res=$(awk -v a="$cp1" -v b="$cp2" \
	'BEGIN{ ce = 1.063417e-10
	        e1 = (a - ce) / ce; if (e1 < 0) e1 = -e1
	        e2 = (b - ce) / ce; if (e2 < 0) e2 = -e2
	        printf "P1 %+.3f%% vs P2 %+.3f%% (ratio %.1f) -> %s",
	               100 * e1, 100 * e2, e1 / e2, ((e1 > 10 * e2) ? "OK" : "NG") }')
echo "  order 2 beats order 1 : $res"
case "$res" in *NG) status=1 ;; esac

# 格子の次数に関する入力の検査 (黙って誤答を出すより弾く)
mesh_reject() {	# mesh_reject <ラベル> <ofe ファイル>
	if (cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1); then
		echo "  $1 : accepted -> NG" >&2
		status=1
	else
		echo "  $1 : rejected -> OK"
	fi
}
# 弾かれた理由まで見る (別の理由で弾かれても mesh_reject は通るので)。**使う節より前で定義すること** (dash は未定義の関数で
# exit 127 になり、検証全体が止まる — [2-D mesh] の節で踏んだ)
th_reject() {	# th_reject <ラベル> <ofe> <理由の文字列>
	mesh_reject "$1" "$2"
	if ! (cd "$WORK" && "$OFE" -n 2 "$2" 2>&1 | grep -q "$3"); then
		echo "  *** it was rejected for a different reason than: $3" >&2
		status=1
	fi
}
echo "[mesh order] inputs the solver must reject"
# 辺要素 (E / A) は四面体ならどの次数でも解ける ([A order 2] / [A order 3+])。高次の六面体・角柱 ([A hex order 2+] /
# [A prism order 2+]) とその混在 ([A mixed order 2+]) も。serendipity の格子は完全形に上げて解く
# 次数の混在 (四面体を 1 個だけ 1 次に落とす)
awk '/^[0-9]+ 11 2 / && !done { print $1, 4, 2, $4, $5, $6, $7, $8, $9; done = 1; next } { print }' \
    "$SRC/box_p2.msh" > "$WORK/mixed.msh"
sed 's/^mesh = .*/mesh = mixed.msh/' "$SRC/box_p2.ofe" > "$WORK/p2_mixed.ofe"
#   次数の違う要素は最高次数に上げて解く ([mixed orders])。直線の要素なので上げると一様な 2 次と同じ離散問題になる
mx_same() {	# mx_same <ラベル> <元の入力> <次数を混ぜた入力> : rlc.csv が一致し、ログに Mixed orders の行がある
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1)
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/mxs_a.csv" 2> /dev/null
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 "$3" > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1)
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/mxs_b.csv" 2> /dev/null
	if [ -s "$WORK/mxs_a.csv" ] && cmp -s "$WORK/mxs_a.csv" "$WORK/mxs_b.csv" && grep -q "^Mixed orders : " "$WORK/ofe.log"; then
		echo "  $1 : raised to the highest order, rlc.csv identical to the uniform mesh -> OK"
	else echo "  $1 : not raised, or differs from the uniform mesh -> NG" >&2; status=1; fi
}
cp "$SRC/box_p2.ofe" "$WORK/"
mx_same "mixed element orders (one 4-node tetrahedron among 10-node ones)" box_p2.ofe p2_mixed.ofe
# 四面体だけ 2 次で三角形が 1 次 (電極面の中間節点が固定されない)
awk '/^[0-9]+ 9 2 / { print $1, 2, 2, $4, $5, $6, $7, $8; next } { print }' \
    "$SRC/box_p2.msh" > "$WORK/tri1.msh"
sed 's/^mesh = .*/mesh = tri1.msh/' "$SRC/box_p2.ofe" > "$WORK/p2_tri1.ofe"
mesh_reject "order-2 tetrahedra with order-1 triangles" p2_tri1.ofe

# 断面 2 次元の非構造格子 (三角形が体積要素) で M / F を解く。形状は構造格子版
# plate_line_dc / plate_line_ac と同じなので同じ 1 次元厳密解が使える。
# **伝送線路軸が違う** (構造格子は z、こちらは x) ので、面内 2 軸の取り方を
# 取り違えるとここで落ちる
echo "[plate2d] parallel plate line on a 2-D (cross-section) triangular mesh"
run_case plate2d_dc
compare "Ldc [H/m]" "$(value_of Ldc)" 2.932153e-07 0.002
compare "Rs [ohm/m]" "$(value_of Rs)" 6.896552e-01 0.001

echo "[plate2d_ac] the same cross-section with the eddy-current (F) analysis"
cp "$SRC/plate2d_ac.ofe" "$WORK/"
for m in "$SRC"/*.msh; do
	[ -f "$m" ] && cp "$m" "$WORK/"
done
# freq  R[ohm/m]       L[H/m]         許容 (格子が表皮深さを刻めているので厳しい)
for pair in "1e3 6.896552e-01 2.932153e-07" \
            "1e7 1.624296e+00 2.780550e-07"; do
	set -- $pair
	sed "s/^frequency = .*/frequency = $1/" "$SRC/plate2d_ac.ofe" > "$WORK/plate2d_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 plate2d_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R(f=$1) [ohm/m]" "$(value_of Rf)" "$2" 0.002
	compare "L(f=$1) [H/m]" "$(value_of Lf)" "$3" 0.002
done

# 直接解法 (近似最小次数 + マルチフロンタル LDL^T)。**反復解法と同じ答えになること**を
# 恒等式に使う。既存のケースにそのまま適用でき、閉形式も許容誤差も要らない。
# 構造格子・非構造格子 (3 次元 / 断面 2 次元)・異方性・非線形をひと通り通す
echo "[direct] the direct solver must agree with the iterative one"
# direct_same <ケース> [nolog]
#   既定では「分解の報告がログに出ること」も見て、黙って反復解法に
#   落ちていないことを確かめる。非線形 (B-H) の内側解法だけはログハンドルを
#   渡していないので報告が出ない。そのケースは nolog を付けて値の一致だけ見る
#   (経路が通っていることは他の 8 ケースで担保している)
direct_same() {
	run_case "$1"; grep -v '^title' "$WORK/rlc.csv" > "$WORK/it.csv"
	sed 's/^analysis = /direct = 1\nanalysis = /' "$SRC/$1.ofe" > "$WORK/dir.ofe"
	if ! (cd "$WORK" && "$OFE" -n 2 dir.ofe > /dev/null && "$OFE_POST" > /dev/null); then
		echo "  $1 : the direct run failed -> NG" >&2
		status=1
		return
	fi
	if [ "$2" != nolog ] && ! grep -q "direct : sparse" "$WORK/ofe.log"; then
		echo "  $1 : the direct solver was not used -> NG" >&2
		status=1
		return
	fi
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/di.csv"
	if cmp -s "$WORK/it.csv" "$WORK/di.csv"; then
		echo "  $1 : identical -> OK"
	else
		echo "  $1 : differ -> NG" >&2
		diff "$WORK/it.csv" "$WORK/di.csv" | head -4 >&2
		status=1
	fi
}
direct_same parallel_plate
direct_same resistor_bar
direct_same aniso_plate
direct_same plate_line_dc
direct_same box_tet
direct_same coax_tet
direct_same plate2d_dc
direct_same plate2d_p2
direct_same plate2d_p3
# 非線形 (B-H) の内側でも使えること (内側解法はログを取らないので nolog)
direct_same plate_line_bh nolog
# **並べ替えが効いていることも見る。** 並べ替えは性能のためだけなので、壊れても答えは正しいままで、
# 値の一致では何も検査できない。L の要素の数とフロントの数を assert する (整数の計算なので OS に依らず
# 決まる。改良して小さくなるのは構わない)。上限は実測 + 2%。埋め込んだ誤りの実測は README の「直接解法」
direct_run() {	# direct_run <ケース> <スレッド数> : 結果は $WORK/ofe.log / ofe.out
	sed 's/^analysis = /direct = 1\nanalysis = /' "$SRC/$1.ofe" > "$WORK/dord.ofe"
	(cd "$WORK" && "$OFE" -n "$2" dord.ofe > /dev/null 2>&1)
}
fill_check() {	# fill_check <ケース> <L の要素の数の上限> <フロントの数の上限>
	if ! direct_run "$1" 2; then
		echo "  fill on $1 : the run failed -> NG" >&2; status=1; return
	fi
	res=$(awk -v cap="$2" -v cf="$3" '
		/direct : sparse/ && (z == "") { for (i = 1; i <= NF; i++) { if ($i == "nonzeros") z = $(i+2) + 0; if ($i == "fronts") f = $(i+2) + 0 } }
		END { if (z == "") { printf "NG (no report)"; exit }
		      printf "%s (%d nonzeros <= %d, %d fronts <= %d)", ((z <= cap + 0) && (f <= cf + 0)) ? "OK" : "NG", z, cap, f, cf }' "$WORK/ofe.log")
	echo "  fill of the factor on $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
for m in "$SRC"/*.msh; do [ -f "$m" ] && cp "$m" "$WORK/"; done
fill_check parallel_plate 136200 71
fill_check coax_tet 74100 131
fill_check box_tet 23600 32
fill_check box_p2 23200 34
# **以前の方式 (スカイライン) では大きすぎて断っていた箱** (30 x 30 x 30 分割、抵抗の厳密解 d / (σ A))。
# フロントが大きいので OpenMP の経路も通る。演算の順はスレッド数に依らないので ofe.out は 1 / 4 スレッドでバイト一致
sed 's/^analysis = /direct = 1\nanalysis = /; s/^xmesh.*/xmesh = 0 30 1e-3/; s/^ymesh.*/ymesh = 0 30 1e-3/; s/^zmesh.*/zmesh = 0 30 0.2e-3/' \
	"$SRC/resistor_bar.ofe" > "$WORK/dbig.ofe"
if (cd "$WORK" && "$OFE" -n 1 dbig.ofe > /dev/null && cp ofe.out dbig1.out && "$OFE" -n 4 dbig.ofe > /dev/null && "$OFE_POST" > /dev/null); then
	compare "direct, 30 x 30 x 30 cells : R = d / (sigma A) [ohm]" "$(value_of R)" 0.2 1e-8
	if cmp -s "$WORK/dbig1.out" "$WORK/ofe.out"; then
		echo "  direct, 30 x 30 x 30 cells : 1 and 4 threads give a byte-identical ofe.out : OK"
	else
		echo "  direct, 30 x 30 x 30 cells : the answer depends on the number of threads -> NG" >&2; status=1
	fi
else
	echo "  direct, 30 x 30 x 30 cells : the run failed -> NG" >&2; status=1
fi
# L が大きすぎる格子は、確保する前に見積もりを書いて断る
sed 's/ 30 / 70 /' "$WORK/dbig.ofe" > "$WORK/dhuge.ofe"
if (cd "$WORK" && "$OFE" -n 2 dhuge.ofe > dhuge.txt 2>&1); then
	echo "  a mesh whose factor needs several GB was accepted -> NG" >&2; status=1
elif grep -q "the factor is too large" "$WORK/dhuge.txt"; then
	echo "  a mesh whose factor needs several GB is refused with the estimate : OK"
else
	echo "  a mesh whose factor needs several GB : wrong message -> NG" >&2; status=1
fi

# 複素対称系 (F / A) の直接解法 (**LDL^T**)。
#
# 実対称のときと違い rlc.csv はバイト単位では一致しない。この系は
# ‖A‖‖x‖ >> ‖b‖ (低周波では ωM << K) なので、後退安定な分解でも相対残差は
# 1e-11 程度で頭打ちになり、COCG とは最後の 1 桁が違い得る。そこで
# 「同じ答えに落ちること」を相対誤差で見て、**分解が破綻していないことは
# ログの残差で別に assert する** (値の一致だけだと、両方が同じくらい
# 間違っている可能性を排除できない)
echo "[direct F/A] the complex-symmetric (LDL^T) direct solver"
direct_close() {	# direct_close <ラベル> <反復の .ofe> <直接の .ofe> <許容>
	if ! (cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null && "$OFE_POST" > /dev/null); then
		echo "  $1 : the iterative run failed -> NG" >&2
		status=1
		return
	fi
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/it.csv"
	if ! (cd "$WORK" && "$OFE" -n 2 "$3" > /dev/null && "$OFE_POST" > /dev/null); then
		echo "  $1 : the direct run failed -> NG" >&2
		status=1
		return
	fi
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/di.csv"
	if ! grep -q "direct : sparse" "$WORK/ofe.log"; then
		echo "  $1 : the direct solver was not used -> NG" >&2
		status=1
		return
	fi
	# 分解の残差 (ソルバーが自分で計算してログに出したもの)。黙って反復解法に
	# 落ちていれば行そのものが無いので、そこも NG にする
	res=$(awk '$NF == "direct" { r = $(NF - 1) + 0; if (r > m) m = r; n++ }
		END { if (n == 0) printf "NG (no residual reported)"
		      else printf "%s (max %.2e over %d solves)", ((m < 1e-8) ? "OK" : "NG"), m, n }' \
		"$WORK/ofe.log")
	echo "  $1 : factorization residual $res"
	case "$res" in NG*) status=1 ;; esac
	# 反復解法との一致 (rlc.csv の全成分の最大相対差)
	res=$(awk -F, -v tol="$4" '
		NR == FNR { a[FNR] = $0; next }
		{ n = split(a[FNR], p, ",")
		  if (n != NF) { bad = 1; exit }
		  for (i = 1; i <= NF; i++) {
			if (($i + 0 != $i) || (p[i] + 0 != p[i])) {
				if ($i != p[i]) bad = 1		# 名前の行が食い違った
				continue
			}
			d = $i - p[i]; if (d < 0) d = -d
			s = ($i < 0) ? -$i : $i
			t = (p[i] < 0) ? -p[i] : p[i]
			if (t > s) s = t
			if ((s > 0) && ((d / s) > m)) m = d / s
		  }
		}
		END { if (bad || (FNR == 0)) printf "NG (the two outputs differ in shape)"
		      else printf "%s (max %.1e)", ((m <= tol) ? "OK" : "NG"), m }' \
		"$WORK/it.csv" "$WORK/di.csv")
	echo "  $1 : agrees with the iterative solver $res"
	case "$res" in NG*) status=1 ;; esac
}
# (a) 構造格子の断面 2 次元 (F、表皮効果)
cp "$SRC/plate_line_ac.ofe" "$WORK/"
sed 's/^analysis = /direct = 1\nanalysis = /' "$SRC/plate_line_ac.ofe" > "$WORK/dir_f.ofe"
direct_close "plate_line_ac (structured, F)" plate_line_ac.ofe dir_f.ofe 1e-6
# (b) 非構造格子 (三角形) の F。断面 2 次元の CRS パターンを通す
cp "$SRC/plate2d_ac.ofe" "$WORK/"
sed 's/^analysis = /direct = 1\nanalysis = /' "$SRC/plate2d_ac.ofe" > "$WORK/dir_f2.ofe"
direct_close "plate2d_ac (triangles, F)" plate2d_ac.ofe dir_f2.ofe 1e-6
# (c) 3 次元 A-φ 連成 (辺 + 節点の混在した行列)。**ゲージ固定が要る** ので
#     反復側も gauge = 1 で回し、違いが解法だけになるようにする
sed 's/^analysis = /gauge = 1\nanalysis = /' "$SRC/bar_eddy.ofe" > "$WORK/g1_a.ofe"
sed 's/^analysis = /gauge = 1\ndirect = 1\nanalysis = /' "$SRC/bar_eddy.ofe" > "$WORK/dir_a.ofe"
direct_close "bar_eddy (3-D A-phi, gauge = 1)" g1_a.ofe dir_a.ofe 1e-6

# ゲージを固定しない A-φ は (A, φ) -> (A + Gψ, φ - jωψ) で不変な**特異系**。
# COCG は右辺が値域に入るので収束するが、分解はピボットが 0 になって成立しない。
# 黙って壊れた答えを返さずに入力段で弾くこと
sed 's/^analysis = /direct = 1\nanalysis = /' "$SRC/bar_eddy.ofe" > "$WORK/dir_a0.ofe"
mesh_reject "direct = 1 with analysis A and no gauge" dir_a0.ofe
if ! (cd "$WORK" && "$OFE" -n 2 dir_a0.ofe 2>&1 | grep -q "requires gauge = 1"); then
	echo "  *** it was rejected for a different reason than the missing gauge" >&2
	status=1
fi

# ---- 反復解法のマルチグリッドの前処理 (multigrid = 1) ----
#
# 前処理は答えを変えないので、値の一致だけでは何も検査できない。**反復回数**を見る :
#   (a) 格子を 2 倍に細かくしても増えない (対角の前処理では 434 回 -> 873 回)
#   (b) 薄い層 (縦横比 100) でも少ない — 強いつながりの判定の誤りはここで大きく出る (22 回 -> 171 回)
#   (c) 高次の要素・複素対称の F・Newton・J-A・過渡解析・熱伝導の経路でも効いている
# 上限は実測 + 2 割程度。値は対角の前処理と rlc.csv / ofe_transient.csv の数字ごとに 1e-7 以内
echo "[multigrid] algebraic multigrid preconditioner : iteration counts and unchanged results"
for m in "$SRC"/*.msh; do [ -f "$m" ] && cp "$m" "$WORK/"; done
mg_diff() {	# mg_diff <a> <b> : 数字ごとの相対差の最大 (数の個数が違えば DIFFERENT)
	awk 'FNR == NR { a[++n] = $0; next } { b[++m] = $0 }
		END { if ((n != m) || (n == 0)) { print "DIFFERENT"; exit }
			for (i = 1; i <= n; i++) { k = split(a[i], x, /[ ,]+/); l = split(b[i], y, /[ ,]+/)
				if (k != l) { print "DIFFERENT"; exit }
				for (j = 1; j <= k; j++) if (x[j] != y[j]) { u = x[j] + 0; v = y[j] + 0
					if ((x[j] !~ /^[-+0-9.]/) || (u == 0)) { print "DIFFERENT"; exit }
					d = (u - v) / u; if (d < 0) d = -d; if (!(d <= e)) e = d } }
			printf "%.1e", e }' "$1" "$2"
}
mg_check() {	# mg_check <ラベル> <入力> <平均の反復回数の上限> <使った階層の数 (- なら見ない)> [<比べるファイル>]
	f=${5:-rlc.csv}
	# 前処理が壊れて収束しないときに既定の上限まで回さない
	awk '/^analysis/ { print "multigrid = 1" } /^solver =/ { $3 = 2000 } { print }' "$2" > "$WORK/mg1.ofe"
	cp "$2" "$WORK/mg0.ofe"
	rm -f "$WORK/mg0.out" "$WORK/mg1.out"
	for k in 0 1; do
		rm -f "$WORK/ofe.log" "$WORK/$f"
		(cd "$WORK" && "$OFE" -n 2 mg$k.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1 && sed 's/,[0-9]*$//' "$f" > mg$k.out) || true	# 末尾の整数の列は反復回数
	done
	d=$(mg_diff "$WORK/mg0.out" "$WORK/mg1.out" 2> /dev/null || true)
	res=$(awk -v cap="$3" -v h="$4" -v d="$d" '/^multigrid :/ { nh = $3; it = $7 }
		END { ok = (it != "") && (it + 0 <= cap + 0) && (d != "") && (d != "DIFFERENT") && (d + 0 <= 1e-7) && ((h == "-") || (nh + 0 == h + 0))
			printf "%s (%s iterations on average <= %s, %s hierarchies, difference %s)", ok ? "OK" : "NG", it, cap, nh, d }' "$WORK/ofe.log" 2> /dev/null || true)
	echo "  $1 : ${res:-NG (no log)}"
	case "$res" in OK*) ;; *) status=1 ;; esac
}
sed 's/^analysis = .*/analysis = C/' "$SRC/microstrip.ofe" > "$WORK/mgm1.ofe"
sed 's/^xmesh.*/xmesh = -4e-3 60 -1e-3 160 1e-3 60 4e-3/; s/^ymesh.*/ymesh = 0 32 0.4e-3 4 0.435e-3 120 4e-3/; s/^zmesh.*/zmesh = 0 2 1e-4/' "$WORK/mgm1.ofe" > "$WORK/mgm2.ofe"
mg_check "microstrip" "$WORK/mgm1.ofe" 15 1
mg_check "microstrip, every cell halved" "$WORK/mgm2.ofe" 19 1
mg_check "coupled_microstrip (C and L, 2 ports : the hierarchy is reused)" "$SRC/coupled_microstrip.ofe" 15 2
mg_check "plate_line_dc (cells of aspect ratio 100)" "$SRC/plate_line_dc.ofe" 27 1
mg_check "coax_p3 (order-3 tetrahedra)" "$SRC/coax_p3.ofe" 33 2
mg_check "plate2d_p2 (6-node triangles, M)" "$SRC/plate2d_p2.ofe" 22 1
mg_check "plate_line_ac (F, complex symmetric)" "$SRC/plate_line_ac.ofe" 15 1
mg_check "plate2d_ac (F, triangles)" "$SRC/plate2d_ac.ofe" 20 1
mg_check "plate_line_bh (Newton)" "$SRC/plate_line_bh.ofe" 31 -
mg_check "strip_ja_loop (hysteresis)" "$SRC/strip_ja_loop.ofe" 23 -
mg_check "lamination_step (M, transient, eddy currents)" "$SRC/lamination_step.ofe" 27 1 ofe_transient.csv
mg_check "thermal_neck (electro-thermal)" "$SRC/thermal_neck.ofe" 14 -
# 前処理はスレッド数に依らない (反復回数が同じ)
for n in 1 4; do
	awk '/^analysis/ { print "multigrid = 1" } { print }' "$WORK/mgm2.ofe" > "$WORK/mg1.ofe"
	(cd "$WORK" && "$OFE" -n $n mg1.ofe > /dev/null 2>&1) || true
	eval "mg_n$n=\$(awk '/^multigrid :/ { print \$7 }' \"\$WORK/ofe.log\")"
done
if [ -n "$mg_n1" ] && [ "$mg_n1" = "$mg_n4" ]; then echo "  1 and 4 threads take the same number of iterations : OK ($mg_n1)"
else echo "  1 and 4 threads take $mg_n1 / $mg_n4 iterations -> NG" >&2; status=1; fi
# 既定では使わない
if (cd "$WORK" && "$OFE" -n 2 mgm1.ofe > /dev/null 2>&1) && ! grep -q multigrid "$WORK/ofe.log"; then echo "  off by default : OK"
else echo "  off by default -> NG" >&2; status=1; fi
awk '/^analysis/ { print "multigrid = 1"; print "direct = 1" } { print }' "$SRC/parallel_plate.ofe" > "$WORK/mgx.ofe"
if (cd "$WORK" && "$OFE" -n 2 mgx.ofe > mgx.txt 2>&1); then echo "  multigrid with direct : accepted -> NG" >&2; status=1
elif grep -q "cannot be combined with direct = 1" "$WORK/mgx.txt"; then echo "  multigrid with direct : rejected -> OK"
else echo "  multigrid with direct : wrong message -> NG" >&2; status=1; fi
# 辺要素の A-φ (1 次) : Hiptmair-Xu の補助空間の前処理。誤りはここでも反復回数にだけ出る
#   (a) 棒の格子を 2 倍に細かくしても増えない (対角の前処理では 403 回 -> 803 回)
#   (b) 空気層 (σ = 0) と、10^4 倍高い周波数 (質量が勝つ系。対角の前処理では 2 万回でも収束しない)
#   (c) 六面体・角柱・ピラミッドの混在、過渡解析 (実対称の系)、B-H、交流の発熱
sed 's/^frequency = .*/frequency = 1e4/' "$SRC/bar_eddy.ofe" > "$WORK/mga1.ofe"
python3 "$SRC/mkmesh.py" bar "$WORK/mga_bar2.msh" --nx 48 --ny 4 --nz 48 > /dev/null 2>&1 || true
sed 's/^mesh = .*/mesh = mga_bar2.msh/' "$WORK/mga1.ofe" > "$WORK/mga2.ofe"
mg_check "bar_eddy (A, order-1 tetrahedra)" "$WORK/mga1.ofe" 55 1
if [ -s "$WORK/mga_bar2.msh" ]; then mg_check "bar_eddy, every cell halved (85 k unknowns)" "$WORK/mga2.ofe" 58 1
else echo "  bar_eddy, every cell halved : skipped (no python3)"; fi
mg_check "bar_air (A with a non-conducting layer)" "$SRC/bar_air.ofe" 50 1
mg_check "bar_hexprism (A, mixed hexahedra and prisms)" "$SRC/bar_hexprism.ofe" 47 1
sed 's/^mesh = .*/mesh = bar_pyr_a.msh/' "$WORK/mga1.ofe" > "$WORK/mga3.ofe"
mg_check "bar_pyr (A, pyramids)" "$WORK/mga3.ofe" 42 1
awk '/^frequency/ { next } /^analysis/ { print "transient = 1e-5 20" } { print }' "$SRC/bar_eddy.ofe" > "$WORK/mga4.ofe"
mg_check "bar_eddy (A, transient : one hierarchy for all steps)" "$WORK/mga4.ofe" 48 1 ofe_transient.csv
mg_check "bar_air_bh (A, nonlinear)" "$SRC/bar_air_bh.ofe" 49 -
mg_check "thermal_ac (A, AC heating)" "$SRC/thermal_ac.ofe" 26 -
awk '/^analysis/ { print "multigrid = 1" } /^solver =/ { $3 = 2000 } { print }' "$SRC/bar_air.ofe" | sed 's/^frequency = .*/frequency = 1e8/' > "$WORK/mga5.ofe"
(cd "$WORK" && "$OFE" -n 2 mga5.ofe > /dev/null 2>&1) || true
res=$(awk '/^  port1 / { it = $2; c = $4 } END { printf "%s (%s iterations <= 130)", ((c == "converged") && (it + 0 <= 130)) ? "OK" : "NG", it }' "$WORK/ofe.log" 2> /dev/null || true)
echo "  bar_air at 100 MHz : ${res:-NG (no log)}"
case "$res" in OK*) ;; *) status=1 ;; esac
# 前の解から始める交流の発熱 : 内側の許容を詰め忘れると外側の反復が揺れで止まらない (27 回 -> 38 回、答えは同じ)
awk '/^thermal =/ { print "thermal = 940"; next } /^frequency/ { print "frequency = 1e7"; next } /^analysis/ { print "multigrid = 1" }
	/^solver =/ { print "solver = 2000 1000 1e-9"; next } { print }' "$SRC/thermal_ac.ofe" > "$WORK/mga6.ofe"
(cd "$WORK" && "$OFE" -n 2 mga6.ofe > /dev/null 2>&1) || true
res=$(awk '/converged in/ { it = $3 } END { printf "%s (%s outer iterations <= 31)", ((it != "") && (it + 0 <= 31)) ? "OK" : "NG", it }' "$WORK/ofe.log" 2> /dev/null || true)
echo "  thermal_ac at 10 MHz, 940 A (warm start) : ${res:-NG (no log)}"
case "$res" in OK*) ;; *) status=1 ;; esac
# 高次の辺要素 (2〜7 次) : 頂点の 1 次のベクトル場への写像 + 自由度のブロックの平滑化。写像・ブロックの誤りも回数にだけ出る
#   (a) 2 次の四面体 (粗い棒と細かい棒)  (b) 種別ごと (四面体・六面体・角柱・混在) の写像
#   (c) 空気層 (勾配の自由度の行が 0)  (d) 1 Hz (ブロックの勾配の方向がほぼ特異。対角を重くし忘れると収束しない)
#   (e) 過渡解析・交流の発熱・1 次の六面体の J-A の経路  (f) 6 次 (対角の前処理では収束しない) が厳密解の R に合うこと
mg_bar() {	# mg_bar <格子> <周波数> <上限> <階層の数> <列番号 1 個あたりの値の数の下限>
	cp "$SRC/$1.msh" "$WORK/"
	b=bar_eddy; case "$1" in bar_air*) b=bar_air;; esac
	sed "s/^mesh = .*/mesh = $1.msh/; s/^frequency = .*/frequency = $2/; s/^solver = .*/solver = 100000 20000 1e-10/" "$SRC/$b.ofe" > "$WORK/mgb.ofe"
	mg_check "$1 (A, high order) at $2 Hz" "$WORK/mgb.ofe" "$3" "$4"
	# 写像の恒等式 : u = ∇(x_j x_k) は頂点の 1 次の場なので、丸めを除いて S u = 0 と (ゲージの零空間から) T u = TG (x_j x_k)
	# (写像の誤りは粗い格子では回数にほとんど出ない)
	res=$(awk '/vertex map defect/ { d = $NF; n++ } END { printf "%s (%s)", ((n > 0) && (d + 0 <= 1e-11)) ? "OK" : "NG", d }' "$WORK/ofe.log" 2> /dev/null || true)
	echo "    vertex map, gradients of quadratics are in the gauge null space : ${res:-NG (no log)}"
	case "$res" in OK*) ;; *) status=1 ;; esac
	# ブロックの行は列番号を 1 組だけ持つ (細かい段の積の速さの元。壊れても答えも回数も同じで遅いだけ。整数の比なので OS に依らない)
	res=$(sed -n 's/.*smoothing blocks (\([0-9.]*\) values per column index).*/\1/p' "$WORK/ofe.log" 2> /dev/null |
		awk -v m="$5" '{ v = $1; n++ } END { printf "%s (%s, at least %s)", ((n > 0) && (v + 0 >= m)) ? "OK" : "NG", v, m }' || true)
	echo "    stored values per column index : ${res:-NG (no log)}"
	case "$res" in OK*) ;; *) status=1 ;; esac
}
mg_bar bar_tet2c 1e5 59 1 1.5
mg_bar bar_tet2 1e5 80 1 1.5
mg_bar bar_ho3 1e5 62 1 2.8
mg_bar bar_hex3 1e5 30 1 14.7
mg_bar bar_prismx3 1e5 54 1 4.6
mg_bar bar_mix_tri3 1e5 64 1 4.4
mg_bar bar_hex5c 1e5 42 1 79.6
mg_bar bar_air_yw_p2 1e5 64 1 1.4
mg_bar bar_air_ho3c 1e5 69 1 3.1
mg_bar bar_ho3 1 59 1 2.8
mg_bar bar_prismx3 1 48 1 4.6
mg_bar bar_hex3 1e8 29 1 14.7
for m in bar_tet2c bar_hex3; do
	sed "s/^mesh = .*/mesh = $m.msh/" "$WORK/mga4.ofe" > "$WORK/mga7.ofe"
	mg_check "$m (A, high order, transient)" "$WORK/mga7.ofe" 40 1 ofe_transient.csv
done
cp "$SRC/bar_prism.msh" "$WORK/"
awk '/^frequency/ { next } /^solver =/ { print "solver = 100000 20000 1e-11"; next } /^mesh =/ { print "mesh = bar_prism.msh"; next }
	/^analysis/ { print "voltage = 1e-4"; print "transient = 2e-5 5"; print "ja = 2 14700014700.0147 1e8 0 1e6 0.999999"; print "nlsolver = 50 1e-9 1" }
	{ print }' "$SRC/bar_eddy.ofe" > "$WORK/mga10.ofe"
mg_check "bar_prism (A, order-1 prisms with J-A, transient)" "$WORK/mga10.ofe" 32 - ofe_transient.csv
cp "$SRC/bar_hex2.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_hex2.msh/' "$SRC/thermal_ac.ofe" > "$WORK/mga8.ofe"
mg_check "bar_hex2 (A, high order, AC heating)" "$WORK/mga8.ofe" 9 -
cp "$SRC/bar_hex6c.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_hex6c.msh/; s/^solver = .*/solver = 300 100 1e-8/; s/^analysis/multigrid = 1\nanalysis/' "$SRC/bar_eddy.ofe" > "$WORK/mga9.ofe"
(cd "$WORK" && "$OFE" -n 2 mga9.ofe > /dev/null 2>&1) || true
res=$(awk '/^  port1 / { it = $2; c = $4 } / R = / { for (i = 1; i < NF; i++) if ($i == "R") r = $(i + 2) }
	END { e = r / 3.24859232e-04 - 1; if (e < 0) e = -e; ok = (c == "converged") && (it + 0 <= 62) && (r != "") && (e <= 1e-6)
		printf "%s (%s iterations <= 62, R against the exact solution %.1e)", ok ? "OK" : "NG", it, e }' "$WORK/ofe.log" 2> /dev/null || true)
echo "  bar_hex6c (A, order 6, iterative) : ${res:-NG (no log)}"
case "$res" in OK*) ;; *) status=1 ;; esac
# スレッド数に依らない (要素ごとの写像の担当、ブロック、べき乗法の和)
sed 's/^mesh = .*/mesh = bar_ho3.msh/; s/^analysis/multigrid = 1\nanalysis/' "$SRC/bar_eddy.ofe" > "$WORK/mgt.ofe"
for k in 1 4; do
	(cd "$WORK" && "$OFE" -n $k mgt.ofe > /dev/null 2>&1 && awk '/^  port1 / { print $2, $4 }' ofe.log > mgt$k.txt) || true
done
if [ -s "$WORK/mgt1.txt" ] && cmp -s "$WORK/mgt1.txt" "$WORK/mgt4.txt"; then echo "  bar_ho3 : 1 and 4 threads take the same number of iterations : OK"
else echo "  bar_ho3 : 1 and 4 threads take different numbers of iterations -> NG" >&2; status=1; fi
# 2 次の四面体の要素の行列は並列に作って直列に足すので、直接解法なら ofe.out は 1 / 4 スレッドでバイト一致
sed 's/^mesh = .*/mesh = bar_tet2c.msh/; s/^analysis/gauge = 1\ndirect = 1\nanalysis/' "$SRC/bar_eddy.ofe" > "$WORK/mgp.ofe"
if (cd "$WORK" && "$OFE" -n 1 mgp.ofe > /dev/null && cp ofe.out mgp1.out && "$OFE" -n 4 mgp.ofe > /dev/null) && cmp -s "$WORK/ofe.out" "$WORK/mgp1.out"; then
	echo "  bar_tet2c (order 2, direct) : 1 and 4 threads give a byte-identical ofe.out : OK"
else echo "  bar_tet2c (order 2, direct) : 1 and 4 threads give different ofe.out -> NG" >&2; status=1; fi
# 効かない解析では警告が 1 件、効く解析では出ない (熱連成の A は熱の系で効く。1 次の E は Hiptmair の節点の補助系で効く)
sed 's/^mesh = .*/mesh = bar_tet2c.msh/; s/^analysis = A/analysis = E/; /^frequency/d; /^solver/d' "$SRC/bar_eddy.ofe" > "$WORK/mg_e2.ofe"
for c in "bar_eddy 0" "bar_eddy 1 gauge" "bar_tet2 0" "nodal_test_p1 1" "edge_test 0" "mg_e2 1" "box_tet 0" "thermal_ac 0"; do
	set -- $c
	src="$SRC/$1.ofe"
	[ -f "$WORK/$1.ofe" ] && src="$WORK/$1.ofe"
	[ -f "$src" ] || { sed "s/^mesh = .*/mesh = $1.msh/" "$SRC/bar_eddy.ofe" > "$WORK/mgy.ofe"; src="$WORK/mgy.ofe"; }
	awk -v g="${3:-}" '/^analysis/ { print "multigrid = 1"; if (g != "") print "gauge = 1" } { print }' "$src" > "$WORK/mgx.ofe"
	nw=$( (cd "$WORK" && "$OFE" -n 2 mgx.ofe 2>&1) | grep -c "warning : multigrid has no effect" || true)
	if [ "$nw" = "$2" ]; then echo "  $1 ${3:-} : $nw no-effect warning(s) : OK"
	else echo "  $1 ${3:-} : $nw no-effect warning(s), expected $2 -> NG" >&2; status=1; fi
done
# MPI : 行列ベクトル積の分散 (1) と行列の分散 (2、階層を作る間だけ全体を集める) でも直列とバイト一致
# root のコンテナでは mpirun が既定で止まるので許す ([mpi] の節と同じ)
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
sed 's/^analysis = /multigrid = 1\nmpisolve = 2\nanalysis = /' "$SRC/coax_tet.ofe" > "$WORK/mgp.ofe"
if command -v mpirun > /dev/null 2>&1 && (cd "$WORK" && "$OFE" -n 1 mgp.ofe > /dev/null 2>&1); then
	for m in bar_tet2c bar_hex3; do sed "s/^mesh = .*/mesh = $m.msh/" "$SRC/bar_eddy.ofe" > "$WORK/mgp_$m.ofe"; done
	for c in coax_tet plate2d_ac plate_line_bh thermal_conv bar_air mgp_bar_tet2c mgp_bar_hex3; do
		src="$SRC/$c.ofe"
		[ -f "$src" ] || src="$WORK/$c.ofe"
		for k in 1 2; do
			awk -v k=$k '/^analysis/ { print "multigrid = 1"; print "mpisolve = " k } { print }' "$src" > "$WORK/mgp.ofe"
			rm -f "$WORK/ofe.out" "$WORK/mgp.out"
			(cd "$WORK" && "$OFE" -n 1 mgp.ofe > /dev/null 2>&1 && mv ofe.out mgp.out) || true
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 1 mgp.ofe > /dev/null 2>&1) || true
			if [ -s "$WORK/mgp.out" ] && cmp -s "$WORK/mgp.out" "$WORK/ofe.out" && grep -q "^multigrid :" "$WORK/ofe.log"; then
				echo "  mpisolve = $k, np = 2 : $c with multigrid gives a byte-identical ofe.out : OK"
			else echo "  mpisolve = $k, np = 2 : $c with multigrid differs from the serial run -> NG" >&2; status=1; fi
		done
	done
else
	echo "  multigrid with MPI : skipped (no mpirun or a build without MPI)"
fi


# Gmsh ASCII 4.1 形式の読み込み。**同じ形状を 2.2 と 4.1 で書いた結果が
# 完全に一致すること**を恒等式に使う (閉形式は要らないうえ、これ以上厳密な
# 検査は無い)。4.1 は要素の行に物理タグが無く $Entities に付くので、
# そこを読み落とすと全要素のタグが 0 になって材料も電極も割り当たらない
echo "[gmsh 4.1] the same mesh in 2.2 and 4.1 must give identical results"
same_mesh() {	# same_mesh <ラベル> <ofe(2.2)> <ofe(4.1)>
	run_case "$2"; cp "$WORK/rlc.csv" "$WORK/a.csv"
	run_case "$3"; cp "$WORK/rlc.csv" "$WORK/b.csv"
	# title 行だけはファイル名由来で違うので外す
	grep -v '^title' "$WORK/a.csv" > "$WORK/a2.csv"
	grep -v '^title' "$WORK/b.csv" > "$WORK/b2.csv"
	if cmp -s "$WORK/a2.csv" "$WORK/b2.csv"; then
		echo "  $1 : identical -> OK"
	else
		echo "  $1 : differ -> NG" >&2
		diff "$WORK/a2.csv" "$WORK/b2.csv" | head -4 >&2
		status=1
	fi
}
same_mesh "3-D tetrahedral mesh (box_tet)" box_tet box_tet_41
same_mesh "2-D triangular mesh (plate2d)" plate2d_dc plate2d_41
# $Entities を落とすと物理タグが全部 0 になる。黙って解かずに落ちること
awk '/^\$Entities/ { skip = 1 } /^\$EndEntities/ { skip = 0; next } !skip { print }' \
    "$SRC/box_tet_41.msh" > "$WORK/noent.msh"
sed 's/^mesh = .*/mesh = noent.msh/' "$SRC/box_tet_41.ofe" > "$WORK/noent.ofe"
mesh_reject "Gmsh 4.1 without \$Entities" noent.ofe
# ヘッダだけバイナリを名乗って中身が ASCII のファイルは弾くこと。
# バイナリを読めるようになった今でも、これは黙って誤読してはいけない形
sed 's/^4.1 0 8$/4.1 1 8/' "$SRC/box_tet_41.msh" > "$WORK/bin.msh"
sed 's/^mesh = .*/mesh = bin.msh/' "$SRC/box_tet_41.ofe" > "$WORK/bin.ofe"
mesh_reject "ASCII content with a binary header" bin.ofe
if ! (cd "$WORK" && "$OFE" -n 2 bin.ofe 2>&1 | grep -q "content is ASCII"); then
	echo "  *** it was rejected for a different reason than the false header" >&2
	status=1
fi

# 六面体 (8 節点、等パラメトリック) の非構造格子。
#
# 検証は 3 段に分ける。**どの検査がどの誤りで落ちるか**が違うため:
#   (a) 直方体   : 閉形式と全桁一致 (要素・組み立て・電極が通っていること)
#   (b) 剛体回転 : (a) と全桁一致。回すと軸に平行でなくなるので、ヤコビアンの
#                  逆行列の転置はここでだけ落ちる (実測 -17.7%)
#   (c) ゆがみ   : analysis = P の線形場の恒等式。**平行六面体では
#                  ヤコビアンが要素内で一定**になるので、(a) も (b) も
#                  「J を要素中心で 1 回だけ評価する」誤りを検出できない
#                  (実測: どちらも 1 桁も動かない)。ゆがんだ格子でだけ 4.7% ずれる
#   (d) 同軸     : 曲がった (アフィンでない) 形状で閉形式と比較。ただし回転対称
#                  なので (c) の誤りはここでも検出できない (要素行列が 3% 違っても
#                  解が theta に依らず相殺する)
echo "[hexahedra] 8-node isoparametric hexahedral meshes"
run_case box_hex
compare "C (hex box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
grep -v '^title' "$WORK/rlc.csv" > "$WORK/hexa.csv"
# 剛体回転しても合同な離散問題なので全桁一致すること
sed 's/^mesh = .*/mesh = box_hex_rot.msh/' "$SRC/box_hex.ofe" > "$WORK/hexrot.ofe"
(cd "$WORK" && "$OFE" -n 2 hexrot.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/hexb.csv"
if cmp -s "$WORK/hexa.csv" "$WORK/hexb.csv"; then
	echo "  rigidly rotated mesh gives the identical answer : OK"
else
	echo "  rigidly rotated mesh differs -> NG" >&2
	diff "$WORK/hexa.csv" "$WORK/hexb.csv" | head -4 >&2
	status=1
fi
# ゆがんだ格子での自己検証 (analysis = P)。恒等式は機械精度で成り立つ
cp "$SRC/nodal_test_hex.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 nodal_test_hex.ofe > /dev/null)
res=$(awk '/linear field/ { for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
	/rel. diff/ { for (i = 1; i <= NF; i++) if ($i == "diff") v = $(i+2) }
	/^  warp/ { w = $3 }
	END { if ((e == "") || (v == "")) { printf "NG (no report)"; exit }
	      printf "%s (linear %s, volume %s, warp %s)",
	             (((e + 0) < 1e-12) && ((v + 0) < 1e-12) && ((w + 0) > 1e-3)) ? "OK" : "NG",
	             e, v, w }' "$WORK/ofe.log")
echo "  distorted mesh : the linear-field identity holds : $res"
case "$res" in NG*) status=1 ;; esac
# 曲がった (アフィンでない) 六面体を閉形式と比べる
run_case coax_hex
compare "C' (hex coax) [F/m]" "$(value_of C)" 1.063417e-10 0.01
compare "L' (hex coax) [H/m]" "$(value_of L)" 2.197225e-07 0.01
# 四面体と六面体の混在は弾くこと (要素種別で分岐しているので黙って通してはいけない)。
# 六面体の格子に四面体を 1 個だけ足す
awk '/^\$Elements/ { print; getline; print $1 + 1
                     print "9999 4 2 1 1 1 2 3 4"; next } { print }' \
    "$SRC/box_hex.msh" > "$WORK/mix.msh"
sed 's/^mesh = .*/mesh = mix.msh/' "$SRC/box_hex.ofe" > "$WORK/mix.ofe"
mesh_reject "a mesh mixing tetrahedra and hexahedra" mix.ofe
if ! (cd "$WORK" && "$OFE" -n 2 mix.ofe 2>&1 | grep -q "conformingly"); then
	echo "  *** it was rejected for a different reason than the conformity" >&2
	status=1
fi
# analysis は 1 トークン 1 文字。"CL" と続けて書くと先頭しか読まれないので弾く
sed 's/^analysis = .*/analysis = CL/' "$SRC/box_hex.ofe" > "$WORK/an.ofe"
mesh_reject "analysis = CL (letters not separated)" an.ofe
if ! (cd "$WORK" && "$OFE" -n 2 an.ofe 2>&1 | grep -q "separated by spaces"); then
	echo "  *** it was rejected for a different reason than the analysis spelling" >&2
	status=1
fi

# 角柱 (6 節点、三角形を押し出した等パラメトリック要素)。
# 検査の分け方は六面体と同じで、**ゆがんだ格子でだけ落ちる誤り**があるのが要点
echo "[prisms] 6-node isoparametric prism (wedge) meshes"
run_case box_prism
compare "C (prism box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
grep -v '^title' "$WORK/rlc.csv" > "$WORK/pra.csv"
sed 's/^mesh = .*/mesh = box_prism_rot.msh/' "$SRC/box_prism.ofe" > "$WORK/prrot.ofe"
(cd "$WORK" && "$OFE" -n 2 prrot.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/prb.csv"
if cmp -s "$WORK/pra.csv" "$WORK/prb.csv"; then
	echo "  rigidly rotated mesh gives the identical answer : OK"
else
	echo "  rigidly rotated mesh differs -> NG" >&2
	status=1
fi
cp "$SRC/nodal_test_prism.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 nodal_test_prism.ofe > /dev/null)
res=$(awk '/linear field/ { for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
	/rel. diff/ { for (i = 1; i <= NF; i++) if ($i == "diff") v = $(i+2) }
	/^  warp/ { w = $3 }
	END { if ((e == "") || (v == "")) { printf "NG (no report)"; exit }
	      printf "%s (linear %s, volume %s, warp %s)",
	             (((e + 0) < 1e-12) && ((v + 0) < 1e-12) && ((w + 0) > 1e-3)) ? "OK" : "NG",
	             e, v, w }' "$WORK/ofe.log")
echo "  distorted mesh : the linear-field identity holds : $res"
case "$res" in NG*) status=1 ;; esac

# 要素種別の混在 (角柱 + 四面体)。境界層を角柱、内部を四面体にした形で、
# 面は三角形どうしなので**適合する**。六面体と四面体の直接の隣接だけは
# 面上の解が食い違うので弾く (上の [hexahedra] 節で検査している)
echo "[mixed] mixing element types in one mesh"
run_case box_mixed
# 角柱側 er = 4、四面体側 er = 2 の直列。材料を種別ごとに変えてあるので、
# 要素番号 -> 材料の対応が種別の境目でずれると必ず落ちる
compare "C (prism er=4 + tet er=2) [F]" "$(value_of C)" 1.180558376e-13 1e-8
# 混在で一番危ないのは「種別をまたぐ面で節点が共有されない」形。
# 線形場の恒等式はそれが起きると破れるので、そこを見る
cp "$SRC/nodal_test_mixed.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 nodal_test_mixed.ofe > /dev/null)
res=$(awk '/linear field/ { for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
	/^Nodes =/ { for (i = 1; i <= NF; i++) {
	                 if ($i == "Tetrahedra") nt = $(i+2)+0
	                 if ($i == "Prisms") np = $(i+2)+0 } }
	END { if (e == "") { printf "NG (no report)"; exit }
	      printf "%s (%s, %d tets + %d prisms)",
	             (((e + 0) < 1e-12) && (nt > 0) && (np > 0)) ? "OK" : "NG", e, nt, np }' \
	"$WORK/ofe.log")
echo "  the linear-field identity holds across the interface : $res"
case "$res" in NG*) status=1 ;; esac

# ピラミッド (5 節点、四角形の底面 + 頂点)。六面体と四面体をつなぐ遷移要素で、
# 四角形面のトレースが双 1 次 (六面体と適合)、三角形面が 1 次 (四面体と適合)。
#
#   (a) 純ピラミッド格子 : 底面がすべて長方形 (平行四辺形) なので剛性が厳密。
#       閉形式と全桁一致
#   (b) 六面体 -> ピラミッド -> 四面体の遷移格子 : 直列容量の閉形式と全桁一致。
#       種別ごとに物理タグを分けてあるので、要素番号 -> 材料の対応が
#       種別の境目でずれると必ず落ちる
#   (c) ゆがんだ純ピラミッド格子 : analysis = P の線形場の恒等式 (機械精度) と
#       8 点 / 27 点則の体積一致。底面が平行四辺形でなくなると剛性は
#       有理式の積分近似になる (warp > 0 でないと検査にならない)
#   (d) ゆがんだ遷移格子 : 混在の恒等式 (種別をまたぐ面の節点共有)
#   (e) 非適合な接続 : ピラミッドがあっても、四角形面を三角形 2 枚で覆った
#       面が残っていれば弾く。**節点は全部共有されるので線形場の恒等式では
#       検出できず**、読み込み時の位相の検査だけが防波堤になる
echo "[pyramids] 5-node pyramid (hex-to-tet transition) meshes"
run_case box_pyr
compare "C (pyramid box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
run_case box_hexpyrtet
compare "C (hex er=4 + pyr/tet er=2) [F]" "$(value_of C)" 1.180558376e-13 1e-8
cp "$SRC/nodal_test_pyr.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 nodal_test_pyr.ofe > /dev/null)
res=$(awk '/linear field/ { for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
	/rel. diff/ { for (i = 1; i <= NF; i++) if ($i == "diff") v = $(i+2) }
	/^  warp/ { w = $3 }
	END { if ((e == "") || (v == "")) { printf "NG (no report)"; exit }
	      printf "%s (linear %s, volume %s, warp %s)",
	             (((e + 0) < 1e-12) && ((v + 0) < 1e-12) && ((w + 0) > 1e-3)) ? "OK" : "NG",
	             e, v, w }' "$WORK/ofe.log")
echo "  distorted mesh : the linear-field identity holds : $res"
case "$res" in NG*) status=1 ;; esac
cp "$SRC/nodal_test_hexpyrtet.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 nodal_test_hexpyrtet.ofe > /dev/null)
res=$(awk '/linear field/ { for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
	/^  nodes =/ { for (i = 1; i <= NF; i++) {
	                 if ($i == "tetrahedra") nt = $(i+2)+0
	                 if ($i == "hexahedra") nh = $(i+2)+0
	                 if ($i == "pyramids") np = $(i+2)+0 } }
	END { if (e == "") { printf "NG (no report)"; exit }
	      printf "%s (%s, %d tets + %d hexes + %d pyramids)",
	             (((e + 0) < 1e-12) && (nt > 0) && (nh > 0) && (np > 0)) ? "OK" : "NG",
	             e, nt, nh, np }' "$WORK/ofe.log")
echo "  the identity holds across the hex-pyramid-tet interfaces : $res"
case "$res" in NG*) status=1 ;; esac
# (e) 四角形面を三角形 2 枚で覆った非適合の接続。六面体の上面 (節点 5 6 7 8) を
# 四面体 2 個の三角形が対角線で割って覆う。ピラミッドが 1 個あるので
# 「hex + tet はピラミッド無しでは混ぜられない」の検査は通過し、
# 位相の検査 (elem_face_check) だけがこれを捕まえる
cat > "$WORK/badjunction.msh" <<'EOF'
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
14
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
5 0 0 1
6 1 0 1
7 1 1 1
8 0 1 1
9 0.5 0.5 2
10 3 0 0
11 4 0 0
12 4 1 0
13 3 1 0
14 3.5 0.5 1
$EndNodes
$Elements
5
1 3 2 10 10 1 2 3 4
2 5 2 1 1 1 2 3 4 5 6 7 8
3 4 2 3 3 5 6 7 9
4 4 2 3 3 5 7 8 9
5 7 2 2 2 10 11 12 13 14
$EndElements
EOF
sed 's/^mesh = .*/mesh = badjunction.msh/' "$SRC/box_pyr.ofe" > "$WORK/badj.ofe"
mesh_reject "a quad face covered by two triangles (pyramids present)" badj.ofe
if ! (cd "$WORK" && "$OFE" -n 2 badj.ofe 2>&1 | grep -q "covered by triangular"); then
	echo "  *** it was rejected for a different reason than the face conformity" >&2
	status=1
fi

# 2 次の六面体・角柱 (Gmsh の型 12 = hex27 / 17 = hex20 / 13 = prism18 /
# 18 = prism15)。局所節点の並びは gmsh 4.12.1 の出力を分類して実測した表を使う。
#
#   (a) 長方形格子 (gmsh 製) : 平行平板 C が閉形式と全桁一致 (4 つの型すべて)。
#       電極の中間節点 (9/8 節点四角形・6 節点三角形) の固定もここで通る
#   (b) 2 次場の恒等式 (analysis = P、長方形格子) : **2 次特有の基底 (辺・面・
#       体心) と積分則を検査できるのはこれだけ**。線形場では grad phi が定数に
#       なり、2 次の係数の誤りの多くが素通りする (tet10 と同じ構図)
#   (c) ゆがんだ格子 : 線形場の恒等式 + 3/4 点則の体積一致 (機械精度)
#   (d) 曲がった同軸 (全節点が円筒面上) : 閉形式と 0.1% + **同じ格子の 1 次より
#       30 倍以上良いこと** (2 次が黙って 1 次に退行すると比の検査で落ちる)
#   (e) 次数の混在・1 次の電極面・2 次どうしの種別混在は理由の文字列まで見て弾く
echo "[order-2 hex/prism] 20/27-node hexahedra and 15/18-node prisms"
run_case box_hex2
compare "C (hex27 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
run_case box_hex2s
compare "C (hex20 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
run_case box_prism2
compare "C (prism18 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
run_case box_prism2s
compare "C (prism15 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
# (b) 2 次場の恒等式 (4 つの型すべて。skipped になっていないことも見る)
for m in box_hex2 box_hex2s box_prism2 box_prism2s; do
	sed "s/^mesh = .*/mesh = $m.msh/" "$SRC/nodal_test_hex2r.ofe" > "$WORK/p2q.ofe"
	(cd "$WORK" && "$OFE" -n 2 p2q.ofe > /dev/null)
	res=$(awk '/quadratic field :/ {
			if ($0 ~ /skipped/) { printf "NG (skipped)"; exit }
			for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
		END { if (e == "") { printf "NG (no report)"; exit }
		      printf "%s (%s)", ((e + 0) < 1e-10) ? "OK" : "NG", e }' "$WORK/ofe.log")
	echo "  quadratic-field identity ($m) : $res"
	case "$res" in NG*) status=1 ;; esac
done
# (c) ゆがんだ格子
for f in nodal_test_hex2 nodal_test_prism2; do
	cp "$SRC/$f.ofe" "$WORK/"
	(cd "$WORK" && "$OFE" -n 2 "$f.ofe" > /dev/null)
	res=$(awk '/linear field/ { for (i = 1; i <= NF; i++) if ($i == "error") e = $(i+2) }
		/rel. diff/ { for (i = 1; i <= NF; i++) if ($i == "diff") v = $(i+2) }
		END { if ((e == "") || (v == "")) { printf "NG (no report)"; exit }
		      printf "%s (linear %s, volume %s)",
		             (((e + 0) < 1e-12) && ((v + 0) < 1e-12)) ? "OK" : "NG", e, v }' \
		"$WORK/ofe.log")
	echo "  distorted mesh ($f) : $res"
	case "$res" in NG*) status=1 ;; esac
done
# (d) 曲がった同軸と 1 次の対照 (同じ nr=4, nt=12)
run_case coax_hex2
compare "C' (hex27 coax) [F/m]" "$(value_of C)" 1.063417e-10 0.001
compare "L' (hex27 coax) [H/m]" "$(value_of L)" 2.197225e-07 0.001
c2=$(value_of C)
run_case coax_h1c
c1=$(value_of C)
res=$(awk -v a="$c1" -v b="$c2" 'BEGIN {
	e = 1.0634166122760362e-10
	e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	r = ((e2 > 0) ? (e1 / e2) : 1e9)
	printf "%s (order 1 %+.2f%%, order 2 %+.4f%%, ratio %.0f)",
	       ((r >= 30) ? "OK" : "NG"), e1 * 100, e2 * 100, r }')
echo "  order 2 beats order 1 on the same coarse mesh : $res"
case "$res" in NG*) status=1 ;; esac
# (e) 弾かれるべき入力 (理由の文字列まで見る)
# (次数の違う六面体の混在は弾かず最高次数に上げる。検査は [mixed orders] の (e)。以前ここにあった「1 次の格子に
#  でたらめな節点の 27 節点六面体を足すと弾く」検査は、次数の混在で弾かなくなったので外した)
# 2 次の六面体格子に 1 次の四角形 (電極面) を足す -> 中間節点が固定されない
awk '/^\$Elements/ { print; getline; print $1 + 1
                     print "9998 3 2 10 10 1 2 3 4"; next } { print }' \
    "$SRC/box_hex2.msh" > "$WORK/q1.msh"
sed 's/^mesh = .*/mesh = q1.msh/' "$SRC/box_hex2.ofe" > "$WORK/q1.ofe"
mesh_reject "an order-2 hex mesh with an order-1 quadrilateral" q1.ofe
if ! (cd "$WORK" && "$OFE" -n 2 q1.ofe 2>&1 | grep -q "regenerate the mesh with -order 2"); then
	echo "  *** it was rejected for a different reason than the face order" >&2
	status=1
fi
# 27 節点の六面体に 8 節点四角形の電極面を混ぜる。辺の中間節点は埋まるので
# 「先頭だけ見る」検査は素通りし、面心 32 個が未固定のまま C が -41% になる
# (レビューの実測)。面心の有無まで見る検査だけがこれを弾く
awk '{ if (($2 == 10) && (NF == 14)) { $2 = 16; NF = 13 } print }' \
    "$SRC/box_hex2.msh" > "$WORK/q8.msh"
sed 's/^mesh = .*/mesh = q8.msh/' "$SRC/box_hex2.ofe" > "$WORK/q8.ofe"
mesh_reject "a 27-node hex mesh with 8-node quadrilaterals" q8.ofe
if ! (cd "$WORK" && "$OFE" -n 2 q8.ofe 2>&1 | grep -q "no centre node"); then
	echo "  *** it was rejected for a different reason than the missing centre node" >&2
	status=1
fi
# (2 次の六面体と 1 次の角柱の混在も最高次数に上げる。検査は [mixed high order] の (d) の同軸)

# 六面体・角柱の辺要素 (最低次 Nedelec)。参照要素の辺基底を共変 Piola 変換
# (W = J^-T W^, ∇×W = J c^ / det J) で物理空間に写して数値積分する。
#
#   (a)-(f) 自己検証 (analysis = E) : 四面体と同じ恒等式。**アフィンな要素
#       (平行六面体 / 平行移動の角柱) が前提**で、剛体回転した格子も回す
#       (回転で J の非対角成分が効くため、Piola の取り違えはそこでだけ落ちる)
#   異方性 ν でも回す (等方性だけだとテンソルの非対角項が死んだコードになる)
#   A 解析 : bar_eddy と同じ導体棒・同じ 1 次元厳密解を六面体・角柱で
#       (awall の四角形面 -> 4 辺の固定もここで通る)
#   gauge = 1 が Z を変えないこと (六面体でも tree-cotree が成立すること)
#   混在格子・ピラミッド格子・2 次格子は理由の文字列まで見て弾く
echo "[edge hex/prism] Nedelec edge elements on hexahedra and prisms"
edge_pass() {	# edge_pass <ラベル> <ofe ファイル>
	(cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1)
	res=$(awk '/rotational field/ { for (i = 1; i <= NF; i++) if ($i == "err") e = $(i+2) }
		/rotational mass/ { for (i = 1; i <= NF; i++) if ($i == "err") e2 = $(i+2) }
		/self test passed/ { ok = 1 }
		END { if (!ok) { printf "NG (failed)"; exit }
		      printf "OK (curl %s, mass %s)", e, e2 }' "$WORK/ofe.log")
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
cp "$SRC/edge_test_hex.ofe" "$SRC/edge_test_prism.ofe" "$WORK/"
edge_pass "hexahedra (box)" edge_test_hex.ofe
sed 's/^mesh = .*/mesh = box_hex_rot.msh/' "$SRC/edge_test_hex.ofe" > "$WORK/ehrot.ofe"
edge_pass "hexahedra (rigidly rotated)" ehrot.ofe
edge_pass "prisms (box)" edge_test_prism.ofe
sed 's/^mesh = .*/mesh = box_prism_rot.msh/' "$SRC/edge_test_prism.ofe" > "$WORK/eprot.ofe"
edge_pass "prisms (rigidly rotated)" eprot.ofe
# 異方性 ν (edge_test_aniso と同じテンソル)。等方性では非対角項が実行されない
sed 's|^material = .*|material = 1.0 1e6\nanisomur = 2 4.0 3.0 2.0 0.5 0.7 1.1|' \
    "$SRC/edge_test_hex.ofe" > "$WORK/ehan.ofe"
edge_pass "hexahedra (anisotropic nu)" ehan.ofe
sed 's|^material = .*|material = 1.0 1e6\nanisomur = 2 4.0 3.0 2.0 0.5 0.7 1.1|' \
    "$SRC/edge_test_prism.ofe" > "$WORK/epan.ofe"
edge_pass "prisms (anisotropic nu)" epan.ofe
# A 解析 (bar_eddy と同じ 1 次元厳密解。許容も同じ物理根拠 : 要素寸法/表皮深さ)
# **六面体と角柱は R/L の印字全桁が一致する** (1 次元解が両空間で同じに
# 離散化される) ので、格子が入れ替わっても値の比較では検出できない。
# ofe.log の要素種別の行まで grep して「本当にその種別で解いたこと」を見る
for m in bar_hex bar_prism; do
	cp "$SRC/$m.ofe" "$WORK/"
	case "$m" in
		bar_hex)   kind="trilinear hexahedra" ;;
		bar_prism) kind="6-node prisms" ;;
	esac
	for pair in "1e2 1.37931436e-04 8.37757344e-10 0.005" \
	            "1e4 1.41899129e-04 8.30877185e-10 0.005" \
	            "1e5 3.24859232e-04 5.34552067e-10 0.02"; do
		set -- $pair
		sed "s/^frequency = .*/frequency = $1/" "$SRC/$m.ofe" > "$WORK/bar_kind.ofe"
		(cd "$WORK" && "$OFE" -n 2 bar_kind.ofe > /dev/null && "$OFE_POST" > /dev/null)
		compare "R($m, f=$1) [ohm]" "$(value_of Rf)" "$2" "$4"
		compare "L($m, f=$1) [H]" "$(value_of Lf)" "$3" "$4"
		if grep -q "NOT converged" "$WORK/ofe.log"; then
			echo "  *** A-phi solver did not converge ($m, $1 Hz)" >&2
			status=1
		fi
		if ! grep -q "$kind" "$WORK/ofe.log"; then
			echo "  *** $m did not actually solve on $kind (mesh mixed up?)" >&2
			status=1
		fi
	done
done
# gauge = 1 は Z を変えてはいけない (awall の四角形の辺を優先して木に入れる
# 処理が壊れると端子電圧がずれる)
sed -e "s/^frequency = .*/frequency = 1e4/" "$SRC/bar_hex.ofe" > "$WORK/bh0.ofe"
sed -e "s/^frequency = .*/frequency = 1e4/" -e "s/^awall = 20/awall = 20\ngauge = 1/" \
    "$SRC/bar_hex.ofe" > "$WORK/bh1.ofe"
(cd "$WORK" && "$OFE" -n 2 bh0.ofe > /dev/null && "$OFE_POST" > /dev/null)
r0=$(value_of Rf); l0=$(value_of Lf)
(cd "$WORK" && "$OFE" -n 2 bh1.ofe > /dev/null && "$OFE_POST" > /dev/null)
r1=$(value_of Rf); l1=$(value_of Lf)
res=$(awk -v a="$r0" -v b="$r1" -v c="$l0" -v d="$l1" 'BEGIN {
	er = (a - b) / a; if (er < 0) er = -er
	el = (c - d) / c; if (el < 0) el = -el
	printf "%s (dR %.1e, dL %.1e)", ((er < 1e-6) && (el < 1e-6)) ? "OK" : "NG", er, el }')
echo "  gauge = 1 leaves Z unchanged (hex) : $res"
case "$res" in NG*) status=1 ;; esac
# 弾かれるべき入力
# ---- ピラミッドの辺要素 (edge.c の有理の Nedelec 基底 : ND1 ⊕ ∇(ξη/(1−ζ)) ⊕ 1、8 辺の循環の双対) ----
#   (p1) E の自己検証 (六面体 - ピラミッド - 四面体の箱、全領域を導体に) : 勾配の零空間・一様場・回転場が厳密、種別をまたぐ面 (45) の
#        接線連続性、Hiptmair が収束する。ピラミッドの基底が ∇(節点の有理形状関数) を含むことが (a)、六面体・四面体と適合することが (g)
#   (p2) A : gmsh が六面体 (x < L/2) と四面体 (x > L/2) の間に自動で挟んだピラミッドの棒 (gmsh_bar_pyr.py、h = 0.25 / 0.125 mm)。
#        100 Hz の R が 1-D の厳密解に 1e-6 (DC への帰着は ∇N が辺の空間に入ることと組み立ての積分が厳密なことの検査)、
#        h/2 で L の誤差が 3 倍以上・100 kHz の R が 2.5 倍以上よくなる (実測 3.6 / 2.8)。**格子の体積を先に確かめる** : gmsh は
#        h = 0.0625 mm でピラミッドと四面体が重なる格子を出した (体積 +3.7e-4、位相では検出できない。DC の R が −1.4e-4)
#   (p3) 非線形の材料のピラミッド (時間領域の ja / bh は四面体だけ) は理由をつけて弾く
cp "$SRC/box_hexpyrtet.msh" "$SRC/bar_pyr_a.msh" "$SRC/bar_pyr_b.msh" "$WORK/"
sed -e 's/^mesh = .*/mesh = box_hexpyrtet.msh/' -e 's/^region = 1 2/region = 1 2\nregion = 2 2\nregion = 3 2/' "$SRC/edge_test.ofe" > "$WORK/pyredge.ofe"
(cd "$WORK" && "$OFE" -n 2 pyredge.ofe > /dev/null 2>&1) || true
if grep -q "edge element self test passed" "$WORK/ofe.log" && grep -q "45 between different kinds" "$WORK/ofe.log"; then
	echo "  pyramid edge elements (hex-pyramid-tet box, E self test) : (a)-(g) and the Hiptmair solve pass, 45 faces between kinds -> OK"
else
	echo "  pyramid edge elements (E self test) : failed -> NG" >&2; grep "^  ([a-g])\|\*\*\*" "$WORK/ofe.log" | cut -c1-150 >&2; status=1
fi
for m in bar_pyr_a bar_pyr_b; do
	grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="$m.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{next} /^voltage/{next} /^awall/{next} /^analysis/{print "analysis = P"; next} {print}' > "$WORK/pyrv.ofe"
	(cd "$WORK" && "$OFE" -n 2 pyrv.ofe > /dev/null 2>&1) || true
	compare "$m : mesh volume (no overlapping elements) [m^3]" "$(awk '/^  volume = / { print $3; exit }' "$WORK/ofe.log")" 5e-10 1e-12
	for f in 1e2 1e5; do
		grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="$m.msh" -v f="$f" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = " f; next} {print}' > "$WORK/pyra.ofe"
		rm -f "$WORK/rlc.csv"
		(cd "$WORK" && "$OFE" -n 2 pyra.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || true
		set -- $(awk -F, '$1 == "Rf" { a = 1; next } a == 1 && $1 == "1" { r = $2; a = 0 } $1 == "Lf" { b = 1; next } b == 1 && $1 == "1" { l = $2; b = 0 } END { printf "%s %s", (r == "") ? "x" : r, (l == "") ? "x" : l }' "$WORK/rlc.csv" 2> /dev/null || echo "x x") $(awk -v f="$f" -f "$SRC/bar_eddy_z.awk")
		eval "${m}_$f=\$(awk -v r=\"\$1\" -v l=\"\$2\" -v re=\"\$3\" -v le=\"\$4\" 'BEGIN { if (r == \"x\") { print \"1 1\"; exit } a = r / re - 1; b = l / le - 1; if (a < 0) a = -a; if (b < 0) b = -b; printf \"%.3e %.3e\", a, b }')"
	done
done
set -- $bar_pyr_b_1e2
compare "bar_pyr_b (pyramids), 100 Hz : R == 1-D exact solution (DC limit) [ohm]" "$(awk -v e="$1" 'BEGIN { printf "%.12e", 1.379314362e-04 * (1 + e) }')" 1.379314362e-04 1e-6
res=$(awk -v a="$bar_pyr_a_1e2" -v b="$bar_pyr_b_1e2" -v c="$bar_pyr_a_1e5" -v d="$bar_pyr_b_1e5" 'BEGIN { split(a, A, " "); split(b, B, " "); split(c, C, " "); split(d, D, " ")
	ok = (A[2] > 3 * B[2]) && (C[1] > 2.5 * D[1]) && (C[2] > 2.5 * D[2])
	printf "%s (100 Hz L %.2e -> %.2e, 100 kHz R %.2e -> %.2e, L %.2e -> %.2e)", ok ? "OK" : "NG", A[2], B[2], C[1], D[1], C[2], D[2] }')
echo "  A on the hex-pyramid-tet bar converges (h -> h/2) : $res"
case "$res" in NG*) status=1 ;; esac
# serendipity (20 / 15 節点) の格子は 27 / 18 節点に上げてから eddy3d_pr.c の自己検証で解く (gmsh が書いた serendipity の格子)
cp "$SRC/box_hex2s.msh" "$SRC/box_prism2s.msh" "$WORK/"
for m in box_hex2s box_prism2s; do
	sed -e 's/^analysis = .*/analysis = E/' -e 's/^material = .*/material = 1.0 1e6/' -e "s/box_hex2.msh/$m.msh/" "$SRC/box_hex2.ofe" > "$WORK/h2edge.ofe"
	(cd "$WORK" && "$OFE" -n 2 h2edge.ofe > /dev/null 2>&1)
	if [ "$(grep -c 'iterations passed' "$WORK/ofe.log")" = 2 ] && grep -q "order-2 edge self test : passed" "$WORK/ofe.log" && grep -q "raised to order 2" "$WORK/ofe.log"; then
		echo "  edge self test on a serendipity mesh ($m, raised to 27 / 18 nodes) : passed -> OK"
	else
		echo "  edge self test on a serendipity mesh ($m) -> NG" >&2; status=1
	fi
done

# ---- 辺要素 : 種別の混在した格子 ----
#
# 最低次 Nedelec の接線トレースは三角形面では三角形の Whitney 空間、四角形面では
# 四角形の最低次 Nedelec 空間になり、どちらもその面の辺の自由度だけで決まるので、
# 面を共有する要素の種別が違っても接線連続性が保たれる。接する面の形が揃う向きに
# しか割れないので、組み合わせで格子の割り方が変わる:
#   六面体 + 角柱 : x で分割 (界面は四角形面)
#   角柱 + 四面体 : z で分割 (界面は三角形面)
#
# **エネルギーの恒等式 (b) (c) (c2) は接線連続性を検査できない。** {a + b×r} の
# 場は要素毎に厳密に補間されるので、隣の要素とトレースが食い違っていても
# 要素積分の和は合ってしまう。面をまたぐ跳びを直接見る (g) が要る。
echo "[edge mixed] Nedelec edge elements on meshes that mix element kinds"
cp "$SRC/edge_mix_hp.ofe" "$SRC/edge_mix_pt.ofe" "$WORK/"
edge_pass "hexahedra + prisms (quadrilateral interface)" edge_mix_hp.ofe
# 種別をまたぐ面が本当にあったか (0 面なら検査は素通りしているのと同じ)
res=$(awk '/tangential continuity/ {
		for (i = 1; i <= NF; i++) {
			if ($i == "faces") { n = $(i-2); m = $(i+1); sub(/^\(/, "", m) }
			if ($i == "=") j = $(i+1)
		}
	}
	END { if (n == "") { printf "NG (no (g) line in the log)"; exit }
	      if (m + 0 < 1) { printf "NG (no face between different kinds)"; exit }
	      if (j + 0 > 1e-10) { printf "NG (jump %s)", j; exit }
	      printf "OK (%s faces, %s between kinds, max jump %s)", n, m, j }' "$WORK/ofe.log")
echo "  (g) tangential trace across kind-mixed faces : $res"
case "$res" in NG*) status=1 ;; esac
edge_pass "prisms + tetrahedra (triangular interface)" edge_mix_pt.ofe
res=$(awk '/tangential continuity/ {
		for (i = 1; i <= NF; i++) if ($i == "faces") { m = $(i+1); sub(/^\(/, "", m) }
	}
	END { printf "%s (%s faces between different kinds)",
	             ((m + 0 > 0) ? "OK" : "NG"), (m == "" ? "no" : m) }' "$WORK/ofe.log")
echo "  (g) the prism-tetrahedron interface is really there : $res"
case "$res" in NG*) status=1 ;; esac
# 渦電流 (A) : 混在させても 1 次元厳密解は同じ。純格子と同じ許容で見る
for pair in "bar_hexprism 0 hexahedra 576 prisms 1152" \
            "bar_prismtet 3456 tetrahedra 0 prisms 1152"; do
	set -- $pair
	m=$1
	cp "$SRC/$m.ofe" "$WORK/"
	sed "s/^frequency = .*/frequency = 1e5/" "$SRC/$m.ofe" > "$WORK/bar_mix.ofe"
	(cd "$WORK" && "$OFE" -n 2 bar_mix.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R($m, f=1e5) [ohm]" "$(value_of Rf)" "3.24859232e-04" "0.02"
	compare "L($m, f=1e5) [H]" "$(value_of Lf)" "5.34552067e-10" "0.02"
	if grep -q "NOT converged" "$WORK/ofe.log"; then
		echo "  *** A-phi solver did not converge ($m)" >&2
		status=1
	fi
	# **本当に混在した格子で解いたか。** 1 次元解はどの空間でも同じように
	# 離散化されるので、値だけでは純格子と区別できない (実測: bar_hexprism の
	# R は純六面体と印字全桁が一致する)。要素数の内訳をログから確かめる
	if ! grep -q "($2 tet / $4 hex / $6 prism)" "$WORK/ofe.log"; then
		echo "  *** $m did not solve on a mixed mesh ($2 tet / $4 hex / $6 prism)" >&2
		status=1
	fi
done
# 弾かれるべき格子
# (1) z に積んだ六面体 + 角柱 : 四角形面を三角形 2 枚が覆う非適合な界面。
#     **どのエネルギー恒等式も (g) も素通りする** (裂けた面はもはや共有面では
#     ないので跳びを比べる相手がいない) ので、位相の検査だけが頼りになる
sed 's/^mesh = .*/mesh = edge_nonconf.msh/' "$SRC/edge_mix_hp.ofe" > "$WORK/enonconf.ofe"
mesh_reject "z-stacked hexahedra + prisms (quadrilateral face covered by triangles)" enonconf.ofe
if ! (cd "$WORK" && "$OFE" -n 2 enonconf.ofe 2>&1 | grep -q "covered by triangular faces"); then
	echo "  *** it was rejected for a different reason than the non-conforming face" >&2
	status=1
fi
# (2) 未マージの格子 (界面の節点を複製したもの、mkmesh.py -mix 1 -tear 1)。
#     これも**すべての恒等式を素通りする** (実測: (a)〜(d) と (g) がすべて
#     機械精度で通り、連結成分が 2 になったことだけが痕跡だった) ので、
#     格子そのものを見るしかない
sed 's/^mesh = .*/mesh = edge_torn.msh/' "$SRC/edge_mix_hp.ofe" > "$WORK/etorn.ofe"
mesh_reject "a torn (unmerged) mesh with duplicated interface nodes" etorn.ofe
if ! (cd "$WORK" && "$OFE" -n 2 etorn.ofe 2>&1 | grep -q "were not merged"); then
	echo "  *** it was rejected for a different reason than the duplicated nodes" >&2
	status=1
fi
# 場の出力 (B / J) を混在格子でも出す。**セル毎のベクトルを作るループは
# 種別ごとに式が違う** (四面体は Whitney の閉形式、六面体・角柱は Piola 変換した
# 要素中心の基底) ので、混在格子ではその分岐を両方通る。
# セル型と、セル数が要素数と種別ごとに合っていることを見る
# (vtkcheck.awk は四面体と三角形しか測れないので体積の恒等式は使えない —
#  六面体・角柱のセルは節点数で三角形と区別が付かず、型を読む必要がある)
awk '/^analysis = A/{print "fieldout = 1"} {print}' "$SRC/bar_hexprism.ofe" > "$WORK/fldmix.ofe"
(cd "$WORK" && "$OFE" -n 2 fldmix.ofe > /dev/null && "$OFE_POST" > /dev/null)
res=$(awk '
	NF == 0            { next }
	/^CELL_TYPES/      { st = "t"; next }
	st == "t" && NF == 1 { n[$1]++ }
	END { printf "%s (%d hexahedra, %d wedges)",
	             ((n[12] == 576) && (n[13] == 1152)) ? "OK" : "NG", n[12], n[13] }' "$WORK/ofe_field.vtk")
echo "  VTK cells are 576 HEXAHEDRON + 1152 WEDGE : $res"
case "$res" in NG*) status=1 ;; esac
# **四面体を含む混在格子でも場を出す。** bar_hexprism は四面体が 0 個なので、
# 角柱の節点勾配を種別ごとの添字 (e - NTet - NHex) で引く経路が NTet > 0 で
# 一度も実行されない。bar_prismtet はそこを通る (四面体 3456 + 角柱 1152)
awk '/^analysis = A/{print "fieldout = 1"} {print}' "$SRC/bar_prismtet.ofe" > "$WORK/fldmix2.ofe"
(cd "$WORK" && "$OFE" -n 2 fldmix2.ofe > /dev/null && "$OFE_POST" > /dev/null)
res=$(awk '
	NF == 0            { next }
	/^CELL_TYPES/      { st = "t"; next }
	st == "t" && NF == 1 { n[$1]++ }
	END { printf "%s (%d tetrahedra, %d wedges)",
	             ((n[10] == 3456) && (n[13] == 1152)) ? "OK" : "NG", n[10], n[13] }' "$WORK/ofe_field.vtk")
echo "  VTK cells are 3456 TETRA + 1152 WEDGE : $res"
case "$res" in NG*) status=1 ;; esac
# **向きの恒等式はこの形状では書けない。** 棒の電流は x 方向なので B は y-z 面内を
# 回り、y 端の近くでは B_z が物理的に 0 でない (実測: 符号つき平均で
# |Bx|/|By| = 9.1e-3、|Bz|/|By| = 4.0e-3、最大値では 6.4e-2 / 2.1e-2)。
# 根拠のあるしきい値が引けないので数値の恒等式は置かず、種別ごとのセル型と
# セル数だけを見る。場の値そのものの恒等式は vtkcheck.awk が六面体・角柱の
# 体積を測れるようになったら (∫J dV = 端子電流の形で) 書ける
# ---- 場の出力の体積 (vtkcheck.awk のセル型対応) ----
#
# vtkcheck.awk は**セル型 (CELL_TYPES) でセルを見分け**、六面体・角柱・
# ピラミッドの体積を**ソルバーと同じ求積**で出す (等パラメトリック写像の体積は
# ∫det J であって四面体に割った和ではない)。節点数だけで見分けていた頃は
# 角柱の 6 節点を 2 次三角形と解釈して面積を足していた (実測: 5.0e-10 のところ
# 6.0e-06)。
#
# 曲げた (warp) 格子でも**外形は変わらない** (内部節点だけ動かすため) ので、
# 六面体・角柱・ピラミッドの ∫det J の和は箱の体積に厳密に一致する。
# 四面体が混ざると直線の要素が角を削るので一致しない — そこは**ソルバー自身が
# 出した体積と突き合わせる** (同じ積分の独立な 2 実装の一致)。
echo "[vtk volume] cell volumes in the field output (hexahedra / prisms / pyramids)"
for pair in "bar_hexprism B_A_re 5.0e-10 mixed hex+prism (A)" \
            "bar_prismtet B_A_re 5.0e-10 mixed prism+tet (A)" \
            "bar_hex B_A_re 5.0e-10 hexahedra (A)" \
            "bar_prism B_A_re 5.0e-10 prisms (A)"; do
	set -- $pair
	awk '/^analysis/{print "fieldout = 1"} {print}' "$SRC/$1.ofe" > "$WORK/vv.ofe"
	(cd "$WORK" && "$OFE" -n 2 vv.ofe > /dev/null 2>&1)
	compare "field volume ($1) [m^3]" "$(vtk vol "$2")" "$3" 1e-12
done
# 曲げた格子 (内部節点だけ動かすので外形 = 箱のまま)
for m in box_hex_warp box_prism_warp box_pyr_warp; do
	# **sed の "i" は GNU 拡張** (BSD sed は i\ + 改行を要求するので macOS で
	# 落ちる)。行の挿入は awk で書く
	awk -v m="$m.msh" '/^mesh = /{print "mesh = " m; next}
		/^analysis/{print "fieldout = 1"} {print}' "$SRC/box_hex.ofe" > "$WORK/vv.ofe"
	(cd "$WORK" && "$OFE" -n 2 vv.ofe > /dev/null 2>&1)
	compare "field volume ($m, warped) [m^3]" "$(vtk vol E_C_port1)" 2.0e-10 1e-12
done
# 四面体が混ざる曲げた格子 : ソルバー自身の体積と突き合わせる
(cd "$WORK" && "$OFE" -n 2 nodal_test_mixed.ofe > /dev/null 2>&1)
vref=$(awk '/volume/ { for (i = 1; i <= NF; i++) if ($i == "=") { print $(i+1); exit } }' "$WORK/ofe.log")
awk -v m="box_mixed_warp.msh" '/^mesh = /{print "mesh = " m; next}
	/^analysis/{print "fieldout = 1"} {print}' "$SRC/box_hex.ofe" > "$WORK/vv.ofe"
(cd "$WORK" && "$OFE" -n 2 vv.ofe > /dev/null 2>&1)
compare "field volume (box_mixed_warp) == the solver's own [m^3]" \
	"$(vtk vol E_C_port1)" "$vref" 1e-12
# ピラミッドは**底面の向きで det J の第 1 項が 0 になる**ので、行列式を
# 1 行で書けていないと 1/3 のセルが 0 になる (実測: 総体積が 2/3 になった)。
# 六面体・四面体だけでは検出できないので、ピラミッド格子を必ず 1 つ通すこと
awk '/^analysis/{print "fieldout = 1"} {print}' "$SRC/box_pyr.ofe" > "$WORK/vv.ofe"
(cd "$WORK" && "$OFE" -n 2 vv.ofe > /dev/null 2>&1)
compare "field volume (box_pyr) [m^3]" "$(vtk vol E_C_port1)" 2.0e-10 1e-12
res=$(awk '/^CELL_TYPES/ { st = "t"; next }
	st == "t" && NF == 1 { n[$1]++ }
	END { printf "%s (%d pyramids)", ((n[14] == 162) ? "OK" : "NG"), n[14] }' "$WORK/ofe_field.vtk")
echo "  the pyramid case really has VTK_PYRAMID cells : $res"
case "$res" in NG*) status=1 ;; esac

# 誤検知の対向検査 : 曲面に載せた 2 次格子は**別々の辺**の中点が同じ点に落ちる
# (実測 coax_p2 で 48 組)。頂点だけを見ているのでこれは弾いてはいけない
res=$( (cd "$WORK" && "$OFE" -n 2 nodal_test_coax.ofe 2>&1 | grep -c "were not merged") || true)
echo "  a curved order-2 mesh with coincident mid-side nodes : $([ "$res" = 0 ] && echo "accepted -> OK" || echo "NG (false positive)")"
[ "$res" = 0 ] || status=1

# MPI (任意依存、WITH_MPI=ON のビルドだけ)。並列化の粒度は**周波数掃引の点の
# 分散**で、各点の演算は直列と完全に同一。したがって検証は閉形式ではなく
# **「mpirun -np N の出力が直列と バイト単位で一致すること」**が恒等式になる
# (同じ物理を別の書き方で 2 通り与えて一致を見る、の並列版)。
#
#   mpirun が無い環境 (Windows / macOS の CI) では節ごと skip する。
#   無効ビルド (WITH_MPI=OFF) では「mpirun 配下に置かれたら弾かれること」だけ
#   見て skip する (黙って N 個の直列プロセスが走ると出力を壊し合う)。
echo "[mpi] frequency-sweep points distributed over processes"
if ! command -v mpirun > /dev/null 2>&1; then
	echo "  mpirun not found : skipped"
else
	# root で走る CI コンテナと少コア環境のための OpenMPI の環境変数
	# (他の MPI 実装は無視するだけなので無害)。**過剰割り当ての変数は OpenMPI 4 と
	# 5 で違う**: 5 (PRRTE) は OMPI_MCA_rmaps_base_oversubscribe を読まない。
	# 実測: CI の runner が OpenMPI 5.0.10 に上がった日から、2 コアの runner で
	# np = 3 が「スロット不足」で起動に失敗し、mpirun がこのスクリプトの
	# シェルごと落として NG の行すら出なかった
	export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
	export OMPI_MCA_rmaps_base_oversubscribe=1
	export PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
	cp "$SRC/sweep_plate.ofe" "$WORK/"
	mpimsg=$( (cd "$WORK" && mpirun -np 2 "$OFE" -n 2 sweep_plate.ofe 2>&1) || true)
	case "$mpimsg" in
	*"built without MPI"*)
		echo "  built without MPI : running under mpirun is rejected -> OK (the rest is skipped)"
		;;
	*)
		# 直列の基準 (同じバイナリを mpirun なしで)
		(cd "$WORK" && "$OFE" -n 2 sweep_plate.ofe > /dev/null && "$OFE_POST" > /dev/null)
		cp "$WORK/ofe_sweep.csv" "$WORK/mpi_ref_sweep.csv"
		cp "$WORK/rlc.csv" "$WORK/mpi_ref_rlc.csv"
		cp "$WORK/ofe.out" "$WORK/mpi_ref.out"
		for np in 2 3; do
			rm -f "$WORK/ofe_sweep.csv" "$WORK/rlc.csv" "$WORK/ofe.out"
			(cd "$WORK" && mpirun -np $np "$OFE" -n 2 sweep_plate.ofe > /dev/null 2>&1 \
				&& "$OFE_POST" > /dev/null)
			if cmp -s "$WORK/mpi_ref_sweep.csv" "$WORK/ofe_sweep.csv" \
			&& cmp -s "$WORK/mpi_ref_rlc.csv" "$WORK/rlc.csv" \
			&& cmp -s "$WORK/mpi_ref.out" "$WORK/ofe.out"; then
				echo "  np = $np gives byte-identical ofe_sweep.csv / rlc.csv / ofe.out : OK"
			else
				echo "  np = $np differs from the serial run -> NG" >&2
				status=1
			fi
		done
		# 掃引の無い入力と fieldout = 1 は黙って直列で走らず弾くこと
		cp "$SRC/parallel_plate.ofe" "$WORK/"
		(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 parallel_plate.ofe > /dev/null 2>&1) \
			&& { echo "  no-sweep input under mpirun : accepted -> NG" >&2; status=1; } \
			|| echo "  no-sweep input under mpirun : rejected -> OK"
		if ! grep -q "fewer than two" "$WORK/ofe.log"; then
			echo "  *** it was rejected for a different reason than the missing sweep" >&2
			status=1
		fi
		sed 's/^analysis = /fieldout = 1\nanalysis = /' "$SRC/sweep_plate.ofe" > "$WORK/mfs.ofe"
		(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 mfs.ofe > /dev/null 2>&1) \
			&& { echo "  fieldout = 1 under mpirun : accepted -> NG" >&2; status=1; } \
			|| echo "  fieldout = 1 under mpirun : rejected -> OK"
		if ! grep -q "cannot be combined with MPI" "$WORK/ofe.log"; then
			echo "  *** it was rejected for a different reason than fieldout" >&2
			status=1
		fi
		# F の掃引 (Rf / Lf と Have* の別の組み合わせが pack の復元を通る。
		# sweep_plate は C だけなので、これが無いと Rfmat / Lfmat の復元が
		# 死んだコードになる)
		sed 's/^frequency = .*/frequencysweep = 1e3 1e5 1e7/' \
		    "$SRC/plate_line_ac.ofe" > "$WORK/mfsw.ofe"
		(cd "$WORK" && "$OFE" -n 2 mfsw.ofe > /dev/null 2>&1)
		cp "$WORK/ofe_sweep.csv" "$WORK/mpi_reff.csv"
		rm -f "$WORK/ofe_sweep.csv"
		(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 mfsw.ofe > /dev/null 2>&1)
		if cmp -s "$WORK/mpi_reff.csv" "$WORK/ofe_sweep.csv"; then
			echo "  np = 2 gives a byte-identical eddy-current (F) sweep : OK"
		else
			echo "  np = 2 differs from the serial F sweep -> NG" >&2
			status=1
		fi
		# 非線形 (B-H) と交流の発熱の掃引 (反復の状態を持つ点を rank に配る。発熱は pack の末尾の温度も通る)
		cp "$SRC/plate2d.msh" "$WORK/"
		sed 's/^frequency = .*/frequencysweep = 1e3 1e5 1e6/' "$SRC/plate_line_bh_ac.ofe" > "$WORK/mfsb.ofe"
		sed 's/^frequency = .*/frequencysweep = 1e2 1e4 1e5/' "$SRC/thermal_f2d.ofe" > "$WORK/mfst.ofe"
		for c in mfsb mfst; do
			rm -f "$WORK/ofe_sweep.csv" "$WORK/mpi_refb.csv"
			(cd "$WORK" && "$OFE" -n 1 $c.ofe > /dev/null 2>&1 && mv ofe_sweep.csv mpi_refb.csv) || true
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 1 $c.ofe > /dev/null 2>&1) || true
			if [ -s "$WORK/mpi_refb.csv" ] && cmp -s "$WORK/mpi_refb.csv" "$WORK/ofe_sweep.csv"; then
				echo "  np = 2 gives a byte-identical sweep ($c : B-H / AC heating) : OK"
			else
				echo "  np = 2 differs from the serial sweep ($c) -> NG" >&2; status=1
			fi
		done
		# HDF5 も有効なビルドなら、系列 (ofe_series.h5) の内容一致も見る。
		# ファイルの cmp はオブジェクトヘッダのタイムスタンプで揺れるので
		# h5dump の内容で比べる
		sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/sweep_plate.ofe" > "$WORK/mh5.ofe"
		h5m=$( (cd "$WORK" && "$OFE" -n 2 mh5.ofe 2>&1) || true)
		if command -v h5dump > /dev/null 2>&1 && [ "${h5m#*needs a build with HDF5}" = "$h5m" ]; then
			(cd "$WORK" && h5dump ofe_series.h5 > mpi_ref.h5dump 2> /dev/null)
			rm -f "$WORK/ofe_series.h5"
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 mh5.ofe > /dev/null 2>&1 \
				&& h5dump ofe_series.h5 > mpi_np2.h5dump 2> /dev/null)
			if cmp -s "$WORK/mpi_ref.h5dump" "$WORK/mpi_np2.h5dump"; then
				echo "  np = 2 gives an identical HDF5 series (h5dump) : OK"
			else
				echo "  np = 2 HDF5 series differs from the serial run -> NG" >&2
				status=1
			fi
		else
			echo "  HDF5 series comparison : skipped (no HDF5 build or no h5dump)"
		fi
		# 行ブロックの行列ベクトル積 (mpisolve = 1)。各 rank が crs_spmv の自分の行だけ計算して
		# Allgatherv で揃え、他の演算は全 rank が直列の順で重複して行うので、出力は直列とバイト一致。
		# 構造格子の CG (C)、A-φ の COCG (A)、熱の過渡 (Picard + θ 法)、掃引、場の出力 (rank 0 だけが書く)
		cp "$SRC/parallel_plate.ofe" "$SRC/bar_eddy.ofe" "$SRC/bar_tet.msh" "$SRC/thermal_transient.ofe" "$SRC/sweep_plate.ofe" "$WORK/"
		for c in parallel_plate bar_eddy thermal_transient sweep_plate; do
			awk '/^analysis/{print "mpisolve = 1"} {print}' "$WORK/$c.ofe" > "$WORK/ms_$c.ofe"
		done
		sed 's/^analysis = /fieldout = 1\nanalysis = /' "$WORK/ms_parallel_plate.ofe" > "$WORK/ms_field.ofe"
		for c in parallel_plate bar_eddy thermal_transient sweep_plate field; do
			rm -rf "$WORK/msref"; mkdir -p "$WORK/msref"
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv" "$WORK/ofe_sweep.csv" "$WORK/ofe_field.vtk"
			(cd "$WORK" && "$OFE" -n 2 "ms_$c.ofe" > /dev/null 2>&1) || { echo "  mpisolve $c : the serial run failed -> NG" >&2; status=1; }
			for o in ofe.out ofe_transient.csv ofe_sweep.csv ofe_field.vtk; do
				[ -f "$WORK/$o" ] && cp "$WORK/$o" "$WORK/msref/"
			done
			nps="2 3"; [ "$c" = thermal_transient ] && nps=2
			for np in $nps; do
				rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv" "$WORK/ofe_sweep.csv" "$WORK/ofe_field.vtk"
				(cd "$WORK" && mpirun -np $np "$OFE" -n 2 "ms_$c.ofe" > /dev/null 2>&1) || true
				r=OK; nf=0
				for o in ofe.out ofe_transient.csv ofe_sweep.csv ofe_field.vtk; do
					if [ -f "$WORK/msref/$o" ]; then
						nf=$((nf + 1))
						cmp -s "$WORK/msref/$o" "$WORK/$o" || r=NG
					fi
				done
				grep -q "matrix-vector products split by rows over $np ranks" "$WORK/ofe.log" || r=NG
				if [ "$r" = OK ] && [ "$nf" -ge 1 ]; then
					echo "  mpisolve = 1, np = $np : $c gives byte-identical output ($nf files) : OK"
				else
					echo "  mpisolve = 1, np = $np : $c differs from the serial run (or not split) -> NG" >&2
					status=1
				fi
			done
		done
		# 行列の分散 (mpisolve = 2、C / L / R / M / F / A と熱連成。自己検証の E / P だけは入力エラー)。各 rank は行ブロック (構造格子は x 方向に切った板) の行だけを
		# 組み立てて持ち、対角・反作用は持ち主から集める。行ごとの和の順は直列と同じなので出力はバイト一致。
		# 「分散したこと」は rank 0 が持つ行の数 (= n / np) で見る (分散し忘れても答えは同じになるので)
		cp "$SRC/resistor_bar.ofe" "$SRC/coupled_microstrip.ofe" "$WORK/"
		for c in parallel_plate resistor_bar coupled_microstrip sweep_plate; do
			awk '/^analysis/{print "mpisolve = 2"} {print}' "$WORK/$c.ofe" > "$WORK/md_$c.ofe"
			rm -f "$WORK/ofe.out" "$WORK/ofe_sweep.csv"; rm -rf "$WORK/mdref"; mkdir -p "$WORK/mdref"
			(cd "$WORK" && "$OFE" -n 2 "md_$c.ofe" > /dev/null 2>&1) || { echo "  mpisolve = 2 $c : the serial run failed -> NG" >&2; status=1; }
			for o in ofe.out ofe_sweep.csv; do [ -f "$WORK/$o" ] && cp "$WORK/$o" "$WORK/mdref/"; done
			for np in 2 3; do
				rm -f "$WORK/ofe.out" "$WORK/ofe_sweep.csv"
				(cd "$WORK" && mpirun -np $np "$OFE" -n 2 "md_$c.ofe" > /dev/null 2>&1) || true
				r=OK; nf=0
				for o in ofe.out ofe_sweep.csv; do
					if [ -f "$WORK/mdref/$o" ]; then nf=$((nf + 1)); cmp -s "$WORK/mdref/$o" "$WORK/$o" || r=NG; fi
				done
				d=$(awk -v np=$np '/the matrix is distributed by rows/ { for (i = 1; i <= NF; i++) if ($i == "rows") { split($(i + 1), a, "\\.\\."); n = $(i + 3) }
					ok = ((a[1] == 0) && (a[2] + 1 == int(n / np))) ? "split" : "bad"; print ok, a[2] + 1, "of", n; exit }' "$WORK/ofe.log")
				case "$d" in split*) ;; *) r=NG ;; esac
				if [ "$r" = OK ] && [ "$nf" -ge 1 ]; then
					echo "  mpisolve = 2, np = $np : $c gives byte-identical output ($nf files), rank 0 holds ${d#split } rows : OK"
				else
					echo "  mpisolve = 2, np = $np : $c differs from the serial run (or not distributed: $d) -> NG" >&2
					status=1
				fi
			done
		done
		# 非構造格子 (四面体・3 次の曲がった同軸・六面体 + ピラミッド + 四面体の混在) の C、四面体の R、1 次の A-φ
		# (四面体・空気層・六面体。実部 Kr と虚部 Ki を同じ分け方で詰める)。A は節点の行列と A-φ の行列の 2 つが分散する
		cp "$SRC/box_tet.ofe" "$SRC/box_tet.msh" "$SRC/coax_p3.ofe" "$SRC/coax_p3.msh" "$SRC/box_hexpyrtet.ofe" "$SRC/box_hexpyrtet.msh" \
		   "$SRC/bar_air.ofe" "$SRC/bar_air.msh" "$SRC/bar_hex.ofe" "$SRC/bar_hex.msh" "$WORK/"
		grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/bar_r.ofe"
		for c in box_tet coax_p3 box_hexpyrtet bar_r bar_eddy bar_air bar_hex; do
			awk '/^analysis/{print "mpisolve = 2"} {print}' "$WORK/$c.ofe" > "$WORK/mu_$c.ofe"
			rm -f "$WORK/ofe.out"
			(cd "$WORK" && "$OFE" -n 2 "mu_$c.ofe" > /dev/null 2>&1) || { echo "  mpisolve = 2 $c : the serial run failed -> NG" >&2; status=1; }
			cp "$WORK/ofe.out" "$WORK/mu_ref.out" 2> /dev/null || true
			nd=1; case "$c" in bar_eddy|bar_air|bar_hex) nd=2 ;; esac
			rm -f "$WORK/ofe.out"
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 "mu_$c.ofe" > /dev/null 2>&1) || true
			k=$(grep -c "the matrix is distributed by rows" "$WORK/ofe.log" || true)
			if cmp -s "$WORK/mu_ref.out" "$WORK/ofe.out" && [ "$k" = "$nd" ]; then
				echo "  mpisolve = 2, np = 2 : $c (unstructured) gives a byte-identical ofe.out, $k distributed matrices : OK"
			else
				echo "  mpisolve = 2, np = 2 : $c (unstructured) differs from the serial run (or $k of $nd matrices distributed) -> NG" >&2
				status=1
			fi
		done
		# 2 次 (eddy3d_p2.c) と 3 次 (eddy3d_pr.c) の A、1 次と 3 次の A の線形の過渡解析 (K と M を分散、ofe_transient.csv も一致)
		# (高次の六面体・角柱も同じ eddy3d_pr.c の経路 : bar_hex3 と局所の座標系を振り直した x に押し出した角柱 bar_prismx3t、
		#  種別の混在 : 六面体・角柱・四面体の 3 種別の bar_mix_tri3)
		cp "$SRC/bar_tet2.msh" "$SRC/bar_ho3.msh" "$SRC/bar_hex3.msh" "$SRC/bar_prismx3t.msh" "$SRC/bar_mix_tri3.msh" "$WORK/"
		for m in bar_tet2 bar_ho3 bar_hex3 bar_prismx3t bar_mix_tri3; do
			grep -v '^#' "$WORK/bar_eddy.ofe" | awk -v m="$m.msh" '/^mesh/{print "mesh = " m; next} /^analysis/{print "mpisolve = 2"} {print}' > "$WORK/mu_$m.ofe"
		done
		grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^frequency/{next} /^analysis/{print "mpisolve = 2"; print "transient = 2e-4 8"} {print}' > "$WORK/mu_tr.ofe"
		awk '/^mesh/{print "mesh = bar_ho3.msh"; next} {print}' "$WORK/mu_tr.ofe" > "$WORK/mu_tr3.ofe"
		awk '/^mesh/{print "mesh = bar_prismx3t.msh"; next} {print}' "$WORK/mu_tr.ofe" > "$WORK/mu_trp.ofe"
		# 直接解法の過渡解析 : 分解は行列を全 rank に集めて 1 回だけ (1 次 / 3 次の六面体、gauge = 1 + direct = 1)
		awk '/^analysis/{print "gauge = 1"; print "direct = 1"} {print}' "$WORK/mu_tr.ofe" > "$WORK/mu_trd.ofe"
		awk '/^mesh/{print "mesh = bar_hex3.msh"; next} {print}' "$WORK/mu_trd.ofe" > "$WORK/mu_trd3.ofe"
		for c in bar_tet2 bar_ho3 bar_hex3 bar_prismx3t bar_mix_tri3 tr tr3 trp trd trd3; do
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv" "$WORK/mu_ref.csv"
			(cd "$WORK" && "$OFE" -n 2 "mu_$c.ofe" > /dev/null 2>&1) || { echo "  mpisolve = 2 $c : the serial run failed -> NG" >&2; status=1; }
			cp "$WORK/ofe.out" "$WORK/mu_ref.out" 2> /dev/null || true
			[ -f "$WORK/ofe_transient.csv" ] && cp "$WORK/ofe_transient.csv" "$WORK/mu_ref.csv"
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv"
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 "mu_$c.ofe" > /dev/null 2>&1) || true
			k=$(grep -c "the matrix is distributed by rows" "$WORK/ofe.log" || true)
			r=OK
			cmp -s "$WORK/mu_ref.out" "$WORK/ofe.out" || r=NG
			if [ -f "$WORK/mu_ref.csv" ]; then cmp -s "$WORK/mu_ref.csv" "$WORK/ofe_transient.csv" || r=NG; fi
			if [ "$r" = OK ] && [ "$k" = 2 ]; then
				echo "  mpisolve = 2, np = 2 : A ($c) gives byte-identical output, $k distributed matrices : OK"
			else
				echo "  mpisolve = 2, np = 2 : A ($c) differs from the serial run (or $k of 2 matrices distributed) -> NG" >&2
				status=1
			fi
		done
		# 断面 2 次元の M (線形、構造格子・三角形) と F (構造格子・三角形・B-H の実効磁気抵抗率法)、熱連成 (構造格子・
		# 四面体・過渡解析)。M / F は K と M (σ) を、熱連成は電気・熱・熱容量の行列を同じ分け方で詰める
		cp "$SRC/plate_line_dc.ofe" "$SRC/plate2d_dc.ofe" "$SRC/plate2d.msh" "$SRC/plate_line_ac.ofe" "$SRC/plate2d_ac.ofe" \
		   "$SRC/plate_line_bh_ac.ofe" "$SRC/thermal_bar.ofe" "$SRC/thermal_tet.ofe" "$SRC/thermal_transient.ofe" "$WORK/"
		for c in plate_line_dc plate2d_dc plate_line_ac plate2d_ac plate_line_bh_ac thermal_bar thermal_tet thermal_transient; do
			[ -f "$WORK/$c.ofe" ] || { echo "  mpisolve = 2 $c : no input -> NG" >&2; status=1; continue; }
			m=$(awk '/^mesh/{print $3}' "$WORK/$c.ofe"); [ -n "$m" ] && cp "$SRC/$m" "$WORK/" 2> /dev/null
			awk '/^analysis/{print "mpisolve = 2"} {print}' "$WORK/$c.ofe" > "$WORK/mv_$c.ofe"
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv" "$WORK/mv_ref.csv"
			(cd "$WORK" && "$OFE" -n 2 "mv_$c.ofe" > /dev/null 2>&1) || { echo "  mpisolve = 2 $c : the serial run failed -> NG" >&2; status=1; }
			cp "$WORK/ofe.out" "$WORK/mv_ref.out" 2> /dev/null || true
			[ -f "$WORK/ofe_transient.csv" ] && cp "$WORK/ofe_transient.csv" "$WORK/mv_ref.csv"
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv"
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 "mv_$c.ofe" > /dev/null 2>&1) || true
			k=$(grep -c "the matrix is distributed by rows" "$WORK/ofe.log" || true)
			r=OK
			cmp -s "$WORK/mv_ref.out" "$WORK/ofe.out" || r=NG
			if [ -f "$WORK/mv_ref.csv" ]; then cmp -s "$WORK/mv_ref.csv" "$WORK/ofe_transient.csv" || r=NG; fi
			if [ "$r" = OK ] && [ "$k" -ge 2 ]; then
				echo "  mpisolve = 2, np = 2 : $c gives byte-identical output, $k distributed matrices : OK"
			else
				echo "  mpisolve = 2, np = 2 : $c differs from the serial run (or $k matrices distributed) -> NG" >&2
				status=1
			fi
		done
		# 非線形の M (Newton の B-H・J-A・渦電流 + J-A の過渡) と、非線形の A の過渡解析 (1 次の J-A、2 次の B-H。接線の
		# 行列 Kt も同じ分け方で詰める)
		cp "$SRC/plate_line_bh.ofe" "$SRC/plate_line_ja.ofe" "$SRC/lamination_step.ofe" "$SRC/bar_tet2c.msh" "$WORK/"
		grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^frequency/{next} /^voltage/{print "voltage = 1e-4"; next}
			/^analysis/{print "transient = 2e-4 10"; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; print "nlsolver = 200 1e-9 1"} {print}' > "$WORK/a1ja.ofe"
		grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_tet2c.msh"; next} /^frequency/{next} /^voltage/{print "voltage = 1e-4"; next}
			/^analysis/{print "transient = 2e-4 10"; print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; print "nlsolver = 50 1e-9 1"} {print}' > "$WORK/a2bh.ofe"
		for c in plate_line_bh plate_line_ja lamination_step a1ja a2bh; do
			awk '/^analysis/{print "mpisolve = 2"} {print}' "$WORK/$c.ofe" > "$WORK/mn_$c.ofe"
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv" "$WORK/mn_ref.csv"
			(cd "$WORK" && "$OFE" -n 2 "mn_$c.ofe" > /dev/null 2>&1) || { echo "  mpisolve = 2 $c : the serial run failed -> NG" >&2; status=1; }
			cp "$WORK/ofe.out" "$WORK/mn_ref.out" 2> /dev/null || true
			[ -f "$WORK/ofe_transient.csv" ] && cp "$WORK/ofe_transient.csv" "$WORK/mn_ref.csv"
			rm -f "$WORK/ofe.out" "$WORK/ofe_transient.csv"
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 "mn_$c.ofe" > /dev/null 2>&1) || true
			k=$(grep -c "the matrix is distributed by rows" "$WORK/ofe.log" || true)
			r=OK
			cmp -s "$WORK/mn_ref.out" "$WORK/ofe.out" || r=NG
			if [ -f "$WORK/mn_ref.csv" ]; then cmp -s "$WORK/mn_ref.csv" "$WORK/ofe_transient.csv" || r=NG; fi
			if [ "$r" = OK ] && [ "$k" -ge 1 ]; then
				echo "  mpisolve = 2, np = 2 : nonlinear $c gives byte-identical output, $k distributed matrices logged : OK"
			else
				echo "  mpisolve = 2, np = 2 : nonlinear $c differs from the serial run (or $k matrices distributed) -> NG" >&2
				status=1
			fi
		done
		# 自己検証 (E / P) は分散しない (入力エラー)
		awk '/^analysis/{print "mpisolve = 2"} {print}' "$SRC/edge_test.ofe" > "$WORK/mdx_e.ofe"
		cp "$SRC/box_tet.msh" "$WORK/"
		(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 mdx_e.ofe > /dev/null 2>&1) \
			&& { echo "  mpisolve = 2 with analysis E : accepted -> NG" >&2; status=1; } \
			|| echo "  mpisolve = 2 with analysis E : rejected -> OK"
		grep -q "mpisolve = 2 (the matrix distributed over the ranks) supports analysis C / L / R / M / F / A" "$WORK/ofe.log" \
			|| { echo "  *** it was rejected for a different reason" >&2; status=1; }
		# 直接解法 (direct = 1) + mpisolve = 2 : 分解の間だけ各 rank の行ブロックを全 rank に集めて (crs_gather_full) 全 rank が同じ分解を
		# する。実対称 (四面体・構造格子の C の Cholesky) と複素対称 (A-φ の LDLᵀ、gauge = 1) で、行列を分散したうえで ofe.out が直列と
		# バイト一致すること (集めずに分解する・値を集めない誤りはどちらも 3 ケースすべてで落ちる)
		cp "$SRC/box_tet.ofe" "$SRC/box_tet.msh" "$SRC/parallel_plate.ofe" "$SRC/bar_eddy.ofe" "$SRC/bar_tet.msh" "$WORK/"
		awk '/^analysis/{print "mpisolve = 2"; print "direct = 1"} {print}' "$WORK/box_tet.ofe" > "$WORK/mdd_c.ofe"
		awk '/^analysis/{print "mpisolve = 2"; print "direct = 1"} {print}' "$WORK/parallel_plate.ofe" > "$WORK/mdd_s.ofe"
		grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^analysis/{print "mpisolve = 2"; print "direct = 1"; print "gauge = 1"} {print}' > "$WORK/mdd_a.ofe"
		for c in mdd_c:1 mdd_s:1 mdd_a:2; do
			f=${c%%:*}; nd=${c#*:}
			rm -f "$WORK/ofe.out"
			(cd "$WORK" && "$OFE" -n 2 "$f.ofe" > /dev/null 2>&1) || { echo "  $f : the serial run failed -> NG" >&2; status=1; }
			cp "$WORK/ofe.out" "$WORK/mdd_ref.out" 2> /dev/null || true
			rm -f "$WORK/ofe.out"
			(cd "$WORK" && mpirun -np 2 "$OFE" -n 2 "$f.ofe" > /dev/null 2>&1) || true
			k=$(grep -c "the matrix is distributed by rows" "$WORK/ofe.log" || true)
			if [ -s "$WORK/mdd_ref.out" ] && cmp -s "$WORK/mdd_ref.out" "$WORK/ofe.out" && [ "$k" = "$nd" ]; then
				echo "  mpisolve = 2 + direct = 1, np = 2 : $f gives a byte-identical ofe.out, $k distributed matrices : OK"
			else
				echo "  mpisolve = 2 + direct = 1, np = 2 : $f differs from the serial run (or $k of $nd matrices distributed) -> NG" >&2
				status=1
			fi
		done
		;;
	esac
fi
# mpisolve = 1 は MPI の無いビルドでは黙って直列に落ちず入力エラー (MPI のビルドでは直列でも走る)
awk '/^analysis/{print "mpisolve = 1"} {print}' "$SRC/parallel_plate.ofe" > "$WORK/msx.ofe"
msmsg=$( (cd "$WORK" && "$OFE" -n 2 msx.ofe 2>&1) || true)
case "$msmsg" in
*"needs a build with -DWITH_MPI=ON"*)
	echo "  [mpi] mpisolve = 1 in a build without MPI : rejected -> OK" ;;
*)
	if grep -q "normal end" "$WORK/ofe.log"; then
		echo "  [mpi] mpisolve = 1 without mpirun (MPI build) : runs serially -> OK"
	else
		echo "  [mpi] mpisolve = 1 : neither rejected nor run -> NG" >&2; status=1
	fi ;;
esac
awk '/^analysis/{print "mpisolve = 2"} {print}' "$SRC/parallel_plate.ofe" > "$WORK/msx2.ofe"
msmsg=$( (cd "$WORK" && "$OFE" -n 2 msx2.ofe 2>&1) || true)
case "$msmsg" in
*"needs a build with -DWITH_MPI=ON"*)
	echo "  [mpi] mpisolve = 2 in a build without MPI : rejected -> OK" ;;
*)
	if grep -q "normal end" "$WORK/ofe.log"; then
		echo "  [mpi] mpisolve = 2 without mpirun (MPI build) : runs serially -> OK"
	else
		echo "  [mpi] mpisolve = 2 : neither rejected nor run -> NG" >&2; status=1
	fi ;;
esac

# Gmsh **バイナリ**形式の読み込み。
#
# 検証用のファイルは**本物の gmsh に作らせてある** (4.12.1):
#   gmsh -0 <格子> -o <出力> -format msh22|msh41 [-bin]
# 自作の書き手と読み手が同じ誤解を共有していると、テストは通るのに実際の
# ツールが出したファイルで落ちる。形式の検証では出所が本質なので、
# ここだけは自前で書き出したファイルを使わない。
#
# gmsh は変換のたびに節点を振り直すため、比較する ASCII 側も**同じ変換で
# 出したもの** (box_bin.msh 等) を置いてある。元の mkmesh.py 出力と直接
# 比べると節点の並びが違い、丸めの順序が変わって一致しない。
echo "[gmsh binary] the same mesh in ASCII and binary must give identical results"
for m in "$SRC"/*.msh; do
	[ -f "$m" ] && cp "$m" "$WORK/"
done
bin_same() {	# bin_same <ラベル> <.ofe> <ASCII の .msh> <バイナリの .msh>
	# **本当にバイナリかを確かめる。** ASCII に差し替えても一致検査は通るので、
	# それだけでは「バイナリを読めている」ことの証拠にならない
	if ! head -c 24 "$WORK/$4" | tr '\n' ' ' | grep -qa 'MeshFormat [0-9.]* 1 8'; then
		echo "  $1 : $4 is not a binary Gmsh file -> NG" >&2
		status=1
		return
	fi
	sed "s/^mesh = .*/mesh = $3/" "$SRC/$2" > "$WORK/bm_a.ofe"
	sed "s/^mesh = .*/mesh = $4/" "$SRC/$2" > "$WORK/bm_b.ofe"
	if ! (cd "$WORK" && "$OFE" -n 2 bm_a.ofe > /dev/null && "$OFE_POST" > /dev/null); then
		echo "  $1 : the ASCII run failed -> NG" >&2
		status=1
		return
	fi
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/bm_a.csv"
	if ! (cd "$WORK" && "$OFE" -n 2 bm_b.ofe > /dev/null && "$OFE_POST" > /dev/null); then
		echo "  $1 : the binary run failed -> NG" >&2
		status=1
		return
	fi
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/bm_b.csv"
	if cmp -s "$WORK/bm_a.csv" "$WORK/bm_b.csv"; then
		echo "  $1 : identical -> OK"
	else
		echo "  $1 : differ -> NG" >&2
		diff "$WORK/bm_a.csv" "$WORK/bm_b.csv" | head -4 >&2
		status=1
	fi
}
# 3 次元四面体 / 断面 2 次元三角形 / 2 次要素の 3 種を、2.2 と 4.1 の両方で。
# 2 次要素を入れてあるのは、バイナリでは節点数が型から決まる (10 / 6) ためで、
# 型ごとの節点数表を間違えるとここでずれる
bin_same "3-D tetrahedra, binary 2.2" box_tet.ofe box_bin.msh box_bin_22.msh
bin_same "3-D tetrahedra, binary 4.1" box_tet.ofe box_bin.msh box_bin_41.msh
bin_same "2-D triangles, binary 2.2" plate2d_dc.ofe plate2d_bin.msh plate2d_bin_22.msh
bin_same "2-D triangles, binary 4.1" plate2d_dc.ofe plate2d_bin.msh plate2d_bin_41.msh
bin_same "order-2 tetrahedra, binary 2.2" box_p2.ofe box_p2_bin.msh box_p2_bin_22.msh
bin_same "order-2 tetrahedra, binary 4.1" box_p2.ofe box_p2_bin.msh box_p2_bin_41.msh
# ピラミッドを含む混在格子 (型 2/3/4/5/7 が 1 つのファイルに同居する)。
# バイナリでは節点数が型の表から決まるので、型 7 = 5 節点の表の誤りはここで
# ずれる。ファイルは本物の gmsh (4.12.1) に box_hexpyrtet.msh を変換させたもの
bin_same "hex-pyramid-tet mix, binary 2.2" box_hexpyrtet.ofe box_hexpyrtet_bin.msh box_hexpyrtet_bin_22.msh
bin_same "hex-pyramid-tet mix, binary 4.1" box_hexpyrtet.ofe box_hexpyrtet_bin.msh box_hexpyrtet_bin_41.msh
# 2 次の六面体 (型 12 と 9 節点四角形 = 型 10)。バイナリでは節点数が型の表から
# 決まるので、27 / 9 の表の誤りはここでずれる。ファイルは本物の gmsh 製
bin_same "order-2 hexahedra, binary 2.2" box_hex2.ofe box_hex2_bin.msh box_hex2_bin_22.msh
bin_same "order-2 hexahedra, binary 4.1" box_hex2.ofe box_hex2_bin.msh box_hex2_bin_41.msh
# ASCII 4.1 のピラミッド (read_elements_v41 の節点数表と $Entities 経由の
# 物理タグ)。比較の基準は**同じ gmsh 変換で出した 2.2 ASCII** (gmsh は変換の
# たびに節点を振り直すので、元の box_hexpyrtet.msh と直接比べると丸めの順序が
# 変わって一致しない)
sed 's/^mesh = .*/mesh = box_hexpyrtet_bin.msh/' "$SRC/box_hexpyrtet.ofe" > "$WORK/pm_a.ofe"
sed 's/^mesh = .*/mesh = box_hexpyrtet_41.msh/' "$SRC/box_hexpyrtet.ofe" > "$WORK/pm_b.ofe"
(cd "$WORK" && "$OFE" -n 2 pm_a.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/pm_a.csv"
(cd "$WORK" && "$OFE" -n 2 pm_b.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/pm_b.csv"
if cmp -s "$WORK/pm_a.csv" "$WORK/pm_b.csv"; then
	echo "  hex-pyramid-tet mix, ASCII 4.1 : identical -> OK"
else
	echo "  hex-pyramid-tet mix, ASCII 4.1 : differ -> NG" >&2
	diff "$WORK/pm_a.csv" "$WORK/pm_b.csv" | head -4 >&2
	status=1
fi
# 2 次の六面体の ASCII 4.1 (read_elements_v41 の節点数表)
sed 's/^mesh = .*/mesh = box_hex2_bin.msh/' "$SRC/box_hex2.ofe" > "$WORK/h2_a.ofe"
sed 's/^mesh = .*/mesh = box_hex2_41.msh/' "$SRC/box_hex2.ofe" > "$WORK/h2_b.ofe"
(cd "$WORK" && "$OFE" -n 2 h2_a.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/h2_a.csv"
(cd "$WORK" && "$OFE" -n 2 h2_b.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/h2_b.csv"
if cmp -s "$WORK/h2_a.csv" "$WORK/h2_b.csv"; then
	echo "  order-2 hexahedra, ASCII 4.1 : identical -> OK"
else
	echo "  order-2 hexahedra, ASCII 4.1 : differ -> NG" >&2
	status=1
fi

# Gmsh 3.0 (gmsh 4.15.2 に `Mesh.MshFileVersion = 3` で書かせたもの、ASCII とバイナリ)。4.1 と同じく物理タグはエンティティに
# 付くが、エンティティの行 (外接直方体が無く、境界が物理タグより前) と節点・要素の行 (1 行 1 個、要素は自分の節点数を持つ) が違う。
# 基準は同じ変換の元の 2.2 (*_bin.msh)。ファイルの版を先に確かめる (2.2 に差し替えても一致検査は通るので)
fmt_same() {	# fmt_same <ラベル> <$WORK の .ofe> <基準の .msh> <比べる .msh> <比べる側の $MeshFormat の版>
	if [ "$5" = 1 ]; then
		# 1.x には $MeshFormat が無く、先頭が $NOD
		if ! sed -n 1p "$WORK/$4" | grep -qa '^\$NOD'; then echo "  $1 : $4 is not a Gmsh 1.x file -> NG" >&2; status=1; return; fi
	elif ! sed -n 2p "$WORK/$4" | grep -qa "^$5 "; then
		echo "  $1 : $4 is not a Gmsh $5 file -> NG" >&2; status=1; return
	fi
	sed "s/^mesh = .*/mesh = $3/" "$WORK/$2" > "$WORK/fm_a.ofe"
	sed "s/^mesh = .*/mesh = $4/" "$WORK/$2" > "$WORK/fm_b.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 fm_a.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  $1 : the reference run failed -> NG" >&2; status=1; return; }
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/fm_a.csv"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 fm_b.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  $1 : the run failed -> NG" >&2; status=1; return; }
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/fm_b.csv"
	if cmp -s "$WORK/fm_a.csv" "$WORK/fm_b.csv"; then
		echo "  $1 : identical to $3 -> OK"
	else
		echo "  $1 : differs from $3 -> NG" >&2
		diff "$WORK/fm_a.csv" "$WORK/fm_b.csv" | head -4 >&2
		status=1
	fi
}
for c in box_tet:box_bin:box plate2d_dc:plate2d_bin:plate2d box_p2:box_p2_bin:box_p2 box_hexpyrtet:box_hexpyrtet_bin:box_hexpyrtet box_hex2:box_hex2_bin:box_hex2; do
	o=${c%%:*}; r=${c#*:}; m=${r#*:}; r=${r%%:*}
	cp "$SRC/$o.ofe" "$WORK/"
	fmt_same "$o, ASCII 3.0" "$o.ofe" "$r.msh" "${m}_3.msh" 3
	fmt_same "$o, binary 3.0" "$o.ofe" "$r.msh" "${m}_bin_3.msh" 3
	fmt_same "$o, ASCII 1.x" "$o.ofe" "$r.msh" "${m}_1.msh" 1
done
# Gmsh 1.x ($NOD / $ELM、gmsh 4.15.2 の `-format msh1` で *_bin.msh から書かせたもの)。要素の行は「id 型 物理タグ 幾何タグ 節点数 節点...」で、
# 物理タグと幾何タグを取り違えると box_hex2_1 の電極の面 (物理 10 / 11、幾何 1 / 26) が消えて落ちる (他の 4 つは両方が同じ番号で等価)。
# 行の節点数が型と食い違うファイル (手で壊したもの) は理由をつけて弾く
awk 'BEGIN { f = 0 } /^\$ELM/ { f = 1; print; getline; print; next } f && !d && ($2 == 4) { $5 = 5; d = 1 } { print }' "$WORK/box_1.msh" > "$WORK/box_1_bad.msh"
sed 's/^mesh = .*/mesh = box_1_bad.msh/' "$SRC/box_tet.ofe" > "$WORK/v1_bad.ofe"
th_reject "Gmsh 1.x element line whose node count disagrees with its type" v1_bad.ofe "nodes in the \$ELM line"
# **面が複数の物理グループに属する格子** (gmsh_bar_hex.py の 3 次の六面体の棒。電極の面は awall にも入っている)。2.2 は面を
# グループごとに別の要素として書くが、3.0 / 4.1 はエンティティに物理タグを並べるので、**グループごとに格納しないと awall が
# 黙って落ちる** (以前の 4.1 の読み手は最初のタグだけを使い、100 kHz の R が +27% になっていた)。幾何から切った格子なので
# エンティティに境界の並びもある。g22 / g41 / g3 は同じ gmsh のセッションで書いたもの、c22 / cb3 / cb41 はその 2.2 を gmsh に
# 読み直させて書いたもの (読み直すと面が 2 重になるので、基準も同じ変換の 2.2)
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/fm_bar.ofe"
fmt_same "faces in two physical groups, ASCII 4.1" fm_bar.ofe bar_hex3_g22.msh bar_hex3_g41.msh 4.1
fmt_same "faces in two physical groups, ASCII 3.0" fm_bar.ofe bar_hex3_g22.msh bar_hex3_g3.msh 3
fmt_same "faces in two physical groups, binary 3.0" fm_bar.ofe bar_hex3_c22.msh bar_hex3_cb3.msh 3
fmt_same "faces in two physical groups, binary 4.1" fm_bar.ofe bar_hex3_c22.msh bar_hex3_cb41.msh 4.1
set -- $(awk -v f=1e5 -f "$SRC/bar_eddy_z.awk")
compare "faces in two physical groups (binary 4.1) : R == 1-D exact solution [ohm]" "$(awk -F, '$1 == "Rf" { f = 1; next } f && $1 == "1" { print $2; exit }' "$WORK/fm_b.csv")" "$1" 2e-4

# 逆エンディアンのファイル (*_sw.msh) : gmsh が書いたバイナリの数値を gmsh_swap_endian.py が自然な幅 (int32 / size_t / double) ごとに
# 並べ替えたもの (手元に別のエンディアンの gmsh が無いので。変換は 2 回かけると元に戻ることを自分で確かめ、並びを読み違えると節の終わりで
# 止まる)。マーカーが逆順の 1 ならバイト入れ替えで読み、元のファイルと rlc.csv がバイト一致すること。2.2 / 3.0 / 4.1、三角形・2 次・
# 種別の混在・面が複数の物理グループに属する 3 次の六面体 (4.1 の size_t の表・3.0 の節点のエンティティの int32 も入れ替わる)
sw_same() {	# sw_same <ラベル> <$WORK の .ofe> <元の .msh> <版>
	m=${3%.msh}
	if [ "$(head -c 40 "$WORK/${m}_sw.msh" | od -An -tx1 | tr -d ' \n' | grep -o '0a000000010a' | head -1)" != "0a000000010a" ]; then
		echo "  $1 : ${m}_sw.msh does not carry the big-endian marker -> NG" >&2; status=1; return
	fi
	fmt_same "$1" "$2" "$3" "${m}_sw.msh" "$4"
	if ! (cd "$WORK" && "$OFE" -n 2 fm_b.ofe 2>&1 | grep -q "opposite byte order (read with byte swapping)"); then
		echo "  $1 : the log does not say the file was byte-swapped -> NG" >&2; status=1
	fi
}
for f in box_tet plate2d_dc box_p2 box_hexpyrtet box_hex2; do cp "$SRC/$f.ofe" "$WORK/"; done
sw_same "opposite byte order, binary 2.2 (tetrahedra)" box_tet.ofe box_bin_22.msh 2.2
sw_same "opposite byte order, binary 4.1 (tetrahedra)" box_tet.ofe box_bin_41.msh 4.1
sw_same "opposite byte order, binary 3.0 (tetrahedra)" box_tet.ofe box_bin_3.msh 3
sw_same "opposite byte order, binary 2.2 (triangles)" plate2d_dc.ofe plate2d_bin_22.msh 2.2
sw_same "opposite byte order, binary 4.1 (triangles)" plate2d_dc.ofe plate2d_bin_41.msh 4.1
sw_same "opposite byte order, binary 4.1 (order-2 tetrahedra)" box_p2.ofe box_p2_bin_41.msh 4.1
sw_same "opposite byte order, binary 2.2 (hex-pyramid-tet mix)" box_hexpyrtet.ofe box_hexpyrtet_bin_22.msh 2.2
sw_same "opposite byte order, binary 4.1 (order-2 hexahedra)" box_hex2.ofe box_hex2_bin_41.msh 4.1
sw_same "opposite byte order, binary 4.1 (faces in two physical groups)" fm_bar.ofe bar_hex3_cb41.msh 4.1
sw_same "opposite byte order, binary 3.0 (faces in two physical groups)" fm_bar.ofe bar_hex3_cb3.msh 3
# マーカーがどちらの順でも 1 でないファイル (手で壊したもの) は読み違えずに落ちること
printf '$MeshFormat\n2.2 1 8\n\002\000\000\000\n$EndMeshFormat\n' > "$WORK/bin_badmarker.msh"
sed 's/^mesh = .*/mesh = bin_badmarker.msh/' "$SRC/box_tet.ofe" > "$WORK/binbm.ofe"
th_reject "binary Gmsh with an invalid endianness marker" binbm.ofe "invalid endianness marker"
# **知らない要素型はバイナリでは読み飛ばせない** (1 要素 1 行の ASCII と違い、
# 節点数が分からないと何バイト進めばよいか決まらない)。黙って誤読しないこと
sed 's/^mesh = .*/mesh = bin_unknown_type.msh/' "$SRC/box_tet.ofe" > "$WORK/binut.ofe"
mesh_reject "binary Gmsh with an unknown element type" binut.ofe
if ! (cd "$WORK" && "$OFE" -n 2 binut.ofe 2>&1 | grep -q "unknown element type"); then
	echo "  *** it was rejected for a different reason than the element type" >&2
	status=1
fi

# 断面 2 次元の 2 次要素 (6 節点三角形)。**導体内の Az は電流密度が一様なとき
# 厳密に 2 次**なので、内部インダクタンス 2t/3 を P2 は厳密に表せる。
# 1 次要素は -0.045% ずれるので、次数が効いていることがそのまま出る
echo "[plate2d_p2] second-order (6-node) triangles on the 2-D mesh"
run_case plate2d_p2
compare "Ldc [H/m]" "$(value_of Ldc)" 2.932153e-07 1e-5
compare "Rs [ohm/m]" "$(value_of Rs)" 6.896552e-01 1e-6
# 1 次との対比 (2 次が黙って 1 次に退行していないこと)
lp2=$(value_of Ldc)
run_case plate2d_dc
res=$(awk -v a="$(value_of Ldc)" -v b="$lp2" \
	'BEGIN{ e = 2.932153e-07
	        e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	        e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	        printf "P1 %+.4f%% vs P2 %+.4f%% -> %s", 100 * e1, 100 * e2,
	               ((e1 > 100 * e2) ? "OK" : "NG") }')
echo "  order 2 beats order 1 : $res"
case "$res" in *NG) status=1 ;; esac

echo "[plate2d_p2 F] the same mesh with the eddy-current analysis"
for pair in "1e3 6.896552e-01 2.932153e-07" "1e7 1.624296e+00 2.780550e-07"; do
	set -- $pair
	sed -e 's/plate2d.msh/plate2d_p2.msh/' -e "s/^frequency = .*/frequency = $1/" \
	    "$SRC/plate2d_ac.ofe" > "$WORK/p2ac.ofe"
	(cd "$WORK" && "$OFE" -n 2 p2ac.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R(f=$1) [ohm/m]" "$(value_of Rf)" "$2" 1e-4
	compare "L(f=$1) [H/m]" "$(value_of Lf)" "$3" 1e-4
done
# 場の出力 : 2 次三角形でも恒等式が成り立つこと + セル型が QUADRATIC_TRIANGLE
sed -e 's/plate2d.msh/plate2d_p2.msh/' -e 's/^analysis = F/fieldout = 1\nanalysis = F/' \
    "$SRC/plate2d_ac.ofe" > "$WORK/p2fld.ofe"
(cd "$WORK" && "$OFE" -n 2 p2fld.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "field area (P2 2-D) [m^2]" "$(vtk vol J_F_re_port1)" 3.0e-7 1e-9
pf=$(awk -v a="$(vtk int2 J_F_re_port1)" -v b="$(vtk int2 J_F_im_port1)" \
	'BEGIN{ printf "%.10e", (a + b) / (2 * 5.8e7) }')
pt=$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
	        printf "%.10e", 0.5 * R / ((R * R) + (X * X)) }')
compare "ohmic loss from the field (P2 2-D) [W/m]" "$pf" "$pt" 1e-4
res=$(awk '
	NF == 0       { next }
	/^CELLS/      { st = "c"; k = 0; next }
	/^CELL_TYPES/ { st = "t"; k = 0; next }
	/^[A-Z_]+ /   { st = ""; next }
	st == "t" { k++; if ($1 != 22) type++; next }
	st == "c" { if ($1 != 6) nn++; next }
	END { if (k == 0) { printf "NG (no cells)" }
	      else if (type || nn) { printf "NG (%d not type 22, %d not 6-node)", type, nn }
	      else { printf "OK" } }' "$WORK/ofe_field.vtk")
echo "  VTK cell type is QUADRATIC_TRIANGLE with 6 nodes : $res"
case "$res" in NG*) status=1 ;; esac
# 次数の混在は弾くこと
awk '/^[0-9]+ 9 2 / && !done { print $1, 2, 2, $4, $5, $6, $7, $8; done = 1; next } { print }' \
    "$SRC/plate2d_p2.msh" > "$WORK/mix2d.msh"
sed 's/^mesh = .*/mesh = mix2d.msh/' "$SRC/plate2d_p2.ofe" > "$WORK/p2mix.ofe"
cp "$SRC/plate2d_p2.ofe" "$WORK/"
mx_same "mixed triangle orders in a 2-D mesh (one 3-node triangle among 6-node ones)" plate2d_p2.ofe p2mix.ofe

# ---- 断面 2 次元の 3 次三角形 (10 節点、gmsh の tri10) ----
#
# 局所節点の並びは gmsh 4.15.2 の tri10 を重心座標で分類した実測の表 (unstruct.c の
# TRI3_A)。形状関数は 3 次四面体と同じ多重指数の Lagrange の式、積分は Duffy + 4 点。
#   (a) DC : 導体内の Az は 2 次なので Ldc・Rs は P2 と同じく閉形式に厳密
#   (b) F (10 MHz、t/δ = 2.4) : 1 次元厳密解に R +6.7e-8 / L +1.8e-7 (実測)。許容 1e-6。
#       **3 次特有の基底を検査できるのは表皮効果の解だけ** (DC の 2 次の Az は P2 の
#       部分空間で厳密に表せる)。同じ頂点の 2 次格子 (plate2d_p3o2.msh、gmsh の -order 2)
#       より R の誤差が 100 倍以上小さいこと (実測 7200 倍) を assert する。L は 43 倍 (> 10)
#   (c) 2.2 と 4.1 (同じ gmsh の変換で出したもの) で rlc.csv が完全一致
#   (d) 場の出力 : 面積と損失の恒等式、セルは VTK_LAGRANGE_TRIANGLE (10 節点)
#   (e) 次数の混在は弾く
echo "[plate2d_p3] third-order (10-node) triangles on the 2-D mesh (gmsh tri10)"
run_case plate2d_p3
compare "Ldc (P3) [H/m]" "$(value_of Ldc)" 2.932153e-07 1e-5
compare "Rs (P3) [ohm/m]" "$(value_of Rs)" 6.896552e-01 1e-6
p3z() {	# p3z <格子> <周波数> : plate2d_ac.ofe の格子と周波数を差し替えて解く
	sed -e "s/plate2d.msh/$1/" -e "s/^frequency = .*/frequency = $2/" "$SRC/plate2d_ac.ofe" > "$WORK/p3ac.ofe"
	(cd "$WORK" && "$OFE" -n 2 p3ac.ofe > /dev/null && "$OFE_POST" > /dev/null)
}
#     閉形式 (awk で全桁) : R = 2k (S + s)、X = 2k (S - s) + ωμ0 d/W、
#     k = 1/(δσW (cosh 2a - cos 2a))、S = sinh 2a、s = sin 2a、a = t/δ
set -- $(awk 'BEGIN { pi = atan2(0, -1); mu = 4e-7 * pi; s = 5.8e7; W = 1e-3; t = 0.05e-3; d = 0.2e-3
	om = 2 * pi * 1e7; de = sqrt(2 / (om * mu * s)); a = t / de
	S = (exp(2 * a) - exp(-2 * a)) / 2; C = (exp(2 * a) + exp(-2 * a)) / 2
	k = 1 / (de * s * W * (C - cos(2 * a)))
	printf "%.12e %.12e", 2 * k * (S + sin(2 * a)), (2 * k * (S - sin(2 * a)) + om * mu * d / W) / om }')
rex=$1; lex=$2
p3z plate2d_p3.msh 1e7
r3=$(value_of Rf); l3=$(value_of Lf)
compare "R(f = 10 MHz, P3) vs coth closed form [ohm/m]" "$r3" "$rex" 1e-6
compare "L(f = 10 MHz, P3) vs coth closed form [H/m]" "$l3" "$lex" 1e-6
p3z plate2d_p3o2.msh 1e7
res=$(awk -v a="$(value_of Rf)" -v b="$r3" -v c="$(value_of Lf)" -v d="$l3" -v r="$rex" -v l="$lex" 'BEGIN {
	e2 = (a - r) / r; if (e2 < 0) e2 = -e2
	e3 = (b - r) / r; if (e3 < 0) e3 = -e3
	f2 = (c - l) / l; if (f2 < 0) f2 = -f2
	f3 = (d - l) / l; if (f3 < 0) f3 = -f3
	ok = (e2 > 100 * e3) && (f2 > 10 * f3)
	printf "%s (R : P2 %.2e vs P3 %.2e, L : P2 %.2e vs P3 %.2e)", ok ? "OK" : "NG", e2, e3, f2, f3 }')
echo "  order 3 beats order 2 on the same vertices (10 MHz) : $res"
case "$res" in NG*) status=1 ;; esac
#     1 kHz (表皮効果なし) では DC と同じく P2 / P3 とも厳密
p3z plate2d_p3.msh 1e3
compare "R(f = 1 kHz, P3) [ohm/m]" "$(value_of Rf)" 6.896552e-01 1e-6
compare "L(f = 1 kHz, P3) [H/m]" "$(value_of Lf)" 2.932153e-07 1e-5
# (c) 2.2 と 4.1
sed 's/^mesh = .*/mesh = plate2d_p3_41.msh/' "$SRC/plate2d_p3.ofe" > "$WORK/p3_41.ofe"
(cd "$WORK" && "$OFE" -n 2 p3_41.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/p3_41.csv"
run_case plate2d_p3
grep -v '^title' "$WORK/rlc.csv" > "$WORK/p3_22.csv"
if cmp -s "$WORK/p3_22.csv" "$WORK/p3_41.csv"; then echo "  10-node triangles, ASCII 2.2 vs 4.1 : identical -> OK"
else echo "  10-node triangles, ASCII 2.2 vs 4.1 : differ -> NG" >&2; status=1; fi
# (d) 場の出力
sed -e 's/plate2d.msh/plate2d_p3.msh/' "$SRC/plate2d_ac.ofe" | awk '/^analysis/{print "fieldout = 1"} {print}' > "$WORK/p3fld.ofe"
(cd "$WORK" && "$OFE" -n 2 p3fld.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "field area (P3 2-D) [m^2]" "$(vtk vol J_F_re_port1)" 3.0e-7 1e-9
pf=$(awk -v a="$(vtk int2 J_F_re_port1)" -v b="$(vtk int2 J_F_im_port1)" \
	'BEGIN{ printf "%.10e", (a + b) / (2 * 5.8e7) }')
pt=$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
	        printf "%.10e", 0.5 * R / ((R * R) + (X * X)) }')
compare "ohmic loss from the field (P3 2-D) [W/m]" "$pf" "$pt" 1e-4
res=$(awk '
	NF == 0       { next }
	/^CELLS/      { st = "c"; k = 0; next }
	/^CELL_TYPES/ { st = "t"; k = 0; next }
	/^[A-Z_]+ /   { st = ""; next }
	st == "t" { k++; if ($1 != 69) type++; next }
	st == "c" { if ($1 != 10) nn++; next }
	END { if (k == 0) { printf "NG (no cells)" }
	      else if (type || nn) { printf "NG (%d not type 69, %d not 10-node)", type, nn }
	      else { printf "OK" } }' "$WORK/ofe_field.vtk")
echo "  VTK cells are VTK_LAGRANGE_TRIANGLE (type 69, 10 nodes) : $res"
case "$res" in NG*) status=1 ;; esac
# (e) 次数の混在 (tri10 を 1 つだけ頂点の tri3 にする) は 3 次に上げて解く。直線の三角形なので一様な 3 次と同じ離散問題
#     (tri10 の先頭 6 節点を tri6 にすると辺の節点が 1/3 の位置の歪んだ要素になり、上げてもその形のままなので一致しない)
awk '/^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 }
	e && ($2 == 21) && !done { s = $1 " 2"; for (i = 3; i <= 3 + $3 + 3; i++) s = s " " $i; print s; done = 1; next } { print }' \
	"$SRC/plate2d_p3.msh" > "$WORK/mix3d2.msh"
sed 's/^mesh = .*/mesh = mix3d2.msh/' "$SRC/plate2d_p3.ofe" > "$WORK/p3mix.ofe"
cp "$SRC/plate2d_p3.ofe" "$WORK/"
mx_same "mixed triangle orders in a 2-D mesh (one 3-node triangle among 10-node ones)" plate2d_p3.ofe p3mix.ofe

# 異方性の μ。**B は ∇Az を 90 度回したものなので、ν を ∇Az にそのまま掛けると
# 面内 2 成分を取り違える。** 等方性では一致するので等方性ケースでは検出できない。
# 1 次元解では B が p 軸を向くので、効くのは μ_pp だけ (μ_qq は L を変えない)。
#   構造格子 : tline = Z -> p = x   (plate_line_dc の形状)
#   2 次元格子 : tline = X -> p = y (plate2d の形状)
echo "[plate2d_rot] the same cross-section rotated 90 degrees in the plane"
run_case plate2d_rot
# 面内で回しただけなので等方性の答えは変わらない (回転不変性)
compare "rotated mesh, isotropic Ldc [H/m]" "$(value_of Ldc)" 2.932153e-07 0.002

echo "[anisotropic mu] the in-plane tensor must act on B, not on grad(Az)"
aniso_mu() {	# aniso_mu <ラベル> <ofe> <sed で入れる anisomur 行> <期待値>
	sed "s/^region = 1 2/region = 1 2\n$3/" "$SRC/$2.ofe" > "$WORK/amu.ofe"
	(cd "$WORK" && "$OFE" -n 2 amu.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "$1" "$(value_of Ldc)" "$4" 0.002
}
# L'dc = mu0 (mur_pp d + 2t/3) / W
aniso_mu "2-D mesh, mu_yy = 5 (along B)"     plate2d_dc "anisomur = 2 1.0 5.0 1.0" 1.298525e-06
aniso_mu "2-D mesh, mu_zz = 5 (across B)"    plate2d_dc "anisomur = 2 1.0 1.0 5.0" 2.932153e-07
# **面内で 90 度回した格子も回すこと。** 1 次元解では面内勾配の片方しか立たない
# ので、片方の格子だけだと面内テンソルの一方の成分が一度も検査されない
# (実測: c_pp を壊す変異が回転前の格子だけでは素通りした)
aniso_mu "rotated mesh, mu_zz = 5 (along B)"  plate2d_rot "anisomur = 2 1.0 1.0 5.0" 1.298525e-06
aniso_mu "rotated mesh, mu_yy = 5 (across B)" plate2d_rot "anisomur = 2 1.0 5.0 1.0" 2.932153e-07

# 非対角成分 (ν_pq) はここでしか検査できない。
#
# 1 次元解では ∂Az/∂p = 0 なので非対角項が効かず、同軸は回転対称なので
# テンソルを回しても答えが変わらない (符号を反転してもビット単位で同じ結果に
# なることを確認済み)。**斜めに回した非対称断面**だけが効く。
#
# plate2d_r30.msh は plate2d.msh を面内に 30 度回しただけで位相は同一なので、
# 材料テンソルも同じ 30 度回せば**元と合同な離散問題**になり、答えは一致する
# はずである (実測で全桁一致)。これが恒等式になる。
#
#   mu = diag(5, 1) を 30 度回す:
#     mu_yy = 5c^2 + 1s^2 = 4,  mu_zz = 5s^2 + 1c^2 = 2,
#     mu_yz = (5-1) c s = 1.7320508075688772
#
# 非対角を落とすと L が -32.0%、符号を反転すると回転でなく鏡映になるので
# やはりずれる
echo "[off-diagonal mu] rotate the mesh and the tensor by the same angle"
run_case plate2d_r30
compare "rotated 30deg, isotropic Ldc [H/m]" "$(value_of Ldc)" 2.932153e-07 0.002
aniso_mu "rotated 30deg mesh + tensor" plate2d_r30 \
	"anisomur = 2 1.0 4.0 2.0 0.0 1.732050807568877 0.0" 1.298525e-06
# 対照 : 非対角を落とすと合同でなくなるので必ずずれること
sed 's/^region = 1 2/region = 1 2\nanisomur = 2 1.0 4.0 2.0 0.0 0.0 0.0/' \
    "$SRC/plate2d_r30.ofe" > "$WORK/amu0.ofe"
(cd "$WORK" && "$OFE" -n 2 amu0.ofe > /dev/null && "$OFE_POST" > /dev/null)
res=$(awk -v v="$(value_of Ldc)" -v e=1.298525e-06 \
	'BEGIN{ d = (v - e) / e; if (d < 0) d = -d
	        printf "%s (%.1f%% off)", ((d > 0.1) ? "OK" : "NG"), 100 * d }')
echo "  dropping mu_yz must change the answer : $res"
case "$res" in NG*) status=1 ;; esac
# 構造格子側は geometry で間隙に材料 2 を割り当てる
mkaniso() {
	sed -e "s/^conductorsigma = 0 5.8e7/material = 1.0 0\ngeometry = 2 1 0 1e-3 0.05e-3 0.25e-3 0 1e-4\n$1\nconductorsigma = 0 5.8e7/" \
	    "$SRC/plate_line_dc.ofe" > "$WORK/samu.ofe"
	(cd "$WORK" && "$OFE" -n 2 samu.ofe > /dev/null && "$OFE_POST" > /dev/null)
}
mkaniso "anisomur = 2 5.0 1.0 1.0"
compare "structured, mu_xx = 5 (along B)"  "$(value_of Ldc)" 1.298525e-06 0.002
mkaniso "anisomur = 2 1.0 5.0 1.0"
compare "structured, mu_yy = 5 (across B)" "$(value_of Ldc)" 2.932153e-07 0.002

# 2 次元格子で弾くべき入力
echo "[2-D mesh] inputs the solver must reject"
sed 's/^analysis = M/analysis = C/' "$SRC/plate2d_dc.ofe" > "$WORK/t2d_c.ofe"
mesh_reject "analysis C on a 2-D mesh" t2d_c.ofe
sed 's/^tline = X/tline = Y/' "$SRC/plate2d_dc.ofe" > "$WORK/t2d_plane.ofe"
mesh_reject "2-D mesh not normal to tline" t2d_plane.ofe
# B-H 曲線 ([M bh 2-D]) と 1 次の三角形のヒステリシス ([M ja 2-D]) は 2 次元格子でも解く。高次の三角形の J-A は [M ja 2-D] で弾く。
# 2 次元格子でも非線形・ヒステリシスの入力の検査 (単一ポートなど) は構造格子と共通 (mag_nl_checks)
cp "$SRC/plate2d.msh" "$WORK/"
awk '/^region = 1 2/{print; print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; next} /^analysis/{print "currentsweep = 1 2"} {print}' "$SRC/plate2d_dc.ofe" > "$WORK/t2d_cs.ofe"
th_reject "currentsweep without a ja material on a 2-D mesh" t2d_cs.ofe "currentsweep needs a hysteretic (ja) material"

# ---- 断面 2 次元の三角形の格子の非線形静磁場 (analysis = M + bh、Newton) ----
#
# assemble_newton_tri : 構造格子の assemble_newton と同じ残差とヤコビアン (ν(|B|) と rank-1 項 2 dν/dB² (∇N・∇A)(∇N・∇A)) を
# 三角形の積分点で組む (1 次は ∇A が要素内一定なので 1 点で厳密、高次は assemble_nu_tri と同じ積分則)。軸ごとの曲線 (bhaniso) は
# B_p = ∂A/∂q, B_q = −∂A/∂p で軸ごとに分離する。plate2d (W = 1 mm の板の間隙 d = 0.2 mm に磁性体) の閉形式は F の (a') と同じ
#   L = L_air + (B(I/W) − μ0 I/W) d / I   (L_air は同じ格子の線形の M)
#   (a) 1 次 : 1e-6 (実測 −4.0e-7 / 1.8e-9。三角形の間隙の H は 1 次元の一様から少しずれる)
#   (b) 2 次 / 3 次 : 1e-8 (間隙の B は一様、板の Az は 2 次なので P2 の空間で厳密)
#   (c) 面内に 30 度回した格子 (plate2d_r30、位相は同じ) で L と Newton の反復回数が一致 (B が軸に沿わないので rank-1 項の
#       面内 2 成分がどちらも効く)。反復回数の上限 (1 A で 8 回) — 接線の誤りは答えを変えず回数だけを変える
#   (d) 軸ごとの曲線 : B は Y 向きなので Y に等方性と同じ曲線、Z / X に硬い曲線を与えると等方性に 1e-5 (Y と Z を入れ替えると
#       桁違いにずれる)
echo "[M bh 2-D] nonlinear magnetostatics (B-H, Newton) on a 2-D triangular mesh"
cp "$SRC/plate2d.msh" "$SRC/plate2d_p2.msh" "$SRC/plate2d_p3.msh" "$SRC/plate2d_r30.msh" "$SRC/plate2d_dc.ofe" "$SRC/plate2d_r30.ofe" "$WORK/"
mb_run() {	# mb_run <.ofe> <電流> <格子 (空なら .ofe のまま)> <材料の行 ("|" 区切り、空なら等方性の曲線)> : "L 反復回数"
	awk -v cur="$2" -v m="$3" -v ex="$4" '/^mesh/{ if (m != "") print "mesh = " m; else print; next }
		/^region = 1 2/{ print; if (ex == "") { print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; print "bh = 2 10000 1.2" }
			else { n = split(ex, a, "|"); for (i = 1; i <= n; i++) print a[i] } next }
		/^current/{ print "current = " cur; print "nlsolver = 50 1e-8 1.0"; next } {print}' "$WORK/$1" > "$WORK/mb.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 mb.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "x 0"; return; }
	if grep -q "did not converge" "$WORK/ofe.log"; then echo "x 0"; return; fi
	echo "$(value_of Ldc) $(grep -cE '^  B-H +[0-9]+ ' "$WORK/ofe.log")"
}
mb_lin() {	# mb_lin <格子> : 同じ格子の線形の L
	sed "s/^mesh = .*/mesh = $1/" "$WORK/plate2d_dc.ofe" > "$WORK/mbl.ofe"
	(cd "$WORK" && "$OFE" -n 2 mbl.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1)
	value_of Ldc
}
mb_exp() { awk -v la="$1" -v I="$2" -v B="$3" 'BEGIN { pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7; printf "%.12e", la + (B - mu0 * I / 1e-3) * 0.2e-3 / I }'; }
for o in 1:plate2d.msh:1e-6 2:plate2d_p2.msh:1e-8 3:plate2d_p3.msh:1e-8; do
	ord=${o%%:*}; r=${o#*:}; msh=${r%%:*}; tol=${r#*:}
	la=$(mb_lin "$msh")
	for pair in "1.0 1.0" "5.0 1.0888888888889"; do
		set -- $pair
		set -- "$1" "$2" $(mb_run plate2d_dc.ofe "$1" "$msh" "")
		compare "order $ord, I = $1 A : L = L_air + (B(I/W) - mu0 I/W) d/I [H/m]" "$3" "$(mb_exp "$la" "$1" "$2")" "$tol"
		[ "$ord" = 1 ] && [ "$1" = 1.0 ] && { l1=$3; n1=$4; }
	done
done
set -- $(mb_run plate2d_r30.ofe 1.0 "" "")
compare "mesh rotated 30 degrees in the plane, I = 1 A : L == unrotated [H/m]" "$1" "$l1" 1e-9
res=$(awk -v a="$2" -v b="$n1" 'BEGIN { printf "%s (%d / %d)", ((a == b) && (b > 0) && (b <= 8)) ? "OK" : "NG", a, b }')
echo "  mesh rotated 30 degrees, I = 1 A : Newton iterations equal and <= 8 (rotated / unrotated) : $res"
case "$res" in NG*) status=1 ;; esac
H="2000 0.1 20000 0.2 200000 0.24"; S="100 0.5 1000 1.0 10000 1.2"
mb_ax() { awk -v soft="$1" -v H="$H" -v S="$S" 'BEGIN { n = split("X Y Z", ax, " "); for (k = 1; k <= 3; k++) { split((ax[k] == soft) ? S : H, c, " ")
	for (i = 1; i <= 6; i += 2) s = s ((s == "") ? "" : "|") "bh = 2 " ax[k] " " c[i] " " c[i + 1] } print s }'; }
set -- $(mb_run plate2d_dc.ofe 1.0 "" "$(mb_ax Y)") $(mb_run plate2d_dc.ofe 1.0 "" "$(mb_ax Z)")
compare "per-axis curves (the Y curve along B), I = 1 A : L == isotropic [H/m]" "$1" "$l1" 1e-5
res=$(awk -v a="$3" -v b="$l1" 'BEGIN { d = a / b - 1; if (d < 0) d = -d; printf "%s (%.2e)", (d > 0.5) ? "OK" : "NG", d }')
echo "  per-axis curves with the stiff curve along B (Y <-> Z swapped) : L moves by more than 50% : $res"
case "$res" in NG*) status=1 ;; esac

# ofe_post が掃引を認識すること。rlc.csv は掃引の**最後の 1 点**しか持たないので、
# 黙って出すと「掃引の結果」と誤読される。点数・範囲・注記を出すこと。
# **誤検知も同じくらい悪い**ので、掃引していないケースで出ないことも見る
echo "[post sweep] rlc.csv must say it holds only the last sweep point"
run_case sweep_plate
if grep -q "^frequency sweep points,5$" "$WORK/rlc.csv" \
   && grep -q "^sweep range \[Hz\],1.00000000e+08,1.00000000e+10$" "$WORK/rlc.csv" \
   && grep -q "LAST sweep point" "$WORK/rlc.csv"; then
	echo "  sweep note in rlc.csv : OK"
else
	echo "  sweep note in rlc.csv : NG" >&2
	status=1
fi
run_case parallel_plate
if grep -q "sweep" "$WORK/rlc.csv"; then
	echo "  no sweep note without a sweep : NG" >&2
	status=1
else
	echo "  no sweep note without a sweep : OK"
fi

# Havriliak-Negami 分散。**3 つの極限がそのまま恒等式になる**ので、
# 閉形式を別に用意しなくても厳密に検査できる:
#   β = 1        -> Cole-Cole (同じ α)
#   α = 0        -> Cole-Davidson (同じ β)
#   α = 0, β = 1 -> Debye
# 「別のキーで書いた同じ物理」が全桁一致することを見る
echo "[hn_plate] Havriliak-Negami (alpha = 0.3, beta = 0.6) at 1 GHz"
run_case hn_plate
compare "C [F]" "$(value_of C)" 1.797624606e-13 1e-6
compare "G [S]" "$(value_of G)" 1.962350996e-04 1e-6
hn_same() {	# hn_same <ラベル> <極 1 の行> <極 2 の行>
	sed "s/^havriliak = .*/$2/" "$SRC/hn_plate.ofe" > "$WORK/hn1.ofe"
	(cd "$WORK" && "$OFE" -n 2 hn1.ofe > /dev/null && "$OFE_POST" > /dev/null)
	c1=$(value_of C); g1=$(value_of G)
	sed "s/^havriliak = .*/$3/" "$SRC/hn_plate.ofe" > "$WORK/hn2.ofe"
	(cd "$WORK" && "$OFE" -n 2 hn2.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "$1 : C" "$(value_of C)" "$c1" 1e-9
	compare "$1 : G" "$(value_of G)" "$g1" 1e-9
}
hn_same "beta = 1 equals Cole-Cole" \
	"havriliak = 2 2.0 3.0 1.591549431e-10 0.3 1.0" \
	"colecole = 2 2.0 3.0 1.591549431e-10 0.3"
hn_same "alpha = 0 equals Cole-Davidson" \
	"havriliak = 2 2.0 3.0 1.591549431e-10 0.0 0.6" \
	"coledavidson = 2 2.0 3.0 1.591549431e-10 0.6"
hn_same "alpha = 0, beta = 1 equals Debye" \
	"havriliak = 2 2.0 3.0 1.591549431e-10 0.0 1.0" \
	"debye = 2 2.0 3.0 1.591549431e-10"
# beta の範囲外は弾くこと
sed 's/^havriliak = .*/havriliak = 2 2.0 3.0 1.591549431e-10 0.3 1.5/' \
    "$SRC/hn_plate.ofe" > "$WORK/hn_bad.ofe"
mesh_reject "havriliak with beta > 1" hn_bad.ofe

# εr / μr / B-H の温度依存。σ(T) と同じ 1 次係数だが、**適用箇所が違う**:
#   εr / μr は読み出し時 (material_freq が εr を上書きするので入力時では消える)
#   B-H は入力時 (曲線は再計算されないので σ と同じでよい)
echo "[temp_material] epsr(T) = epsr0 (1 + alpha (T - T0)), C is exactly proportional"
for pair in "20 1.7708376e-13" "70 2.4849e-13" "120 2.2135470e-13" "-30 1.5495329e-13"; do
	set -- $pair
	sed "s/^temperature = .*/temperature = $1/" "$SRC/temp_material.ofe" > "$WORK/tm.ofe"
	(cd "$WORK" && "$OFE" -n 2 tm.ofe > /dev/null && "$OFE_POST" > /dev/null)
	# C = eps0 epsr0 (1 + alpha (T - T0)) A / d
	exp=$(awk -v t="$1" 'BEGIN{ printf "%.10e", 1.7708375600e-13 * (1 + 2.5e-3 * (t - 20)) }')
	compare "C(T=$1) [F]" "$(value_of C)" "$exp" 1e-6
done

# μr の温度依存。**L 全体は μr に比例しない** (内部インダクタンス 2t/3 は
# 導体側なので温度で動かない)。比例と誤って実装すると必ずずれる
echo "[temp_mur] mur(T) with the internal inductance held fixed"
for t in 20 120; do
	sed "s/^temperature = .*/temperature = $t/" "$SRC/temp_mur.ofe" > "$WORK/tu.ofe"
	(cd "$WORK" && "$OFE" -n 2 tu.ofe > /dev/null && "$OFE_POST" > /dev/null)
	# L' = mu0 (mur(T) d + 2t/3) / W
	exp=$(awk -v t="$t" 'BEGIN{ pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
		mur = 4.0 * (1 - 3.0e-3 * (t - 20))
		printf "%.10e", mu0 * ((mur * 0.2e-3) + (2 * 0.05e-3 / 3)) / 1e-3 }')
	compare "Ldc(T=$t) [H/m]" "$(value_of Ldc)" "$exp" 0.002
done

# B-H 曲線の温度依存。1 次元では H = I/W が Ampere の法則で固定されるので、
# B 軸を k 倍すると**間隙の鎖交磁束がちょうど k 倍**になる。内部インダクタンス
# L_int = mu0 2t/(3W) は動かないので (L - L_int) の比が厳密に k になる
echo "[bhtempco] scaling the B axis scales the flux exactly"
lint_bh=""
for t in 20 120; do
	sed 's/^analysis = M/bhtempco = 2 -2.0e-3 20\ntemperature = '"$t"'\nanalysis = M/' \
	    "$SRC/plate_line_bh.ofe" > "$WORK/tb.ofe"
	(cd "$WORK" && "$OFE" -n 2 tb.ofe > /dev/null && "$OFE_POST" > /dev/null)
	lint_bh="$lint_bh $(value_of Ldc)"
done
set -- $lint_bh
compare "(L - L_int) ratio at T = 120 vs 20" \
	"$(awk -v a="$2" -v b="$1" 'BEGIN{ pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
		li = mu0 * 2 * 0.05e-3 / (3 * 1e-3)
		printf "%.10e", (a - li) / (b - li) }')" 0.8 1e-5

# 温度係数の表 (epstemptable / mutemptable / bhtemptable = <mid> <T1> <f1> ...)。
# 1 次係数の代わりに折れ線の倍率を使い、キュリー点近傍の非線形な落ち込みを書く。
# 適用箇所は 1 次係数と同じ (εr / μr は読み出し時、B-H は入力時) で、temp_factor() に
# 集約してある
echo "[temptable] piecewise-linear temperature factors (Curie-point drop)"
tt_run() {	# tt_run <dir> : $WORK/<dir>/x.ofe を解いて ofe_post まで
	(cd "$WORK/$1" && "$OFE" -n 2 x.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1)
}
tt_val() { awk -F, -v name="$2" '$1 == name && NF == 2 { f = 1; next } f && $1 == "1" { print $2; exit }' "$WORK/$1/rlc.csv"; }
#   (a) 1 次と同じ直線の表は 1 次係数と一致する (μr、T = 70 / 120)
for t in 70 120; do
	mkdir -p "$WORK/ttl$t" "$WORK/ttt$t"
	sed "s/^temperature = .*/temperature = $t/" "$SRC/temp_mur.ofe" > "$WORK/ttl$t/x.ofe"
	sed "s/^temperature = .*/temperature = $t/; s/^mutempco = .*/mutemptable = 2 20 1 120 0.7/" \
		"$SRC/temp_mur.ofe" > "$WORK/ttt$t/x.ofe"
	tt_run "ttl$t"; tt_run "ttt$t"
	compare "mutemptable (a straight line) == mutempco, T = $t [H/m]" "$(tt_val ttt$t Ldc)" "$(tt_val ttl$t Ldc)" 1e-12
done
#   (b) キュリー点 : 100 degC まで 1、110 degC で 0.25 (μr0 = 4 なので μr = 1)。
#       Tc を越えると**真空と同じ問題**になる : μr = 4 x 0.25 は浮動小数点でも厳密に 1
#       なので、mur = 1 の入力と ofe.out がバイト一致する。表の外 (300 degC) は端の値
#       のまま (バイト一致)、表の内側 (105 degC) は f = 0.625 -> μr = 2.5 の閉形式
tt_curie() {	# tt_curie <dir> <T>
	mkdir -p "$WORK/$1"
	sed "s/^temperature = .*/temperature = $2/; s/^mutempco = .*/mutemptable = 2 20 1 100 1 110 0.25/" \
		"$SRC/temp_mur.ofe" > "$WORK/$1/x.ofe"
	tt_run "$1"
}
tt_curie ttc150 150
tt_curie ttc300 300
tt_curie ttc105 105
tt_curie ttc0 0
mkdir -p "$WORK/ttvac" "$WORK/tt20"
sed "s/^temperature = .*/temperature = 150/; s/^mur = .*/mur = 2 1.0/; /^mutempco/d" "$SRC/temp_mur.ofe" > "$WORK/ttvac/x.ofe"
sed "s/^temperature = .*/temperature = 20/; /^mutempco/d" "$SRC/temp_mur.ofe" > "$WORK/tt20/x.ofe"
tt_run ttvac; tt_run tt20
tt_same() {	# tt_same <ラベル> <dir1> <dir2>
	if [ -s "$WORK/$2/ofe.out" ] && cmp -s "$WORK/$2/ofe.out" "$WORK/$3/ofe.out"; then echo "  $1 : byte-identical -> OK"
	else echo "  $1 : differ -> NG" >&2; status=1; fi
}
tt_same "above Tc (150 degC) == mur = 1 (vacuum)" ttc150 ttvac
tt_same "beyond the table (300 degC) == its last point (150 degC)" ttc300 ttc150
tt_same "below the table (0 degC) == its first point (no temperature factor)" ttc0 tt20
compare "inside the drop (105 degC, mur = 2.5) [H/m]" "$(tt_val ttc105 Ldc)" \
	"$(awk 'BEGIN{ pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
		printf "%.10e", mu0 * ((2.5 * 0.2e-3) + (2 * 0.05e-3 / 3)) / 1e-3 }')" 0.002
#   (c) εr の表 (2 区間)。C は εr に厳密に比例する。T = 170 は折れ目の先の区間で
#       f = 1.5 + 0.5 (1.2 - 1.5) = 1.35。T = 0 は表の手前で最初の点の値 1.1
#       (**最初の点を 1 以外にしておかないと、手前を 1 にする誤りが等価になる**)
for pair in "170 1.35" "0 1.1"; do
	set -- $pair
	mkdir -p "$WORK/tte$1"
	sed "s/^temperature = .*/temperature = $1/; s/^epstempco = .*/epstemptable = 2 20 1.1 120 1.5 220 1.2/" \
		"$SRC/temp_material.ofe" > "$WORK/tte$1/x.ofe"
	tt_run "tte$1"
	compare "epstemptable : C($1 degC) = $2 C0 [F]" "$(tt_val tte$1 C)" \
		"$(awk -v f="$2" 'BEGIN { printf "%.10e", 1.7708375600e-13 * f }')" 1e-6
done
#   (d) B-H の表 : B 軸を 0.8 倍すると (L - L_int) がちょうど 0.8 倍
for t in 20 120; do
	mkdir -p "$WORK/ttb$t"
	sed 's/^analysis = M/bhtemptable = 2 20 1 120 0.8\ntemperature = '"$t"'\nanalysis = M/' \
	    "$SRC/plate_line_bh.ofe" > "$WORK/ttb$t/x.ofe"
	tt_run "ttb$t"
done
compare "bhtemptable : (L - L_int) ratio at T = 120 vs 20" \
	"$(awk -v a="$(tt_val ttb120 Ldc)" -v b="$(tt_val ttb20 Ldc)" 'BEGIN{ pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
		li = mu0 * 2 * 0.05e-3 / (3 * 1e-3)
		printf "%.10e", (a - li) / (b - li) }')" 0.8 1e-5
#   (d2) 抵抗率の表 (tempcotable、σ(T) = σ0 / f(T))。R は抵抗率に厳密に比例する。
#       temp_resistor.ofe (85 degC) : 直線の表は tempco と一致、折れ線の表は
#       f(85) = 1.2 + (35/50) 0.8 = 1.76 で R = 1.76 R(20 degC, 補正なし)
for c in lin tab ref; do mkdir -p "$WORK/tts_$c"; done
cp "$SRC/temp_resistor.ofe" "$WORK/tts_lin/x.ofe"
sed "s/^tempco = .*/tempcotable = 2 20 1 50 1.2 100 2.0/" "$SRC/temp_resistor.ofe" > "$WORK/tts_tab/x.ofe"
sed "/^tempco/d; s/^temperature = .*/temperature = 20/" "$SRC/temp_resistor.ofe" > "$WORK/tts_ref/x.ofe"
for c in lin tab ref; do tt_run "tts_$c"; done
mkdir -p "$WORK/tts_line"
sed "s/^tempco = .*/tempcotable = 2 20 1 220 1.786/" "$SRC/temp_resistor.ofe" > "$WORK/tts_line/x.ofe"
tt_run tts_line
compare "tempcotable (a straight line) == tempco, R(85 degC) [ohm]" "$(tt_val tts_line R)" "$(tt_val tts_lin R)" 1e-12
compare "tempcotable : R(85 degC) = 1.76 R(20 degC) [ohm]" "$(tt_val tts_tab R)" \
	"$(awk -v r="$(tt_val tts_ref R)" 'BEGIN { printf "%.12e", 1.76 * r }')" 1e-7
#   (d4) 非線形 (B-H) の M で、同居する**線形**磁性体の μr にも表が効くこと。非線形の
#       経路は要素ごとの ν を自前で作るので、そこで 1 次係数を直接書くと表が黙って
#       無視される (実際にあった)。板間を非線形層と線形層 (μr0 = 4、100 degC で 0.5 倍)
#       に分け、μr = 2 を直接書いたものと ofe.out がバイト一致することを見る
for c in tab ref; do mkdir -p "$WORK/ttnl_$c"; done
awk '/^geometry/{print "geometry = 2 1 0 1e-3 0.05e-3 0.15e-3 0 1e-4"
		print "material = 1.0 0"; print "mur = 3 4.0"; print "mutemptable = 3 20 1 100 0.5"
		print "geometry = 3 1 0 1e-3 0.15e-3 0.25e-3 0 1e-4"; next}
	/^analysis/{print "temperature = 100"} {print}' "$SRC/plate_line_bh.ofe" > "$WORK/ttnl_tab/x.ofe"
awk '/^geometry/{print "geometry = 2 1 0 1e-3 0.05e-3 0.15e-3 0 1e-4"
		print "material = 1.0 0"; print "mur = 3 2.0"
		print "geometry = 3 1 0 1e-3 0.15e-3 0.25e-3 0 1e-4"; next}
	/^analysis/{print "temperature = 100"} {print}' "$SRC/plate_line_bh.ofe" > "$WORK/ttnl_ref/x.ofe"
mkdir -p "$WORK/ttnl_lin"
awk '/^mutemptable/{print "mutempco = 3 -5e-3 0"; next} {print}' "$WORK/ttnl_tab/x.ofe" > "$WORK/ttnl_lin/x.ofe"
tt_run ttnl_tab; tt_run ttnl_ref; tt_run ttnl_lin
tt_same "mutemptable on a linear layer inside a nonlinear (B-H) M problem == mur written directly" ttnl_tab ttnl_ref
#       1 次係数 (mutempco) も同じ。**Newton の反復の中で線形材料の ν を作る関数が温度を
#       見ておらず、1 次係数でも黙って無視されていた** (この検査を足して見つかった)
tt_same "mutempco on a linear layer inside a nonlinear (B-H) M problem == mur written directly" ttnl_lin ttnl_ref

#   (e) 弾く入力 (理由まで見る)
tt_reject() {	# tt_reject <ラベル> <sed の置換> <理由>
	sed "$2" "$SRC/temp_mur.ofe" > "$WORK/ttx.ofe"
	mesh_reject "$1" ttx.ofe
	if ! (cd "$WORK" && "$OFE" -n 2 ttx.ofe 2>&1 | grep -q "$3"); then
		echo "  *** it was rejected for a different reason than: $3" >&2
		status=1
	fi
}
tt_reject "mutemptable with temperatures not increasing" "s/^mutempco = .*/mutemptable = 2 20 1 20 0.5/" "invalid mutemptable data"
tt_reject "mutemptable with a non-positive factor" "s/^mutempco = .*/mutemptable = 2 20 1 120 0/" "invalid mutemptable data"
tt_reject "mutemptable with an odd number of values" "s/^mutempco = .*/mutemptable = 2 20 1 120/" "invalid mutemptable data"
tt_reject "mutempco and mutemptable together" "s/^mutempco = .*/mutempco = 2 -3e-3 20\nmutemptable = 2 20 1 120 0.7/" "both mutempco and mutemptable"
sed "s/^tempco = .*/tempco = 2 3.93e-3 20\ntempcotable = 2 20 1 100 1.3/" "$SRC/temp_resistor.ofe" > "$WORK/ttx.ofe"
mesh_reject "tempco and tempcotable together" ttx.ofe
if ! (cd "$WORK" && "$OFE" -n 2 ttx.ofe 2>&1 | grep -q "both tempco and tempcotable"); then
	echo "  *** it was rejected for a different reason than: both tempco and tempcotable" >&2
	status=1
fi

# 非線形 (B-H) と渦電流 (F) の同時解析 (実効磁気抵抗率法)。
echo "[plate_line_bh_ac] nonlinear B-H with eddy currents (effective reluctivity)"
nf_run() {	# nf_run <dir> : $WORK/<dir>/x.ofe を解いて ofe_post まで。非 0 なら NG
	if ! (cd "$WORK/$1" && "$OFE" -n 2 x.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1); then
		echo "  $1 : the run failed -> NG" >&2; status=1
	fi
}
nf_val() { awk -F, -v name="$2" '$1 == name && NF == 2 { f = 1; next } f && $1 == "1" { print $2; exit }' "$WORK/$1/rlc.csv"; }
nf_iters() { awk '/nl-it/ { f = 1; next } f && ($1 ~ /^[0-9]+$/) && (NF == 4) { n = $1 } END { print n + 0 }' "$WORK/$1/ofe.log"; }
#   (a) 1 次元の板間 (data/sample/plate_line_bh_ac.ofe)。板間の H = I/W は周波数にも
#       μ にも依らないので、空気の板間との差は磁性体の磁束だけ:
#         R_nl = R_air、L_nl = L_air + (B(I/W) - mu0 I/W) d / I (どの周波数でも厳密)
#       H が固定されているので H を独立変数にした更新は 2 回で収束する
#       (**B を独立変数にした逐次代入は 2 値を往復して収束しない**、実測)
for f in 1e3 1e5; do
	mkdir -p "$WORK/nfair$f"
	awk -v f="$f" '/^material|^bh|^geometry|^current|^nlsolver/{next} /^frequency/{print "frequency = " f; next} {print}' \
		"$SRC/plate_line_bh_ac.ofe" > "$WORK/nfair$f/x.ofe"
	nf_run "nfair$f"
	# 1e3 Hz では B-H 曲線の最初の点の手前 (0.05 A、初期透磁率の直線) と最後の点の先
	# (20 A、最終区間の傾きで外挿) も通す (逆関数 B(H) の 3 つの枝を全部見る)
	pairs="1.0 1.0|0.5 0.72222222222222|5.0 1.0888888888889"
	[ "$f" = 1e3 ] && pairs="$pairs|0.05 0.25|20.0 1.4222222222222"
	old_ifs=$IFS; IFS='|'; set -- $pairs; IFS=$old_ifs
	for pair in "$@"; do
		set -- $pair
		d="nf$f-$1"
		mkdir -p "$WORK/$d"
		awk -v f="$f" -v cur="$1" '/^frequency/{print "frequency = " f; next} /^current/{print "current = " cur; next} {print}' \
			"$SRC/plate_line_bh_ac.ofe" > "$WORK/$d/x.ofe"
		nf_run "$d"
		compare "f = $f, I = $1 : L = L_air + (B(I/W) - mu0 I/W) d/I [H/m]" "$(nf_val $d Lf)" \
			"$(awk -v la="$(nf_val nfair$f Lf)" -v I="$1" -v B="$2" 'BEGIN { pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
				printf "%.12e", la + (B - mu0 * I / 1e-3) * 0.2e-3 / I }')" 1e-7
		compare "f = $f, I = $1 : R == R_air (the core carries no current) [ohm/m]" "$(nf_val $d Rf)" "$(nf_val nfair$f Rf)" 1e-8
		it=$(nf_iters "$d")
		if [ "$it" -ge 1 ] && [ "$it" -le 3 ]; then echo "  f = $f, I = $1 : converged in $it nonlinear iterations (<= 3) -> OK"
		else echo "  f = $f, I = $1 : $it nonlinear iterations (expected <= 3) -> NG" >&2; status=1; fi
	done
done
#   (a') 同じ板間を断面 2 次元の三角形の格子 (plate2d.msh、plate2d_ac.ofe と同じ形) で。要素ごとの ν を assemble_nu_tri に
#        渡す同じ実効磁気抵抗率法で、L が同じ閉形式に 1e-6 (実測 4e-7。三角形の板間の H は 1 次元の一様から少しずれる)、R == R_air
cp "$SRC/plate2d_ac.ofe" "$SRC/plate2d.msh" "$WORK/"
mkdir -p "$WORK/nf2air"
cp "$SRC/plate2d_ac.ofe" "$WORK/nf2air/x.ofe"; cp "$SRC/plate2d.msh" "$WORK/nf2air/"
nf_run nf2air
for pair in "1.0 1.0" "5.0 1.0888888888889"; do
	set -- $pair
	d="nf2-$1"
	mkdir -p "$WORK/$d"; cp "$SRC/plate2d.msh" "$WORK/$d/"
	awk -v cur="$1" '/^region = 1 2/{print; print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; print "bh = 2 10000 1.2"; next}
		/^analysis/{print "current = " cur; print "nlsolver = 50 1e-10 1.0"} {print}' "$SRC/plate2d_ac.ofe" > "$WORK/$d/x.ofe"
	nf_run "$d"
	compare "2-D triangles, I = $1 : L = L_air + (B(I/W) - mu0 I/W) d/I [H/m]" "$(nf_val $d Lf)" \
		"$(awk -v la="$(nf_val nf2air Lf)" -v I="$1" -v B="$2" 'BEGIN { pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
			printf "%.12e", la + (B - mu0 * I / 1e-3) * 0.2e-3 / I }')" 1e-6
	compare "2-D triangles, I = $1 : R == R_air [ohm/m]" "$(nf_val $d Rf)" "$(nf_val nf2air Rf)" 1e-8
done
#   (b) 直線の B-H 曲線 (初期透磁率と同じ傾きの 2 点) は線形の μr = 3979 と一致する
mkdir -p "$WORK/nflin" "$WORK/nfmur"
awk '/^bh = 2 10000 /{next} /^bh = 2 1000 /{print "bh = 2 1000 5.0"; next} {print}' "$SRC/plate_line_bh_ac.ofe" > "$WORK/nflin/x.ofe"
awk '/^bh = 2 100 /{print "mur = 2 3978.873577297384"; next} /^bh/{next} /^current|^nlsolver/{next} {print}' "$SRC/plate_line_bh_ac.ofe" > "$WORK/nfmur/x.ofe"
nf_run nflin; nf_run nfmur
compare "a straight-line B-H curve == linear mur, L(f) [H/m]" "$(nf_val nflin Lf)" "$(nf_val nfmur Lf)" 1e-9
#   R は μr ~ 4000 の板間で系が悪条件になり 1e-9 程度で頭打ち (COCG の判定 1e-11)
compare "a straight-line B-H curve == linear mur, R(f) [ohm/m]" "$(nf_val nflin Rf)" "$(nf_val nfmur Rf)" 1e-8
#   (c) 場の出力は与えた電流での物理的な場 : 板間の |B| = B(I/W) = 1.0 T (I = 1 A)
mkdir -p "$WORK/nfvtk"
awk '/^analysis/{print "fieldout = 1"} {print}' "$SRC/plate_line_bh_ac.ofe" > "$WORK/nfvtk/x.ofe"
nf_run nfvtk
bcore=$(awk '/^VECTORS B_F_re_port1 / { f = 1; g = 0; c = 0; next } /^VECTORS B_F_im_port1 / { g = 1; f = 0; c = 0; next }
	f && (NF == 3) && ($1 ~ /^-?[0-9]/) { br[c++] = ($1 * $1) + ($2 * $2) + ($3 * $3); next } f { f = 0 }
	g && (NF == 3) && ($1 ~ /^-?[0-9]/) { bi[c++] = ($1 * $1) + ($2 * $2) + ($3 * $3); next } g { g = 0 }
	END { for (k in br) { b = sqrt(br[k] + bi[k]); if (b > m) m = b } printf "%.9e", m }' "$WORK/nfvtk/ofe_field.vtk")
compare "field output : max |B| in the core == B(I/W) = 1.0 T" "$bcore" 1.0 1e-6
#       電流密度 J_z = σ (s V' - jω Az) も与えた電流での値 : 導体 1 のセルの J_z x 面積の和が
#       current (実部 1 A、虚部 0)。V' に s を掛け忘れると実部がずれる
jsum=$(awk '/^SCALARS conductor / { sc = 1; c = 0; next } sc && /^LOOKUP/ { next }
	sc && (NF == 1) && ($1 ~ /^-?[0-9]/) { cd[c++] = $1; next } sc { sc = 0 }
	/^VECTORS J_F_re_port1 / { fr = 1; fi = 0; c = 0; next } /^VECTORS J_F_im_port1 / { fi = 1; fr = 0; c = 0; next }
	fr && (NF == 3) && ($1 ~ /^-?[0-9]/) { jr[c++] = $3; next } fr { fr = 0 }
	fi && (NF == 3) && ($1 ~ /^-?[0-9]/) { ji[c++] = $3; next } fi { fi = 0 }
	END { a = 0.25e-3 * 2.5e-6; for (k in cd) if (cd[k] == 1) { sr += jr[k] * a; si += ji[k] * a }
	      printf "%.9e %.9e", sr, si }' "$WORK/nfvtk/ofe_field.vtk")
set -- $jsum
compare "field output : sum of J_z over conductor 1 == current (real part) [A]" "$1" 1.0 1e-6
res=$(awk -v v="$2" 'BEGIN { a = (v < 0) ? -v : v; printf "%s (%.1e)", (a < 1e-9) ? "OK" : "NG", v }')
echo "  field output : sum of J_z over conductor 1, imaginary part == 0 : $res"
case "$res" in NG*) status=1 ;; esac
#   (d) 2 次元 (板が磁性体より狭く、縁で磁界が広がる)。F (100 Hz、渦電流はほぼ効かない)
#       は M (Newton) の非線形解と一致する。線形域 (0.2 A) は 1e-5 で一致。飽和域 (5 A)
#       では ν の評価点が違う (F は要素中心、M は Gauss 点) ので h² の差が残り、格子を
#       半分にすると差が 1/4 になる (実測 3.89)。低い周波数ほど F の系は悪条件になる
#       (Az の定数分が 1/ω で大きくなる) ので 1 Hz では比べない (実測 0.18% ずれる)
nf_2d() {	# nf_2d <dir> <F|M> <current> <xdiv> <ydiv-per-region>
	mkdir -p "$WORK/$1"
	awk -v an="$2" -v cur="$3" -v nx="$4" -v ny="$5" '
		/^xmesh/{print "xmesh = 0 " nx " 1e-3"; next}
		/^ymesh/{print "ymesh = 0 " ny " 0.05e-3 " ny " 0.25e-3 " ny " 0.30e-3"; next}
		/^conductor = 0/{print "conductor = 0 1 0.25e-3 0.75e-3 0 0.05e-3 0 1e-4"; next}
		/^conductor = 1/{print "conductor = 1 1 0.25e-3 0.75e-3 0.25e-3 0.30e-3 0 1e-4"; next}
		/^frequency/{ if (an == "F") print "frequency = 100"; next}
		/^current/{print "current = " cur; next}
		/^nlsolver/{print "nlsolver = 100 1e-10 1.0"; next}
		/^analysis/{print "analysis = " an; next} {print}' "$SRC/plate_line_bh_ac.ofe" > "$WORK/$1/x.ofe"
	nf_run "$1"
}
nf_2d nf2F02 F 0.2 8 20; nf_2d nf2M02 M 0.2 8 20
compare "2-D, 0.2 A (initial permeability) : F(100 Hz) == M [H/m]" "$(nf_val nf2F02 Lf)" "$(nf_val nf2M02 Ldc)" 1e-5
#       解けていない Newton (反復 2 回で打ち切り、残差 1.6e+1) は正常終了にしない。丸めの下限で止まった nf2M02 (残差 1.3e-10、
#       許容 1e-10) は警告だけで解として使う
sed 's/^nlsolver.*/nlsolver = 2 1e-10 1.0/' "$WORK/nf2M02/x.ofe" > "$WORK/nf2M_stop.ofe"
if (cd "$WORK" && "$OFE" -n 2 nf2M_stop.ofe > /dev/null 2>&1); then
	echo "  M + bh, Newton stopped after 2 iterations : not reported as an error -> NG"; status=1
elif grep -q "B-H Newton iteration did not converge" "$WORK/ofe.log"; then
	echo "  M + bh, Newton stopped after 2 iterations : error -> OK"
else
	echo "  M + bh, Newton stopped after 2 iterations : failed for a different reason -> NG"; status=1
fi
nf_2d nf2F5 F 5 8 20; nf_2d nf2M5 M 5 8 20
nf_2d nf2F5h F 5 16 40; nf_2d nf2M5h M 5 16 40
res=$(awk -v a="$(nf_val nf2F5 Lf)" -v b="$(nf_val nf2M5 Ldc)" -v c="$(nf_val nf2F5h Lf)" -v d="$(nf_val nf2M5h Ldc)" 'BEGIN {
	e1 = (a - b) / b; if (e1 < 0) e1 = -e1
	e2 = (c - d) / d; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (diff %.2e -> %.2e, ratio %.2f)", ((e1 < 1e-3) && (q > 3.5) && (q < 4.5)) ? "OK" : "NG", e1, e2, q }')
echo "  2-D, 5 A (saturated) : F(100 Hz) - M shrinks as h^2 : $res"
case "$res" in NG*) status=1 ;; esac
#      Anderson 加速 : 2 次元の飽和域でも 40 回以内 (加速なしの固定点は 0.2 A で 77 回、
#      1 A / 5 A は 100 回で収束しなかった、実測)
it=$(nf_iters nf2F5)
if [ "$it" -ge 1 ] && [ "$it" -le 40 ]; then echo "  2-D, 5 A : converged in $it nonlinear iterations (<= 40, Anderson) -> OK"
else echo "  2-D, 5 A : $it nonlinear iterations (expected <= 40) -> NG" >&2; status=1; fi
#   (e) 弾く入力
nf_reject() {	# nf_reject <ラベル> <awk の置換> <理由>
	awk "$2" "$SRC/plate_line_bh_ac.ofe" > "$WORK/nfx.ofe"
	mesh_reject "$1" nfx.ofe
	if ! (cd "$WORK" && "$OFE" -n 2 nfx.ofe 2>&1 | grep -q "$3"); then
		echo "  *** it was rejected for a different reason than: $3" >&2; status=1
	fi
}
nf_reject "nonlinear F with two ports" '/^conductor = 1/{print; print "conductor = 2 1 0.4e-3 0.6e-3 0.12e-3 0.18e-3 0 1e-4"; print "conductorsigma = 2 5.8e7"; next} {print}' "exactly one port"

# 鉄損 (Bertotti の損失分離)。板間を積層鉄心で埋めた平行平板線路で、
# 磁束密度が厳密に 1 次元 (B = mu0 I/W) なので閉形式と機械精度で一致する
echo "[bertotti_core] iron loss vs the closed form on a 1-D exact field"
pfe_of() {	# pfe_of : rlc.csv の Pfe (ポート 1)
	awk -F, '$1 == "Pfe" { f = 1; next } f && ($1 == "1") { print $2; exit }' "$WORK/rlc.csv"
}
run_case bertotti_core
# B = mu0 I/W、V = d W (単位長あたり)
exp_all=$(awk 'BEGIN{ pi = 3.14159265358979324; mu0 = 4 * pi * 1e-7
	B = mu0 * 1 / 1e-3; V = 0.2e-3 * 1e-3; f = 50
	ph = 200 * f * (B ^ 2) * V
	pc = (pi * pi * 2e6 * (0.35e-3) ^ 2 / 6) * f * f * B * B * V
	pe = 1.5 * ((f * B) ^ 1.5) * V
	printf "%.10e", ph + pc + pe }')
compare "Pfe (total) [W/m]" "$(pfe_of)" "$exp_all" 1e-9
compare "max|B| in the core [T]" \
	"$(awk '/max\|B\|/ { for (i = 1; i <= NF; i++) if ($i == "max|B|") print $(i+2) }' "$WORK/ofe.log")" \
	1.2566370614e-3 1e-6

# **3 項の分離は指数で検査する。** 係数だけ合わせても指数を取り違えると
# 別の周波数・電流で必ずずれるので、1 項ずつ残して f と I を 2 倍にする:
#   ヒステリシス f^1   B^alpha(=2) -> f x2、I x4
#   古典渦電流   f^2   B^2         -> f x4、I x4
#   異常 (過剰)  f^1.5 B^1.5       -> f x2.8284、I x2.8284
bert_ratio() {	# bert_ratio <ラベル> <bertotti 行> <変える行> <期待比>
	sed -e "s/^bertotti = .*/$2/" "$SRC/bertotti_core.ofe" > "$WORK/be0.ofe"
	(cd "$WORK" && "$OFE" -n 2 be0.ofe > /dev/null && "$OFE_POST" > /dev/null)
	p0=$(pfe_of)
	sed -e "s/^bertotti = .*/$2/" -e "$3" "$SRC/bertotti_core.ofe" > "$WORK/be1.ofe"
	(cd "$WORK" && "$OFE" -n 2 be1.ofe > /dev/null && "$OFE_POST" > /dev/null)
	p1=$(pfe_of)
	compare "$1" "$(awk -v a="$p1" -v b="$p0" 'BEGIN{ printf "%.10e", a / b }')" "$4" 1e-6
}
# ヒステリシス項だけ (ke = 0, d = 0)
bert_ratio "hysteresis: f x2"  "bertotti = 2 200.0 2.0 0.0 0.0" "s/^frequency = .*/frequency = 100/" 2.0
bert_ratio "hysteresis: I x2"  "bertotti = 2 200.0 2.0 0.0 0.0" "s/^current = .*/current = 2/"        4.0
# 古典渦電流項だけ (kh = 0, ke = 0)
bert_ratio "classical: f x2"   "bertotti = 2 0.0 2.0 0.0 0.35e-3" "s/^frequency = .*/frequency = 100/" 4.0
bert_ratio "classical: I x2"   "bertotti = 2 0.0 2.0 0.0 0.35e-3" "s/^current = .*/current = 2/"       4.0
# 異常 (過剰) 項だけ (kh = 0, d = 0)
bert_ratio "excess: f x2"      "bertotti = 2 0.0 2.0 1.5 0.0" "s/^frequency = .*/frequency = 100/" 2.8284271247
bert_ratio "excess: I x2"      "bertotti = 2 0.0 2.0 1.5 0.0" "s/^current = .*/current = 2/"       2.8284271247
# alpha が実際に効くこと (alpha = 2 -> 3 で I x2 の比が 4 -> 8)
bert_ratio "hysteresis: alpha = 3, I x2" "bertotti = 2 200.0 3.0 0.0 0.0" "s/^current = .*/current = 2/" 8.0

# 積層厚だけ与えて sigma が無いと古典項が黙って 0 になるので警告すること
sed -e 's/^material = 1.0 2e6/material = 1.0 0/' "$SRC/bertotti_core.ofe" > "$WORK/be_nosig.ofe"
if (cd "$WORK" && "$OFE" -n 2 be_nosig.ofe 2>&1 | grep -q "classical eddy-current term is 0"); then
	echo "  bertotti with sigma = 0 warns : OK"
else
	echo "  bertotti with sigma = 0 warns : NG" >&2
	status=1
fi
# frequency 無しは弾くこと
grep -v '^frequency = ' "$SRC/bertotti_core.ofe" > "$WORK/be_nofreq.ofe"
mesh_reject "bertotti without frequency" be_nofreq.ofe

# 3 次元渦電流 (A-φ、辺要素)。1 次元厳密解 Z = γL/(2σW tanh(γt/2)) と比較する。
# ω→0 では R が DC 抵抗 L/(σWt) に厳密一致しなければならない (連成系全体の検査)
echo "[bar_eddy] 3D eddy current (A-phi) vs the 1-D exact skin effect"
cp "$SRC/bar_eddy.ofe" "$WORK/"
for m in "$SRC"/*.msh; do
	[ -f "$m" ] && cp "$m" "$WORK/"
done
# freq  R[ohm]        L[H]           許容 (要素の最大寸法 / 表皮深さ で決まる)
for pair in "1e2 1.37931436e-04 8.37757344e-10 0.005" \
            "1e4 1.41899129e-04 8.30877185e-10 0.005" \
            "1e5 3.24859232e-04 5.34552067e-10 0.02"; do
	set -- $pair
	freq=$1
	sed "s/^frequency = .*/frequency = $freq/" "$SRC/bar_eddy.ofe" > "$WORK/bar_eddy_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 bar_eddy_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R(f=$freq) [ohm]" "$(value_of Rf)" "$2" "$4"
	compare "L(f=$freq) [H]" "$(value_of Lf)" "$3" "$4"
	if grep -q "NOT converged" "$WORK/ofe.log"; then
		echo "  *** A-phi solver did not converge at $freq Hz" >&2
		status=1
	fi
done

# ゲージ固定 (gauge = 1) は Z を変えてはいけない。awall の辺を優先して木に入れる
# 処理が壊れると端子電圧がずれるので、その不変性を直接検査する
# (既定 gauge = 0 のケースだけでは edge_tree_gauge() が一度も実行されない)
sed -e "s/^frequency = .*/frequency = 1e4/" -e "s/^awall = 20/awall = 20\ngauge = 1/" \
    "$SRC/bar_eddy.ofe" > "$WORK/bar_eddy_gauge.ofe"
# 木が awall を壊すと ofe 自身が電極の連結を検出して落とすので、
# その失敗を set -e の打ち切りではなく読める形で報告する
if (cd "$WORK" && "$OFE" -n 2 bar_eddy_gauge.ofe > /dev/null && "$OFE_POST" > /dev/null); then
	compare "R(gauge=1, f=1e4) [ohm]" "$(value_of Rf)" 1.41899129e-04 0.005
	compare "L(gauge=1, f=1e4) [H]" "$(value_of Lf)" 8.30877185e-10 0.005
else
	echo "  gauge=1 : the run failed -> NG" >&2
	sed -n 's/^\*\*\* /    /p' "$WORK/ofe.log" >&2
	status=1
fi

# 磁性導体 (mur != 1)。ν = (μ0 μr)^-1 の材料参照を通す唯一のケース。
# 厳密解は同じ閉形式で γ = sqrt(jω 50 μ0 σ) としたもの
sed -e "s/^frequency = .*/frequency = 1e2/" -e "s/^region = 1 2/region = 1 2\nmur = 2 50/" \
    "$SRC/bar_eddy.ofe" > "$WORK/bar_eddy_mur.ofe"
(cd "$WORK" && "$OFE" -n 2 bar_eddy_mur.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "R(mur=50, f=1e2) [ohm]" "$(value_of Rf)" 1.38932306e-04 0.005
compare "L(mur=50, f=1e2) [H]" "$(value_of Lf)" 4.18010403e-08 0.005
# 磁性導体では表皮深さに μr が効く。診断が μ0 だけで計算していると
# 「刻めている」と誤報するので、警告が出るべきケースで出ることを見る
sed -e "s/^frequency = .*/frequency = 1e5/" -e "s/^region = 1 2/region = 1 2\nmur = 2 50/" \
    "$SRC/bar_eddy.ofe" > "$WORK/bar_eddy_mur_coarse.ofe"
(cd "$WORK" && "$OFE" -n 2 bar_eddy_mur_coarse.ofe > /dev/null) || true
if grep -q "exceeds the skin depth" "$WORK/ofe.log"; then
	echo "  skin-depth warning (mur=50, f=1e5) : raised -> OK"
else
	echo "  skin-depth warning (mur=50, f=1e5) : missing -> NG" >&2
	status=1
fi

# 周波数掃引。**掃引の各点が個別実行とビット単位で一致すること**を見る。
# これは掃引間で状態が漏れる誤りを直接捕まえる (分散材料の再展開漏れで
# 実際に C が最初の周波数で凍結する不具合が出た)。
echo "[sweep_plate] frequency sweep : each point must equal a separate run"
cp "$SRC/sweep_plate.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 sweep_plate.ofe > /dev/null)
# 閉形式との比較 (Lorentz 共鳴をまたぐので C が 3.6 倍変わる)
n=0
for pair in "1.00000000e+08 2.64414642e-13 8.61164622e-06" \
            "3.16227766e+08 2.54612385e-13 7.95141286e-05" \
            "1.00000000e+09 2.12380856e-13 4.77387017e-04" \
            "3.16227766e+09 7.30183021e-14 9.03125045e-04" \
            "1.00000000e+10 8.80172244e-14 8.32245471e-04"; do
	set -- $pair
	n=$((n + 1))
	row=$(awk -F, -v r="$n" 'NR == r + 1 { print }' "$WORK/ofe_sweep.csv")
	compare "sweep f=$1 : f [Hz]" "$(echo "$row" | cut -d, -f1)" "$1" 1e-6
	compare "sweep f=$1 : C [F]"  "$(echo "$row" | cut -d, -f2)" "$2" 1e-6
	compare "sweep f=$1 : G [S]"  "$(echo "$row" | cut -d, -f3)" "$3" 1e-6
done
# 掃引の 1 点を個別に回して**完全一致**すること (状態の漏れの検出)
for f in 1e8 1e10; do
	sed -e "s/^frequencysweep = .*/frequency = $f/" "$SRC/sweep_plate.ofe" > "$WORK/sweep_one.ofe"
	(cd "$WORK" && "$OFE" -n 2 sweep_one.ofe > /dev/null && "$OFE_POST" > /dev/null)
	r=$(awk -F, -v ff="$f" 'NR > 1 { if (($1 + 0) == (ff + 0)) print }' "$WORK/ofe_sweep.csv")
	compare "sweep vs single run (f=$f) C" "$(echo "$r" | cut -d, -f2)" "$(value_of C)" 1e-12
	compare "sweep vs single run (f=$f) G" "$(echo "$r" | cut -d, -f3)" "$(value_of G)" 1e-12
done
# log / lin の生成が正しいこと
sed "s/^frequencysweep = .*/frequencysweep = lin 1e9 5e9 3/" "$SRC/sweep_plate.ofe" > "$WORK/sweep_lin.ofe"
(cd "$WORK" && "$OFE" -n 2 sweep_lin.ofe > /dev/null)
compare "lin sweep point 2 [Hz]" "$(awk -F, 'NR == 3 { print $1 }' "$WORK/ofe_sweep.csv")" 3.0e9 1e-9
# currentsweep との併用は禁止。ja がある正当なケース (plate_line_ja) に
# frequencysweep を足す。ja 抜きで currentsweep を書くと「ja が要る」という
# 別の検査に引っかかり、併用禁止が外れても気づけない
sed "s/^analysis = .*/frequencysweep = 1e3 1e4\nanalysis = M/" \
    "$SRC/plate_line_ja.ofe" > "$WORK/sweep_bad.ofe"
if (cd "$WORK" && "$OFE" -n 2 sweep_bad.ofe > /dev/null 2>&1); then
	echo "  frequencysweep + currentsweep rejected : no -> NG" >&2
	status=1
else
	echo "  frequencysweep + currentsweep rejected : yes -> OK"
fi

# 場の出力 (fieldout = 1)。**書き出した場から集中定数を作り直して**元の抽出値と
# 比べる。厳密な恒等式なので、場が壊れていれば必ず落ちる
#   ∫ ½ε|E|² dV = ½CV²          (静電界)
#   ∫ |J|²/(2σ) dV = ½Re(V I*)  (渦電流。J が一様な低周波では厳密)
echo "[fieldout] the written field must reproduce the extracted lumped values"

# (0) 向き・分母・並べ替えの検査。直列 2 材料で E が区分一様になり、
#     3 軸とも長さも分割数も違い、通電方向は不等間隔にしてある。
#     体積加重平均は**符号つき**なので E = -∇φ の向きの誤りが落ちる。
#     xcut で界面の両側に分けた平均は、セルと座標の対応が崩れると入れ替わる。
for pair in "x 0" "y 1"; do
	set -- $pair
	cp "$SRC/field_probe_$1.ofe" "$WORK/"
	(cd "$WORK" && "$OFE" -n 2 "field_probe_$1.ofe" > /dev/null)
	compare "mean E_$1 (signed) [V/m]" "$(vtk mean$2 E_R_port1 $2 0.4e-3)" -1.0e3 1e-6
	compare "E_$1 below the interface [V/m]" "$(vtk lo E_R_port1 $2 0.4e-3)" -1.8181818182e3 1e-6
	compare "E_$1 above the interface [V/m]" "$(vtk hi E_R_port1 $2 0.4e-3)" -4.5454545455e2 1e-6
	o=$(vtk amax0 E_R_port1); p=$(vtk amax1 E_R_port1); q=$(vtk amax2 E_R_port1)
	res=$(awk -v a="$o" -v b="$p" -v c="$q" -v ax="$2" \
		'BEGIN{ m = (ax == 0) ? (b > c ? b : c) : (a > c ? a : c)
		        printf "%s", (m < 1e-6) ? "OK" : "NG" }')
	echo "  E transverse to $1 ~ 0 : $res"
	case "$res" in NG*) status=1 ;; esac
done

# (1) 構造格子 + 静電界 : E は誘電体内で厳密に一様、C は恒等式で戻る

awk '/^analysis = /{print "fieldout = 1"} {print}' "$SRC/parallel_plate.ofe" > "$WORK/fld_pp.ofe"
(cd "$WORK" && "$OFE" -n 2 fld_pp.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "field vol [m^3]" "$(vtk vol E_C_port1)" 2.0e-10 1e-9
compare "|E| min [V/m]" "$(vtk vmin E_C_port1)" 5.0e3 1e-9
compare "|E| max [V/m]" "$(vtk vmax E_C_port1)" 5.0e3 1e-9
compare "mean E_z (signed) [V/m]" "$(vtk mean2 E_C_port1)" -5.0e3 1e-9
res=$(awk -v a="$(vtk amax0 E_C_port1)" -v b="$(vtk amax1 E_C_port1)" \
	'BEGIN{ printf "%s", ((a < 1e-3) && (b < 1e-3)) ? "OK" : "NG" }')
echo "  E transverse ~ 0 : max|Ex|=$(vtk amax0 E_C_port1) -> $res"
case "$res" in NG*) status=1 ;; esac
cfld=$(awk -v i2="$(vtk int2 E_C_port1)" 'BEGIN{ printf "%.10e", 8.8541878128e-12 * 4 * i2 }')
compare "C from the field [F]" "$cfld" "$(value_of C)" 1e-6

# (2) 非構造格子 + 静電界 : 同じ恒等式が四面体でも成り立つこと
awk '/^analysis = /{print "fieldout = 1"} {print}' "$SRC/box_tet.ofe" > "$WORK/fld_box.ofe"
(cd "$WORK" && "$OFE" -n 2 fld_box.ofe > /dev/null && "$OFE_POST" > /dev/null)
cfld=$(awk -v i2="$(vtk int2 E_C_port1)" 'BEGIN{ printf "%.10e", 8.8541878128e-12 * 4 * i2 }')
compare "C from the field (tet) [F]" "$cfld" "$(value_of C)" 1e-6
# |E|^2 の恒等式は符号に無感なので、四面体側も符号つきで見る (E = -∇φ の向き)
compare "mean E_z (tet, signed) [V/m]" "$(vtk mean2 E_C_port1)" -5.0e3 1e-9

# (2b) 2 次要素 : 同じ恒等式に加えて、セルの型と節点数が VTK の 2 次四面体に
#      なっていること。∇N は重心で評価するので、E が一様な平行平板では厳密
awk '/^analysis = /{print "fieldout = 1"} {print}' "$SRC/box_p2.ofe" > "$WORK/fld_p2.ofe"
(cd "$WORK" && "$OFE" -n 2 fld_p2.ofe > /dev/null && "$OFE_POST" > /dev/null)
cfld=$(awk -v i2="$(vtk int2 E_C_port1)" 'BEGIN{ printf "%.10e", 8.8541878128e-12 * 4 * i2 }')
compare "C from the field (P2) [F]" "$cfld" "$(value_of C)" 1e-6
compare "mean E_z (P2, signed) [V/m]" "$(vtk mean2 E_C_port1)" -5.0e3 1e-9
# VTK_QUADRATIC_TETRA = 24、1 セルあたり 10 節点。あわせて中間節点の並べ替え
# (Gmsh -> VTK) も見る。VTK の規約では中間節点 m はその辺の中点に載るはずで、
# 辺 (1,3) と (2,3) を入れ替えると 2 個ずつ外れる。型だけ見ても並びの誤りは
# 検出できない (ParaView は黙って歪んだ要素を描く)
res=$(awk '
	NF == 0       { next }
	/^POINTS/     { st = "p"; k = 0; next }
	/^CELLS/      { st = "c"; k = 0; next }
	/^CELL_TYPES/ { st = "t"; k = 0; next }
	/^[A-Z_]+ /   { st = ""; next }
	st == "p" { px[k] = $1; py[k] = $2; pz[k] = $3; k++; next }
	st == "t" { k++; if ($1 != 24) type++; next }
	st == "c" {
		if ($1 != 10) { nn++; next }
		# VTK の並び : 頂点 0..3、中間 (0,1)(1,2)(0,2)(0,3)(1,3)(2,3)
		split("0 1 1 2 0 2 0 3 1 3 2 3", ev, " ")
		for (m = 0; m < 6; m++) {
			a = $(2 + ev[(2 * m) + 1]); b = $(2 + ev[(2 * m) + 2]); c = $(6 + m)
			d = ((px[c] - ((px[a] + px[b]) / 2)) ^ 2) \
			  + ((py[c] - ((py[a] + py[b]) / 2)) ^ 2) \
			  + ((pz[c] - ((pz[a] + pz[b]) / 2)) ^ 2)
			if (d > 1e-24) off++
		}
	}
	END { if (k == 0) { printf "NG (no cells)" }
	      else if (type || nn) { printf "NG (%d cells not type 24, %d not 10-node)", type, nn }
	      else if (off) { printf "NG (%d mid-nodes off their edge)", off }
	      else { printf "OK" } }' "$WORK/ofe_field.vtk")
echo "  VTK quadratic tetra (type, node count, mid-node order) : $res"
case "$res" in NG*) status=1 ;; esac

# (3) 3 次元渦電流 : 場の損失と端子電力が一致すること。
#     J は重心で評価するので、J が一様な低周波でのみ厳密になる (100 Hz で 8 桁)
sed -e "s/^frequency = .*/frequency = 1e2/" \
    -e "s/^analysis = A/fieldout = 1\nanalysis = A/" "$SRC/bar_eddy.ofe" > "$WORK/fld_bar.ofe"
(cd "$WORK" && "$OFE" -n 2 fld_bar.ofe > /dev/null)
compare "field vol (tet) [m^3]" "$(vtk vol J_A_re)" 5.0e-10 1e-9
# DC の電流密度は σ V / L = 5.8e7 / 2e-3 = 2.9e10 [A/m^2] で一様
compare "|J| max [A/m^2]" "$(vtk vmax J_A_re)" 2.9e10 1e-4
compare "|J| min [A/m^2]" "$(vtk vmin J_A_re)" 2.9e10 1e-4
compare "mean J_x (signed) [A/m^2]" "$(vtk mean0 J_A_re)" -2.9e10 1e-4
pf=$(awk -v r="$(vtk int2 J_A_re)" -v m="$(vtk int2 J_A_im)" \
	'BEGIN{ printf "%.10e", (r + m) / (2 * 5.8e7) }')
pt=$(awk '/port 1 : I =/{ printf "%.10e", 0.5 * $6 }' "$WORK/ofe.log")
compare "ohmic loss from the field [W]" "$pf" "$pt" 1e-6

# (4) 2 次元渦電流 (F) の場。オーム損が端子から見た ½Re(Y) と一致すること。
#     F は V' = 1 [V/m] 励振なので Y = 1/Z より ½Re(Y) = ½R/(R²+X²)
awk '/^analysis = /{print "fieldout = 1"} {print}' "$SRC/plate_line_ac.ofe" > "$WORK/fld_ac.ofe"
(cd "$WORK" && "$OFE" -n 2 fld_ac.ofe > /dev/null && "$OFE_POST" > /dev/null)
tl=$(awk '/Transmission line axis/ { for (i = 1; i <= NF; i++) if ($i == "=") l = $(i+1); print l }' \
	"$WORK/ofe.log" | tail -1)
pf=$(awk -v a="$(vtk int2 J_F_re_port1)" -v b="$(vtk int2 J_F_im_port1)" -v t="$tl" \
	'BEGIN{ printf "%.10e", (a + b) / (2 * 5.8e7) / t }')
pt=$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
	        printf "%.10e", 0.5 * R / ((R * R) + (X * X)) }')
compare "ohmic loss from the field (F) [W/m]" "$pf" "$pt" 1e-6
# 磁気エネルギーの恒等式 : ω∫|B|²/μ0 dA = X/(R²+X²)。
# **B の実部と虚部の両方**が効くので、片方を取り違えると落ちる
qf=$(awk -v a="$(vtk int2 B_F_re_port1)" -v b="$(vtk int2 B_F_im_port1)" -v t="$tl" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3
	        printf "%.10e", om * (a + b) / (4e-7 * 3.14159265358979324) / t }')
qt=$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
	        printf "%.10e", X / ((R * R) + (X * X)) }')
compare "magnetic energy from the field (F)" "$qf" "$qt" 1e-6
# 導体毎の電流。|J|² は符号に無感なので、**符号つきで**端子アドミタンスと比べる。
# 2 枚の板は y で分かれ、電流は tline 軸 (z) 向きなので分割軸と成分を分ける
compare "Re(I) of the driven conductor" \
	"$(awk -v v="$(vtk ihi J_F_re_port1 1 0.15e-3 2)" -v t="$tl" 'BEGIN{ printf "%.10e", v / t }')" \
	"$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
		'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
		        printf "%.10e", R / ((R * R) + (X * X)) }')" 1e-6
compare "Im(I) of the driven conductor" \
	"$(awk -v v="$(vtk ihi J_F_im_port1 1 0.15e-3 2)" -v t="$tl" 'BEGIN{ printf "%.10e", v / t }')" \
	"$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
		'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
		        printf "%.10e", -X / ((R * R) + (X * X)) }')" 1e-6
# B の向き。板は x 方向に一様なので ∂Az/∂x = 0、B = ∇×(Az ẑ) は **x 向き**になる。
# 回転を取らず -∇Az にすると同じ大きさで y 向きになるため、|B|² の恒等式では
# 見えず、この成分比較でだけ落ちる
res=$(awk -v bx="$(vtk amax0 B_F_re_port1)" -v by="$(vtk amax1 B_F_re_port1)" \
	'BEGIN{ printf "%s", ((bx > 0) && (by < 1e-6 * bx)) ? "OK" : "NG" }')
echo "  B_F is x-directed (curl, not gradient) : $res"
case "$res" in NG*) status=1 ;; esac
# 帰路の導体はちょうど符号が逆 (伝送線路の前提)
compare "Re(I) of the return conductor" \
	"$(awk -v v="$(vtk ilo J_F_re_port1 1 0.15e-3 2)" 'BEGIN{ printf "%.10e", -v }')" \
	"$(vtk ihi J_F_re_port1 1 0.15e-3 2)" 1e-9

# (4b) 同じ恒等式を**断面 2 次元の非構造格子**でも通す。三角形セルなので
#      vtkcheck.awk はセル面積を使う (単位長あたりなので面積 = 「体積」)。
#      この経路は場の出力を足したときに検証が無いまま出荷していた
awk '/^analysis = F/{print "fieldout = 1"} {print}' "$SRC/plate2d_ac.ofe" > "$WORK/fld2d.ofe"
(cd "$WORK" && "$OFE" -n 2 fld2d.ofe > /dev/null && "$OFE_POST" > /dev/null)
# 断面積 = W (2t + d) = 1e-3 * 0.3e-3
compare "field area (2-D mesh) [m^2]" "$(vtk vol J_F_re_port1)" 3.0e-7 1e-9
# VTK_TRIANGLE = 5、1 セルあたり 3 節点。**vtkcheck.awk は先頭の節点数で
# 判定するのでセル型の誤りは見えない**ので、型そのものを別に assert する
# (型が違うと ParaView が開けない)
res=$(awk '
	NF == 0       { next }
	/^CELLS/      { st = "c"; k = 0; next }
	/^CELL_TYPES/ { st = "t"; k = 0; next }
	/^[A-Z_]+ /   { st = ""; next }
	st == "t" { k++; if ($1 != 5) type++; next }
	st == "c" { if ($1 != 3) nn++; next }
	END { if (k == 0) { printf "NG (no cells)" }
	      else if (type || nn) { printf "NG (%d not type 5, %d not 3-node)", type, nn }
	      else { printf "OK" } }' "$WORK/ofe_field.vtk")
echo "  VTK cell type is TRIANGLE with 3 nodes : $res"
case "$res" in NG*) status=1 ;; esac
pf=$(awk -v a="$(vtk int2 J_F_re_port1)" -v b="$(vtk int2 J_F_im_port1)" \
	'BEGIN{ printf "%.10e", (a + b) / (2 * 5.8e7) }')
pt=$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
	        printf "%.10e", 0.5 * R / ((R * R) + (X * X)) }')
compare "ohmic loss from the field (2-D) [W/m]" "$pf" "$pt" 1e-4
qf=$(awk -v a="$(vtk int2 B_F_re_port1)" -v b="$(vtk int2 B_F_im_port1)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3
	        printf "%.10e", om * (a + b) / (4e-7 * 3.14159265358979324) }')
qt=$(awk -v R="$(value_of Rf)" -v L="$(value_of Lf)" \
	'BEGIN{ om = 2 * 3.14159265358979324 * 1e3; X = om * L
	        printf "%.10e", X / ((R * R) + (X * X)) }')
compare "magnetic energy from the field (2-D)" "$qf" "$qt" 1e-3
# B の向き : 板は y (幅方向) に一様なので ∂Az/∂y = 0、B = ∇×(Az x̂) は **y 向き**。
# 回転を取らず -∇Az にすると同じ大きさで z 向きになるので、大きさの恒等式では
# 見えずこの比較でだけ落ちる。
#
# **最大値ではなく符号つきの体積加重平均で見ること。** 四角形を対角線で 2 つの
# 三角形に割っているので、z にだけ変化する場でも重心での ∂Az/∂y が対角線の
# 向きに応じて交番し、max|B_z| は max|B_y| の 0.9% ほど残る (実測 1.6e-5 対
# 1.8e-3)。符号つき平均ではこれが打ち消し合って 1e-11 まで落ちる
res=$(awk -v by="$(vtk mean1 B_F_re_port1)" -v bz="$(vtk mean2 B_F_re_port1)" \
	'BEGIN{ if (by < 0) by = -by; if (bz < 0) bz = -bz
	        printf "%s", ((by > 0) && (bz < 1e-6 * by)) ? "OK" : "NG" }')
echo "  B_F is y-directed on the 2-D mesh (curl, not gradient) : $res"
case "$res" in NG*) status=1 ;; esac
# 符号つきの導体電流。2 枚の板は z で分かれ、電流は tline 軸 (x) 向きなので
# 分割軸 (z=2) と積分する成分 (x=0) を分ける。界面は z = 0.1e-3 (間隙の中央)
compare "Re(I) of the return conductor (2-D)" \
	"$(awk -v v="$(vtk ilo J_F_re_port1 2 0.1e-3 0)" 'BEGIN{ printf "%.10e", -v }')" \
	"$(vtk ihi J_F_re_port1 2 0.1e-3 0)" 1e-6


# 非導電領域 (空気) を含む 3 次元渦電流。空気層は界面で Robin 条件に潰れるので
# 1 次元の閉形式が残る。**空気が効いていることを見るには L を見る必要がある**
# (空気の辺を A=0 に固定する変異は R をほとんど動かさず L だけ -43% ずらす)
echo "[bar_air] A-phi with a non-conducting layer : 1-D exact with an air gap"
cp "$SRC/bar_air.ofe" "$WORK/"
for m in "$SRC"/*.msh; do
	[ -f "$m" ] && cp "$m" "$WORK/"
done
for pair in "1e2 1.3793210584e-04 1.6755132157e-09 0.005" \
            "1e4 1.4831436443e-04 1.6479186641e-09 0.005" \
            "1e5 4.7930357804e-04 9.7419014024e-10 0.02"; do
	set -- $pair
	sed "s/^frequency = .*/frequency = $1/" "$SRC/bar_air.ofe" > "$WORK/bar_air_run.ofe"
	(cd "$WORK" && "$OFE" -n 2 bar_air_run.ofe > /dev/null && "$OFE_POST" > /dev/null)
	compare "R(f=$1) [ohm]" "$(value_of Rf)" "$2" "$4"
	compare "L(f=$1) [H]" "$(value_of Lf)" "$3" "$4"
	if grep -q "NOT converged" "$WORK/ofe.log"; then
		echo "  *** A-phi solver did not converge at $1 Hz (air)" >&2
		status=1
	fi
done
# 磁性導体 + 空気。**1 つの格子に 2 つの異なる ν が同居する唯一のケース**なので、
# 要素毎の材料参照を取り違える誤りを捕まえられるのはここだけ
sed -e "s/^frequency = .*/frequency = 1e2/" -e "s/^region = 1 2/region = 1 2\nmur = 2 50/" \
    "$SRC/bar_air.ofe" > "$WORK/bar_air_mur.ofe"
(cd "$WORK" && "$OFE" -n 2 bar_air_mur.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "R(mur=50, f=1e2) [ohm]" "$(value_of Rf)" 1.3893378002e-04 0.005
compare "L(mur=50, f=1e2) [H]" "$(value_of Lf)" 4.3045141586e-08 0.005
# 空気があってもゲージ不変性は保たれること
sed -e "s/^frequency = .*/frequency = 1e4/" -e "s/^awall = 20/awall = 20\ngauge = 1/" \
    "$SRC/bar_air.ofe" > "$WORK/bar_air_gauge.ofe"
if (cd "$WORK" && "$OFE" -n 2 bar_air_gauge.ofe > /dev/null && "$OFE_POST" > /dev/null); then
	compare "R(gauge=1, air) [ohm]" "$(value_of Rf)" 1.4831436443e-04 0.005
	compare "L(gauge=1, air) [H]" "$(value_of Lf)" 1.6479186641e-09 0.005
else
	echo "  gauge=1 (air) : the run failed -> NG" >&2
	status=1
fi

# 非線形 (B-H) と 3 次元渦電流 (A) : bar_air の層を B-H 曲線の磁性体に替える
# (data/sample/bar_air_bh.ofe)。層の H が一様なので、界面の Robin 条件の κ = g μr を
# 自己無撞着に解いた 1 次元の閉形式 (data/sample/bar_layer.awk) と比べる
echo "[bar_air_bh] nonlinear B-H with 3-D eddy currents (effective reluctivity)"
na_val() { awk -F, -v name="$2" '$1 == name && NF == 2 { f = 1; next } f && $1 == "1" { print $2; exit }' "$WORK/$1/rlc.csv"; }
na_run() {	# na_run <dir> : $WORK/<dir>/x.ofe を解いて ofe_post まで
	cp "$SRC/bar_air.msh" "$WORK/$1/"
	if ! (cd "$WORK/$1" && "$OFE" -n 2 x.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1); then
		echo "  $1 : the run failed -> NG" >&2; status=1
	fi
}
#   (a) 3 つの電流で曲線の 2 区間目 (150 A)・3 区間目 (200 A)・外挿の区間 (250 A) を通す。
#       許容 0.1% : 線形の層 (μr = 50) と同じ格子の離散化誤差が L -0.028% (実測)
#       磁束で駆動される構成 (層の μ を上げると H が下がる) なので収束は遅く、
#       上限 100 回 (実測 16〜38 回、許容 1e-7)。上限を越えたら入力エラーになる。
#       許容を内側の COCG と同じ 1e-9 にすると回数が丸めの雑音で決まり、CI で上限を
#       越えた (手元 54 回)
for I in 150 200 250; do
	mkdir -p "$WORK/na$I"
	sed "s/^current = .*/current = $I/" "$SRC/bar_air_bh.ofe" > "$WORK/na$I/x.ofe"
	na_run "na$I"
	set -- $(awk -v f=1e2 -v mode=nl -v I="$I" -f "$SRC/bar_layer.awk")
	compare "I = $I A (layer H = $(printf '%.0f' "$3") A/m, mur = $(printf '%.0f' "$4")) : R [ohm]" "$(na_val na$I Rf)" "$1" 1e-3
	compare "I = $I A : L [H]" "$(na_val na$I Lf)" "$2" 1e-3
done
#   非線形は電流振幅で決まるので、励振の電圧 (voltage) に依らない。既定の 1 V だと
#   端子電流に電圧を掛け忘れる誤りが等価になるので、0.5 V でも解いて一致を見る
mkdir -p "$WORK/na200v"
awk '/^frequency/{print; print "voltage = 0.5"; next} {print}' "$WORK/na200/x.ofe" > "$WORK/na200v/x.ofe"
na_run na200v
compare "nonlinear A does not depend on the drive voltage (0.5 V vs 1 V) : L [H]" "$(na_val na200v Lf)" "$(na_val na200 Lf)" 1e-7
#   線形の層の閉形式 (κ = g μr) そのものも見ておく (μr = 50、同じ許容)
mkdir -p "$WORK/nal50"
awk '/^bh/{next} /^current|^nlsolver/{next} /^region = 2 3/{print; print "mur = 3 50"; next} {print}' \
	"$SRC/bar_air_bh.ofe" > "$WORK/nal50/x.ofe"
na_run nal50
set -- $(awk -v f=1e2 -v mode=lin -v mr=50 -v I=1 -f "$SRC/bar_layer.awk")
compare "linear layer, mur = 50 (kappa = g mur) : L [H]" "$(na_val nal50 Lf)" "$2" 1e-3
#   (b) 直線の B-H 曲線 (初期透磁率と同じ傾き) は線形の μr = 3979 の層と一致する
mkdir -p "$WORK/nalin" "$WORK/namur"
awk '/^bh = 3 10000 /{next} /^bh = 3 1000 /{print "bh = 3 1000 5.0"; next} {print}' "$SRC/bar_air_bh.ofe" > "$WORK/nalin/x.ofe"
awk '/^bh/{next} /^current|^nlsolver/{next} /^region = 2 3/{print; print "mur = 3 3978.873577297384"; next} {print}' \
	"$SRC/bar_air_bh.ofe" > "$WORK/namur/x.ofe"
na_run nalin; na_run namur
compare "a straight-line B-H layer == linear mur, L [H]" "$(na_val nalin Lf)" "$(na_val namur Lf)" 1e-7
compare "a straight-line B-H layer == linear mur, R [ohm]" "$(na_val nalin Rf)" "$(na_val namur Rf)" 1e-7
#   (c) 弾く入力。**A の検査は非構造格子の分岐の中に置く** (構造格子向けの bh の検査は
#       非構造格子の早期 return の後ろにあって A には効かない)
na_reject() {	# na_reject <ラベル> <awk の置換> <理由>
	awk "$2" "$SRC/bar_air_bh.ofe" > "$WORK/nax.ofe"
	mesh_reject "$1" nax.ofe
	if ! (cd "$WORK" && "$OFE" -n 2 nax.ofe 2>&1 | grep -q "$3"); then
		echo "  *** it was rejected for a different reason than: $3" >&2; status=1
	fi
}

# ---- 電気-熱連成 (thermal) ----
#
# 電流が一様な棒では熱の式が T について線形になり、閉形式が残る
# (data/sample/thermal_bar.ofe のコメント参照):
#   R = (ρ_s L / A) tan(mL/2) / (mL/2),  T_max = T_s + (1/α')(1/cos(mL/2) - 1)
# α < 0 では tanh / cosh、α = 0 では放物線。mL = π で定常解が無くなる (熱暴走)。
echo "[thermal] electro-thermal coupling : a bar cooled at both ends (closed form)"
th_r() { awk '/^  R = / { print $3; exit }' "$WORK/ofe.log"; }
th_t() { awk '/^  T_max = / { print $3; exit }' "$WORK/ofe.log"; }
# th_exact <I> <alpha> [one] -> "R T_max" (thermal_bar.ofe の形状・材料)
#   one を付けると片側 (x = 0) だけヒートシンクで反対側は断熱。長さ 2L の両側
#   ヒートシンクの棒の半分と同じなので、式の mL/2 が mL になる (熱暴走は mL = π/2)
th_exact() {
	awk -v I="$1" -v a="$2" -v one="$3" 'BEGIN {
		r0 = 1e-6; k = 10; L = 0.01; A = 1e-6; T0 = 0; Ts = 20
		rs = r0 * (1 + a * (Ts - T0))
		J = I / A
		h = ((one == "one") ? L : L / 2)
		if (a == 0) { printf "%.12e %.12e", rs * L / A, Ts + J * J * rs * h * h / (2 * k); exit }
		ap = a / (1 + a * (Ts - T0))
		m2 = J * J * r0 * a / k
		if (m2 > 0) { x = sqrt(m2) * h; t = sin(x) / cos(x); c = cos(x) }
		else { x = sqrt(-m2) * h; ex = exp(x); t = (ex - 1 / ex) / (ex + 1 / ex); c = (ex + 1 / ex) / 2 }
		printf "%.12e %.12e", rs * L / A * t / x, Ts + (1 / ap) * (1 / c - 1) }'
}
# 発熱の恒等式 : I^2 R (端子) = Σ f (場の積分) = ヒートシンク + 対流 + 輻射で出ていく熱
th_energy() {	# th_energy <ラベル>
	res=$(awk '/joule power/ {
		for (i = 1; i <= NF; i++) {
			if ($i == "R") a = $(i+2)
			if ($i == "integral") b = $(i+2)
			if ($i == "sinks") c = $(i+2) + 0
			if ($i == "convection") e = $(i+2) + 0
			if ($i == "radiation") g = $(i+2) + 0
		}
	}
	END { if ((a == "") || (e == "") || (g == "")) { printf "NG (no joule line)"; exit }
	      d1 = (b - a) / a; if (d1 < 0) d1 = -d1
	      d2 = (c + e + g - a) / a; if (d2 < 0) d2 = -d2
	      printf "%s (field %.1e, out %.1e)", ((d1 < 1e-9) && (d2 < 1e-9)) ? "OK" : "NG", d1, d2 }' "$WORK/ofe.log")
	echo "  $1 : I^2 R = field integral = heat out (sinks + convection + radiation) : $res"
	case "$res" in NG*) status=1 ;; esac
}
th_run() {	# th_run <ofe> : 実行して非 0 なら NG
	if ! (cd "$WORK" && "$OFE" -n 2 "$1" > /dev/null 2>&1); then
		echo "  $1 : the run failed -> NG" >&2
		status=1
	fi
}
cp "$SRC/thermal_bar.ofe" "$SRC/thermal_neck.ofe" "$WORK/"
# (1) 閉形式 (I = 7.5 A, mL = 1.5)。許容 0.1% の根拠 : 要素内で σ を一定にするので
#     離散化誤差は h² で、40 分割で R -0.018% / T_max -0.025% (実測)。
#     次の (2) で誤差の次数そのものを見るので、許容を緩めても退行は隠れない
th_run thermal_bar.ofe
set -- $(th_exact 7.5 4e-3)
compare "R(I = 7.5 A, mL = 1.5) [ohm]" "$(th_r)" "$1" 0.001
compare "T_max(I = 7.5 A) [degC]" "$(th_t)" "$2" 0.001
th_energy "thermal_bar"
r40=$(th_r); rex=$1
# (2) 誤差の次数 : 20 分割と 40 分割の誤差比が 4 (h²)。要素の温度を 8 節点の平均で
#     なく 1 節点で取るような誤りは h の 1 次になって比が 2 に落ちる
awk '/^xmesh/{print "xmesh = 0 20 0.01"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thb20.ofe"
th_run thb20.ofe
r20=$(th_r)
res=$(awk -v a="$r20" -v b="$r40" -v e="$rex" 'BEGIN {
	e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.2)) ? "OK" : "NG", e1, e2, q }')
echo "  second-order convergence of R (20 -> 40 cells) : $res"
case "$res" in NG*) status=1 ;; esac
# (2b) 片側だけヒートシンク (反対側は断熱)。**両側の棒は左右対称なので、要素の
#     温度を 8 節点の平均でなく 1 節点で取る誤り (評価点が h/2 ずれる) が
#     左半分と右半分で逆符号の 1 次誤差になって打ち消し、h² のまま通ってしまう**
#     (実測: 両側の棒では誤差比 4.0 のまま)。温度が単調な片側の棒では打ち消さず、
#     1 次に落ちる (実測: 誤差比 2.0、40 分割で -0.44%)
th_one() {	# th_one <nx> : 片側ヒートシンク、I = 3.75 A (mL = 0.75 < π/2)
	awk -v nx="$1" '/^xmesh/{print "xmesh = 0 " nx " 0.01"; next}
		/^heatsink = 1/{next} /^thermal/{print "thermal = 3.75"; next} {print}' \
		"$SRC/thermal_bar.ofe" > "$WORK/thone$1.ofe"
	th_run "thone$1.ofe"
}
th_one 40
set -- $(th_exact 3.75 4e-3 one)
compare "R(one-sided heat sink, mL = 0.75) [ohm]" "$(th_r)" "$1" 0.001
compare "T_max(one-sided heat sink) [degC]" "$(th_t)" "$2" 0.001
r40=$(th_r); rex=$1
th_one 20
r20=$(th_r)
res=$(awk -v a="$r20" -v b="$r40" -v e="$rex" 'BEGIN {
	e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.2)) ? "OK" : "NG", e1, e2, q }')
echo "  second-order convergence, one-sided (20 -> 40 cells) : $res"
case "$res" in NG*) status=1 ;; esac
# (3) α = 0 : σ が温度に依らないので R は冷えた棒の値に厳密に一致し、一様断面の
#     棒の 1 次要素解は節点で厳密 (定数の発熱源の 1 次元 Poisson) なので
#     T_max も放物線の頂点に全桁一致する
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/tha0.ofe"
th_run tha0.ofe
set -- $(th_exact 7.5 0)
compare "R(alpha = 0) == the uncoupled value [ohm]" "$(th_r)" "$1" 1e-10
compare "T_max(alpha = 0) == parabola, nodally exact [degC]" "$(th_t)" "$2" 1e-10
# (4) α < 0 (NTC) : tanh / cosh の枝
awk '/^tempco/{print "tempco = 2 -4e-3 0"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thntc.ofe"
th_run thntc.ofe
set -- $(th_exact 7.5 -4e-3)
compare "R(alpha < 0, NTC) [ohm]" "$(th_r)" "$1" 0.001
compare "T_max(alpha < 0, NTC) [degC]" "$(th_t)" "$2" 0.001
# (5) 熱暴走の境目 (臨界電流 15.708 A, mL = π) の両側。
#     手前 (mL = 2.9) は収束して閉形式に合う。臨界に近いほど解が敏感になる
#     (tan の極) ので許容は 1% (実測 -0.53%)。Picard 反復の収縮率はほぼ
#     (mL/π)² なので、ここでは 130 回程度かかる
awk '/^thermal/{print "thermal = 14.5"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thnear.ofe"
th_run thnear.ofe
set -- $(th_exact 14.5 4e-3)
compare "R(I = 14.5 A, mL = 2.9, near runaway) [ohm]" "$(th_r)" "$1" 0.01
#     向こう側 (mL = 3.3) は定常解が無いので、黙って値を出さずに弾くこと
awk '/^thermal/{print "thermal = 16.5"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thrun.ofe"
mesh_reject "I = 16.5 A (mL = 3.3 > pi, no steady state)" thrun.ofe
if ! grep -q "thermal runaway" "$WORK/ofe.log"; then
	echo "  *** it was rejected for a different reason than thermal runaway" >&2
	status=1
fi
# (6) 首のある導体 : ∇φ が要素の中で変わるので、発熱の積分則を検査できる
#     (1 次元の棒では要素中心の 1 点則でも厳密に通ってしまう)
th_run thermal_neck.ofe
th_energy "thermal_neck (current crowding)"
#     場の出力の温度の最大 = ログの T_max (VTK は %.9e、ログは %.10e)
tvtk=$(awk '/^SCALARS T / { f = 1; next } f && /^LOOKUP/ { next }
	f && (NF == 1) { if (($1 + 0) > m) m = $1 + 0; next } f { f = 0 }
	END { printf "%.9e", m }' "$WORK/ofe_field.vtk")
compare "max of the T field == T_max in the log [degC]" "$tvtk" "$(th_t)" 1e-8
# (8) 対流 (convection)。data/sample/thermal_conv.ofe : 側面だけから対流で冷やす棒。
#     両端が断熱で発熱も冷却も一様なので温度は一様、断面を 1 x 1 セルにしてあるので
#     離散解も厳密に一様になる (どの節点でも受け持つ体積と側面積の比が A/P)。
#     許容 1e-9 は Picard 反復の打ち切り (1e-10、収縮率 (I/I_c)² = 0.48) の分
echo "[thermal] convection : a bar cooled from its sides only (uniform, exact)"
th_conv() {	# th_conv <I> -> "R T_max" (thermal_conv.ofe の形状・材料)
	awk -v I="$1" 'BEGIN {
		r0 = 1e-6; a = 4e-3; T0 = 0; Ta = 30; h = 200; L = 0.01; A = 5e-7; P = 3e-3
		J = I / A; ra = r0 * (1 + a * (Ta - T0)); aa = a / (1 + a * (Ta - T0))
		th = J * J * ra * A / (h * P - J * J * r0 * a * A)
		printf "%.12e %.12e", ra * (1 + aa * th) * L / A, Ta + th }'
}
th_faces() { awk '/exposed faces/ { for (i = 1; i < NF; i++) if ($(i+1) == "exposed") print $i; exit }' "$WORK/ofe.log"; }
th_nface() {	# th_nface <ラベル> <期待値> : 対流を課した面の数
	if [ "$(th_faces)" = "$2" ]; then echo "  $1 : $2 exposed faces -> OK"
	else echo "  $1 : $(th_faces) exposed faces, expected $2 -> NG" >&2; status=1; fi
}
cp "$SRC/thermal_conv.ofe" "$WORK/"
th_run thermal_conv.ofe
set -- $(th_conv 6)
compare "R(convection only, I = 6 A) [ohm]" "$(th_r)" "$1" 1e-9
compare "T_max(convection only, uniform) [degC]" "$(th_t)" "$2" 1e-9
th_energy "thermal_conv"
#     電極の面 (棒の両端) は除くので側面の 40 x 4 面だけ。両端に課すと温度が
#     一様でなくなるうえ数が 162 になる
th_nface "thermal_conv (sides only, not the electrode faces)" 160
#     棒の向きを y / z に回す (座標の巡回置換)。x 向きの棒では x 方向の面が
#     電極の面として除かれるだけで、面の質量の組み立てを一度も通らない
th_rot() {	# th_rot <y|z> : thermal_conv.ofe の座標を巡回置換した棒
	awk -v ax="$1" '
		function perm(a, b, c) { if (ax == "y") return c " " a " " b; return b " " c " " a }
		/^xmesh/ { X = $3 " " $4 " " $5; next }
		/^ymesh/ { Y = $3 " " $4 " " $5; next }
		/^zmesh/ { Z = $3 " " $4 " " $5
			if (ax == "y") { print "xmesh = " Z; print "ymesh = " X; print "zmesh = " Y }
			else { print "xmesh = " Y; print "ymesh = " Z; print "zmesh = " X }
			next }
		/^geometry|^conductor/ { print $1, $2, $3, $4, perm($5 " " $6, $7 " " $8, $9 " " $10); next }
		{ print }' "$SRC/thermal_conv.ofe" > "$WORK/thconv_$1.ofe"
	th_run "thconv_$1.ofe"
}
for ax in y z; do
	th_rot $ax
	set -- $(th_conv 6)
	compare "R(convection only, bar along $ax) [ohm]" "$(th_r)" "$1" 1e-9
	th_nface "bar along $ax" 160
done
#     熱を通さないセル (空気) に囲まれた棒。露出面は格子の外だけでなく「隣が
#     熱を通さないセル」の面も含む。格子の外だけを見る誤りはこれでだけ落ちる
awk '/^ymesh/{print "ymesh = -1e-3 1 0 1 1e-3 1 2e-3"; next}
	/^zmesh/{print "zmesh = -1e-3 1 0 1 0.5e-3 1 1.5e-3"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thconv_air.ofe"
th_run thconv_air.ofe
set -- $(th_conv 6)
compare "R(convection only, bar embedded in air) [ohm]" "$(th_r)" "$1" 1e-9
th_nface "bar embedded in air" 160
#     熱暴走の境目 (I_c = 8.660 A) の両側。手前 (I = 8、収縮率 0.85) は
#     130 回程度で収束して厳密値に合い、向こう側 (I = 9) は弾く
awk '/^thermal/{print "thermal = 8"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thconv8.ofe"
th_run thconv8.ofe
set -- $(th_conv 8)
compare "R(convection only, I = 8 A, near runaway) [ohm]" "$(th_r)" "$1" 1e-8
awk '/^thermal/{print "thermal = 9"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thconv9.ofe"
mesh_reject "convection only, I = 9 A (> I_c = 8.66 A, no steady state)" thconv9.ofe
if ! grep -q "thermal runaway" "$WORK/ofe.log"; then
	echo "  *** it was rejected for a different reason than thermal runaway" >&2
	status=1
fi
# (9) ヒートシンク + 側面の対流 (フィン)。θ = T - T_s として
#       θ'' + μ² θ = -c,  μ² = (J² ρ0 α A - h P) / (k A),  c = (J² ρ_s A - h P (T_s - T_a)) / (k A)
#       R = (ρ_s L + ρ0 α ∫θ) / A,  ∫θ = (c/μ²) ((2/μ) tan(μL/2) - L)   (μ² < 0 なら tanh)
#     h = 20 で μ² > 0 (tan)、h = 200 で μ² < 0 (tanh)。T_a = 30 ≠ T_s = 20 なので
#     対流が熱を持ち込む項 (c の第 2 項) も効く。ヒートシンクの節点は側面にも
#     接しているので、「ヒートシンクへ出ていく熱」に対流の右辺を入れ忘れると
#     エネルギーの恒等式が落ちる
th_fin() {	# th_fin <I> <h> -> "R T_max" (thermal_bar.ofe + convection = h 30)
	awk -v I="$1" -v h="$2" 'BEGIN {
		r0 = 1e-6; k = 10; L = 0.01; A = 1e-6; P = 4e-3; T0 = 0; Ts = 20; Ta = 30; a = 4e-3
		J = I / A; rs = r0 * (1 + a * (Ts - T0))
		mu2 = (J * J * r0 * a * A - h * P) / (k * A)
		c = (J * J * rs * A - h * P * (Ts - Ta)) / (k * A)
		if (mu2 > 0) { x = sqrt(mu2); t = sin(x * L / 2) / cos(x * L / 2); cc = cos(x * L / 2) }
		else { x = sqrt(-mu2); ex = exp(x * L / 2); t = (ex - 1 / ex) / (ex + 1 / ex); cc = (ex + 1 / ex) / 2 }
		i1 = (c / mu2) * ((2 / x) * t - L)
		printf "%.12e %.12e", (rs * L + r0 * a * i1) / A, Ts + (c / mu2) * (1 / cc - 1) }'
}
for h in 20 200; do
	for nx in 20 40; do
		awk -v nx="$nx" -v h="$h" '/^xmesh/{print "xmesh = 0 " nx " 0.01"; next}
			/^thermal/{print "convection = " h " 30"} {print}' \
			"$SRC/thermal_bar.ofe" > "$WORK/thfin$h-$nx.ofe"
		th_run "thfin$h-$nx.ofe"
		eval "r$nx=\$(th_r)"
	done
	set -- $(th_fin 7.5 "$h")
	#   許容 0.1% : h² の離散化誤差 (40 分割で -0.015% / -0.007%、実測)
	compare "R(fin, h = $h) [ohm]" "$r40" "$1" 0.001
	compare "T_max(fin, h = $h) [degC]" "$(th_t)" "$2" 0.001
	th_energy "fin, h = $h"
	res=$(awk -v a="$r20" -v b="$r40" -v e="$1" 'BEGIN {
		e1 = (a - e) / e; if (e1 < 0) e1 = -e1
		e2 = (b - e) / e; if (e2 < 0) e2 = -e2
		q = (e2 > 0) ? e1 / e2 : 0
		printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.2)) ? "OK" : "NG", e1, e2, q }')
	echo "  second-order convergence, fin h = $h (20 -> 40 cells) : $res"
	case "$res" in NG*) status=1 ;; esac
done
# (10) 首のある導体を対流だけで冷やす。x / y 方向の面 (パッドの肩と首の側面) と
#      空気に接する面が全部出てくる 3 次元の形で、発熱 = 対流で出ていく熱
awk '!/^heatsink/ && /^thermal/{print "convection = 500 30"} !/^heatsink/{print}' \
	"$SRC/thermal_neck.ofe" > "$WORK/thneck_conv.ofe"
th_run thneck_conv.ofe
th_energy "thermal_neck cooled by convection only"
#      エネルギーの恒等式は「どの面に課したか」を見ない (内部の面に課しても
#      つじつまは合う) ので、面の数を別に数える:
#        上下 (z) : 導体の柱 (パッド 6x16x2 + 首 6x4) x 2 = 432
#        y 方向   : パッドの両脇 6x2x2x2 = 48 + 首の両脇 6x2x2 = 24
#        x 方向   : パッドの肩 (首の外の 12x2) x 2 = 48 (両端は電極の面で除く)
th_nface "thermal_neck (432 + 72 + 48)" 552

# (11) 輻射 (radiation)。-k dT/dn = ε σ_SB (T_K^4 - T_r,K^4)、絶対温度。
#      側面だけから冷やす棒 (thermal_conv.ofe の形状) は温度が一様なので、釣り合い
#        J² ρ0 (1 + α (T - T0)) A = P [h (T - T_c) + ε σ_SB (T_K^4 - T_r,K^4)]
#      を二分法で解いたものと機械精度で一致する (断面 1 x 1 セルなので離散解も一様)
echo "[thermal] radiation : uniform bars (algebraic), a bar with heat sinks (shooting)"
th_radu() {	# th_radu <I> <h> <T_c> <ε> <T_r> [<α>] -> "R T"
	awk -v I="$1" -v h="$2" -v Tc="$3" -v e="$4" -v Tr="$5" -v a="${6:-4e-3}" 'BEGIN {
		r0 = 1e-6; T0 = 0; L = 0.01; A = 5e-7; P = 3e-3; sb = 5.670374419e-8; K = 273.15
		J = I / A; lo = -200; hi = 1e5
		for (it = 0; it < 300; it++) {
			T = (lo + hi) / 2
			F = J * J * r0 * (1 + a * (T - T0)) * A - P * (h * (T - Tc) + e * sb * ((T + K) ^ 4 - (Tr + K) ^ 4))
			if (F > 0) lo = T; else hi = T
		}
		printf "%.12e %.12e", r0 * (1 + a * (T - T0)) * L / A, T }'
}
#      輻射だけ (ε = 0.8, T_r = 10, I = 2 A : 約 345 degC)。T_r を他のどの温度とも
#      違えてあるのは取り違えを落とすため。摂氏のまま 4 乗する誤りもここで落ちる
awk '/^convection/{print "radiation = 0.8 10"; next} /^thermal/{print "thermal = 2"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thrad_u.ofe"
th_run thrad_u.ofe
set -- $(th_radu 2 0 30 0.8 10)
compare "R(radiation only, uniform) [ohm]" "$(th_r)" "$1" 1e-9
compare "T_max(radiation only, uniform) [degC]" "$(th_t)" "$2" 1e-9
th_energy "radiation only"
th_nface "radiation only (sides, not the electrode faces)" 160
#      対流 + 輻射 (I = 6 A、輻射が熱の約 7%)
awk '/^convection/{print; print "radiation = 0.8 10"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thrad_cu.ofe"
th_run thrad_cu.ofe
set -- $(th_radu 6 200 30 0.8 10)
compare "R(convection + radiation, uniform) [ohm]" "$(th_r)" "$1" 1e-9
th_energy "convection + radiation"
#      α = 0 なら非線形は輻射だけで、Newton 線形化なら 2 次収束して数回で止まる
#      (実測 7 回)。**線形化を誤っても (接線を落とす・割線にする) 同じ不動点に
#      収束し得るので値の比較では捕まらない**。回数そのものを assert する
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$WORK/thrad_u.ofe" > "$WORK/thrad_a0.ofe"
th_run thrad_a0.ofe
set -- $(th_radu 2 0 30 0.8 10 0)
compare "T_max(radiation only, alpha = 0) [degC]" "$(th_t)" "$2" 1e-9
nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
if [ -n "$nit" ] && [ "$nit" -le 8 ]; then
	echo "  Newton on radiation (alpha = 0) : converged in $nit iterations (<= 8) -> OK"
else
	echo "  Newton on radiation (alpha = 0) : ${nit:-?} iterations (> 8, not quadratic) -> NG" >&2
	status=1
fi
#      ヒートシンク + 輻射 (data/sample/thermal_rad.ofe)。1 次元の非線形 2 点境界値問題を
#      中央 (T' = 0) から RK4 で撃ち、端で T_s になる中央の温度を二分法で求める
th_radfin() {	# th_radfin -> "R T_max" (thermal_rad.ofe の形状・材料)
	awk 'function f(T) { return (-J * J * r0 * (1 + a * (T - T0)) + (P / A) * e * sb * ((T + K) ^ 4 - (Tr + K) ^ 4)) / k }
	function rho(T) { return r0 * (1 + a * (T - T0)) }
	function shoot(Tc,   i, hs, T, D, k1, k2, k3, k4, l1, l2, l3, l4) {
		hs = (L / 2) / n; T = Tc; D = 0; S = 0
		for (i = 0; i < n; i++) {
			k1 = D;               l1 = f(T)
			k2 = D + hs * l1 / 2; l2 = f(T + hs * k1 / 2)
			k3 = D + hs * l2 / 2; l3 = f(T + hs * k2 / 2)
			k4 = D + hs * l3;     l4 = f(T + hs * k3)
			S += hs * (rho(T) + 2 * rho(T + hs * k1 / 2) + 2 * rho(T + hs * k2 / 2) + rho(T + hs * k3)) / 6
			T += hs * (k1 + 2 * k2 + 2 * k3 + k4) / 6
			D += hs * (l1 + 2 * l2 + 2 * l3 + l4) / 6
		}
		return T
	}
	BEGIN {
		r0 = 1e-6; a = 4e-3; T0 = 0; L = 0.01; A = 1e-6; P = 4e-3; k = 1; e = 1; Tr = 10
		sb = 5.670374419e-8; K = 273.15; Ts = 20; J = 2.5 / A; n = 4000
		lo = Ts; hi = Ts + 500
		for (it = 0; it < 80; it++) {
			Tc = (lo + hi) / 2
			if (shoot(Tc) > Ts) hi = Tc; else lo = Tc
		}
		shoot(Tc)
		printf "%.12e %.12e", 2 * S / A, Tc }'
}
for nx in 20 40; do
	awk -v nx="$nx" '/^xmesh/{print "xmesh = 0 " nx " 0.01"; next} {print}' \
		"$SRC/thermal_rad.ofe" > "$WORK/thradf$nx.ofe"
	th_run "thradf$nx.ofe"
	eval "r$nx=\$(th_r)"
done
set -- $(th_radfin)
#   許容 0.1% : h² の離散化誤差 (40 分割で -0.011%、実測)
compare "R(heat sinks + radiation, 40 cells) [ohm]" "$r40" "$1" 0.001
compare "T_max(heat sinks + radiation) [degC]" "$(th_t)" "$2" 0.001
th_energy "heat sinks + radiation"
res=$(awk -v a="$r20" -v b="$r40" -v e="$1" 'BEGIN {
	e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.2)) ? "OK" : "NG", e1, e2, q }')
echo "  second-order convergence, radiation (20 -> 40 cells) : $res"
case "$res" in NG*) status=1 ;; esac
#      首のある導体を対流 + 輻射で冷やす (ヒートシンクも残す) : 3 経路の収支
awk '/^thermal/{print "convection = 100 30"; print "radiation = 0.9 10"} {print}' \
	"$SRC/thermal_neck.ofe" > "$WORK/thneck_rad.ofe"
th_run thneck_rad.ofe
th_energy "thermal_neck : sinks + convection + radiation"
th_nface "thermal_neck with convection and radiation" 552

# (12) 過渡解析 (transient = <t_end> <nstep> [<θ>]、heatcap = ρc)。θ 法で
#        M (T^{n+1} - T^n)/Δt + θ R(T^{n+1}) + (1-θ) R(T^n) = 0
#      を各刻みで (σ(T) と輻射を含めて) 完全陰的に解く。
echo "[thermal] transient : uniform bars (exact recurrence), Fourier series, steady limit"
th_balance() {	# th_balance <ラベル> : 発熱 = 蓄熱 + ヒートシンク + 対流 + 輻射 [J]
	res=$(awk '/heat balance/ {
		for (i = 1; i <= NF; i++) {
			if ($i == "joule") a = $(i+2) + 0
			if ($i == "stored") b = $(i+2) + 0
			if ($i == "sinks") c = $(i+2) + 0
			if ($i == "convection") e = $(i+2) + 0
			if ($i == "radiation") g = $(i+2) + 0
		}
		got = 1
	}
	END { if (!got || (a == 0)) { printf "NG (no heat balance line)"; exit }
	      d = (b + c + e + g - a) / a; if (d < 0) d = -d
	      printf "%s (%.1e)", (d < 1e-9) ? "OK" : "NG", d }' "$WORK/ofe.log")
	echo "  $1 : joule = stored + sinks + convection + radiation : $res"
	case "$res" in NG*) status=1 ;; esac
}
#      一様な棒では温度が一様のまま (断面 1 x 1 セル、電極の面は断熱) なので、
#      θ 法の離散解が 1 次の漸化式で**厳密に**書ける。y = θ - θ_∞ が y' = λ y に
#      従うとき y_N = y_0 ((1 + (1-θ) λ Δt) / (1 - θ λ Δt))^N (連続解は y_0 e^{λt})
th_ode() {	# th_ode <λ> <y_0> <T_∞> <t_end> <N> <θ> <ρ0 (1+α(T-T0)) を R にする L/A> <α> <T0>
	awk -v lam="$1" -v y0="$2" -v Tf="$3" -v te="$4" -v ns="$5" -v th="$6" -v la="$7" -v a="$8" -v T0="$9" 'BEGIN {
		dt = te / ns
		yd = y0 * ((1 + (1 - th) * lam * dt) / (1 - th * lam * dt)) ^ ns
		yc = y0 * exp(lam * te)
		printf "%.12e %.12e %.12e %.12e", 1e-6 * (1 + a * (Tf + yd - T0)) * la, Tf + yd,
			1e-6 * (1 + a * (Tf + yc - T0)) * la, Tf + yc }'
}
#      (a) 断熱の棒 (thermal_bar.ofe からヒートシンクを外す)。
#          ρc dθ/dt = J² ρ_i (1 + α_i θ) なので λ = J² ρ0 α / ρc、y = θ + 1/α_i
th_adia() {	# th_adia <N> <θ> -> 離散解の R, T と連続解の R, T
	awk -v I=7.5 'BEGIN { J = I / 1e-6; ai = 4e-3 / (1 + 4e-3 * 50)
		printf "%.15e %.15e %.15e", J * J * 1e-6 * 4e-3 / 3.4e6, 1 / ai, 50 - 1 / ai }' > "$WORK/thode.txt"
	set -- $(cat "$WORK/thode.txt") "$1" "$2"
	th_ode "$1" "$2" "$3" 10 "$4" "$5" 1e4 4e-3 0
}
for th in 1 0.5; do
	for ns in 50 100; do
		awk -v th="$th" -v ns="$ns" '/^heatsink/{next}
			/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 10 " ns " " th} {print}' \
			"$SRC/thermal_bar.ofe" > "$WORK/thad$ns.ofe"
		th_run "thad$ns.ofe"
		eval "r$ns=\$(th_r)"
	done
	set -- $(th_adia 100 "$th")
	#   許容 1e-9 : 内側の反復の打ち切り (1e-10) の分。漸化式は厳密
	compare "adiabatic bar, theta = $th : R == the discrete recurrence [ohm]" "$r100" "$1" 1e-9
	compare "adiabatic bar, theta = $th : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
	th_balance "adiabatic bar, theta = $th"
	#   時間の次数 : 連続解に対する 50 -> 100 刻みの誤差比が 2 (後退 Euler) / 4 (CN)
	rc=$3
	set -- $(th_adia 50 "$th")
	res=$(awk -v a="$r50" -v b="$r100" -v e="$rc" -v th="$th" 'BEGIN {
		e1 = (a - e) / e; if (e1 < 0) e1 = -e1
		e2 = (b - e) / e; if (e2 < 0) e2 = -e2
		q = (e2 > 0) ? e1 / e2 : 0; w = ((th == 1) ? 2 : 4)
		printf "%s (err %.2e -> %.2e, ratio %.3f, expected %d)", ((q > 0.95 * w) && (q < 1.05 * w)) ? "OK" : "NG", e1, e2, q, w }')
	echo "  time order, theta = $th (50 -> 100 steps) : $res"
	case "$res" in NG*) status=1 ;; esac
done
#      csv : 行数 = 刻み + 1 (t = 0 を含む)、最初の行は初期温度の R、最後の行はログの R
nrow=$(awk 'NR > 1' "$WORK/ofe_transient.csv" | wc -l | tr -d ' ')
if [ "$nrow" = 101 ]; then echo "  ofe_transient.csv : 101 rows (100 steps + t = 0) -> OK"
else echo "  ofe_transient.csv : $nrow rows, expected 101 -> NG" >&2; status=1; fi
compare "ofe_transient.csv : R at t = 0 == rho(50 degC) L / A [ohm]" \
	"$(awk -F, 'NR == 2 { print $2 }' "$WORK/ofe_transient.csv")" 1.2e-2 1e-8
compare "ofe_transient.csv : last R == the log [ohm]" \
	"$(awk -F, 'END { print $2 }' "$WORK/ofe_transient.csv")" "$(th_r)" 1e-8
#      (b) 対流で冷やす一様な棒 (thermal_conv.ofe)。θ = T - T_a は
#          dθ/dt = a - b θ、a = J² ρ_a / ρc、b = (hP/A - J² ρ0 α) / ρc、θ(0) = 20
set -- $(awk 'BEGIN { J = 6 / 5e-7; ra = 1e-6 * 1.12; a = J * J * ra / 3.4e6
	b = (200 * 3e-3 / 5e-7 - J * J * 1e-6 * 4e-3) / 3.4e6
	printf "%.15e %.15e %.15e", -b, 20 - a / b, 30 + a / b }')
set -- $(th_ode "$1" "$2" "$3" 5 50 1 2e4 4e-3 0)
awk '/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 5 50"} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thconv_tr.ofe"
th_run thconv_tr.ofe
compare "convection-cooled bar, transient : R == the discrete recurrence [ohm]" "$(th_r)" "$1" 1e-9
compare "convection-cooled bar, transient : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
th_balance "convection-cooled bar, transient"
#      (c) ヒートシンクの棒 (data/sample/thermal_transient.ofe) : Fourier 級数解。
#          比べるのは中央の温度上昇 θ_max = T_max - 20 (T_max そのものだと 20 の分だけ
#          誤差が薄まる)
th_four() {	# th_four -> t = 2 s の中央の温度 [degC]
	awk 'BEGIN { PI = atan2(0, -1); k = 10; c = 3.4e6; L = 0.01
		s = (7.5e6 * 7.5e6 * 1e-6) / c; kap = k / c; th = (s / (2 * kap)) * (L / 2) * (L / 2)
		for (nn = 1; nn < 4000; nn += 2) th += -(s / kap) * 4 * L * L / (nn * PI) ^ 3 * sin(nn * PI / 2) * exp(-kap * (nn * PI / L) ^ 2 * 2)
		printf "%.12e", 20 + th }'
}
cp "$SRC/thermal_transient.ofe" "$WORK/"
th_run thermal_transient.ofe
tf=$(th_four)
t40=$(th_t)
#   許容 0.1% : 空間の h² (40 分割で +0.040%、実測)。時間の誤差は 1e-5 以下
compare "heat-sink bar, transient : T_max - 20 vs Fourier series (t = 2 s) [K]" \
	"$(awk -v t="$t40" 'BEGIN { printf "%.12e", t - 20 }')" "$(awk -v t="$tf" 'BEGIN { printf "%.12e", t - 20 }')" 0.001
th_balance "thermal_transient"
awk '/^xmesh/{print "xmesh = 0 20 0.01"; next} {print}' "$SRC/thermal_transient.ofe" > "$WORK/thtr20.ofe"
th_run thtr20.ofe
t20=$(th_t)
res=$(awk -v a="$t20" -v b="$t40" -v e="$tf" 'BEGIN {
	e1 = (a - e) / (e - 20); if (e1 < 0) e1 = -e1
	e2 = (b - e) / (e - 20); if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.2)) ? "OK" : "NG", e1, e2, q }')
echo "  second-order convergence in space, transient (20 -> 40 cells) : $res"
case "$res" in NG*) status=1 ;; esac
#      (d) 長い時間で定常解に行き着く (thermal_bar.ofe を 400 s = 時定数の約 90 倍)。
#          後退 Euler の刻みの式は ΔT -> 0 で定常の式そのものになるので、定常の
#          ソルバーの R と内側の反復の打ち切りの程度で一致しなければならない
th_run thermal_bar.ofe
rss=$(th_r)
awk '/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 400 200"} {print}' \
	"$SRC/thermal_bar.ofe" > "$WORK/thlong.ofe"
th_run thlong.ofe
compare "transient at t = 400 s == the steady solver [ohm]" "$(th_r)" "$rss" 1e-8
#          初期温度 (50) がヒートシンク (20) と違う唯一のケースなので、蓄熱を
#          「初期の温度場」でなく「temperature の値」から測る誤りはここでだけ落ちる
th_balance "thermal_bar, transient to steady (initial 50 degC, sinks 20 degC)"
#      (e) 首のある導体を ヒートシンク + 対流 + 輻射で、CN (θ = 0.5) : 4 経路の収支。
#          (1-θ) 側の項 R(T^n) を取り違えると後退 Euler では見えないので CN で見る
awk '/^thermal/{print "convection = 100 30"; print "radiation = 0.9 10"; print "heatcap = 2 3.4e6"; print "transient = 1 50 0.5"} {print}' \
	"$SRC/thermal_neck.ofe" > "$WORK/thneck_tr.ofe"
th_run thneck_tr.ofe
th_balance "thermal_neck, transient (CN, sinks + convection + radiation)"

# (13) 電流の波形 (waveform = <t0> <f0> <t1> <f1> ...、I(t) = I x f(t) の折れ線)。
#      刻み [t_n, t_{n+1}] の中では f(t_n^+) と f(t_{n+1}^-) を使う
echo "[thermal] transient current waveform : a pulse (exact recurrence, CN order), a ramp"
#      (a) 一定の波形 (waveform = 0 1) は波形なしとバイト一致 (恒等式)
mkdir -p "$WORK/thw1" "$WORK/thw0"
cp "$SRC/thermal_transient.ofe" "$WORK/thw0/"
awk '/^transient/{print; print "waveform = 0 1"; next} {print}' "$SRC/thermal_transient.ofe" \
	> "$WORK/thw1/thermal_transient.ofe"
(cd "$WORK/thw0" && "$OFE" -n 2 thermal_transient.ofe > /dev/null 2>&1)
(cd "$WORK/thw1" && "$OFE" -n 2 thermal_transient.ofe > /dev/null 2>&1)
if [ -s "$WORK/thw0/ofe_transient.csv" ] && cmp -s "$WORK/thw0/ofe.out" "$WORK/thw1/ofe.out" \
	&& cmp -s "$WORK/thw0/ofe_transient.csv" "$WORK/thw1/ofe_transient.csv"; then
	echo "  waveform = 0 1 == no waveform (ofe.out, ofe_transient.csv byte-identical) -> OK"
else
	echo "  waveform = 0 1 differs from no waveform -> NG" >&2; status=1
fi
#      (b) 矩形パルス (data/sample/thermal_pulse.ofe)。一様な棒なので θ 法の離散解は
#          1 次の漸化式で厳密 (段差の両側の電流を刻みの両端で取り分ける)
th_pulse() {	# th_pulse <N> <θ> -> 離散解の R T、連続解の R T
	awk -v ns="$1" -v th="$2" 'function curr(t) { return (t < 2) ? 6 : 0 }
	function curl(t) { return (t <= 2) ? 6 : 0 }
	BEGIN {
		r0 = 1e-6; al = 4e-3; T0 = 0; L = 0.01; A = 5e-7; P = 3e-3; h = 200; Ta = 30; c = 3.4e6; te = 4
		ra = r0 * (1 + al * (Ta - T0)); aa = al / (1 + al * (Ta - T0)); hp = h * P / A
		dt = te / ns; x = 50 - Ta
		for (k = 0; k < ns; k++) {
			J0 = curr(k * dt) / A; J1 = curl((k + 1) * dt) / A
			G0 = J0 * J0 * ra * (1 + aa * x) - hp * x
			x = (x + (dt / c) * ((1 - th) * G0 + th * J1 * J1 * ra)) / (1 - (dt / c) * th * (J1 * J1 * ra * aa - hp))
		}
		J = 6 / A; a1 = J * J * ra / c; b1 = (hp - J * J * r0 * al) / c; b2 = hp / c
		thi = a1 / b1; x2 = thi + (20 - thi) * exp(-b1 * 2); xc = x2 * exp(-b2 * (te - 2))
		printf "%.12e %.12e %.12e %.12e", ra * (1 + aa * x) * L / A, Ta + x, ra * (1 + aa * xc) * L / A, Ta + xc }'
}
for th in 1 0.5; do
	for ns in 64 128; do
		awk -v th="$th" -v ns="$ns" '/^transient/{print "transient = 4 " ns " " th; next} {print}' \
			"$SRC/thermal_pulse.ofe" > "$WORK/thpu$ns.ofe"
		th_run "thpu$ns.ofe"
		eval "r$ns=\$(th_r)"
	done
	set -- $(th_pulse 128 "$th")
	compare "pulse, theta = $th : R == the discrete recurrence [ohm]" "$r128" "$1" 1e-9
	compare "pulse, theta = $th : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
	th_balance "pulse, theta = $th"
	#   段差が刻みの境目にあっても次数が落ちない : 後退 Euler 2、CN 4。
	#   **段差の両側を取り分けずに f(t_{n+1}) をそのまま使うと CN は 1 次に落ちる**
	res=$(awk -v a="$r64" -v b="$r128" -v e="$3" -v th="$th" 'BEGIN {
		e1 = (a - e) / e; if (e1 < 0) e1 = -e1
		e2 = (b - e) / e; if (e2 < 0) e2 = -e2
		q = (e2 > 0) ? e1 / e2 : 0; w = ((th == 1) ? 2 : 4)
		printf "%s (err %.2e -> %.2e, ratio %.3f, expected %d)", ((q > 0.95 * w) && (q < 1.05 * w)) ? "OK" : "NG", e1, e2, q, w }')
	echo "  time order across the jump, theta = $th (64 -> 128 steps) : $res"
	case "$res" in NG*) status=1 ;; esac
done
#          csv の電流の列 : 段差の時刻 t = 2 の行は右極限 (0)、その 1 刻み前は 6
res=$(awk -F, '($1 + 0 == 2) { a = $6 } (($1 + 0) > 1.96) && (($1 + 0) < 1.97) { b = $6 }
	END { printf "%s (I(1.96875) = %s, I(2) = %s)", ((b + 0 == 6) && (a != "") && (a + 0 == 0)) ? "OK" : "NG", b, a }' "$WORK/ofe_transient.csv")
echo "  ofe_transient.csv current column at the jump : $res"
case "$res" in NG*) status=1 ;; esac
#      (c) 直線のランプ (waveform = 0 0 10 1) を断熱の棒 (α = 0) に。
#          ρc dT/dt = J0² ρ0 (t/10)² なので T = T_0 + c0 t³ / 300 (c0 = J0² ρ0 / ρc)。
#          離散解は和で厳密に書ける (後退 Euler : Δt Σ f(t_n)、CN : 台形則)。
#          電流を刻みの始めの時刻で取り違えると後退 Euler の和が 1 項ずれて落ちる
th_ramp() {	# th_ramp <N> <θ> -> 離散解の T、連続解の T
	awk -v ns="$1" -v th="$2" 'BEGIN {
		c0 = 7.5e6 * 7.5e6 * 1e-6 / 3.4e6; dt = 10 / ns; T = 50
		for (k = 1; k <= ns; k++) T += dt * c0 * (th * (k * dt / 10) ^ 2 + (1 - th) * ((k - 1) * dt / 10) ^ 2)
		printf "%.12e %.12e", T, 50 + c0 * 1000 / 300 }'
}
for th in 1 0.5; do
	for ns in 50 100; do
		awk -v th="$th" -v ns="$ns" '/^heatsink/{next} /^tempco/{print "tempco = 2 0 0"; next}
			/^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 10 " ns " " th; print "waveform = 0 0 10 1"; next} {print}' \
			"$SRC/thermal_bar.ofe" > "$WORK/thramp$ns.ofe"
		th_run "thramp$ns.ofe"
		eval "t$ns=\$(th_t)"
	done
	set -- $(th_ramp 100 "$th")
	compare "ramp, theta = $th : T == the discrete sum [degC]" "$t100" "$1" 1e-9
	th_balance "ramp, theta = $th"
	res=$(awk -v a="$t50" -v b="$t100" -v e="$2" -v th="$th" 'BEGIN {
		e1 = (a - e) / (e - 50); if (e1 < 0) e1 = -e1
		e2 = (b - e) / (e - 50); if (e2 < 0) e2 = -e2
		q = (e2 > 0) ? e1 / e2 : 0; w = ((th == 1) ? 2 : 4)
		printf "%s (err %.2e -> %.2e, ratio %.3f, expected %d)", ((q > 0.95 * w) && (q < 1.05 * w)) ? "OK" : "NG", e1, e2, q, w }')
	echo "  time order of the ramp, theta = $th (50 -> 100 steps) : $res"
	case "$res" in NG*) status=1 ;; esac
done
#      (d) 過渡解析の場の出力。電気は単位電流で解いて最後に終了時刻の電流を掛けるので、
#          φ の最大 (ポートの電位) = ログの V = I R、T の最大 = ログの T_max を見る。
#          終了時刻の電流が 1 でない波形 (0.5 倍) にして、掛け忘れを落とす
awk '/^waveform/{print "waveform = 0 1 3 0.5"; print "fieldout = 1"; next} {print}' \
	"$SRC/thermal_pulse.ofe" > "$WORK/thpu_vtk.ofe"
th_run thpu_vtk.ofe
vmax=$(awk '/^SCALARS phi_R_port1 / { f = 1; next } f && /^LOOKUP/ { next }
	f && (NF == 1) { if (($1 + 0) > m) m = $1 + 0; next } f { f = 0 }
	END { printf "%.9e", m }' "$WORK/ofe_field.vtk")
vlog=$(awk '/^  R = / { gsub(/\(V = /, ""); for (i = 1; i <= NF; i++) if ($i == "[V]),") print $(i-1); exit }' "$WORK/ofe.log")
compare "transient field : max phi == V = I R at t_end [V]" "$vmax" "$vlog" 1e-8
tvtk=$(awk '/^SCALARS T / { f = 1; next } f && /^LOOKUP/ { next }
	f && (NF == 1) { if (($1 + 0) > m) m = $1 + 0; next } f { f = 0 }
	END { printf "%.9e", m }' "$WORK/ofe_field.vtk")
compare "transient field : max T == T_max in the log [degC]" "$tvtk" "$(th_t)" 1e-8

# (14) 領域ごとの対流・輻射 (convection / radiation に直方体を付ける。面は
#      あとに書いた行ほど優先)
echo "[thermal] per-face convection / radiation : closed form, ordering, mirror symmetry"
#      (a) 下面だけ冷やす板 (data/sample/thermal_plate.ofe)。α = 0 なので温度は z だけの
#          2 次式で、1 次要素は節点で厳密 : T_max = T_a + qd/h + qd²/(2k) = 145.3125
cp "$SRC/thermal_plate.ofe" "$WORK/"
th_run thermal_plate.ofe
compare "plate cooled from the bottom only : T_max == the closed form (nodally exact) [degC]" \
	"$(th_t)" 145.3125 1e-10
th_energy "plate cooled from the bottom only"
th_nface "plate cooled from the bottom only (10 bottom faces)" 10
#      (b) 同じ板を逆の書き方で : 既定 h = 500、側面 2 枚と上面を h = 0 で上書き。
#          面ごとの係数が同じなら同じ演算になるので ofe.out はバイト一致する。
#          **「最初に当たった行」を取る誤りは、どちらか片方の書き方で必ず落ちる**
mkdir -p "$WORK/thpl_a" "$WORK/thpl_b"
cp "$SRC/thermal_plate.ofe" "$WORK/thpl_a/"
awk '/^convection = 0 30$/{print "convection = 500 30"
		print "convection = 0 30  0 0.01  0 0  0 1e-3"
		print "convection = 0 30  0 0.01  1e-3 1e-3  0 1e-3"
		print "convection = 0 30  0 0.01  0 1e-3  1e-3 1e-3"; next}
	/^convection = 500/{next} {print}' "$SRC/thermal_plate.ofe" > "$WORK/thpl_b/thermal_plate.ofe"
(cd "$WORK/thpl_a" && "$OFE" -n 2 thermal_plate.ofe > /dev/null 2>&1)
(cd "$WORK/thpl_b" && "$OFE" -n 2 thermal_plate.ofe > /dev/null 2>&1)
if [ -s "$WORK/thpl_a/ofe.out" ] && cmp -s "$WORK/thpl_a/ofe.out" "$WORK/thpl_b/ofe.out"; then
	echo "  the same faces written as 'default 0 + bottom 500' and 'default 500 + three zeros' : byte-identical -> OK"
else
	echo "  the two ways of writing the same faces differ -> NG" >&2; status=1
fi
#      (b2) 直方体の許容幅。zmesh = 0 1 1e-4 5 8e-4 の最上面は丸めで
#          0.00079999999999999993 になり、利用者の書く 8e-4 (0.00080000000000000004) と
#          1 ulp ずれる。上面を z = 8e-4 の直方体で断熱にしても、許容幅が無いと
#          上面が冷えたまま残る。厚さ d = 0.8mm の閉形式 T_max = 30 + 140.625 + 2.8125
awk '/^zmesh/{print "zmesh = 0 1 1e-4 5 8e-4"; next}
	/^geometry/{print "geometry = 2 1 0 0.01 0 1e-3 0 8e-4"; next}
	/^conductor = 0/{print "conductor = 0 1 0 0 0 1e-3 0 8e-4"; next}
	/^conductor = 1/{print "conductor = 1 1 0.01 0.01 0 1e-3 0 8e-4"; next}
	/^convection = 0 30$/{print "convection = 500 30"
		print "convection = 0 30  0 0.01  0 0  0 8e-4"
		print "convection = 0 30  0 0.01  1e-3 1e-3  0 8e-4"
		print "convection = 0 30  0 0.01  0 1e-3  8e-4 8e-4"; next}
	/^convection = 500/{next} {print}' "$SRC/thermal_plate.ofe" > "$WORK/thpl_eps.ofe"
th_run thpl_eps.ofe
compare "plate on a grid whose top plane is 1 ulp off the box : T_max == the closed form [degC]" \
	"$(th_t)" 173.4375 1e-10
th_nface "plate on a grid whose top plane is 1 ulp off the box (10 bottom faces)" 10
#      (b3) 直方体が棒の途中で切れる場合。下面の左半分 (x <= 5mm) だけ冷やすものと
#          右半分 (x >= 5mm) だけ冷やすものは x = L/2 の鏡映で合同 (電極は両端、
#          断熱) なので R・T_max が一致し、どちらも 5 面 (α = 4e-3 にして R も温度に
#          依らせる。半分しか冷やさないので 7.5 A では熱暴走する。3 A にする)。**面の係数を中心でなく
#          角の座標で引く誤り**は、境目 x = 5mm の面を片側にだけ入れて落ちる
#          (ここまでの直方体は棒の全長を覆うので、x の位置を見ていなかった)
for side in left right; do
	if [ "$side" = left ]; then box="0 5e-3"; else box="5e-3 0.01"; fi
	awk -v box="$box" '/^convection = 500/{print "convection = 500 30  " box "  0 1e-3  0 0"; next}
		/^tempco/{print "tempco = 2 4e-3 0"; next} /^thermal/{print "thermal = 3"; next} {print}' \
		"$SRC/thermal_plate.ofe" > "$WORK/thpl_$side.ofe"
	th_run "thpl_$side.ofe"
	eval "rr_$side=\$(th_r); tt_$side=\$(th_t)"
	th_nface "plate, bottom cooled on the $side half only" 5
done
compare "plate, left half vs right half cooled (mirror) : R [ohm]" "$rr_right" "$rr_left" 1e-9
compare "plate, left half vs right half cooled (mirror) : T_max [degC]" "$tt_right" "$tt_left" 1e-9
#      (c) 鏡映の恒等式 : 厚さ 1mm (z 2 セル) の棒を全面から冷やしたものと、その半分
#          (厚さ 0.5mm、1 セル、電流も半分) の上面 (鏡面) だけを直方体で h = 0 / ε = 0
#          にしたもの。離散問題が合同なので T_max が一致し、R は半分の棒が 2 倍になる。
#          対流と輻射の両方で見る (輻射は直方体の係数で放射率を引く別の経路)
for kind in convection radiation; do
	if [ "$kind" = convection ]; then bcl="convection = 200 30"; bcm="convection = 0 30  0 0.01  0 1e-3  0.5e-3 0.5e-3"
	else bcl="radiation = 0.8 10"; bcm="radiation = 0 10  0 0.01  0 1e-3  0.5e-3 0.5e-3"; fi
	awk -v bcl="$bcl" '/^zmesh/{print "zmesh = 0 2 1e-3"; next}
		/^geometry/{print "geometry = 2 1 0 0.01 0 1e-3 0 1e-3"; next}
		/^conductor = 0/{print "conductor = 0 1 0 0 0 1e-3 0 1e-3"; next}
		/^conductor = 1/{print "conductor = 1 1 0.01 0.01 0 1e-3 0 1e-3"; next}
		/^convection/{print bcl; next} /^thermal/{print "thermal = 12"; next} {print}' \
		"$SRC/thermal_conv.ofe" > "$WORK/thmir_full.ofe"
	awk -v bcl="$bcl" -v bcm="$bcm" '/^convection/{print bcl; print bcm; next} {print}' \
		"$SRC/thermal_conv.ofe" > "$WORK/thmir_half.ofe"
	th_run thmir_full.ofe
	rf=$(th_r); tf=$(th_t)
	th_nface "$kind, full bar (40 x 6 faces)" 240
	th_run thmir_half.ofe
	compare "$kind, mirror : R(half bar, half current) == 2 R(full bar) [ohm]" "$(th_r)" \
		"$(awk -v r="$rf" 'BEGIN { printf "%.12e", 2 * r }')" 1e-9
	compare "$kind, mirror : T_max(half bar) == T_max(full bar) [degC]" "$(th_t)" "$tf" 1e-9
	th_nface "$kind, half bar with the mirror face switched off (40 x 3 faces)" 120
done

echo "[thermal] tempcotable : a piecewise-linear resistivity in the coupling"
# (15) 抵抗率の温度係数の表 (tempcotable) は熱連成の σ(T) も通る。対流で冷やす一様な棒 (thermal_conv.ofe) は
#       温度が一様なので、釣り合い J² ρ0 f(T) A = hP (T - T_a) を二分法で解いた値と
#       機械精度で一致する。表は 4 点で、解 (約 197 degC) は 2 区間目の途中
awk '/^tempco/{print "tempcotable = 2 0 1 100 1.2 300 1.6 600 3"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/tts_conv.ofe"
th_run tts_conv.ofe
set -- $(awk 'function f(T) { if (T <= 0) return 1; if (T <= 100) return 1 + 0.2 * T / 100
		if (T <= 300) return 1.2 + 0.4 * (T - 100) / 200; if (T <= 600) return 1.6 + 1.4 * (T - 300) / 300; return 3 }
	BEGIN { lo = 30; hi = 2000
		for (it = 0; it < 300; it++) { T = (lo + hi) / 2; if (72 * f(T) - 0.6 * (T - 30) > 0) lo = T; else hi = T }
		printf "%.12e %.12e", 0.02 * f(T), T }')
compare "tempcotable in thermal (convection-cooled bar) : R == the equilibrium [ohm]" "$(th_r)" "$1" 1e-9
compare "tempcotable in thermal (convection-cooled bar) : T == the equilibrium [degC]" "$(th_t)" "$2" 1e-9
#       表の外だけを通る棒 (どの温度でも f = 2) は α = 0 で抵抗率 2ρ0 の棒と同じで、
#       放物線が節点で厳密 : R = 2e-2、T_max = 20 + J² (2ρ0) L² / (8k) = 160.625
awk '/^tempco/{print "tempcotable = 2 -100 1.5 -50 2"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/tts_flat.ofe"
th_run tts_flat.ofe
compare "tempcotable beyond its last point in thermal : R = 2 rho0 L / A [ohm]" "$(th_r)" 2e-2 1e-10
compare "tempcotable beyond its last point in thermal : T_max (parabola) [degC]" "$(th_t)" 160.625 1e-10


# (7) 弾くべき入力 (理由まで grep する。th_reject は mesh_reject の直後で定義してある)
awk '/^analysis/{print "analysis = C"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thx_c.ofe"
th_reject "thermal with analysis C" thx_c.ofe "analysis = R alone"
awk '/^conductor = 1/{print; print "conductor = 2 1 0.005 0.005 0 1e-3 0 1e-3"; next} {print}' \
    "$SRC/thermal_bar.ofe" > "$WORK/thx_2p.ofe"
th_reject "thermal with two ports" thx_2p.ofe "exactly one port"
awk '!/^heatsink/' "$SRC/thermal_bar.ofe" > "$WORK/thx_nosink.ofe"
th_reject "thermal without a heat sink" thx_nosink.ofe "at least one heatsink"
awk '!/^kthermal/' "$SRC/thermal_bar.ofe" > "$WORK/thx_nok.ofe"
th_reject "a conductor without kthermal" thx_nok.ofe "no thermal conductivity"
awk '/^thermal/{print "frequency = 1e3"} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thx_freq.ofe"
th_reject "thermal with frequency" thx_freq.ofe "DC coupling"
awk '/^heatsink = 1/{print "heatsink = 3 20"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/thx_badsink.ofe"
th_reject "heatsink on a conductor that does not exist" thx_badsink.ofe "does not exist"
#     高次の四面体でも解ける (閉形式は [thermal higher-order tet])。ここでは 2 次の箱の恒等式だけ
cp "$SRC/box_p2.msh" "$WORK/"
awk '/^material/{print "material = 1.0 1e6"; print "kthermal = 2 10"; next}
	/^analysis/{print "heatsink = 0 20"; print "thermal = 1"; print "analysis = R"; next}
	{print}' "$SRC/box_p2.ofe" > "$WORK/thx_p2.ofe"
th_run thx_p2.ofe
th_energy "thermal on a second-order tetrahedral mesh"
#     h = 0 の対流は熱の逃げ道にならない (ヒートシンクも無ければ定常解が無い)
awk '/^convection/{print "convection = 0 30"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thx_h0.ofe"
th_reject "convection with h = 0 and no heat sink" thx_h0.ofe "at least one heatsink"
awk '/^convection/{print "convection = -200 30"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thx_hneg.ofe"
th_reject "convection with h < 0" thx_hneg.ofe "invalid convection data"
awk '/^convection/{print "convection = 200"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thx_h1.ofe"
th_reject "convection without the ambient temperature" thx_h1.ofe "invalid convection data"
awk '/^convection/{print "radiation = 0 10"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thx_e0.ofe"
th_reject "radiation with emissivity 0 and no heat sink" thx_e0.ofe "at least one heatsink"
awk '/^radiation/{print "radiation = 1.2 10"; next} {print}' "$SRC/thermal_rad.ofe" > "$WORK/thx_e12.ofe"
th_reject "radiation with emissivity > 1" thx_e12.ofe "invalid radiation data"
awk '/^radiation/{print "radiation = 0.5 -300"; next} {print}' "$SRC/thermal_rad.ofe" > "$WORK/thx_tk.ofe"
th_reject "radiation to a wall below absolute zero" thx_tk.ofe "invalid radiation data"
awk '!/^thermal/' "$SRC/thermal_transient.ofe" > "$WORK/thx_trnoth.ofe"
th_reject "transient without thermal" thx_trnoth.ofe "transient needs thermal"
awk '/^transient/{print "transient = 2 200 0.4"; next} {print}' "$SRC/thermal_transient.ofe" > "$WORK/thx_th04.ofe"
th_reject "transient with theta < 0.5 (conditionally stable)" thx_th04.ofe "invalid transient data"
awk '/^transient/{print "transient = 2 0"; next} {print}' "$SRC/thermal_transient.ofe" > "$WORK/thx_ns0.ofe"
th_reject "transient with no time step" thx_ns0.ofe "invalid transient data"
awk '!/^heatcap/' "$SRC/thermal_transient.ofe" > "$WORK/thx_noc.ofe"
th_reject "transient with a material without heatcap" thx_noc.ofe "no heat capacity"
awk '!/^transient/' "$SRC/thermal_pulse.ofe" > "$WORK/thx_wnotr.ofe"
th_reject "waveform without transient" thx_wnotr.ofe "waveform needs transient"
awk '/^waveform/{print "waveform = 0 1 2 1 1 0"; next} {print}' "$SRC/thermal_pulse.ofe" > "$WORK/thx_wdec.ofe"
th_reject "waveform with decreasing times" thx_wdec.ofe "invalid waveform data"
awk '/^waveform/{print "waveform = 0 1 2"; next} {print}' "$SRC/thermal_pulse.ofe" > "$WORK/thx_wodd.ofe"
th_reject "waveform with an odd number of values" thx_wodd.ofe "invalid waveform data"
awk '/^convection = 500/{print "convection = 500 30  0 0.01  0 1e-3  -1 -1"; next} {print}' \
	"$SRC/thermal_plate.ofe" > "$WORK/thx_box0.ofe"
#     (解く段で見つかるので理由はログに出る)
mesh_reject "a convection box that contains no exposed face" thx_box0.ofe
if ! grep -q "contains no exposed face" "$WORK/ofe.log"; then
	echo "  *** it was rejected for a different reason than the empty box" >&2
	status=1
fi
awk '/^convection = 500/{print "convection = 500 30  0.01 0  0 1e-3  0 0"; next} {print}' \
	"$SRC/thermal_plate.ofe" > "$WORK/thx_boxinv.ofe"
th_reject "a convection box with x1 > x2" thx_boxinv.ofe "invalid convection data"
awk '/^convection = 500/{print "convection = 500 30  0 0.01  0 1e-3"; next} {print}' \
	"$SRC/thermal_plate.ofe" > "$WORK/thx_box4.ofe"
th_reject "a convection box with four coordinates" thx_box4.ofe "invalid convection data"
awk '/^radiation/{print "radiation = 1.5 10  0 0.01  0 1e-3  0 0"; next} {print}' \
	"$SRC/thermal_rad.ofe" > "$WORK/thx_radbox.ofe"
th_reject "a radiation box with emissivity > 1" thx_radbox.ofe "invalid radiation data"

# ---- 電気-熱連成の非構造格子 (1 次四面体) ----
#
# data/sample/thermal_tet.ofe : thermal_bar.ofe と同じ棒 (10mm x 1mm x 1mm) を四面体で
# 切ったもの (thermal_tet20/40.msh、mkmesh.py bar)。構造格子の閉形式 (th_exact /
# th_fin / th_radfin / th_adia / th_four) がそのまま使える。熱の反復は格子に依らず、
# 四面体で分かれるのは剛性・発熱 (σ|∇φ|² V/4)・質量 (ρc V (1+δ)/20)・要素の温度
# (4 節点の平均)・露出面 (三角形) だけ。
#
# **断面の温度の一様性に注意。** 構造格子の断面 1 x 1 セルは節点が 4 隅だけなので
# 対称性から断面で温度が一様になり、1 次元の閉形式 (フィン近似) が離散解の極限に
# なる。四面体の格子 (y 1 x z 2 分割) は側面の中央に節点があるので、側面から
# 冷やすと断面の温度勾配 (Bi = hw/k) を本当に解く。h = 200 (Bi = 0.02) では
# T_max が 1 次元の式から +0.18% ずれて細分しても縮まない (実測) — 誤差ではなく
# 3 次元の物理なので、側面から冷やす閉形式は Bi の小さい h = 20 で比べる
echo "[thermal_tet] electro-thermal coupling on linear tetrahedra"
cp "$SRC/thermal_tet.ofe" "$SRC/thermal_tet20.msh" "$SRC/thermal_tet40.msh" \
	"$SRC/bar_tet.msh" "$SRC/bar_air.msh" "$WORK/"
tt_mesh() {	# tt_mesh <nx> <入力> <出力> : 格子を thermal_tet<nx>.msh に差し替える
	awk -v nx="$1" '/^mesh/{print "mesh = thermal_tet" nx ".msh"; next} {print}' "$WORK/$2" > "$WORK/$3"
}
tt_order() {	# tt_order <ラベル> <20 分割の値> <40 分割の値> <閉形式> [<基準を引く量>]
	res=$(awk -v a="$2" -v b="$3" -v e="$4" -v z="${5:-0}" 'BEGIN {
		e1 = (a - e) / (e - z); if (e1 < 0) e1 = -e1
		e2 = (b - e) / (e - z); if (e2 < 0) e2 = -e2
		q = (e2 > 0) ? e1 / e2 : 0
		printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.2)) ? "OK" : "NG", e1, e2, q }')
	echo "  $1 (20 -> 40 cells) : $res"
	case "$res" in NG*) status=1 ;; esac
}
# (1) 両端ヒートシンク (I = 7.5 A, mL = 1.5) : 閉形式・恒等式・誤差の次数。
#     許容 0.1% : h² の離散化誤差 (40 分割で R -0.020% / T_max -0.032%、実測)
th_run thermal_tet.ofe
set -- $(th_exact 7.5 4e-3)
compare "tet : R(I = 7.5 A, mL = 1.5) [ohm]" "$(th_r)" "$1" 0.001
compare "tet : T_max(I = 7.5 A) [degC]" "$(th_t)" "$2" 0.001
th_energy "tet : thermal_tet"
r40=$(th_r); rex=$1
tt_mesh 20 thermal_tet.ofe tt20.ofe
th_run tt20.ofe
tt_order "tet : second-order convergence of R" "$(th_r)" "$r40" "$rex"
#     場の出力の温度の最大 = ログの T_max
awk '/^thermal/{print; print "fieldout = 1"; next} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tt_fo.ofe"
th_run tt_fo.ofe
tvtk=$(awk '/^SCALARS T / { f = 1; next } f && /^LOOKUP/ { next }
	f && (NF == 1) { if (($1 + 0) > m) m = $1 + 0; next } f { f = 0 }
	END { printf "%.9e", m }' "$WORK/ofe_field.vtk")
compare "tet : max of the T field == T_max in the log [degC]" "$tvtk" "$(th_t)" 1e-8
# (2) α = 0 : R は熱連成なしの値に厳密に一致し、この格子では T_max も放物線の頂点に
#     全桁一致する (x の各断面に節点が並ぶので、一様な発熱の節点荷重が断面ごとに揃う)
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tt_a0.ofe"
th_run tt_a0.ofe
set -- $(th_exact 7.5 0)
compare "tet : R(alpha = 0) == the uncoupled value [ohm]" "$(th_r)" "$1" 1e-10
compare "tet : T_max(alpha = 0) == parabola, nodally exact [degC]" "$(th_t)" "$2" 1e-10
# (3) ヒートシンク + 側面の対流 (フィン、h = 20 で Bi = 0.002)。面の数は
#     y 側面 2 x 40 x 2 + z 側面 2 x 40 x 1 の四角形 = 240 枚 x 三角形 2 = 480
#     (電極の面は除く)。ヒートシンクと対流の両方があるので、対流の右辺を
#     熱の収支に入れ忘れるとエネルギーの恒等式が落ちる
awk '/^thermal/{print "convection = 20 30"} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tt_fin.ofe"
th_run tt_fin.ofe
set -- $(th_fin 7.5 20)
compare "tet : R(fin, h = 20) [ohm]" "$(th_r)" "$1" 0.001
compare "tet : T_max(fin, h = 20) [degC]" "$(th_t)" "$2" 0.001
th_energy "tet : fin, h = 20"
th_nface "tet : fin (sides only, not the electrode faces)" 480
r40=$(th_r); rex=$1
tt_mesh 20 tt_fin.ofe tt_fin20.ofe
th_run tt_fin20.ofe
tt_order "tet : second-order convergence, fin h = 20" "$(th_r)" "$r40" "$rex"
#     h = 200 は 3 次元の効果で 1 次元の式と比べられない (上の注意) ので恒等式だけ
awk '/^thermal/{print "convection = 200 30"} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tt_fin200.ofe"
th_run tt_fin200.ofe
th_energy "tet : fin, h = 200"
#     直方体で y = 0 の側面だけに対流 : 40 x 2 x 2 = 160 枚。面の中心でなく頂点で
#     判定すると z 側面の三角形が混ざる
awk '/^thermal/{print "convection = 200 30  0 0.01  0 0  0 1e-3"} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/tt_box.ofe"
th_run tt_box.ofe
th_energy "tet : convection on the y = 0 face only"
th_nface "tet : convection box on y = 0" 160
# (4) ヒートシンク + 輻射 (thermal_rad.ofe と同じ k = 1, ε = 1, I = 2.5 A)。
#     k = 1 なので断面の勾配が T_max に +0.09% 出る (R には -0.008%、実測)。
#     α = 0 では Newton の 2 次収束で 4 回 (実測)。線形化の誤りは同じ不動点へ
#     遅く収束するだけなので回数を assert する
awk '/^kthermal/{print "kthermal = 2 1"; next} /^thermal/{print "radiation = 1 10"; print "thermal = 2.5"; next} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/tt_rad.ofe"
th_run tt_rad.ofe
set -- $(th_radfin)
compare "tet : R(heat sinks + radiation) [ohm]" "$(th_r)" "$1" 0.001
compare "tet : T_max(heat sinks + radiation) [degC]" "$(th_t)" "$2" 0.002
th_energy "tet : heat sinks + radiation"
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$WORK/tt_rad.ofe" > "$WORK/tt_rad0.ofe"
th_run tt_rad0.ofe
nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
if [ -n "$nit" ] && [ "$nit" -le 5 ]; then
	echo "  tet : Newton on radiation (alpha = 0) : converged in $nit iterations (<= 5) -> OK"
else
	echo "  tet : Newton on radiation (alpha = 0) : ${nit:-?} iterations (> 5) -> NG" >&2
	status=1
fi
# (5) 過渡解析。断熱の棒は発熱 σ|∇φ|² V/4 と質量の行和 ρc V/4 が同じ節点の重みなので
#     温度が一様のまま進み、θ 法の漸化式に機械精度で一致する (四面体でも厳密)。
#     質量の (1 + δ) の重みを取り違えると行和が崩れてここで落ちる
for th in 1 0.5; do
	awk -v th="$th" '/^heatsink/{next}
		/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 10 100 " th} {print}' \
		"$SRC/thermal_tet.ofe" > "$WORK/tt_ad.ofe"
	th_run tt_ad.ofe
	set -- $(th_adia 100 "$th")
	compare "tet : adiabatic bar, theta = $th : R == the discrete recurrence [ohm]" "$(th_r)" "$1" 1e-9
	compare "tet : adiabatic bar, theta = $th : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
	th_balance "tet : adiabatic bar, theta = $th"
done
#     ヒートシンクの棒 (thermal_transient.ofe と同じ) : Fourier 級数解と空間の次数。
#     許容 0.1% : 40 分割で +0.040% (実測)
awk '/^tempco/{print "tempco = 2 0 0"; next} /^temperature/{print "temperature = 20"; next}
	/^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 2 200 0.5"; next} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/tt_tr.ofe"
th_run tt_tr.ofe
tf=$(th_four); t40=$(th_t)
compare "tet : heat-sink bar, transient : T_max - 20 vs Fourier series [K]" \
	"$(awk -v t="$t40" 'BEGIN { printf "%.12e", t - 20 }')" "$(awk -v t="$tf" 'BEGIN { printf "%.12e", t - 20 }')" 0.001
th_balance "tet : heat-sink bar, transient"
tt_mesh 20 tt_tr.ofe tt_tr20.ofe
th_run tt_tr20.ofe
tt_order "tet : second-order convergence in space, transient" "$(th_t)" "$t40" "$tf" 20
#     CN でヒートシンク + 対流 + 輻射 : 4 経路の収支 ((1-θ) 側の項は CN でしか見えない)
awk '/^thermal/{print "convection = 100 30"; print "radiation = 0.9 10"; print "heatcap = 2 3.4e6"; print "transient = 1 50 0.5"} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/tt_trall.ofe"
th_run tt_trall.ofe
th_balance "tet : transient (CN, sinks + convection + radiation)"
# (6) 熱を通さない領域 (空気、k = 0) : bar_air.msh は bar_tet.msh と同じ導体の格子に
#     空気層を載せたもの。導体と空気の界面は露出面になるので、空気の無い棒と
#     同じ答え・同じ露出面の数 (y 側面 2 x 24 x 24 + z 側面 2 x 24 x 2 の四角形 x 2
#     = 2496) にならなければならない (節点番号が違うので許容は反復の打ち切りの分)
awk '/^mesh/{print "mesh = bar_tet.msh"; next} /^heatsink = 1/{next}
	/^thermal/{print "convection = 2000 30"; print "thermal = 5"; next} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/tt_bar.ofe"
th_run tt_bar.ofe
rb=$(th_r); tb=$(th_t)
th_nface "tet : bar without air" 2496
awk '/^region/{print; print "region = 2 0"; next} /^mesh/{print "mesh = bar_air.msh"; next} {print}' \
	"$WORK/tt_bar.ofe" > "$WORK/tt_air.ofe"
th_run tt_air.ofe
compare "tet : bar + air (k = 0) == bar alone : R [ohm]" "$(th_r)" "$rb" 1e-9
compare "tet : bar + air (k = 0) == bar alone : T_max [degC]" "$(th_t)" "$tb" 1e-9
th_nface "tet : bar + air, the conductor-air interface is exposed" 2496
th_energy "tet : bar + air"

# ---- 4 次要素 (gmsh の tet35 = 型 30 / tri15 = 型 23) ----
#
# 局所節点の並びは gmsh 4.15.2 の出力を重心座標で分類した実測の表 (unstruct.c の TET4_A /
# TRI4_A)。形状関数は 3 次と同じ多重指数の Lagrange の式、積分は Duffy + 5 点。
#   (a) 箱 (box_p4.msh) の平行平板 : C が閉形式に全桁 (φ が 1 次)。2.2 / 4.1 / バイナリで一致
#   (b) analysis = P : 4 次の φ の恒等式 (g) が機械精度。**4 次特有の基底を検査できるのは
#       これだけ** (1〜3 次の場は 3 次の基底でも厳密に表せる)
#   (c) 曲がった同軸 (coax_p4.msh、h = 0.4mm) : 円の等間隔補間の幾何誤差は 4 次で h⁶
#       (偶数次の超収束。3 次・2 次は h⁴) なので、**同じ h の 3 次より有意に良い**ことを
#       assert してよい (3 次と 2 次の間ではしてはいけない。[order-3 tet] の注意)。
#       実測 C' : 3 次 3.2e-4 -> 4 次 8.5e-6 (38 倍)、体積 : 6.5e-5 -> 9.5e-7 (68 倍)。
#       h = 0.4 -> 0.2mm の比は C' 61、体積 66 (h⁶ = 64。0.2mm の格子は 1.3MB なので置かない)
#   (d) 断面 2 次元 (plate2d_p4.msh、plate2d_p3.geo を -order 4) : 10 MHz の表皮効果で
#       R -1.3e-8 / L +1.3e-9 (同じ頂点の 3 次は +6.7e-8 / +1.8e-7)。L で 10 倍を assert
#       (R は csv の 9 桁の丸めに届くので比を取らない)
echo "[order-4] 35-node tetrahedra / 15-node triangles (gmsh tet35 / tri15)"
for m in box_p4 box_p4_41 box_p4_bin_22 box_p4_bin_41 coax_p4 coax_p3 plate2d_p4 plate2d_p3; do cp "$SRC/$m.msh" "$WORK/"; done
sed 's/^mesh = .*/mesh = box_p4.msh/' "$SRC/box_p3.ofe" > "$WORK/box_p4.ofe"
(cd "$WORK" && "$OFE" -n 2 box_p4.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "C (tet35 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
grep -v '^title' "$WORK/rlc.csv" > "$WORK/p4_22.csv"
for f in box_p4_41 box_p4_bin_22 box_p4_bin_41; do
	sed "s/^mesh = .*/mesh = $f.msh/" "$WORK/box_p4.ofe" > "$WORK/p4f.ofe"
	(cd "$WORK" && "$OFE" -n 2 p4f.ofe > /dev/null && "$OFE_POST" > /dev/null)
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/p4f.csv"
	if cmp -s "$WORK/p4_22.csv" "$WORK/p4f.csv"; then echo "  35-node tetrahedra, $f == ASCII 2.2 -> OK"
	else echo "  35-node tetrahedra, $f differs from ASCII 2.2 -> NG" >&2; status=1; fi
done
if ! head -c 24 "$WORK/box_p4_bin_22.msh" | tr '\n' ' ' | grep -qa 'MeshFormat [0-9.]* 1 8'; then
	echo "  box_p4_bin_22.msh is not a binary Gmsh file -> NG" >&2; status=1
fi
run_case nodal_test_p4
if grep -q "(g) quartic" "$WORK/ofe.log" && grep -q "result : passed" "$WORK/ofe.log"; then
	echo "  P4 self test (quartic field identity, machine precision) : $(awk '/\(g\) quartic/ { print $NF; exit }' "$WORK/ofe.log") -> OK"
else
	echo "  P4 self test : the quartic-field identity was not run or failed -> NG" >&2
	status=1
fi
# (c) 同軸 : 4 次と 3 次 (同じ h = 0.4mm) の C' と体積
p4c() {	# p4c <格子> -> C' と積分した体積
	sed "s/^mesh = .*/mesh = $1.msh/" "$SRC/coax_p3.ofe" > "$WORK/p4c.ofe"
	(cd "$WORK" && "$OFE" -n 2 p4c.ofe > /dev/null && "$OFE_POST" > /dev/null)
	cc=$(value_of C)
	sed -e "s/^mesh = .*/mesh = $1.msh/" -e 's/^analysis = .*/analysis = P/' -e '/^tline/d' \
		"$SRC/coax_p3.ofe" > "$WORK/p4v.ofe"
	(cd "$WORK" && "$OFE" -n 2 p4v.ofe > /dev/null 2>&1)
	echo "$cc $(awk '/integrated volume/ { print $4; exit }' "$WORK/ofe.log")"
}
set -- $(p4c coax_p4); c4=$1; v4=$2
set -- $(p4c coax_p3); c3=$1; v3=$2
compare "C (tet35 coax, h = 0.4 mm) [F/m]" "$c4" 1.063417e-10 0.0001
res=$(awk -v a="$c3" -v b="$c4" -v va="$v3" -v vb="$v4" 'BEGIN { ce = 2 * atan2(0, -1) * 8.8541878128e-12 * 2.1 / log(3)
	ve = atan2(0, -1) * (1.5e-3 ^ 2 - 0.5e-3 ^ 2) * 0.1e-3
	e3 = (a - ce) / ce; if (e3 < 0) e3 = -e3
	e4 = (b - ce) / ce; if (e4 < 0) e4 = -e4
	w3 = (va - ve) / ve; if (w3 < 0) w3 = -w3
	w4 = (vb - ve) / ve; if (w4 < 0) w4 = -w4
	ok = (e3 > 10 * e4) && (w3 > 10 * w4)
	printf "%s (C : P3 %.2e vs P4 %.2e, volume : P3 %.2e vs P4 %.2e)", ok ? "OK" : "NG", e3, e4, w3, w4 }')
echo "  curved coax, order 4 (h^6 geometry) beats order 3 (h^4) at the same h : $res"
case "$res" in NG*) status=1 ;; esac
# (d) 断面 2 次元
set -- $(awk 'BEGIN { pi = atan2(0, -1); mu = 4e-7 * pi; s = 5.8e7; W = 1e-3; t = 0.05e-3; d = 0.2e-3
	om = 2 * pi * 1e7; de = sqrt(2 / (om * mu * s)); a = t / de
	S = (exp(2 * a) - exp(-2 * a)) / 2; C = (exp(2 * a) + exp(-2 * a)) / 2
	k = 1 / (de * s * W * (C - cos(2 * a)))
	printf "%.12e %.12e", 2 * k * (S + sin(2 * a)), (2 * k * (S - sin(2 * a)) + om * mu * d / W) / om }')
rex=$1; lex=$2
for o in 4 3; do
	sed -e "s/plate2d.msh/plate2d_p$o.msh/" -e "s/^frequency = .*/frequency = 1e7/" "$SRC/plate2d_ac.ofe" > "$WORK/p4ac.ofe"
	(cd "$WORK" && "$OFE" -n 2 p4ac.ofe > /dev/null && "$OFE_POST" > /dev/null)
	eval "r$o=\$(value_of Rf); l$o=\$(value_of Lf)"
done
compare "R(f = 10 MHz, 2-D P4) vs coth closed form [ohm/m]" "$r4" "$rex" 1e-7
compare "L(f = 10 MHz, 2-D P4) vs coth closed form [H/m]" "$l4" "$lex" 1e-7
res=$(awk -v a="$l3" -v b="$l4" -v l="$lex" 'BEGIN {
	f3 = (a - l) / l; if (f3 < 0) f3 = -f3
	f4 = (b - l) / l; if (f4 < 0) f4 = -f4
	printf "%s (L : P3 %.2e vs P4 %.2e)", (f3 > 10 * f4) ? "OK" : "NG", f3, f4 }')
echo "  2-D, order 4 beats order 3 on the same vertices (10 MHz) : $res"
case "$res" in NG*) status=1 ;; esac
sed "s/^mesh = .*/mesh = plate2d_p4.msh/" "$SRC/plate2d_dc.ofe" > "$WORK/p4dc.ofe"
(cd "$WORK" && "$OFE" -n 2 p4dc.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "Ldc (2-D P4) [H/m]" "$(value_of Ldc)" 2.932153e-07 1e-5
# (e) 弾くべき入力 : 4 次の四面体の面に 3 次の三角形 (型 23 を型 21 の 10 節点に落とす)
awk 'BEGIN { e = 0 } /^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 } e && ($2 == 23) { s = $1 " 21"; for (i = 3; i <= 3 + $3 + 10; i++) s = s " " $i; print s; next } { print }' "$WORK/box_p4.msh" > "$WORK/box_p4_tri10.msh"
sed 's/^mesh = .*/mesh = box_p4_tri10.msh/' "$WORK/box_p4.ofe" > "$WORK/p4x_tri.ofe"
th_reject "35-node tetrahedra with 10-node electrode triangles" p4x_tri.ofe "triangles are supported only as the faces of 20-node"
#   analysis E (辺要素の自己検証) は [A order 3+] の (h) で通す

# ---- 5 次要素 (gmsh の tet56 = 型 31 / tri21 = 型 25) ----
#
# 並びは gmsh 4.15.2 の出力を重心座標で分類した実測の表 (unstruct.c の TET5_A / TRI5_A。同じ分類で TET4_A /
# TRI4_A が全項一致)。積分は Duffy + 6 点 (216 点)、自己検証の右辺は 7 点。格子は gmsh_geo_order.py。
#   (a) 箱の平行平板 : C が閉形式に全桁。2.2 / 4.1 / バイナリ 4.1 で rlc.csv が一致
#   (b) analysis = P : 5 次の φ の恒等式 (h) と重心の勾配が機械精度 (**5 次特有の基底を見るのはこれだけ**)
#   (c) 曲がった同軸 (h = 0.4mm) : C' 2e-5・体積 5e-6 以内 (実測 −6.7e-6 / +1.9e-6)。奇数次の幾何誤差は 1 つ下の
#       偶数次と同じ h⁶ なので、**4 次に勝つことは assert しない** (実測 4 次 +8.5e-6 / −9.5e-7、偽陽性になる)
#   (d) 断面 2 次元の 10 MHz の表皮効果 : R が閉形式に 2e-9 以内 (実測 −2.9e-10)、同じ頂点の 4 次 (−1.3e-8) より 5 倍以上よい
#   (e) 5 次の四面体の面に 4 次の三角形、E は弾く。面の多重指数を入れ替えると写像が裏返って setup で落ちる (実測)
echo "[order-5] 56-node tetrahedra / 21-node triangles (gmsh tet56 / tri21)"
for m in box_p5 box_p5_41 box_p5_bin_41 coax_p5 plate2d_p5; do cp "$SRC/$m.msh" "$WORK/"; done
sed 's/^mesh = .*/mesh = box_p5.msh/' "$SRC/box_p3.ofe" > "$WORK/box_p5.ofe"
(cd "$WORK" && "$OFE" -n 2 box_p5.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "C (tet56 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
grep -v '^title' "$WORK/rlc.csv" > "$WORK/p5_22.csv"
for f in box_p5_41 box_p5_bin_41; do
	sed "s/^mesh = .*/mesh = $f.msh/" "$WORK/box_p5.ofe" > "$WORK/p5f.ofe"
	(cd "$WORK" && "$OFE" -n 2 p5f.ofe > /dev/null && "$OFE_POST" > /dev/null)
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/p5f.csv"
	if cmp -s "$WORK/p5_22.csv" "$WORK/p5f.csv"; then echo "  56-node tetrahedra, $f == ASCII 2.2 -> OK"
	else echo "  56-node tetrahedra, $f differs from ASCII 2.2 -> NG" >&2; status=1; fi
done
run_case nodal_test_p5
if grep -q "(h) quintic" "$WORK/ofe.log" && grep -q "centroid gradient (quintic" "$WORK/ofe.log" && grep -q "result : passed" "$WORK/ofe.log"; then
	echo "  P5 self test (quintic field identity, machine precision) : $(awk '/\(h\) quintic/ { print $NF; exit }' "$WORK/ofe.log") -> OK"
else
	echo "  P5 self test : the quintic-field identity was not run or failed -> NG" >&2
	status=1
fi
set -- $(p4c coax_p5)
res=$(awk -v c="$1" -v v="$2" 'BEGIN { ce = 2 * atan2(0, -1) * 8.8541878128e-12 * 2.1 / log(3)
	ve = atan2(0, -1) * (1.5e-3 ^ 2 - 0.5e-3 ^ 2) * 0.1e-3
	e = (c - ce) / ce; w = (v - ve) / ve; ae = (e < 0) ? -e : e; aw = (w < 0) ? -w : w
	printf "%s (C %+.2e, volume %+.2e)", ((ae <= 2e-5) && (aw <= 5e-6)) ? "OK" : "NG", e, w }')
echo "  curved coax, order 5 (h = 0.4 mm) : C' within 2e-5 and the isoparametric volume within 5e-6 : $res"
case "$res" in NG*) status=1 ;; esac
sed -e "s/plate2d.msh/plate2d_p5.msh/" -e "s/^frequency = .*/frequency = 1e7/" "$SRC/plate2d_ac.ofe" > "$WORK/p5ac.ofe"
(cd "$WORK" && "$OFE" -n 2 p5ac.ofe > /dev/null && "$OFE_POST" > /dev/null)
r5=$(value_of Rf)
compare "L(f = 10 MHz, 2-D P5) vs coth closed form [H/m]" "$(value_of Lf)" "$lex" 1e-7
res=$(awk -v a="$r4" -v b="$r5" -v r="$rex" 'BEGIN {
	f4 = (a - r) / r; if (f4 < 0) f4 = -f4
	f5 = (b - r) / r; if (f5 < 0) f5 = -f5
	printf "%s (R : P4 %.2e vs P5 %.2e)", ((f5 <= 2e-9) && (f4 > 5 * f5)) ? "OK" : "NG", f4, f5 }')
echo "  2-D, order 5 : R(10 MHz) within 2e-9 of the closed form and 5x better than order 4 : $res"
case "$res" in NG*) status=1 ;; esac
sed "s/^mesh = .*/mesh = plate2d_p5.msh/" "$SRC/plate2d_dc.ofe" > "$WORK/p5dc.ofe"
(cd "$WORK" && "$OFE" -n 2 p5dc.ofe > /dev/null && "$OFE_POST" > /dev/null)
compare "Ldc (2-D P5) [H/m]" "$(value_of Ldc)" 2.932153e-07 1e-5
awk 'BEGIN { e = 0 } /^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 } e && ($2 == 25) { s = $1 " 23"; for (i = 3; i <= 3 + $3 + 15; i++) s = s " " $i; print s; next } { print }' "$WORK/box_p5.msh" > "$WORK/box_p5_tri15.msh"
sed 's/^mesh = .*/mesh = box_p5_tri15.msh/' "$WORK/box_p5.ofe" > "$WORK/p5x_tri.ofe"
mesh_reject "56-node tetrahedra with 15-node electrode triangles" p5x_tri.ofe
#   analysis E (辺要素の自己検証) は [A order 3+] の (h) で通す

# ---- 6 次 / 7 次要素 (gmsh の tet84 = 型 71 / tet120 = 型 72 / tri28 = 型 42 / tri36 = 型 43) ----
#
# 並びは表でなく gmsh の並びの**再帰の規則** (unstruct.c の tet_rule / tri_rule : 頂点、辺、面に次数 p−3 の三角形、
# 内部に次数 p−4 の四面体)。規則は gmsh 4.15.2 の出力 (立方体の 1140 要素 / 540 面) を重心座標で分類したものと
# 2〜7 次の全項で一致し (gmsh_ho_order.py)、起動時に 3〜5 次の実測の表と全項一致することを確かめる。積分は
# Duffy + p+1 点 (8 点以上の Gauss-Legendre は Newton で根を求める。以前は表に無い点数を黙って 5 点に落としていた)。
#   (a) 小さな箱 (box_ho.geo、24 要素) の平行平板 : C が閉形式に全桁、バイナリ 2.2 (6 次) / 4.1 (7 次) で rlc.csv が一致
#   (b) analysis = P : 6 次 (i) / 7 次 (j) の φ の恒等式と重心の勾配 (**その次数特有の基底を見るのはこれだけ**)
#   (c) 曲がった同軸 (6 次、h = 0.8mm) : 幾何誤差が h⁸ なので、**倍の要素の大きさで 4 次 (h = 0.4mm) に勝つ**
#       (実測 C' −2.4e-6 / 体積 +4.7e-7 に対し 4 次 +8.5e-6 / −9.5e-7)
#   (d) 断面 2 次元の 400 MHz の表皮効果 (10 MHz では 5 次が rlc.csv の桁 (3e-10) に届いていて差が見えない) :
#       R の誤差が 4 次 8.0e-4、5 次 5.4e-5、6 次 8.2e-7、7 次 5.0e-8 (実測)。6 次は 5 次の 10 倍、7 次は 6 次の 5 倍よい
#   (e) 6 次の四面体の面に 5 次の三角形、E は弾く
echo "[order-6/7] 84 / 120-node tetrahedra, 28 / 36-node triangles (gmsh tet84 / tet120 / tri28 / tri36)"
for m in box_p6 box_p6_bin_22 box_p7 box_p7_bin_41 coax_p6 plate2d_p6 plate2d_p7; do cp "$SRC/$m.msh" "$WORK/"; done
for f in box_p6:box_p6_bin_22 box_p7:box_p7_bin_41; do
	a=${f%%:*}; b=${f#*:}
	sed "s/^mesh = .*/mesh = $a.msh/" "$SRC/box_p3.ofe" > "$WORK/$a.ofe"
	(cd "$WORK" && "$OFE" -n 2 "$a.ofe" > /dev/null && "$OFE_POST" > /dev/null)
	compare "C ($a box, 24 elements) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/p67a.csv"
	sed "s/^mesh = .*/mesh = $b.msh/" "$WORK/$a.ofe" > "$WORK/p67f.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 p67f.ofe > /dev/null && "$OFE_POST" > /dev/null)
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/p67f.csv" 2> /dev/null
	if [ -s "$WORK/p67f.csv" ] && cmp -s "$WORK/p67a.csv" "$WORK/p67f.csv"; then echo "  $b == ASCII 2.2 -> OK"
	else echo "  $b differs from ASCII 2.2 (or did not run) -> NG" >&2; status=1; fi
done
for p in 6:i:sextic 7:j:septic; do
	o=${p%%:*}; r=${p#*:}; c=${r%%:*}; w=${r#*:}
	run_case "nodal_test_p$o"
	if grep -q "($c) $w" "$WORK/ofe.log" && grep -q "centroid gradient ($w" "$WORK/ofe.log" && grep -q "result : passed" "$WORK/ofe.log"; then
		echo "  P$o self test ($w field identity, machine precision) : $(awk -v c="($c)" '$1 == c { print $NF; exit }' "$WORK/ofe.log") -> OK"
	else
		echo "  P$o self test : the $w-field identity was not run or failed -> NG" >&2
		status=1
	fi
done
set -- $(p4c coax_p6)
res=$(awk -v c="$1" -v v="$2" -v c4="$c4" -v v4="$v4" 'function ab(x) { return (x < 0) ? -x : x }
	BEGIN { ce = 2 * atan2(0, -1) * 8.8541878128e-12 * 2.1 / log(3); ve = atan2(0, -1) * (1.5e-3 ^ 2 - 0.5e-3 ^ 2) * 0.1e-3
	e = (c - ce) / ce; w = (v - ve) / ve; e4 = (c4 - ce) / ce; w4 = (v4 - ve) / ve
	ok = (c != "") && (ab(e) <= 1e-5) && (ab(w) <= 2e-6) && (ab(e) < ab(e4)) && (ab(w) < ab(w4))
	printf "%s (P6 h = 0.8mm : C %+.2e, volume %+.2e; P4 h = 0.4mm : C %+.2e, volume %+.2e)", ok ? "OK" : "NG", e, w, e4, w4 }')
echo "  curved coax, order 6 at twice the element size beats order 4 (geometry error h^8) : $res"
case "$res" in NG*) status=1 ;; esac
set -- $(awk 'BEGIN { pi = atan2(0, -1); mu = 4e-7 * pi; s = 5.8e7; W = 1e-3; t = 0.05e-3; d = 0.2e-3
	om = 2 * pi * 4e8; de = sqrt(2 / (om * mu * s)); a = t / de
	S = (exp(2 * a) - exp(-2 * a)) / 2; C = (exp(2 * a) + exp(-2 * a)) / 2
	k = 1 / (de * s * W * (C - cos(2 * a)))
	printf "%.12e", 2 * k * (S + sin(2 * a)) }')
r400=$1
for o in 5 6 7; do
	sed -e "s/plate2d.msh/plate2d_p$o.msh/" -e "s/^frequency = .*/frequency = 4e8/" "$SRC/plate2d_ac.ofe" > "$WORK/p67ac.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 p67ac.ofe > /dev/null && "$OFE_POST" > /dev/null)
	e=$(awk -v a="$(value_of Rf)" -v r="$r400" 'BEGIN { if (a == "") { print "nan"; exit } d = (a - r) / r; if (d < 0) d = -d; printf "%.3e", d }')
	eval "r4h_$o=\$e"
done
res=$(awk -v a="$r4h_5" -v b="$r4h_6" -v c="$r4h_7" 'BEGIN {
	ok = (b <= 2e-6) && (c <= 2e-7) && (a > 10 * b) && (b > 5 * c)
	printf "%s (R error : P5 %.1e, P6 %.1e, P7 %.1e)", ok ? "OK" : "NG", a, b, c }')
echo "  2-D, 400 MHz skin effect : order 6 within 2e-6 and 10x better than order 5, order 7 within 2e-7 and 5x better than order 6 : $res"
case "$res" in NG*) status=1 ;; esac
awk 'BEGIN { e = 0 } /^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 } e && ($2 == 42) { s = $1 " 25"; for (i = 3; i <= 3 + $3 + 21; i++) s = s " " $i; print s; next } { print }' "$WORK/box_p6.msh" > "$WORK/box_p6_tri21.msh"
sed 's/^mesh = .*/mesh = box_p6_tri21.msh/' "$WORK/box_p6.ofe" > "$WORK/p6x_tri.ofe"
th_reject "84-node tetrahedra with 21-node electrode triangles" p6x_tri.ofe "21-node (order 5) triangles are supported only as the faces of 56-node"
#   analysis E (辺要素の自己検証) は [A order 3+] の (h) で通す

# ---- 次数の違う四面体 / 三角形が面を共有する格子 (低い次数を最高次数 P に上げる、unstruct.c の ho_raise) ----
#
# 辺・面の節点は「全体の頂点番号と多重指数の組」を鍵に隣と共有し、新しい節点は元の要素の q 次の写像の上に置く。
# 格子は gmsh 製の一様な高次の格子の一部を mesh_downgrade.awk で低い次数に落としたもの (使われない節点は残る)。
#   (a) 箱 (z の下半分を落とす : 界面が場を横切るので、界面が裂けると C が変わる) : 1/2・1/3・2/4 の 3 通りで
#       C が閉形式に全桁、analysis = P の P 次の場の恒等式。**P の恒等式は界面の裂け目を見ない** (要素毎の和。鍵の
#       頂点番号を並べ替えない誤りでも通る、実測) ので C と (c) が要る
#   (b) 曲がった同軸 (coax_p4 の x < 0 を 2 次に落とす) : 新しい節点は 2 次の写像の上 (実測 −1.7e-4。同じ頂点の
#       一様な 2 次 +1.4e-4、1 次 −4.1e-3)。許容 5e-4。頂点だけから置く誤りは格子が裏返って弾かれる (実測)
#   (c) 断面 2 次元 (plate2d_p3 の y < 0 を 1 次に落とす) : 直線の三角形なので上げた格子は一様な 3 次と同じ離散問題に
#       なり、400 MHz の rlc.csv が一様な 3 次とバイト一致
#   (d) 三角形が四面体の最高次数より高い、ピラミッドのある格子、は弾く
#   (e) 六面体・角柱 (z の下半分を 1 次に落とす) : 六面体 1 -> 2 (27 節点)・1 -> 3・1 -> 4、角柱 1 -> 3 で C が全桁、P 次の場の
#       恒等式。電極の四角形・三角形は要素の面の節点に置き直す (**目標と同じ次数の面も**。面の下の要素が上げられると元の面の
#       節点は要素のものでない。実測 : 曲がった同軸の 9 節点の電極を残したら C' −16%)。種別の違う要素の次数の混在は [thermal
#       mixed] の同軸 (角柱 + 六面体) でも見る
echo "[mixed orders] elements of different orders sharing faces (raised to the highest order)"
cp "$SRC/mesh_downgrade.awk" "$SRC/box_p2.msh" "$SRC/box_p3.msh" "$SRC/box_p4.msh" "$SRC/coax_p4.msh" "$SRC/plate2d_p3.msh" "$WORK/"
mx_down() {	# mx_down <入力> <出力> <列> <しきい値> <四面体の型> <三角形の型> <1|2>
	awk -v col="$3" -v xc="$4" -v tf="$5" -v ff="$6" -v to="$7" -f "$WORK/mesh_downgrade.awk" "$WORK/$1" > "$WORK/$2"
}
for c in box_p2:11:9:1:1:2:c:quadratic box_p3:29:21:1:1:3:f:cubic box_p4:30:23:2:2:4:g:quartic; do
	IFS=: read -r m tf ff to q p lt fw <<EOF2
$c
EOF2
	mx_down "$m.msh" mx_$m.msh 4 1e-4 "$tf" "$ff" "$to"
	sed -e "s/^mesh = .*/mesh = mx_$m.msh/" "$SRC/box_p3.ofe" > "$WORK/mx.ofe"
	(cd "$WORK" && "$OFE" -n 2 mx.ofe > /dev/null && "$OFE_POST" > /dev/null) || { echo "  mx_$m : the run failed -> NG" >&2; status=1; }
	if grep -q "Mixed orders : [0-9]* tetrahedra of order $q and up raised to order $p" "$WORK/ofe.log"; then
		echo "  mx_$m : $(grep 'Mixed orders' "$WORK/ofe.log" | sed 's/^Mixed orders : //') -> OK"
	else echo "  mx_$m : the order-$q tetrahedra were not raised to order $p -> NG" >&2; status=1; fi
	compare "mx_$m (orders $q and $p, interface across the field) : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	sed -e "s/^analysis = .*/analysis = P/" "$WORK/mx.ofe" > "$WORK/mxp.ofe"
	(cd "$WORK" && "$OFE" -n 2 mxp.ofe > /dev/null 2>&1)
	if grep -q "($lt) $fw" "$WORK/ofe.log" && grep -q "result : passed" "$WORK/ofe.log"; then
		echo "  mx_$m (analysis P) : order-$p field identity on the raised mesh ($(awk -v c="($lt)" '$1 == c { print $NF; exit }' "$WORK/ofe.log")) -> OK"
	else echo "  mx_$m (analysis P) : the order-$p field identity failed or did not run -> NG" >&2; status=1; fi
done
mx_down coax_p4.msh mx_coax24.msh 2 0 30 23 2
sed "s/^mesh = .*/mesh = mx_coax24.msh/" "$SRC/coax_p2.ofe" > "$WORK/mxc.ofe"
rm -f "$WORK/rlc.csv"
(cd "$WORK" && "$OFE" -n 2 mxc.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  mx_coax24 : the run failed -> NG" >&2; status=1; }
compare "curved coax, half order 2 raised to order 4 : C' [F/m]" "$(value_of C)" 1.063416612e-10 5e-4
mx_down plate2d_p3.msh mx_plate13.msh 3 0 -1 21 1
for m in plate2d_p3 mx_plate13; do
	sed -e "s/plate2d.msh/$m.msh/" -e "s/^frequency = .*/frequency = 4e8/" "$SRC/plate2d_ac.ofe" > "$WORK/mxa.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 mxa.ofe > /dev/null && "$OFE_POST" > /dev/null) || { echo "  $m : the run failed -> NG" >&2; status=1; }
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/$m.mx.csv" 2> /dev/null
done
if [ -s "$WORK/plate2d_p3.mx.csv" ] && cmp -s "$WORK/plate2d_p3.mx.csv" "$WORK/mx_plate13.mx.csv"; then
	echo "  2-D, triangles of orders 1 and 3 (raised to 3) == uniform order 3 : rlc.csv identical at 400 MHz -> OK"
else echo "  2-D mixed-order plate differs from the uniform order-3 plate -> NG" >&2; status=1; fi
mx_down box_p4.msh mx_t1.msh 4 1e-4 30 -1 2
mx_down mx_t1.msh mx_tri.msh 4 1 30 -1 1
sed "s/^mesh = .*/mesh = mx_tri.msh/" "$SRC/box_p3.ofe" > "$WORK/mxr1.ofe"
th_reject "mixed-order tetrahedra (1 and 2) with 15-node electrode triangles" mxr1.ofe "a triangle is order 4 but the highest tetrahedron order is 2"
cp "$SRC/box_hexpyrtet.msh" "$SRC/box_hexpyrtet.ofe" "$WORK/"
awk '/^\$Nodes/ { print; getline; n = $1; print n + 10; next }
	/^\$EndNodes/ { for (i = 0; i < 10; i++) printf "%d %.6g %.6g %.6g\n", n + 1 + i, 5e-3 + (i == 1) * 1e-4, 5e-3 + (i == 2) * 1e-4, (i == 3) * 1e-4; print; next }
	/^\$Elements/ { print; getline; m = $1; print m + 1; next }
	/^\$EndElements/ { s = (m + 1) " 11 2 1 1"; for (i = 1; i <= 10; i++) s = s " " (n + i); print s; print; next }
	{ print }' "$WORK/box_hexpyrtet.msh" > "$WORK/mx_pyr.msh"
sed "s/^mesh = .*/mesh = mx_pyr.msh/" "$WORK/box_hexpyrtet.ofe" > "$WORK/mxr2.ofe"
th_reject "elements of different orders with pyramids" mxr2.ofe "pyramids are first order only"
for c in box_hex2:12:-1:10:hex:2:quadratic box_hex3:92:-1:36:hex:3:cubic box_hex4:93:-1:37:hex:4:quartic box_prism3:90:21:36:prism:3:cubic; do
	IFS=: read -r m tf ff qf kd p fw <<EOF2
$c
EOF2
	cp "$SRC/$m.msh" "$WORK/"
	awk -v col=4 -v xc=1e-4 -v tf="$tf" -v ff="$ff" -v qf="$qf" -v kind="$kd" -v to=1 -f "$WORK/mesh_downgrade.awk" "$WORK/$m.msh" > "$WORK/mx_$m.msh"
	sed -e "s/box_hex2.msh/mx_$m.msh/" -e "s/^analysis.*/analysis = C/" "$SRC/box_hex2.ofe" > "$WORK/mxh.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 mxh.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  mx_$m : the run failed -> NG" >&2; status=1; }
	grep -q "^Mixed orders : [0-9]* elements of order 1 and up raised to order $p" "$WORK/ofe.log" || { echo "  mx_$m : not raised to order $p -> NG" >&2; status=1; }
	compare "mx_$m ($kd, orders 1 and $p, interface across the field) : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	sed -e "s/^analysis.*/analysis = P/" "$WORK/mxh.ofe" > "$WORK/mxhp.ofe"
	(cd "$WORK" && "$OFE" -n 2 mxhp.ofe > /dev/null 2>&1)
	if grep -q '^\*\*\*' "$WORK/ofe.log" || ! grep -q "$fw field : phi" "$WORK/ofe.log"; then
		echo "  mx_$m (analysis P) : the order-$p field identity failed or did not run -> NG" >&2; status=1
	else echo "  mx_$m (analysis P) : order-$p field identity on the raised mesh ($(awk -v w="$fw" '$1 == w && $2 == "field" { print $NF; exit }' "$WORK/ofe.log")) -> OK"; fi
done

# ---- 熱連成の六面体・角柱・ピラミッド (1 次、混在可) ----
#
# 剛性・発熱・質量・要素の温度を 1 つの積分点 API (unstruct.c の elem3d_ip) で組む
# (thermal.c の gen_assemble の注釈)。六面体は構造格子と同じ 2x2x2 Gauss なので、
# **同じ格子を六面体で書いたものは構造格子と同じ離散問題**になり全桁一致する
# (閉形式も許容誤差も要らない恒等式)。角柱・ピラミッドは閉形式・誤差の次数・
# エネルギーの恒等式・露出面の数で見る。
echo "[thermal 3-D elements] hexahedra / prisms / pyramids (mixed) in the electro-thermal coupling"
for m in thermal_hex40 thermal_pri20 thermal_pri40 thermal_pyr80 thermal_pyr160 \
	thermal_neck_hex thermal_neck_pri thermal_neck_pyr thermal_neck_mix; do
	cp "$SRC/$m.msh" "$WORK/"
done
cp "$SRC/thermal_hex.ofe" "$SRC/thermal_neck_mix.ofe" "$SRC/thermal_bar.ofe" "$SRC/thermal_conv.ofe" \
	"$SRC/thermal_rad.ofe" "$SRC/thermal_transient.ofe" "$SRC/thermal_neck.ofe" "$WORK/"
t3_mesh() {	# t3_mesh <格子> <入力> <出力> : mesh の行を差し替える
	awk -v m="$1" '/^mesh/{print "mesh = " m ".msh"; next} {print}' "$WORK/$2" > "$WORK/$3"
}
t3_tm() { awk '/^  T_max = / { print $(NF-1); exit }' "$WORK/ofe.log"; }
t3_same() {	# t3_same <ラベル> <構造格子の入力> <六面体の入力> : R / T_max / T_mean が全桁一致
	th_run "$2"; r0=$(th_r); t0=$(th_t); m0=$(t3_tm)
	th_run "$3"
	compare "$1 : hexahedra == structured grid : R [ohm]" "$(th_r)" "$r0" 1e-10
	compare "$1 : hexahedra == structured grid : T_max [degC]" "$(th_t)" "$t0" 1e-10
	compare "$1 : hexahedra == structured grid : T_mean [degC]" "$(t3_tm)" "$m0" 1e-10
}
t3_iter() {	# t3_iter <ラベル> <上限> : Newton の反復回数
	nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
	if [ -n "$nit" ] && [ "$nit" -le "$2" ]; then
		echo "  $1 : converged in $nit iterations (<= $2) -> OK"
	else
		echo "  $1 : ${nit:-?} iterations (> $2) -> NG" >&2
		status=1
	fi
}
# (1) 六面体 == 構造格子 (同じ 40 x 1 x 1 の不等間隔の棒) : 両端ヒートシンク、側面の
#     対流だけ、ヒートシンク + 輻射、過渡 (CN)。対流・輻射は四角形の露出面 (2x2 Gauss)
#     を通る。不等間隔なのは要素の体積を揃えないため (T_mean を体積でなく要素の数で
#     平均する誤りは等間隔の格子では等価)
t3_grid() {	# t3_grid <入力> <出力> : 構造格子の x を thermal_hex40.msh と同じ不等間隔に
	awk '/^xmesh/{print "xmesh = 0 10 4e-3 30 0.01"; next} {print}' "$WORK/$1" > "$WORK/$2"
}
t3_grid thermal_bar.ofe t3g_bar.ofe
t3_same "bar, heat sinks" t3g_bar.ofe thermal_hex.ofe
th_energy "hex : thermal_hex"
awk '{ gsub(/0\.5e-3/, "1e-3"); print }' "$SRC/thermal_conv.ofe" > "$WORK/t3g_conv0.ofe"
t3_grid t3g_conv0.ofe t3g_conv.ofe
awk '/^heatsink/{next} /^thermal/{print "convection = 200 30"; print "thermal = 6"; next} {print}' \
	"$SRC/thermal_hex.ofe" > "$WORK/t3h_conv.ofe"
t3_same "bar, convection only" t3g_conv.ofe t3h_conv.ofe
th_nface "hex : convection, sides only (not the electrode faces)" 160
th_energy "hex : convection only"
awk '/^kthermal/{print "kthermal = 2 1"; next} /^thermal/{print "radiation = 1 10"; print "thermal = 2.5"; next} {print}' \
	"$SRC/thermal_hex.ofe" > "$WORK/t3h_rad.ofe"
t3_grid thermal_rad.ofe t3g_rad.ofe
t3_same "bar, heat sinks + radiation" t3g_rad.ofe t3h_rad.ofe
th_energy "hex : heat sinks + radiation"
awk '/^tempco/{print "tempco = 2 0 0"; next} /^temperature/{print "temperature = 20"; next}
	/^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 2 200 0.5"; next} {print}' \
	"$SRC/thermal_hex.ofe" > "$WORK/t3h_tr.ofe"
t3_grid thermal_transient.ofe t3g_tr.ofe
t3_same "bar, transient (CN)" t3g_tr.ofe t3h_tr.ofe
th_balance "hex : transient (CN)"
# (2) 首のある導体 (∇φ が要素内で変わる) を 2 材料で : 六面体は構造格子と全桁一致、
#     角柱・ピラミッド・混在 (六面体 + 首のピラミッド) はエネルギーの恒等式
#     (発熱を剛性と同じ積分点で組んだことの検査。1 点で取ると落ちる)
awk '/^material/{print; print "material = 1.0 2e6"; next}
	/^kthermal/{print; print "kthermal = 3 25"; print "tempco = 3 2e-3 0"; next}
	/^geometry = 2 1 1e-3/{print "geometry = 3 1 1e-3 2e-3 0.75e-3 1.25e-3 0 0.5e-3"; next}
	/^fieldout/{next} {print}' "$SRC/thermal_neck.ofe" > "$WORK/t3g_neck.ofe"
t3_mesh thermal_neck_hex thermal_neck_mix.ofe t3h_neck.ofe
t3_same "neck, two materials" t3g_neck.ofe t3h_neck.ofe
for k in pri pyr mix; do
	t3_mesh "thermal_neck_$k" thermal_neck_mix.ofe "t3_neck_$k.ofe"
	th_run "t3_neck_$k.ofe"
	th_energy "neck, two materials, $k"
done
#     場の出力の温度の最大 = ログの T_max (混在格子のセル)
awk '/^thermal/{print "fieldout = 1"} {print}' "$SRC/thermal_neck_mix.ofe" > "$WORK/t3_fo.ofe"
th_run t3_fo.ofe
tvtk=$(awk '/^SCALARS T / { f = 1; next } f && /^LOOKUP/ { next }
	f && (NF == 1) { if (($1 + 0) > m) m = $1 + 0; next } f { f = 0 }
	END { printf "%.9e", m }' "$WORK/ofe_field.vtk")
compare "mixed : max of the T field == T_max in the log [degC]" "$tvtk" "$(th_t)" 1e-8
# (3) 角柱・ピラミッドの棒 : 閉形式と h² の誤差比。α = 0 では φ が 1 次で厳密
#     (ピラミッドの求積の重み 1/2 を落とすと R が倍になる)。ピラミッドは h⁴ の項が
#     大きく、40 -> 80 で比 4.53、80 -> 160 で 4.15 と上から 4 に近づく (実測) ので
#     80 -> 160 で見て上限を 4.3 にする
set -- $(th_exact 7.5 4e-3)
rex=$1; tex=$2
t3_mesh thermal_pri40 thermal_hex.ofe t3p40.ofe
th_run t3p40.ofe
compare "prism : R(I = 7.5 A, mL = 1.5) [ohm]" "$(th_r)" "$rex" 0.001
compare "prism : T_max(I = 7.5 A) [degC]" "$(th_t)" "$tex" 0.001
th_energy "prism : bar"
r40=$(th_r)
t3_mesh thermal_pri20 thermal_hex.ofe t3p20.ofe
th_run t3p20.ofe
tt_order "prism : second-order convergence of R" "$(th_r)" "$r40" "$rex"
t3_mesh thermal_pyr160 thermal_hex.ofe t3y160.ofe
th_run t3y160.ofe
r160=$(th_r)
compare "pyramid : R(I = 7.5 A, mL = 1.5) [ohm]" "$r160" "$rex" 0.001
compare "pyramid : T_max(I = 7.5 A) [degC]" "$(th_t)" "$tex" 0.001
th_energy "pyramid : bar"
t3_mesh thermal_pyr80 thermal_hex.ofe t3y80.ofe
th_run t3y80.ofe
res=$(awk -v a="$(th_r)" -v b="$r160" -v e="$rex" 'BEGIN {
	e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 3.8) && (q < 4.3)) ? "OK" : "NG", e1, e2, q }')
echo "  pyramid : second-order convergence of R (80 -> 160 cells) : $res"
case "$res" in NG*) status=1 ;; esac
set -- $(th_exact 7.5 0)
for k in pri40 pyr80; do
	t3_mesh "thermal_$k" thermal_hex.ofe t3_a0.ofe
	awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$WORK/t3_a0.ofe" > "$WORK/t3_a0b.ofe"
	th_run t3_a0b.ofe
	compare "$k : R(alpha = 0) == the uncoupled value [ohm]" "$(th_r)" "$1" 1e-10
done
# (4) 側面の対流 : 露出面の数 (角柱は y 側面の四角形 2 x 40 + z 側面の三角形 2 x 2 x 40
#     = 240、ピラミッドは 4 側面の四角形 4 x 80 = 320) とエネルギーの恒等式。
#     輻射の Newton (α = 0) は四角形・三角形の面の接線の検査 (反復回数の上限)
for k in pri40:240 pyr80:320; do
	m=${k%%:*}; n=${k##*:}
	t3_mesh "thermal_$m" t3h_conv.ofe t3_c.ofe
	th_run t3_c.ofe
	th_nface "$m : convection, sides only" "$n"
	th_energy "$m : convection only"
	t3_mesh "thermal_$m" t3h_rad.ofe t3_r.ofe
	awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$WORK/t3_r.ofe" > "$WORK/t3_r0.ofe"
	th_run t3_r0.ofe
	th_energy "$m : heat sinks + radiation, alpha = 0"
	t3_iter "$m : Newton on radiation (alpha = 0)" 5
done
# (5) 断熱の棒の過渡 (CN) : 発熱と質量の行和が同じ節点の重み ∫N_i なので温度は一様の
#     まま進み、θ 法の漸化式に機械精度で一致する (質量を積分点で組んだことの検査)
for m in pri40 pyr80; do
	awk -v m="$m" '/^mesh/{print "mesh = thermal_" m ".msh"; next} /^heatsink/{next}
		/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 10 100 0.5"} {print}' \
		"$SRC/thermal_hex.ofe" > "$WORK/t3_ad.ofe"
	th_run t3_ad.ofe
	set -- $(th_adia 100 0.5)
	compare "$m : adiabatic bar, CN : R == the discrete recurrence [ohm]" "$(th_r)" "$1" 1e-9
	compare "$m : adiabatic bar, CN : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
	th_balance "$m : adiabatic bar, CN"
done
# (6) 2 次の六面体・角柱は [thermal second-order hex/prism] で解く (以前はここで弾いていた)
cp "$SRC/bar_hex.msh" "$WORK/"

# ---- 熱連成の高次の四面体 (2〜4 次、等パラメトリック、曲がった面) ----
#
# 剛性・発熱・質量・要素の温度は積分点の経路 (elem3d_ip、Duffy + 各方向 p + 2 点)、露出面は
# 親の四面体の形状関数を面に制限して積分する (thermal.c の surf_tri_ho)。σ(T) は要素内で一定
# (要素の平均温度) なので、温度の解く精度が上がっても R は h² (定数は 1 次の 1/10)。高次の
# 効き目は曲がった形 (面積・体積の幾何の誤差) に出る。
echo "[thermal higher-order tet] electro-thermal coupling on 10/20/35-node tetrahedra (curved)"
for m in thermal_tet20_p2 thermal_tet40_p2 coax_p3 coax_p4 cyl_p1 cyl_p2 cyl_p3; do cp "$SRC/$m.msh" "$WORK/"; done
# (1) 直線の棒 (2 次) : 閉形式と誤差比。σ が要素内で一定なので h² (20 -> 40 で比 4.2、
#     40 分割で R -1.9e-5、1 次の 1/10。実測)
set -- $(th_exact 7.5 4e-3)
rex=$1; tex=$2
for nx in 20 40; do
	awk -v m="thermal_tet${nx}_p2" '/^mesh/{print "mesh = " m ".msh"; next} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tho_bar.ofe"
	th_run tho_bar.ofe
	eval "r$nx=\$(th_r)"
done
compare "P2 bar : R(I = 7.5 A, mL = 1.5) [ohm]" "$r40" "$rex" 1e-4
th_energy "P2 bar"
tt_order "P2 bar : second-order convergence of R (sigma constant per element)" "$r20" "$r40" "$rex"
#     断熱の棒の過渡 (CN) : 2 次の頂点の ∫N は負 (-V/20) だが、発熱と質量の行和が同じ重みなので
#     温度は一様のまま進み、θ 法の漸化式に機械精度で一致する
awk '/^mesh/{print "mesh = thermal_tet40_p2.msh"; next} /^heatsink/{next}
	/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 10 100 0.5"} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tho_ad.ofe"
th_run tho_ad.ofe
set -- $(th_adia 100 0.5)
compare "P2 bar : adiabatic, CN : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
th_balance "P2 bar : adiabatic, CN"
# (2) 曲がった同軸、内外の円筒が電極 (半径方向の電流、q ∝ 1/r²)、両方ヒートシンク、α = 0 :
#       R = ln(b/a) / (2πσ l_z)、T(r) = T_s + (c/2)(ln r - ln a)(ln b - ln r)、c = (I/(2π l_z))²/(σk)
#     R の誤差は静電の C' と同じ幾何の誤差 (3 次 h⁴ : 3.3e-4、4 次 h⁶ : 8.5e-6)。体積平均の
#     温度上昇は 3 次 6.3e-4 / 4 次 2.5e-5 (実測)。許容は C' と同じ (3 次 5e-4、4 次 1e-4) と、
#     温度にその 2 倍
set -- $(awk 'BEGIN { pi = atan2(0, -1); a = 0.5e-3; b = 1.5e-3; lz = 0.1e-3; s = 1e6; k = 10; I = 30
	c = (I / (2 * pi * lz)) ^ 2 / (s * k); sa = log(a); sb = log(b); n = 20000; num = 0; den = 0
	for (i = 0; i < n; i++) { r = a + (b - a) * (i + 0.5) / n; x = log(r); num += r * (c / 2) * (x - sa) * (sb - x); den += r }
	printf "%.12e %.12e", log(b / a) / (2 * pi * s * lz), num / den }')
rcx=$1; tcx=$2
for k in 3:5e-4:1e-3 4:1e-4:2e-4; do
	o=${k%%:*}; rest=${k#*:}; rt=${rest%%:*}; tt=${rest#*:}
	printf 'OpenFEM 1 0\ntitle = radial conduction heating in a coax\nmesh = coax_p%s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nheatsink = 0 20\nheatsink = 1 20\ntemperature = 20\nthermal = 30\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$o" > "$WORK/tho_cx.ofe"
	th_run tho_cx.ofe
	compare "P$o curved coax, radial current : R = ln(b/a) / (2 pi sigma l) [ohm]" "$(th_r)" "$rcx" "$rt"
	compare "P$o curved coax, radial current : volume-mean temperature rise [K]" \
		"$(awk -v t="$(t3_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$tcx" "$tt"
	th_energy "P$o curved coax"
done
# (3) 円柱 (cyl_p*.msh、gmsh 製、半径 0.5mm) を曲がった側面だけから冷やす (端面は電極で
#     断熱)、α = 0 : T(r) = T_s + q (R² - r²)/(4k)、T_s - T_a = P / (h 2πRL)、
#     T_mean = T_s + q R²/(8k)。**曲がった面の積分を検査できるのはこれ** (面積の誤差が
#     T_s に直接入る)。1 次は折れ線の面で +3.1%、2 次・3 次は h⁴ で 1e-4 (実測)。許容 5e-4、
#     1 次との比 (> 50) も見る
set -- $(awk 'BEGIN { pi = atan2(0, -1); R0 = 0.5e-3; L = 0.5e-3; s = 1e6; k = 10; h = 2000; I = 5
	re = L / (s * pi * R0 * R0); P = I * I * re; ts = P / (h * 2 * pi * R0 * L); q = P / (pi * R0 * R0 * L)
	printf "%.12e %.12e", re, ts + q * R0 * R0 / (8 * k) }')
rcy=$1; tcy=$2
for o in 1 2 3; do
	printf 'OpenFEM 1 0\ntitle = cylinder cooled from its curved side\nmesh = cyl_p%s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 2000 20\ntemperature = 20\nthermal = 5\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$o" > "$WORK/tho_cy.ofe"
	th_run tho_cy.ofe
	eval "ecy$o=\$(awk -v t=\"\$(t3_tm)\" -v e=\"\$tcy\" 'BEGIN { d = (t - 20 - e) / e; if (d < 0) d = -d; printf \"%.6e\", d }')"
	th_nface "P$o cylinder : convection on the curved side only" 80
	th_energy "P$o cylinder"
	if [ "$o" != 1 ]; then
		compare "P$o cylinder : R = L / (sigma pi R^2) [ohm]" "$(th_r)" "$rcy" 5e-4
		compare "P$o cylinder, curved-side convection : volume-mean temperature rise [K]" \
			"$(awk -v t="$(t3_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$tcy" 5e-4
	fi
done
res=$(awk -v a="$ecy1" -v b="$ecy2" 'BEGIN { printf "%s (P1 %.2e vs P2 %.2e)", (a > 50 * b) ? "OK" : "NG", a, b }')
echo "  cylinder : the curved P2 surface beats the P1 facets (geometry h^4 vs h^2) : $res"
case "$res" in NG*) status=1 ;; esac
# (高次の四面体の相互放射は [radiation exchange] の (8))

# ---- 熱連成の 2 次の六面体・角柱 (20 / 27 / 15 / 18 節点、等パラメトリック) ----
#
# 剛性・発熱・質量・要素の温度は積分点の経路 (elem3d_ip、六面体 3x3x3 Gauss、角柱 面内 Duffy 9 点
# x ζ 3 点 = 剛性の組み立てと同じ則)、露出面は親の要素の形状関数を面に制限して積分する
# (elem3d_face_ip : 六面体・角柱の四角形 3 x 3 Gauss、角柱の三角形 Duffy 9 点。thermal.c の
# surf_face_ho)。
echo "[thermal second-order hex/prism] electro-thermal coupling on 20/27-node hexahedra and 15/18-node prisms"
for m in box_hex2 box_hex2s box_prism2 box_prism2s thermal_slab_h27 thermal_slab_p18 \
	thermal_ann_h27 thermal_ann_p18 thermal_ann_h8 thermal_ann_h27b; do cp "$SRC/$m.msh" "$WORK/"; done
h2_write() {	# h2_write <格子> <電流> <追加の行 (\n 区切り)> : 熱連成 (α = 0) の入力を書く
	printf 'OpenFEM 1 0\ntitle = second-order hex/prism thermal\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\n%b\ntemperature = 20\nthermal = %s\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' \
		"$1" "$3" "$2" > "$WORK/th2.ofe"
}
h2_ofe() { h2_write "$@"; th_run th2.ofe; }
# (1) 箱 (1mm x 1mm x 0.2mm、厚さ方向の電流、両方の電極がヒートシンク)、α = 0 :
#     T(z) = T_s + q z (t - z)/(2k) は 2 次なので 4 種とも (serendipity を含めて) 厳密に表せる
#     R = t/(σA) = 2e-4、T_max = 20 + q t²/(8k) = 25、T_mean = 20 + q t²/(12k) (q = 1e10)
for m in box_hex2 box_hex2s box_prism2 box_prism2s; do
	h2_ofe "$m" 100 'heatsink = 0 20\nheatsink = 1 20'
	compare "$m : R = t / (sigma A) [ohm]" "$(th_r)" 2e-4 1e-9
	compare "$m : T_max = T_s + q t^2 / (8k) [degC]" "$(th_t)" 25 1e-9
	compare "$m : T_mean = T_s + q t^2 / (12k) [degC]" "$(t3_tm)" 23.3333333333 1e-9
	th_energy "$m"
done
#     σ(T) あり (α = 4e-3) : 要素内一定の σ なので厳密でない。恒等式だけ
h2_write box_hex2 100 'heatsink = 0 20\nheatsink = 1 20'
awk '/^tempco/{print "tempco = 2 4e-3 20"; next} {print}' "$WORK/th2.ofe" > "$WORK/th2a.ofe"
th_run th2a.ofe
th_energy "box_hex2, alpha = 4e-3"
#     断熱の過渡 (CN、σ(T) あり) : 一様な温度のまま進むので thermal_bar と同じ漸化式
#     (断面 1mm² で J が同じ。漸化式は長さに依らない) に機械精度で一致する
for m in box_hex2 box_prism2s; do
	awk -v m="$m" '/^mesh/{print "mesh = " m ".msh"; next} /^heatsink/{next}
		/^thermal/{print "heatcap = 2 3.4e6"; print "transient = 10 100 0.5"} {print}' "$SRC/thermal_tet.ofe" > "$WORK/th2ad.ofe"
	th_run th2ad.ofe
	set -- $(th_adia 100 0.5)
	compare "$m : adiabatic, CN : T == the discrete recurrence [degC]" "$(th_t)" "$2" 1e-9
	th_balance "$m : adiabatic, CN"
done
# (2) 板 (x 向きの電流、z = 0 の面だけを直方体で選んで対流、h = 5000、z = t は断熱)、α = 0 :
#     T(z) = T_a + q t/h + q (t z - z²/2)/k が 2 次なので機械精度。六面体は四角形の面、
#     角柱は三角形の面を通る。T_max = T_a + q t/h + q t²/(2k) = 125、
#     T_mean = T_a + q t/h + q t²/(3k) = 123.333... (q = 2.5e9)。
#     **両面を冷やすと検査にならない**: 面の形状関数を ζ について裏返す (z = 0 の面の熱を
#     中央面の節点で取る) 誤りは、半分ずつが断熱の板 (厚さ t/2) になるだけで T_max・T_mean が
#     全桁一致する (実測)。片面だけ冷やして対称性を壊す
for m in thermal_slab_h27:8 thermal_slab_p18:16; do
	g=${m%%:*}; nf=${m#*:}
	h2_ofe "$g" 10 'convection = 5000 20 0 2e-3 0 1e-3 0 0'
	compare "$g : R = L / (sigma A) [ohm]" "$(th_r)" 1e-2 1e-9
	compare "$g : bottom face cooled : T_max (parabola) [degC]" "$(th_t)" 125 1e-9
	compare "$g : bottom face cooled : T_mean [degC]" "$(t3_tm)" 123.333333333 1e-9
	th_nface "$g : convection on the bottom face only" "$nf"
	th_energy "$g"
	#   輻射 (α = 0、0.5 A) : 面の Newton の接線・右辺・熱の評価点がそろっていることの恒等式
	h2_ofe "$g" 0.5 'radiation = 0.8 20 0 2e-3 0 1e-3 0 0'
	th_energy "$g : radiation"
done
# (3) 円環 (内径 0.5mm、外径 1mm、軸方向の電流、内外の円筒面 = 曲がった面を対流 h = 2000)、α = 0 :
#     T(r) = T_a - q r²/(4k) + C1 ln r + C2 (両側の Robin 条件で C1, C2)。**曲がった面の積分を
#     検査できるのはこれ** (面積の誤差が温度に直接入る)。周方向 12 分割で 2 次 +2.3e-4、24 分割で
#     +1.3e-5 (h⁴、比 18)。1 次の折れ線 (同じ頂点) は +5.7%。許容は 2 次 5e-4、比 > 50
set -- $(awk 'BEGIN { pi = atan2(0, -1); a = 0.5e-3; b = 1e-3; lz = 0.2e-3; s = 1e6; k = 10; h = 2000; I = 10
	A = pi * (b * b - a * a); q = (I / A) ^ 2 / s
	Pb = -q * b * b / (4 * k); Pa = -q * a * a / (4 * k)
	a11 = -k / b - h * log(b); a12 = -h; r1 = h * Pb - q * b / 2
	a21 = k / a - h * log(a); a22 = -h; r2 = h * Pa + q * a / 2
	d = a11 * a22 - a12 * a21; c1 = (r1 * a22 - a12 * r2) / d; c2 = (a11 * r2 - a21 * r1) / d
	n = 20000; num = 0; den = 0
	for (i = 0; i < n; i++) { r = a + (b - a) * (i + 0.5) / n; num += r * (-q * r * r / (4 * k) + c1 * log(r) + c2); den += r }
	printf "%.12e %.12e", lz / (s * A), num / den }')
ran=$1; tan=$2
for m in thermal_ann_h8 thermal_ann_h27 thermal_ann_p18 thermal_ann_h27b; do
	h2_ofe "$m" 10 'convection = 2000 20'
	e=$(awk -v t="$(t3_tm)" -v x="$tan" 'BEGIN { d = (t - 20 - x) / x; if (d < 0) d = -d; printf "%.6e", d }')
	eval "e_$m=\$e"
	th_energy "$m"
	case "$m" in
	*_h8) ;;
	*) compare "$m : R = L / (sigma pi (b^2 - a^2)) [ohm]" "$(th_r)" "$ran" 5e-4
	   compare "$m : curved faces cooled : volume-mean temperature rise [K]" \
		"$(awk -v t="$(t3_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$tan" 5e-4 ;;
	esac
	case "$m" in *_h27b) th_nface "$m : convection on the curved faces only" 96 ;; *) th_nface "$m : convection on the curved faces only" 48 ;; esac
done
res=$(awk -v a="$e_thermal_ann_h8" -v b="$e_thermal_ann_h27" -v c="$e_thermal_ann_h27b" 'BEGIN {
	ok = (a > 50 * b) && (b > 10 * c)
	printf "%s (P1 %.2e, P2 %.2e, P2 refined %.2e)", ok ? "OK" : "NG", a, b, c }')
echo "  annulus : curved P2 faces beat the P1 facets, and converge at h^4 : $res"
case "$res" in NG*) status=1 ;; esac
# (高次の六面体・角柱の相互放射は [radiation exchange] の (8) の (c)〜(e))

# ---- 3 次の六面体 (64 節点、gmsh の hexa64) と角柱 (40 節点、prism40) ----
#
# 局所節点の並びは gmsh 4.15.2 の出力を分類した実測の表 (unstruct.c の HEX3_I / PRISM3_A)。形状関数は
# 次数によらない Lagrange の式 (1 次元の等間隔の積 / 三角形の多重指数)、積分は各方向 4 点 (角柱は
# 面内 Duffy 16 点 x ζ 4 点)。格子はすべて gmsh 製 (gmsh_box_ho.py / gmsh_coax_ho.py / gmsh_slab_ho.py)。
#   (a) 箱の平行平板 : C が閉形式に全桁、analysis = P の線形場・3 次の場の恒等式 (3 次特有の基底を
#       検査できるのは 3 次の場だけ)、2.2 / 4.1 / バイナリで rlc.csv が完全一致
#   (b) 曲がった同軸 : C' が h⁴ 以上で収束 (1/4 周 2 -> 4 分割で 六面体 24 倍・角柱 26 倍、実測)
#   (c) 熱連成 : 片面を冷やす板が閉形式に機械精度 (四角形の面 / 三角形の面)、曲がった面を冷やす円環が
#       h⁴ (1 次の折れ線の 1/1000)
echo "[order-3 hex/prism] 64-node hexahedra / 40-node prisms (gmsh hexa64 / prism40)"
for m in box_hex3 box_prism3; do
	for f in "" _41 _bin_22 _bin_41; do cp "$SRC/$m$f.msh" "$WORK/"; done
done
for m in coax_hex3a coax_hex3b coax_prism3a coax_prism3b slab_hex3 slab_prism3 ann_hex3a ann_hex3b ann_prism3a ann_prism3b ann_hex1b; do
	cp "$SRC/$m.msh" "$WORK/"
done
h3_c() {	# h3_c <格子> <解析> : box_hex2.ofe の格子と解析を差し替えて解く
	sed -e "s/box_hex2.msh/$1.msh/" -e "s/^analysis.*/analysis = $2/" "$SRC/box_hex2.ofe" > "$WORK/h3.ofe"
	(cd "$WORK" && "$OFE" -n 2 h3.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  $1 : the run failed -> NG" >&2; status=1; }
}
h3_selftest() {	# h3_selftest <ラベル> <cubic|skip> : analysis = P の自己検証の結果
	if grep -q '^\*\*\*' "$WORK/ofe.log"; then echo "  $1 : self test failed -> NG" >&2; status=1; return; fi
	if ! grep -q "linear field : .*rel. error" "$WORK/ofe.log"; then echo "  $1 : no linear-field line -> NG" >&2; status=1; return; fi
	if [ "$2" = cubic ]; then
		e=$(awk '/cubic field : phi/ { print $NF }' "$WORK/ofe.log")
		if [ -z "$e" ]; then echo "  $1 : the cubic-field identity did not run -> NG" >&2; status=1; return; fi
		echo "  $1 : linear and cubic field identities (cubic rel. error $e) -> OK"
	else
		if ! grep -q "cubic field : skipped" "$WORK/ofe.log"; then echo "  $1 : the cubic identity ran on a curved mesh -> NG" >&2; status=1; return; fi
		echo "  $1 : linear field identity on a curved mesh (cubic skipped) -> OK"
	fi
}
for m in box_hex3 box_prism3; do
	h3_c "$m" C
	compare "$m : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/h3_22.csv"
	for f in _41 _bin_22 _bin_41; do
		h3_c "$m$f" C
		grep -v '^title' "$WORK/rlc.csv" > "$WORK/h3_f.csv"
		if [ -s "$WORK/h3_22.csv" ] && cmp -s "$WORK/h3_22.csv" "$WORK/h3_f.csv"; then echo "  $m : 2.2 vs ${f#_} : rlc.csv identical -> OK"
		else echo "  $m : 2.2 vs ${f#_} : differ -> NG" >&2; status=1; fi
	done
	h3_c "$m" P
	h3_selftest "$m (analysis P)" cubic
done
# (b) 曲がった同軸 (C' = 2π ε0 εr / ln 3)
cex=$(awk 'BEGIN { pi = atan2(0, -1); printf "%.12e", 2 * pi * 8.8541878128e-12 * 2.1 / log(3) }')
for k in hex prism; do
	for r in a b; do
		sed -e "s/coax_hex2.msh/coax_${k}3$r.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/h3cx.ofe"
		(cd "$WORK" && "$OFE" -n 2 h3cx.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  coax_${k}3$r : the run failed -> NG" >&2; status=1; }
		eval "c_$r=\$(value_of C)"
	done
	tol=$( [ $k = hex ] && echo 1e-4 || echo 2e-4 )
	compare "curved coax ($k, order 3, finer) : C' [F/m]" "$c_b" "$cex" "$tol"
	res=$(awk -v a="$c_a" -v b="$c_b" -v e="$cex" 'BEGIN { ea = (a - e) / e; if (ea < 0) ea = -ea; eb = (b - e) / e; if (eb < 0) eb = -eb
		printf "%s (%.2e -> %.2e, ratio %.1f)", (ea > 12 * eb) ? "OK" : "NG", ea, eb, (eb > 0) ? ea / eb : 0 }')
	echo "  curved coax ($k, order 3) : C' converges at h^4 or faster (1/4 turn 2 -> 4 cells) : $res"
	case "$res" in NG*) status=1 ;; esac
done
sed -e "s/coax_hex2.msh/coax_hex3a.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = P"; next} {print}' > "$WORK/h3cx.ofe"
(cd "$WORK" && "$OFE" -n 2 h3cx.ofe > /dev/null 2>&1) || true
h3_selftest "curved coax (hexa64, analysis P)" skip
# (c) 熱連成
for m in slab_hex3:8 slab_prism3:16; do
	g=${m%%:*}; nf=${m#*:}
	printf 'OpenFEM 1 0\ntitle = order-3 slab cooled on one face\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 5000 20 0 2e-3 0 1e-3 0 0\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$g" > "$WORK/h3th.ofe"
	th_run h3th.ofe
	compare "$g : bottom face cooled : T_max (parabola) [degC]" "$(th_t)" 125 1e-9
	compare "$g : bottom face cooled : T_mean [degC]" "$(t3_tm)" 123.333333333 1e-9
	th_nface "$g : convection on the bottom face only" "$nf"
	th_energy "$g"
done
set -- $(awk 'BEGIN { pi = atan2(0, -1); a = 0.5e-3; b = 1.5e-3; lz = 0.1e-3; s = 1e6; k = 10; h = 2000; I = 10
	A = pi * (b * b - a * a); q = (I / A) ^ 2 / s
	Pb = -q * b * b / (4 * k); Pa = -q * a * a / (4 * k)
	a11 = -k / b - h * log(b); a12 = -h; r1 = h * Pb - q * b / 2
	a21 = k / a - h * log(a); a22 = -h; r2 = h * Pa + q * a / 2
	d = a11 * a22 - a12 * a21; c1 = (r1 * a22 - a12 * r2) / d; c2 = (a11 * r2 - a21 * r1) / d
	n = 20000; num = 0; den = 0
	for (i = 0; i < n; i++) { r = a + (b - a) * (i + 0.5) / n; num += r * (-q * r * r / (4 * k) + c1 * log(r) + c2); den += r }
	printf "%.12e %.12e", lz / (s * A), num / den }')
h3ra=$1; h3ta=$2
for m in ann_hex1b ann_hex3a ann_hex3b ann_prism3a ann_prism3b; do
	printf 'OpenFEM 1 0\ntitle = order-3 annulus cooled on its curved faces\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 2000 20\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$m" > "$WORK/h3an.ofe"
	th_run h3an.ofe
	th_energy "$m"
	eval "e_$m=\$(awk -v t=\"\$(t3_tm)\" -v x=\"\$h3ta\" 'BEGIN { d = (t - 20 - x) / x; if (d < 0) d = -d; printf \"%.6e\", d }')"
	case "$m" in *3b) compare "$m : R = L / (sigma pi (b^2 - a^2)) [ohm]" "$(th_r)" "$h3ra" 1e-4
	                  compare "$m : curved faces cooled : volume-mean temperature rise [K]" \
	                          "$(awk -v t="$(t3_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$h3ta" 1e-4 ;; esac
done
res=$(awk -v l="$e_ann_hex1b" -v ha="$e_ann_hex3a" -v hb="$e_ann_hex3b" -v pa="$e_ann_prism3a" -v pb="$e_ann_prism3b" 'BEGIN {
	ok = (ha > 12 * hb) && (pa > 12 * pb) && (l > 100 * hb)
	printf "%s (hexa64 %.2e -> %.2e, prism40 %.2e -> %.2e, hex8 %.2e)", ok ? "OK" : "NG", ha, hb, pa, pb, l }')
echo "  annulus : order 3 converges at h^4 and beats the linear facets : $res"
case "$res" in NG*) status=1 ;; esac
# (d) 弾くべき入力 : 電極面の次数違い、辺要素
awk '/^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 }
	e && ($2 == 36) && !done { s = $1 " 10"; for (i = 3; i <= 3 + $3 + 9; i++) s = s " " $i; print s; done = 1; next } { print }' \
	"$SRC/box_hex3.msh" > "$WORK/h3x_q9.msh"
sed -e "s/box_hex2.msh/h3x_q9.msh/" "$SRC/box_hex2.ofe" > "$WORK/h3x_q9.ofe"
mesh_reject "hexa64 with a 9-node electrode quadrilateral" h3x_q9.ofe
(cd "$WORK" && "$OFE" -n 2 h3x_q9.ofe 2>&1 | grep -q "not a 16-node quadrilateral") || { echo "  *** rejected for a different reason" >&2; status=1; }
awk '/^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 }
	e && ($2 == 21) && !done { s = $1 " 9"; for (i = 3; i <= 3 + $3 + 6; i++) s = s " " $i; print s; done = 1; next } { print }' \
	"$SRC/box_prism3.msh" > "$WORK/h3x_t6.msh"
sed -e "s/box_hex2.msh/h3x_t6.msh/" "$SRC/box_hex2.ofe" > "$WORK/h3x_t6.ofe"
mesh_reject "prism40 with a 6-node electrode triangle" h3x_t6.ofe
(cd "$WORK" && "$OFE" -n 2 h3x_t6.ofe 2>&1 | grep -q "not a 10-node triangle") || { echo "  *** rejected for a different reason" >&2; status=1; }

# ---- 4 次の六面体 (125 節点、gmsh の hexa125) と角柱 (75 節点、prism75) ----
#
# 3 次と同じ形 (表 HEX4_I / PRISM4_A、各方向 5 点、角柱は面内 Duffy 25 点 x ζ 5 点)。4 次は曲がった
# 境界の幾何の誤差が h⁶ なので、**同じ h の 3 次に勝つことを assert してよい** (四面体の 4 次と同じ)
#   (a) 平行平板の C が全桁、4 形式で完全一致、4 次の場 (x⁴, x²y², yz³, xyz² を足す) の恒等式
#   (b) 曲がった同軸 : 1/4 周 2 -> 4 分割で 六面体 64 倍・角柱 75 倍 (h⁶、実測)、同じ格子の 3 次の
#       13.7 / 10.2 倍よい
#   (c) 熱連成 : 片面を冷やす板が機械精度、曲がった面を冷やす円環が同じ格子の 3 次の 10 倍よい
echo "[order-4 hex/prism] 125-node hexahedra / 75-node prisms (gmsh hexa125 / prism75)"
for m in box_hex4 box_prism4; do
	for f in "" _41 _bin_22 _bin_41; do cp "$SRC/$m$f.msh" "$WORK/"; done
done
for m in coax_hex4a coax_hex4b coax_prism4a coax_prism4b slab_hex4 slab_prism4 ann_hex4a ann_prism4a; do cp "$SRC/$m.msh" "$WORK/"; done
for m in box_hex4 box_prism4; do
	h3_c "$m" C
	compare "$m : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/h3_22.csv"
	for f in _41 _bin_22 _bin_41; do
		h3_c "$m$f" C
		grep -v '^title' "$WORK/rlc.csv" > "$WORK/h3_f.csv"
		if [ -s "$WORK/h3_22.csv" ] && cmp -s "$WORK/h3_22.csv" "$WORK/h3_f.csv"; then echo "  $m : 2.2 vs ${f#_} : rlc.csv identical -> OK"
		else echo "  $m : 2.2 vs ${f#_} : differ -> NG" >&2; status=1; fi
	done
	h3_c "$m" P
	if grep -q '^\*\*\*' "$WORK/ofe.log" || ! grep -q "quartic field : phi" "$WORK/ofe.log"; then
		echo "  $m (analysis P) : the quartic-field identity failed or did not run -> NG" >&2; status=1
	else
		echo "  $m (analysis P) : linear and quartic field identities ($(awk '/quartic field : phi/ { print $NF }' "$WORK/ofe.log")) -> OK"
	fi
done
for k in hex prism; do
	for r in 3a 4a 4b; do
		sed -e "s/coax_hex2.msh/coax_${k}$r.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/h3cx.ofe"
		(cd "$WORK" && "$OFE" -n 2 h3cx.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  coax_${k}$r : the run failed -> NG" >&2; status=1; }
		eval "c_$r=\$(value_of C)"
	done
	compare "curved coax ($k, order 4, finer) : C' [F/m]" "$c_4b" "$cex" 1e-5
	res=$(awk -v a="$c_4a" -v b="$c_4b" -v t="$c_3a" -v e="$cex" 'BEGIN {
		ea = (a - e) / e; if (ea < 0) ea = -ea; eb = (b - e) / e; if (eb < 0) eb = -eb; et = (t - e) / e; if (et < 0) et = -et
		ok = (ea > 40 * eb) && (et > 5 * ea)
		printf "%s (order 4 : %.2e -> %.2e, ratio %.1f; order 3 on the coarse mesh %.2e)", ok ? "OK" : "NG", ea, eb, (eb > 0) ? ea / eb : 0, et }')
	echo "  curved coax ($k) : order 4 converges at h^6 and beats order 3 on the same mesh : $res"
	case "$res" in NG*) status=1 ;; esac
done
for m in slab_hex4:8 slab_prism4:16; do
	g=${m%%:*}; nf=${m#*:}
	printf 'OpenFEM 1 0\ntitle = order-4 slab cooled on one face\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 5000 20 0 2e-3 0 1e-3 0 0\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$g" > "$WORK/h3th.ofe"
	th_run h3th.ofe
	compare "$g : bottom face cooled : T_max (parabola) [degC]" "$(th_t)" 125 1e-9
	compare "$g : bottom face cooled : T_mean [degC]" "$(t3_tm)" 123.333333333 1e-9
	th_nface "$g : convection on the bottom face only" "$nf"
	th_energy "$g"
done
for m in ann_hex4a ann_prism4a; do
	printf 'OpenFEM 1 0\ntitle = order-4 annulus cooled on its curved faces\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 2000 20\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$m" > "$WORK/h3an.ofe"
	th_run h3an.ofe
	th_energy "$m"
	eval "e_$m=\$(awk -v t=\"\$(t3_tm)\" -v x=\"\$h3ta\" 'BEGIN { d = (t - 20 - x) / x; if (d < 0) d = -d; printf \"%.6e\", d }')"
done
res=$(awk -v h3="$e_ann_hex3a" -v h4="$e_ann_hex4a" -v p3="$e_ann_prism3a" -v p4="$e_ann_prism4a" 'BEGIN {
	ok = (h4 <= 2e-4) && (p4 <= 2e-4) && (h3 > 5 * h4) && (p3 > 5 * p4)
	printf "%s (hexa125 %.2e vs hexa64 %.2e, prism75 %.2e vs prism40 %.2e)", ok ? "OK" : "NG", h4, h3, p4, p3 }')
echo "  annulus (coarse) : order 4 beats order 3 on the curved faces (geometry h^6 vs h^4) : $res"
case "$res" in NG*) status=1 ;; esac

# ---- 5 次の六面体 (216 節点、gmsh の hexa216 = 型 94) と角柱 (126 節点、prism126 = 型 106) ----
#
# 3 次 / 4 次と同じ形 (実測の表 HEX5_I / PRISM5_A、各方向 6 点)。表は gmsh の出力を分類する gmsh_hp_order.py で作り、
# 同じ分類が 3 次・4 次の表を全項再現することを先に確かめた。境界面は 36 節点四角形 (型 38) と 21 節点三角形。
#   (a) 平行平板の C が全桁、2.2 / バイナリ 4.1 で rlc.csv が一致、5 次の場の恒等式 (許容 1e-12、実測 4e-16 / 8e-15)。
#       **5 次の場は軸ごとの大きさで割る** (薄い箱で全体の大きさで割ると Z⁵ の項が 6e-6 しか効かず、積分点を 5 点に
#       落とす誤りが 1e-11 しか動かなかった、実測)
#   (b) 曲がった同軸 : 1/4 周 2 -> 4 分割で 六面体 166 倍・角柱 182 倍 (h⁶ 以上、実測)、同じ格子の 4 次の 14 / 13 倍よい
#   (c) 熱連成 : 片面を冷やす板が閉形式に機械精度 (四角形の面 / 三角形の面)
echo "[order-5 hex/prism] 216-node hexahedra / 126-node prisms (gmsh hexa216 / prism126)"
for m in box_hex5 box_hex5_bin_41 box_prism5 box_prism5_bin_41 coax_hex5a coax_hex5b coax_prism5a coax_prism5b slab_hex5 slab_prism5; do
	cp "$SRC/$m.msh" "$WORK/"
done
for m in box_hex5 box_prism5; do
	h3_c "$m" C
	compare "$m : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/h5_22.csv"
	rm -f "$WORK/rlc.csv"
	h3_c "${m}_bin_41" C
	grep -v '^title' "$WORK/rlc.csv" > "$WORK/h5_f.csv" 2> /dev/null
	if [ -s "$WORK/h5_22.csv" ] && cmp -s "$WORK/h5_22.csv" "$WORK/h5_f.csv"; then echo "  $m : 2.2 vs bin_41 : rlc.csv identical -> OK"
	else echo "  $m : 2.2 vs bin_41 : differ -> NG" >&2; status=1; fi
	h3_c "$m" P
	if grep -q '^\*\*\*' "$WORK/ofe.log" || ! grep -q "quintic field : phi" "$WORK/ofe.log"; then
		echo "  $m (analysis P) : the quintic-field identity failed or did not run -> NG" >&2; status=1
	else
		echo "  $m (analysis P) : linear and quintic field identities ($(awk '/quintic field : phi/ { print $NF }' "$WORK/ofe.log")) -> OK"
	fi
done
for k in hex prism; do
	for r in 4a 5a 5b; do
		sed -e "s/coax_hex2.msh/coax_${k}$r.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/h5cx.ofe"
		(cd "$WORK" && "$OFE" -n 2 h5cx.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  coax_${k}$r : the run failed -> NG" >&2; status=1; }
		eval "c_$r=\$(value_of C)"
	done
	compare "curved coax ($k, order 5, finer) : C' [F/m]" "$c_5b" "$cex" 1e-6
	res=$(awk -v a="$c_5a" -v b="$c_5b" -v t="$c_4a" -v e="$cex" 'BEGIN {
		ea = (a - e) / e; if (ea < 0) ea = -ea; eb = (b - e) / e; if (eb < 0) eb = -eb; et = (t - e) / e; if (et < 0) et = -et
		ok = (ea > 64 * eb) && (et > 5 * ea)
		printf "%s (order 5 : %.2e -> %.2e, ratio %.1f; order 4 on the coarse mesh %.2e)", ok ? "OK" : "NG", ea, eb, (eb > 0) ? ea / eb : 0, et }')
	echo "  curved coax ($k) : order 5 converges at h^6 or faster and beats order 4 on the same mesh : $res"
	case "$res" in NG*) status=1 ;; esac
done
for m in slab_hex5:8 slab_prism5:16; do
	g=${m%%:*}; nf=${m#*:}
	printf 'OpenFEM 1 0\ntitle = order-5 slab cooled on one face\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 5000 20 0 2e-3 0 1e-3 0 0\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$g" > "$WORK/h5th.ofe"
	th_run h5th.ofe
	compare "$g : bottom face cooled : T_max (parabola) [degC]" "$(th_t)" 125 1e-9
	compare "$g : bottom face cooled : T_mean [degC]" "$(t3_tm)" 123.333333333 1e-9
	th_nface "$g : convection on the bottom face only" "$nf"
	th_energy "$g"
done

# ---- 6 次 / 7 次の六面体 (hexa343 = 型 95 / hexa512 = 型 96) と角柱 (prism196 = 型 107 / prism288 = 型 108) ----
#
# 局所節点の並びは gmsh の並びの再帰の規則 (unstruct.c の hex_rule / prism_rule : 頂点、辺、面に 1 つ低い 2 次元の格子、内部に 2 つ
# 低い同じ形)。規則は gmsh の出力と 2〜8 次の全項で一致し (gmsh_hp_order.py)、起動時に 3〜5 次の実測の表と照合する。境界面の
# 四角形は 49 / 64 節点 (型 47 / 48)。格子はどれも gmsh 製 (box_hex.geo / box_prism.geo を 2 x 2 x 1 にしたもの、gmsh_coax_ho.py、
# gmsh_slab_ho.py、gmsh_bar_hex.py <out> p 2 1 2、gmsh_bar_prism.py <out> p 0.5e-3 1 y)。
#   (a) 平行平板の C が全桁、analysis = P の 6 次 / 7 次の場の恒等式 (X Z^p と X^p Y の項が各方向 p + 1 点の積分を検査する)
#   (b) 曲がった同軸 (1/4 周 2 分割) : 6 次が同じ格子の 5 次の 5 倍、7 次が 6 次の 3 倍よい (実測 13.5 / 13.9 倍、12 / 11 倍)
#   (c) 熱連成 : 片面を冷やす板が閉形式に 1e-9 (6 次)
#   (d) A (部分辺の Nedelec の 6 次 / 7 次、100 kHz の棒、粗い 2 x 1 x 2 / h = 0.5 mm) : 6 次が 5 次の 10 倍、7 次が 6 次の 10 倍よく
#       7 次は 1e-8 以内 (実測 六面体 −4.6e-6 → +1.8e-7 → +2.8e-9、角柱 −2.3e-6 → +8.3e-8 → −3.1e-10)。**7 次の反復解法は
#       収束しない** (20000 回で残差 9e-3、部分辺の基底の悪条件) ので、3 次以上のゲージの検査と同じく gauge = 1 + direct = 1 で解く
#   (e) 辺要素の自己検証 (E) : 6 次の六面体・角柱、7 次の六面体で (Pra) (Prb) が厳密
echo "[order-6/7 hex/prism] 343 / 512-node hexahedra and 196 / 288-node prisms (gmsh hexa343 / hexa512 / prism196 / prism288)"
for m in box_hex6 box_hex7 box_prism6 box_prism7 coax_hex6a coax_hex7a coax_prism6a coax_prism7a coax_hex5a coax_prism5a slab_hex6 slab_prism6 \
	bar_hex5c bar_hex6c bar_hex7c bar_prismy5c bar_prismy6c bar_prismy7c; do cp "$SRC/$m.msh" "$WORK/"; done
for m in box_hex6:sextic box_hex7:septic box_prism6:sextic box_prism7:septic; do
	g=${m%%:*}; w=${m#*:}
	h3_c "$g" C
	compare "$g : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	h3_c "$g" P
	if grep -q '^\*\*\*' "$WORK/ofe.log" || ! grep -q "$w field : phi" "$WORK/ofe.log"; then
		echo "  $g (analysis P) : the $w-field identity failed or did not run -> NG" >&2; status=1
		grep "field : \|volume\|^\*\*\*" "$WORK/ofe.log" | cut -c1-160 >&2
	else
		echo "  $g (analysis P) : linear and $w field identities ($(awk -v w="$w" '$0 ~ w " field : phi" { print $NF }' "$WORK/ofe.log")) -> OK"
	fi
done
for k in hex prism; do
	for r in 5a 6a 7a; do
		sed -e "s/coax_hex2.msh/coax_${k}$r.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/h67cx.ofe"
		(cd "$WORK" && "$OFE" -n 2 h67cx.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  coax_${k}$r : the run failed -> NG" >&2; status=1; }
		eval "c_$r=\$(value_of C)"
	done
	res=$(awk -v a="$c_5a" -v b="$c_6a" -v c="$c_7a" -v e="$cex" 'BEGIN {
		e5 = (a - e) / e; if (e5 < 0) e5 = -e5; e6 = (b - e) / e; if (e6 < 0) e6 = -e6; e7 = (c - e) / e; if (e7 < 0) e7 = -e7
		printf "%s (order 5 %.2e, order 6 %.2e, order 7 %.2e)", ((e5 > 5 * e6) && (e6 > 3 * e7)) ? "OK" : "NG", e5, e6, e7 }')
	echo "  curved coax ($k, same mesh) : order 6 beats order 5, order 7 beats order 6 : $res"
	case "$res" in NG*) status=1 ;; esac
done
for m in slab_hex6:8 slab_prism6:16; do
	g=${m%%:*}; nf=${m#*:}
	printf 'OpenFEM 1 0\ntitle = order-6 slab cooled on one face\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 5000 20 0 2e-3 0 1e-3 0 0\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$g" > "$WORK/h67th.ofe"
	th_run h67th.ofe
	compare "$g : bottom face cooled : T_max (parabola) [degC]" "$(th_t)" 125 1e-9
	compare "$g : bottom face cooled : T_mean [degC]" "$(t3_tm)" 123.333333333 1e-9
	th_nface "$g : convection on the bottom face only" "$nf"
	th_energy "$g"
done
set -- $(awk -v f=1e5 -f "$SRC/bar_eddy_z.awk"); hbre=$1; hble=$2
for k in hex prismy; do
	for o in 5 6 7; do
		grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="bar_${k}${o}c.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} /^analysis/{print "gauge = 1"; print "direct = 1"} {print}' > "$WORK/h67a.ofe"
		rm -f "$WORK/rlc.csv"
		(cd "$WORK" && "$OFE" -n 2 h67a.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || true
		set -- $(awk -F, '$1 == "Rf" && NF == 2 { f = 1; next } f && $1 == "1" { r = $2; exit } END { print (r == "") ? "x" : r }' "$WORK/rlc.csv" 2> /dev/null || echo x)
		eval "e_$o=\$(awk -v r=\"\$1\" -v re=\"\$hbre\" 'BEGIN { if (r == \"x\") { print 1; exit } d = r / re - 1; if (d < 0) d = -d; printf \"%.3e\", d }')"
		if [ "$o" = 7 ]; then
			# 直接解法のピボットの桁落ち (pv_check と同じ判定。pv_check はこの節より後ろで定義されている)
			res=$(awk '/smallest pivot \/ diagonal/ { v = $NF } END { if (v == "") { print "NG (no value)"; exit } printf "%s (%s)", (v + 0 > 1e-6) ? "OK" : "NG", v }' "$WORK/ofe.log")
			echo "  bar_${k}7c : gauge = 1 + direct = 1 : smallest LDL^T pivot / diagonal > 1e-6 (no null space left) : $res"
			case "$res" in NG*) status=1 ;; esac
		fi
	done
	res=$(awk -v a="$e_5" -v b="$e_6" -v c="$e_7" 'BEGIN { printf "%s (R : order 5 %.2e, order 6 %.2e, order 7 %.2e)", ((a > 10 * b) && (b > 10 * c) && (c < 1e-8)) ? "OK" : "NG", a, b, c }')
	echo "  A, $k bar (2 x 1 x 2), 100 kHz : order 6 beats 5, order 7 beats 6 by 10x, order 7 within 1e-8 of the 1-D exact solution : $res"
	case "$res" in NG*) status=1 ;; esac
done
cp "$SRC/edge_test.ofe" "$WORK/"
for c in "box_hex6 6" "box_hex7 7" "box_prism6 6"; do
	set -- $c
	sed "s/^mesh = .*/mesh = $1.msh/" "$WORK/edge_test.ofe" > "$WORK/h67e.ofe"
	(cd "$WORK" && "$OFE" -n 2 h67e.ofe > /dev/null 2>&1) || true
	np=$(grep -c "^  (Pr[ab]) .* passed$" "$WORK/ofe.log" || true)
	if [ "$np" = 2 ] && grep -q "order-$2 edge self test : passed" "$WORK/ofe.log"; then
		echo "  order-$2 edge self test (edge_test on $1) : (Pra) degree r-1, (Prb) + r x q : passed -> OK"
	else
		echo "  order-$2 edge self test (edge_test on $1) : $np of 2 identities passed -> NG" >&2; status=1
	fi
done
#   (f) 6 次 / 7 次の種別混在 (四面体 + 六面体 + 角柱、gmsh_bar_mix.py <out> p 1e-3 tri) : 四面体の 6 次以上の節点の表が
#       種別によらず用意されること。六面体・角柱のある格子では elem_finish が途中で return して表が 0 のままになり、正しい四面体を
#       「裏返り」として弾いていた (5 次以下は静的な表、六面体 + 角柱は四面体の表を使わないので素通りした)。体積と線形場の恒等式、
#       A は 6 次が 5 次の 10 倍よく厳密解に 1e-6 (実測 −2.6e-6 → +1.0e-7、手元で 7 次は −3.1e-10)
cp "$SRC/bar_mix_tri5c.msh" "$SRC/bar_mix_tri6c.msh" "$SRC/bar_mix_tri7c.msh" "$WORK/"
for o in 6 7; do
	grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="bar_mix_tri${o}c.msh" '/^mesh/{print "mesh = " m; next} /^analysis/{print "analysis = P"; next} {print}' > "$WORK/h67p.ofe"
	rm -f "$WORK/ofe.log"
	(cd "$WORK" && "$OFE" -n 2 h67p.ofe > /dev/null 2>&1) || true
	res=$(awk '/^  volume = /{ v = $3 } /linear field : phi/{ e = $NF } /normal end/{ n = 1 }
		END { d = v / 5e-10 - 1; if (d < 0) d = -d; ok = n && (v != "") && (e != "") && (d < 1e-9) && (e + 0 < 1e-11)
		printf "%s (volume %s, linear field %s)", ok ? "OK" : "NG", v, e }' "$WORK/ofe.log" 2> /dev/null || echo "NG (no log)")
	echo "  mixed tet + hex + prism, order $o (analysis P) : volume and linear field identity : $res"
	case "$res" in NG*) status=1 ;; esac
done
for o in 5 6; do
	grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="bar_mix_tri${o}c.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} /^analysis/{print "gauge = 1"; print "direct = 1"} {print}' > "$WORK/h67m.ofe"
	rm -f "$WORK/rlc.csv"
	(cd "$WORK" && "$OFE" -n 2 h67m.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || true
	if [ "$o" = 6 ]; then
		# 種別の混在では要素の自由度を最大 (六面体) にそろえる。詰め物の 0 を計算していないこと (答えは同じで 10 倍遅くなるだけ)
		res=$(awk '/padded size/ { v = $4 } END { printf "%s (%s %%)", ((v != "") && (v + 0 < 25)) ? "OK" : "NG", v }' "$WORK/ofe.log" 2> /dev/null || true)
		echo "  A, mixed tet + hex + prism bar, order 6 : the padding of the element matrices is skipped : ${res:-NG (no log)}"
		case "$res" in OK*) ;; *) status=1 ;; esac
	fi
	eval "m_$o=\$(awk -F, -v re=\"\$hbre\" '\$1 == \"Rf\" && NF == 2 { f = 1; next } f && \$1 == \"1\" { r = \$2; exit } END { if (r == \"\") { print 1; exit } d = r / re - 1; if (d < 0) d = -d; printf \"%.3e\", d }' \"\$WORK/rlc.csv\" 2> /dev/null || echo 1)"
done
res=$(awk -v a="$m_5" -v b="$m_6" 'BEGIN { printf "%s (R : order 5 %.2e, order 6 %.2e)", ((a > 10 * b) && (b < 1e-6)) ? "OK" : "NG", a, b }')
echo "  A, mixed tet + hex + prism bar, 100 kHz : order 6 beats 5 by 10x and is within 1e-6 of the exact solution : $res"
case "$res" in NG*) status=1 ;; esac
#   (g) DC の熱連成の 6 次 / 7 次 (箱、両方の電極がヒートシンク、α = 0) : T_mean = 20 + q t² / (12k)。7 次は厚さの中央に節点が
#       無いので T_max (節点の最大) は 25 にならない (20 + 5 x 48/49) — T_mean で見る
cp "$SRC/box_p6.msh" "$SRC/box_p7.msh" "$WORK/"
for m in box_p6 box_p7 box_hex7 box_prism7; do
	h2_ofe "$m" 100 'heatsink = 0 20\nheatsink = 1 20'
	compare "$m : thermal : T_mean = T_s + q t^2 / (12k) [degC]" "$(t3_tm)" 23.3333333333 1e-9
	th_energy "$m"
done

# ---- 高次の種別混在 (同じ次数の四面体・六面体・角柱) ----
#
# 面のトレースは三角形なら P_p、四角形なら Q_p なので、同じ次数の種別どうしは面で適合する
# (unstruct.c の elem_finish)。格子は gmsh 製 (gmsh_coaxmix_ho.py : 同軸の内側のリングを角柱、外側を
# 六面体 / gmsh_boxmix_ho.py : 下半分を角柱、上半分を四面体)。
#   (a) 角柱 + 六面体の曲がった同軸 : 2 次 h⁴ (比 15.5)、3 次 h⁴ 以上 (比 42、実測)
#   (b) 角柱 + 四面体の箱 : C が全桁、analysis = P の線形場の恒等式 (種別ごとの要素の行列の振り分け)
#   (c) 熱連成 : 三角形の露出面が四面体のものか角柱のものかで振り分ける (混在で初めて両方が出る)。
#       恒等式と露出面の数
#   (d) 弾く : 次数の違う種別、serendipity と完全 Lagrange の混在、四角形面を三角形で覆う界面
echo "[mixed high order] tetrahedra / hexahedra / prisms of the same order in one mesh"
for m in coaxmix2a coaxmix2b coaxmix3a coaxmix3b boxmix2 boxmix3 coaxmixt2a; do cp "$SRC/$m.msh" "$WORK/"; done
for o in 2 3; do
	for r in a b; do
		sed -e "s/coax_hex2.msh/coaxmix$o$r.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/mxcx.ofe"
		(cd "$WORK" && "$OFE" -n 2 mxcx.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  coaxmix$o$r : the run failed -> NG" >&2; status=1; }
		eval "c_$r=\$(value_of C)"
	done
	tol=$( [ $o = 2 ] && echo 5e-4 || echo 2e-5 )
	compare "prisms + hexahedra, curved coax (order $o, finer) : C' [F/m]" "$c_b" "$cex" "$tol"
	res=$(awk -v a="$c_a" -v b="$c_b" -v e="$cex" 'BEGIN { ea = (a - e) / e; if (ea < 0) ea = -ea; eb = (b - e) / e; if (eb < 0) eb = -eb
		printf "%s (%.2e -> %.2e, ratio %.1f)", (ea > 12 * eb) ? "OK" : "NG", ea, eb, (eb > 0) ? ea / eb : 0 }')
	echo "  prisms + hexahedra, curved coax (order $o) : C' converges at h^4 or faster : $res"
	case "$res" in NG*) status=1 ;; esac
done
for o in 2 3; do
	h3_c "boxmix$o" C
	compare "prisms + tetrahedra (order $o) : C (parallel plate) [F]" "$(value_of C)" 1.77083756e-13 1e-8
	h3_c "boxmix$o" P
	if grep -q '^\*\*\*' "$WORK/ofe.log" || ! grep -q "mixed, order $o) self test" "$WORK/ofe.log" || ! grep -q "linear field : .*rel. error" "$WORK/ofe.log"; then
		echo "  prisms + tetrahedra (order $o, analysis P) : the self test failed -> NG" >&2; status=1
	else
		echo "  prisms + tetrahedra (order $o, analysis P) : linear field identity ($(awk '/linear field : / { print $NF }' "$WORK/ofe.log")) -> OK"
	fi
done
# 六面体・角柱・四面体の 3 種別の棒 (角柱を挟む、bar_mix_tri3) も同じ恒等式。露出面の数は格子の面を数えた独立な値 (132)
cp "$SRC/bar_mix_tri3.msh" "$WORK/"
for m in boxmix2:36 boxmix3:36 coaxmix2a:48 coaxmix3a:48 bar_mix_tri3:132; do
	g=${m%%:*}; nf=${m#*:}
	printf 'OpenFEM 1 0\ntitle = mixed high-order thermal\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 4e-3 20\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nheatsink = 0 20\nconvection = 3000 20\nradiation = 0.5 20\ntemperature = 20\nthermal = 5\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$g" > "$WORK/mxth.ofe"
	th_run mxth.ofe
	th_energy "$g : convection + radiation"
	th_nface "$g : exposed faces (triangles of tetrahedra / prisms, quadrilaterals)" "$nf"
done
# (d)
awk '/^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 }
	e && ($2 == 13) { s = $1 " 6"; for (i = 3; i <= 3 + $3 + 6; i++) s = s " " $i; print s; next } { print }' "$SRC/coaxmix2a.msh" > "$WORK/mxx_ord.msh"
#     次数の違う種別は最高次数に上げる ([mixed orders])。角柱を 1 次に落とした同軸 : 角柱は 1 次の形のまま (内側の円が
#     8 角形、面積の等しい半径 0.949 a で C' −4.6% の見積もり) なので許容 5% (実測 −3.6%)
sed -e "s/coax_hex2.msh/mxx_ord.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/mxx_ord.ofe"
rm -f "$WORK/rlc.csv"
(cd "$WORK" && "$OFE" -n 2 mxx_ord.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  mxx_ord : the run failed -> NG" >&2; status=1; }
grep -q "^Mixed orders : 16 elements of order 1 and up raised to order 2" "$WORK/ofe.log" || { echo "  hex27 + prism6 : the prisms were not raised -> NG" >&2; status=1; }
compare "hex27 + prism6 raised to order 2 (prisms keep their first-order shape) : C' [F/m]" "$(value_of C)" "$cex" 5e-2
awk '/^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 }
	e && ($2 == 12) { s = $1 " 17"; for (i = 3; i <= 3 + $3 + 20; i++) s = s " " $i; print s; next } { print }' "$SRC/coaxmix2a.msh" > "$WORK/mxx_fam.msh"
#     serendipity と完全の混在も 27 節点に上げる : 27 節点の六面体から面心・体心を落とした格子を上げると元の格子に戻る
sed -e "s/coax_hex2.msh/mxx_fam.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/mxx_fam.ofe"
sed -e "s/coax_hex2.msh/coaxmix2a.msh/" "$SRC/coax_hex2.ofe" | awk '/^analysis/{print "analysis = C"; next} {print}' > "$WORK/mxx_fam0.ofe"
mx_same "hex20 + prism18 (serendipity and complete) raised to hex27" mxx_fam0.ofe mxx_fam.ofe
sed -e "s/coax_hex2.msh/coaxmixt2a.msh/" "$SRC/coax_hex2.ofe" > "$WORK/mxx_nc.ofe"
mesh_reject "prism quadrilaterals covered by tetrahedron triangles (order 2)" mxx_nc.ofe
(cd "$WORK" && "$OFE" -n 2 mxx_nc.ofe 2>&1 | grep -q "covered by triangular faces") || { echo "  *** rejected for a different reason" >&2; status=1; }

# ---- 交流の発熱 (thermal + analysis = A) ----
#
# 3 次元渦電流 (A-φ) の時間平均の損失 Q_e = ½ eᴴ T_e e (e = jωa + Gφ) で温度を解く。
# Σ Q_e = ½ Re(V I*) は連成系の行から厳密に出る (eddy3d.c の注釈) ので、
# エネルギーの恒等式がそのまま損失の積分の検査になる。電流は波高値。
echo "[thermal_ac] AC heating : eddy-current losses (A-phi) in the electro-thermal coupling"
# 熱の反復の 2 回目以降の A-φ は前の解から始める (solver_cocg_from)。働いていなくても・初期値の尺度を誤っても
# 答えは同じで遅くなるだけなので、COCG の平均の反復回数が最初の 1 回の 0.7 倍以下であることを見る
# (実測 0.44〜0.57。0 から始めると 1.0)
th_warm() {	# th_warm <ラベル>
	res=$(awk '/^  COCG : / { a = $5; b = $10; n++ } END { r = (a > 0) ? b / a : 9; printf "%s (first %d, average %.1f)", ((n == 1) && (r <= 0.7)) ? "OK" : "NG", a, b }' "$WORK/ofe.log")
	echo "  $1 : COCG starts from the previous solution (average / first <= 0.7) : $res"
	case "$res" in NG*) status=1 ;; esac
}
cp "$SRC/thermal_ac.ofe" "$SRC/bar_tet.msh" "$WORK/"
# (1) 100 Hz (表皮深さ 50mm ≫ 断面) : ω -> 0 で A-φ は DC の導電解析に帰着するので、
#     DC の熱連成 (thermal_tet.ofe、I = 7.5 A) と波高値 7.5√2 A の交流が一致する。
#     α = 4e-3 なので σ(T) を要素ごとに A-φ へ渡していなければ R が 9% ずれる。
#     許容 1e-8 : 低周波の A-φ と DC の差 (実測 9e-10)
th_run thermal_tet.ofe
rdc=$(th_r); tdc=$(th_t)
awk '/^analysis/{print "frequency = 100"; print "awall = 20"; print "analysis = A"; next}
	/^thermal/{print "thermal = 10.606601717798213"; next} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/tac_lf.ofe"
th_run tac_lf.ofe
compare "AC at 100 Hz (I = 7.5 sqrt 2 A peak) == DC thermal (7.5 A) : R [ohm]" "$(th_r)" "$rdc" 1e-8
compare "AC at 100 Hz == DC thermal : T_max [degC]" "$(th_t)" "$tdc" 1e-8
th_energy "AC at 100 Hz (joule = I^2 R / 2 with the peak current)"
# (2) 100 kHz の銅の棒 (thermal_ac.ofe、表皮深さ 0.21mm)、α = 0。
#     R・X は熱連成なしの A (bar_eddy.ofe と同じ格子・材料) と一致し、中央の断面の
#     表面と中心の温度差が表皮効果の発熱分布の Fourier 級数解 (ac_heat.awk) に合う。
#     損失を要素で一様に配ったり (分布を潰す)、e の Gφ の符号を誤ると差が崩れる。
#     許容 0.3% : 24 分割で +0.17% (12 / 24 / 48 分割で +0.35 / +0.17 / +0.05%、実測)
awk '/^tempco/{print "tempco = 2 0 0"; next} /^thermal/{print "thermal = 100"; print "fieldout = 1"; next} {print}' \
	"$SRC/thermal_ac.ofe" > "$WORK/tac_a0.ofe"
th_run tac_a0.ofe
ra0=$(th_r)
xa0=$(awk '/^  X = / { print $3; exit }' "$WORK/ofe.log")
tma0=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
th_energy "AC, 100 kHz, alpha = 0"
dfe=$(awk -v xc=1e-3 -v z1=0 -v z2=0.5e-3 '
	/^POINTS/ { np = $2; pt = 1; n = 0; next }
	pt { for (i = 1; i <= NF; i++) { c[n] = $i; n++ } if (n >= 3 * np) pt = 0; next }
	/^SCALARS T / { st = 1; m = 0; next }
	st && /^LOOKUP/ { next }
	st && (NF != 1) { st = 0; next }
	st { x = c[3 * m]; z = c[3 * m + 2]; if (((x - xc) ^ 2 < 1e-18) && ((z - z1) ^ 2 < 1e-18)) { s1 += $1; n1++ } if (((x - xc) ^ 2 < 1e-18) && ((z - z2) ^ 2 < 1e-18)) { s2 += $1; n2++ } m++; if (m >= np) st = 0 }
	END { if ((n1 > 0) && (n2 > 0)) printf "%.12e", s1 / n1 - s2 / n2 }' "$WORK/ofe_field.vtk")
set -- $(awk -v f=1e5 -v sig=5.8e7 -v k=400 -v I=100 -v R="$ra0" -f "$SRC/ac_heat.awk")
compare "AC, 100 kHz : T(L/2, surface) - T(L/2, centre) vs Fourier series [K]" "$dfe" "$1" 0.003
compare "AC, 100 kHz : volume-mean temperature rise == q L^2 / (12 k) [K]" \
	"$(awk -v t="$tma0" 'BEGIN { printf "%.12e", t - 20 }')" "$2" 0.003
awk '!/^tempco|^kthermal|^heatsink|^temperature|^thermal/' "$SRC/thermal_ac.ofe" > "$WORK/tac_unc.ofe"
th_run tac_unc.ofe
zline=$(awk '/Z\(1,1\)/ { print; exit }' "$WORK/ofe.log")
compare "AC, alpha = 0 : R == the uncoupled A [ohm]" "$ra0" "$(echo "$zline" | awk '{ print $3 }')" 1e-6
compare "AC, alpha = 0 : X == the uncoupled A [ohm]" "$xa0" "$(echo "$zline" | awk '{ print $4 }' | tr -d '+')" 1e-6
# (3) α > 0 (thermal_ac.ofe) : 恒等式と収束。断熱の棒の過渡 (CN) で発熱 = 蓄熱
th_run thermal_ac.ofe
th_warm "thermal_ac (order 1)"
th_energy "thermal_ac (alpha = 3.9e-3, 300 A peak)"
# 前の解から始めると打ち切りの誤差が履歴に依って揺れるので、内側の許容を熱の許容より 1 桁小さくしないと
# dR/R が止まり「熱暴走」と誤って止まる (10 MHz・940 A で 26 回 -> 200 回でも終わらない、実測)。
# th_warm の平均の回数はそのとき逆に良く見えるので、外側の反復回数を見る
awk '/^frequency/{print "frequency = 1e7"; next} /^thermal/{print "thermal = 940"; next} {print}' \
	"$SRC/thermal_ac.ofe" > "$WORK/tac_hot.ofe"
th_run tac_hot.ofe
if awk '/converged in/ { for (i = 1; i < NF; i++) if ($i == "in") n = $(i + 1) } END { exit !((n > 0) && (n <= 35)) }' "$WORK/ofe.log"; then
	echo "  thermal_ac (10 MHz, 940 A) : $(grep -o 'converged in [0-9]*' "$WORK/ofe.log" | head -1) iterations (<= 35) : OK"
else
	echo "  thermal_ac (10 MHz, 940 A) : the thermal loop stalls : NG" >&2; status=1
fi
compare "thermal_ac : R rises above the alpha = 0 value by the heating [ohm]" \
	"$(awk -v a="$(th_r)" -v b="$ra0" 'BEGIN { printf "%.12e", ((a > b) ? 1 : 0) }')" 1 0
awk '/^heatsink/{next} /^thermal/{print; print "heatcap = 2 3.45e6"; print "transient = 0.01 20 0.5"; next} {print}' \
	"$SRC/thermal_ac.ofe" > "$WORK/tac_tr.ofe"
th_run tac_tr.ofe
th_balance "thermal_ac, adiabatic transient (CN)"
# (2b) 10 節点四面体 (bar_tet2.msh) の交流の発熱 : 2 次の Nedelec (eddy3d_p2.c)。損失 ½σ|e|² を組み立てと同じ
#      積分点で節点の形状関数に掛けるので Σf = ½I²R が厳密。
#      1 Hz (表皮効果の補正 3e-10) の交流が同じ格子の DC の熱連成に 1e-8 で一致し、100 kHz・α = 0 では R が
#      熱連成なしの 2 次の A に一致、中央の断面の温度差が Fourier 級数解に 0.1% 以内 (実測 +0.031%、1 次 +0.17%)
cp "$SRC/bar_tet2.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_tet2.msh/' "$SRC/thermal_ac.ofe" > "$WORK/tac2.ofe"
awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} /^thermal/{print "thermal = 7.5"; next} {print}' "$WORK/tac2.ofe" > "$WORK/tac2_dc.ofe"
th_run tac2_dc.ofe
rdc2=$(th_r); tdc2=$(th_t)
awk '/^frequency/{print "frequency = 1"; next} /^thermal/{print "thermal = 10.606601717798213"; next} {print}' "$WORK/tac2.ofe" > "$WORK/tac2_lf.ofe"
th_run tac2_lf.ofe
compare "10-node tets : AC at 1 Hz (7.5 sqrt 2 A peak) == DC thermal (7.5 A) : R [ohm]" "$(th_r)" "$rdc2" 1e-8
compare "10-node tets : AC at 1 Hz == DC thermal : T_max [degC]" "$(th_t)" "$tdc2" 1e-8
th_energy "10-node tets, AC at 1 Hz"
awk '/^tempco/{print "tempco = 2 0 0"; next} /^thermal/{print "thermal = 100"; print "fieldout = 1"; next} {print}' "$WORK/tac2.ofe" > "$WORK/tac2_a0.ofe"
th_run tac2_a0.ofe
ra02=$(th_r)
tma02=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
th_energy "10-node tets, AC, 100 kHz, alpha = 0"
dfe2=$(awk -v xc=1e-3 -v z1=0 -v z2=0.5e-3 '
	/^POINTS/ { np = $2; pt = 1; n = 0; next }
	pt { for (i = 1; i <= NF; i++) { c[n] = $i; n++ } if (n >= 3 * np) pt = 0; next }
	/^SCALARS T / { st = 1; m = 0; next }
	st && /^LOOKUP/ { next }
	st && (NF != 1) { st = 0; next }
	st { x = c[3 * m]; z = c[3 * m + 2]; if (((x - xc) ^ 2 < 1e-18) && ((z - z1) ^ 2 < 1e-18)) { s1 += $1; n1++ } if (((x - xc) ^ 2 < 1e-18) && ((z - z2) ^ 2 < 1e-18)) { s2 += $1; n2++ } m++; if (m >= np) st = 0 }
	END { if ((n1 > 0) && (n2 > 0)) printf "%.12e", s1 / n1 - s2 / n2 }' "$WORK/ofe_field.vtk")
set -- $(awk -v f=1e5 -v sig=5.8e7 -v k=400 -v I=100 -v R="$ra02" -f "$SRC/ac_heat.awk")
compare "10-node tets, AC, 100 kHz : T(L/2, surface) - T(L/2, centre) vs Fourier series [K]" "$dfe2" "$1" 1e-3
compare "10-node tets, AC, 100 kHz : volume-mean temperature rise == q L^2 / (12 k) [K]" \
	"$(awk -v t="$tma02" 'BEGIN { printf "%.12e", t - 20 }')" "$2" 1e-6
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_tet2.msh"; next} {print}' > "$WORK/tac2_unc.ofe"
th_run tac2_unc.ofe
compare "10-node tets, AC, alpha = 0 : R == the uncoupled second-order A [ohm]" "$ra02" \
	"$(awk '/Z\(1,1\)/ { print $3; exit }' "$WORK/ofe.log")" 1e-6
awk '/^heatsink/{next} /^thermal/{print; print "heatcap = 2 3.45e6"; print "transient = 0.01 20 0.5"; next} {print}' \
	"$WORK/tac2.ofe" > "$WORK/tac2_tr.ofe"
th_run tac2_tr.ofe
th_balance "10-node tets, AC (alpha = 3.9e-3), adiabatic transient (CN)"
# (2c) 3 次の四面体 (bar_ho3.msh) の交流の発熱 : 次数 r の Nedelec (eddy3d_pr.c)。2 次と同じ形 (損失を組み立てと同じ積分点で
#      節点の形状関数に掛けるので Σf = ½I²R が厳密)。1 Hz の交流 = DC の熱連成 (1e-8)、α = 0 で R = 熱連成なしの 3 次の A、
#      体積平均の温度上昇 = q L²/(12 k) (格子は gmsh の非構造なので断面の点の温度差は見ない)
cp "$SRC/bar_ho3.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_ho3.msh/' "$SRC/thermal_ac.ofe" > "$WORK/tac3.ofe"
awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} /^thermal/{print "thermal = 7.5"; next} {print}' "$WORK/tac3.ofe" > "$WORK/tac3_dc.ofe"
th_run tac3_dc.ofe
rdc3=$(th_r); tdc3=$(th_t)
awk '/^frequency/{print "frequency = 1"; next} /^thermal/{print "thermal = 10.606601717798213"; next} {print}' "$WORK/tac3.ofe" > "$WORK/tac3_lf.ofe"
th_run tac3_lf.ofe
compare "order-3 tets : AC at 1 Hz (7.5 sqrt 2 A peak) == DC thermal (7.5 A) : R [ohm]" "$(th_r)" "$rdc3" 1e-8
compare "order-3 tets : AC at 1 Hz == DC thermal : T_max [degC]" "$(th_t)" "$tdc3" 1e-8
th_energy "order-3 tets, AC at 1 Hz"
awk '/^tempco/{print "tempco = 2 0 0"; next} /^thermal/{print "thermal = 100"; next} {print}' "$WORK/tac3.ofe" > "$WORK/tac3_a0.ofe"
th_run tac3_a0.ofe
ra03=$(th_r)
tma03=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
th_energy "order-3 tets, AC, 100 kHz, alpha = 0"
set -- $(awk -v f=1e5 -v sig=5.8e7 -v k=400 -v I=100 -v R="$ra03" -f "$SRC/ac_heat.awk")
compare "order-3 tets, AC, 100 kHz : volume-mean temperature rise == q L^2 / (12 k) [K]" \
	"$(awk -v t="$tma03" 'BEGIN { printf "%.12e", t - 20 }')" "$2" 1e-6
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_ho3.msh"; next} {print}' > "$WORK/tac3_unc.ofe"
th_run tac3_unc.ofe
compare "order-3 tets, AC, alpha = 0 : R == the uncoupled order-3 A [ohm]" "$ra03" \
	"$(awk '/Z\(1,1\)/ { print $3; exit }' "$WORK/ofe.log")" 1e-6
# (2d) 3 次の六面体 (bar_hex3.msh) の交流の発熱 : 部分辺の Nedelec (eddy3d_pr.c の六面体の分岐)。(2c) と同じ 4 つの検査
cp "$SRC/bar_hex3.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_hex3.msh/' "$SRC/thermal_ac.ofe" > "$WORK/tach.ofe"
awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} /^thermal/{print "thermal = 7.5"; next} {print}' "$WORK/tach.ofe" > "$WORK/tach_dc.ofe"
th_run tach_dc.ofe
rdch=$(th_r); tdch=$(th_t)
awk '/^frequency/{print "frequency = 1"; next} /^thermal/{print "thermal = 10.606601717798213"; next} {print}' "$WORK/tach.ofe" > "$WORK/tach_lf.ofe"
th_run tach_lf.ofe
compare "order-3 hexahedra : AC at 1 Hz (7.5 sqrt 2 A peak) == DC thermal (7.5 A) : R [ohm]" "$(th_r)" "$rdch" 1e-8
compare "order-3 hexahedra : AC at 1 Hz == DC thermal : T_max [degC]" "$(th_t)" "$tdch" 1e-8
th_energy "order-3 hexahedra, AC at 1 Hz"
awk '/^tempco/{print "tempco = 2 0 0"; next} /^thermal/{print "thermal = 100"; next} {print}' "$WORK/tach.ofe" > "$WORK/tach_a0.ofe"
th_run tach_a0.ofe
ra0h=$(th_r)
tma0h=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
th_energy "order-3 hexahedra, AC, 100 kHz, alpha = 0"
set -- $(awk -v f=1e5 -v sig=5.8e7 -v k=400 -v I=100 -v R="$ra0h" -f "$SRC/ac_heat.awk")
compare "order-3 hexahedra, AC, 100 kHz : volume-mean temperature rise == q L^2 / (12 k) [K]" \
	"$(awk -v t="$tma0h" 'BEGIN { printf "%.12e", t - 20 }')" "$2" 1e-6
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_hex3.msh"; next} {print}' > "$WORK/tach_unc.ofe"
th_run tach_unc.ofe
compare "order-3 hexahedra, AC, alpha = 0 : R == the uncoupled order-3 A [ohm]" "$ra0h" \
	"$(awk '/Z\(1,1\)/ { print $3; exit }' "$WORK/ofe.log")" 1e-6
# (2e) 高次の交流の発熱の直接解法 (gauge = 1 + direct = 1)。ゲージ固定と分解は周波数領域の A と同じ経路で、Z と損失はゲージに
#      依らないので反復解法 (gauge = 0) と一致する : 2 次 / 3 次の四面体、3 次の六面体・角柱・混在、熱の過渡解析、B-H の層。
#      6 次は反復解法では 100 秒でも終わらない (部分辺の基底の悪条件) ので直接解法だけで、α = 0 の R を 1 次元の厳密解と比べる (実測 +1.8e-7)
cp "$SRC/bar_tet2c.msh" "$SRC/bar_ho3c.msh" "$SRC/bar_hex3.msh" "$SRC/bar_prismy3.msh" "$SRC/bar_mix_hp3.msh" "$SRC/bar_hex6c.msh" \
	"$SRC/bar_air_ho3c.msh" "$WORK/"
tacd_run() {	# tacd_run <入力> <0 | 1 (gauge = 1 + direct = 1)>
	awk -v g="$2" '/^analysis/ && (g > 0) { print "gauge = 1"; print "direct = 1" } {print}' "$WORK/$1" > "$WORK/tacd.ofe"
	th_run tacd.ofe
}
for m in bar_tet2c bar_ho3c bar_hex3 bar_prismy3 bar_mix_hp3; do
	grep -v '^#' "$SRC/thermal_ac.ofe" | sed "s/^mesh = .*/mesh = $m.msh/" > "$WORK/tacd_in.ofe"
	tacd_run tacd_in.ofe 0
	th_warm "AC heating, $m"
	r0=$(th_r); t0=$(th_t)
	tacd_run tacd_in.ofe 1
	compare "AC heating, $m : gauge = 1 + direct = 1 == iterative : R [ohm]" "$(th_r)" "$r0" 1e-8
	compare "AC heating, $m : gauge = 1 + direct = 1 == iterative : T_max [degC]" "$(th_t)" "$t0" 1e-8
	th_energy "AC heating, $m, direct"
	# 黙って反復解法に落ちていないこと + ゲージの零空間が残っていないこと (ピボットの桁落ち)
	res=$(awk '/smallest pivot \/ diagonal/ { v = $NF; n++ } END { printf "%s (%s, %d report)", ((n == 1) && (v + 0 > 1e-6)) ? "OK" : "NG", v, n }' "$WORK/ofe.log")
	echo "  AC heating, $m : LDL^T was used, smallest pivot / diagonal > 1e-6 : $res"
	case "$res" in NG*) status=1 ;; esac
done
grep -v '^#' "$SRC/thermal_ac.ofe" | awk '/^mesh/{print "mesh = bar_hex3.msh"; next} /^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 1e-3 5 0.5"; next} {print}' > "$WORK/tacd_in.ofe"
tacd_run tacd_in.ofe 0
t0=$(th_t)
tacd_run tacd_in.ofe 1
compare "AC heating, bar_hex3, transient (CN) : direct == iterative : T_max(t_end) [degC]" "$(th_t)" "$t0" 1e-8
th_balance "AC heating, bar_hex3, transient (CN), direct"
grep -v '^#' "$SRC/bar_air_bh.ofe" | awk '/^mesh/{print "mesh = bar_air_ho3c.msh"; next} /^current/{next} /^analysis/{print "tempco = 2 3.9e-3 20"; print "kthermal = 2 400"; print "heatsink = 0 20"; print "heatsink = 1 20"; print "temperature = 20"; print "thermal = 200"} {print}' > "$WORK/tacd_in.ofe"
tacd_run tacd_in.ofe 0
r0=$(th_r); t0=$(th_t)
tacd_run tacd_in.ofe 1
compare "AC heating, B-H layer (order-3 tets) : direct == iterative : R [ohm]" "$(th_r)" "$r0" 1e-7
compare "AC heating, B-H layer (order-3 tets) : direct == iterative : T_max [degC]" "$(th_t)" "$t0" 1e-7
grep -v '^#' "$SRC/thermal_ac.ofe" | awk '/^mesh/{print "mesh = bar_hex6c.msh"; next} /^tempco/{print "tempco = 2 0 0"; next} {print}' > "$WORK/tacd_in.ofe"
tacd_run tacd_in.ofe 1
compare "AC heating, order-6 hexahedra, alpha = 0, direct : R == the 1-D exact solution [ohm]" "$(th_r)" "$(awk -v f=1e5 -f "$SRC/bar_eddy_z.awk" | awk '{print $1}')" 1e-6
th_energy "AC heating, order-6 hexahedra, direct"
# 7 次の種別混在 : 行列の条件が悪く、R が分解の丸めで 1e-9 前後揺れる。**熱の反復の許容を分解の真の残差から決めないと終わらない**
# (許容 1e-10 のままだと、偶然その下に入るまで続く : 7.5 A で 13 回、30 A では 15 回でも終わらない、実測)。
# 温度がほとんど上がらない 7.5 A で外側の反復の回数を見る (実測 3 回、上限 8)
grep -v '^#' "$SRC/thermal_ac.ofe" | awk '/^mesh/{print "mesh = bar_mix_tri7c.msh"; next} {print}' > "$WORK/tacd_in.ofe"
# 時間でなく反復の上限 (8 回) で止める (macOS に timeout コマンドは無い)
awk '/^analysis/ { print "gauge = 1"; print "direct = 1" } /^thermal/ { print "thermal = 7.5 8"; next } {print}' "$WORK/tacd_in.ofe" > "$WORK/tacd.ofe"
rm -f "$WORK/ofe.log"
(cd "$WORK" && "$OFE" -n 2 tacd.ofe > /dev/null 2>&1) || true
res=$(awk 'NF == 4 && $1 ~ /^[0-9]+$/ && $4 ~ /e[-+]/ { n = $1 } /normal end/ { e = 1 } END { printf "%s (%d iterations)", (e && (n > 1) && (n <= 8)) ? "OK" : "NG", n }' "$WORK/ofe.log" 2> /dev/null || true)
echo "  AC heating, order-7 mixed mesh, direct : the outer iteration stops at the accuracy of the factorization : ${res:-NG (no log)}"
case "$res" in OK*) ;; *) status=1 ;; esac
# (4) 弾くべき入力
# (定常の掃引は解く : [frequencysweep + bh / thermal]。過渡解析との併用だけ弾く)
awk '/^frequency/{print "frequencysweep = 1e4 1e5"; next} /^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 1e-3 2"; next} {print}' "$SRC/thermal_ac.ofe" > "$WORK/tacx_sw.ofe"
th_reject "transient AC heating with frequencysweep" tacx_sw.ofe "thermal with transient cannot be combined with frequencysweep"
# (非線形 (B-H) の磁性体は 1 次の辺要素なら解く : 下の (5)。2 次 / 3 次以上の辺要素と F は弾く)
awk '/^analysis/{print "analysis = A"; print "frequency = 1e3"; next} {print}' "$SRC/thermal_bar.ofe" > "$WORK/tacx_grid.ofe"
th_reject "AC heating on the structured grid" tacx_grid.ofe "requires an unstructured mesh"
# (5) 六面体・角柱 (辺要素の種別に依らない損失 ½ eᴴ T_e e)。awall の四角形面が要る
#     (無いと非受動 R になる。edge.c の注釈)。σ = 1e6 の棒 (表皮深さ 50mm) なら 100 Hz の
#     A は DC の熱連成と 7e-10 で一致 (許容 1e-8)。混在 (六面体 + 角柱) は界面で損失を要素で
#     一様に配る近似が DC の積分点の重みと 2e-8 違うので恒等式だけ
cp "$SRC/bar_hex.msh" "$SRC/bar_prism.msh" "$SRC/bar_hexprism.msh" "$SRC/bar_hex12.msh" "$SRC/ac_heat.awk" "$WORK/"
for m in bar_hex bar_prism bar_hexprism; do
	awk -v m="$m" '/^mesh/{print "mesh = " m ".msh"; next} /^region/{print; print "region = 2 2"; next}
		/^thermal/{print "thermal = 3"; next} {print}' "$SRC/thermal_tet.ofe" > "$WORK/tach_dc.ofe"
	th_run tach_dc.ofe
	rdc=$(th_r); tdc=$(th_t)
	awk '/^analysis/{print "frequency = 100"; print "awall = 20"; print "analysis = A"; next}
		/^thermal/{print "thermal = 4.242640687119285"; next} {print}' "$WORK/tach_dc.ofe" > "$WORK/tach_lf.ofe"
	th_run tach_lf.ofe
	if [ "$m" != bar_hexprism ]; then
		compare "$m : AC at 100 Hz (I = 3 sqrt 2 A peak) == DC thermal (3 A) : R [ohm]" "$(th_r)" "$rdc" 1e-8
		compare "$m : AC at 100 Hz == DC thermal : T_max [degC]" "$(th_t)" "$tdc" 1e-8
	fi
	th_energy "$m : AC at 100 Hz"
done
#     100 kHz の銅の棒 (bar_hex.msh、thermal_ac.ofe と同じ形)、α = 0 : 表面と中心の温度差の
#     Fourier 級数解との誤差が h² で縮む (12 -> 24 分割で比 4.04、24 で -1.1%、48 で -0.26%、
#     実測。六面体は損失を 8 節点に一様に配るので四面体より定数が大きい)。体積平均の
#     温度上昇は 0.3% で一致
tach_dt() {	# tach_dt <格子> -> "表面と中心の温度差 Fourier の値 平均の上昇 閉形式"
	awk -v m="$1" '/^mesh/{print "mesh = " m ".msh"; next} /^region/{print; print "region = 2 2"; next}
		/^tempco/{print "tempco = 2 0 0"; next} /^thermal/{print "thermal = 100"; print "fieldout = 1"; next} {print}' \
		"$SRC/thermal_ac.ofe" > "$WORK/tach_a0.ofe"
	th_run tach_a0.ofe
	fd=$(awk -v xc=1e-3 -v z1=0 -v z2=0.5e-3 '
		/^POINTS/ { np = $2; pt = 1; n = 0; next }
		pt { for (i = 1; i <= NF; i++) { c[n] = $i; n++ } if (n >= 3 * np) pt = 0; next }
		/^SCALARS T / { st = 1; m = 0; next }
		st && /^LOOKUP/ { next }
		st && (NF != 1) { st = 0; next }
		st { x = c[3 * m]; z = c[3 * m + 2]; m++; if (m >= np) st = 0 }
		st && ((x - xc) ^ 2 < 1e-18) && ((z - z1) ^ 2 < 1e-18) { s1 += $1; n1++ }
		st && ((x - xc) ^ 2 < 1e-18) && ((z - z2) ^ 2 < 1e-18) { s2 += $1; n2++ }
		END { if ((n1 > 0) && (n2 > 0)) printf "%.12e", s1 / n1 - s2 / n2 }' "$WORK/ofe_field.vtk")
	tm=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
	set -- $(awk -v f=1e5 -v sig=5.8e7 -v k=400 -v I=100 -v R="$(th_r)" -f "$SRC/ac_heat.awk")
	echo "$fd $1 $(awk -v t="$tm" 'BEGIN { printf "%.12e", t - 20 }') $2"
}
set -- $(tach_dt bar_hex12); d12=$1; f12=$2
set -- $(tach_dt bar_hex); d24=$1; f24=$2
compare "hexahedra, 100 kHz : volume-mean temperature rise == q L^2 / (12 k) [K]" "$3" "$4" 0.003
res=$(awk -v a="$d12" -v fa="$f12" -v b="$d24" -v fb="$f24" 'BEGIN {
	e1 = (a - fa) / fa; if (e1 < 0) e1 = -e1
	e2 = (b - fb) / fb; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.2f)", ((e2 < 0.02) && (q > 3.6) && (q < 4.6)) ? "OK" : "NG", e1, e2, q }')
echo "  hexahedra, 100 kHz : surface - centre temperature vs Fourier series, h^2 (12 -> 24 cells) : $res"
case "$res" in NG*) status=1 ;; esac
# (5) 非線形 (B-H) の磁性体の交流の発熱 (誘導加熱。1 次の辺要素の A)。熱連成の各回の σ(T) で実効磁気抵抗率の反復を
#     収束するまで解く (入れ子、前の回の ν から始める)。bar_air_bh (導体の上に非導電の非線形の層、100 Hz、200 A):
#     ・α = 0 : R・L が熱連成なしの非線形の A (current = 200) と ν の許容 (1e-7) の範囲で一致
#     ・α = 3.9e-3 : 層の H は Ampère で I だけで決まる (σ に依らない) ので、層を閉形式の μr_eff (bar_layer.awk) の
#       線形にした熱連成と R・T_max が一致する (実測 1e-10。σ(T) と ν の入れ子の検査)
#     ・I²R = 場の積分 = 出ていく熱。断面 2 次元の F と高次の辺要素は線形のみ (入力エラー)
cp "$SRC/bar_air_bh.ofe" "$SRC/bar_air.msh" "$WORK/"
grep -v '^#' "$SRC/bar_air_bh.ofe" | awk '/^current/{next} /^analysis/{print "kthermal = 2 400"; print "heatsink = 0 20"; print "heatsink = 1 20"; print "temperature = 20"; print "thermal = 200"} {print}' > "$WORK/tacb_a0.ofe"
th_run tacb_a0.ofe
th_energy "B-H layer, alpha = 0"
(cd "$WORK" && "$OFE_POST" > /dev/null 2>&1)
set -- $(awk -F, '$1 == "Rf" { a = 1; next } a == 1 && $1 == "1" { r = $2; a = 0 } $1 == "Lf" { b = 1; next } b == 1 && $1 == "1" { l = $2; b = 0 } END { printf "%s %s", r, l }' "$WORK/rlc.csv")
rth=$1; lth=$2
(cd "$WORK" && "$OFE" -n 2 bar_air_bh.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  bar_air_bh : the run failed -> NG" >&2; status=1; }
set -- $(awk -F, '$1 == "Rf" { a = 1; next } a == 1 && $1 == "1" { r = $2; a = 0 } $1 == "Lf" { b = 1; next } b == 1 && $1 == "1" { l = $2; b = 0 } END { printf "%s %s", r, l }' "$WORK/rlc.csv")
compare "B-H layer, alpha = 0 : thermal R == the uncoupled nonlinear A (200 A) [ohm]" "$rth" "$1" 1e-7
compare "B-H layer, alpha = 0 : thermal L == the uncoupled nonlinear A (200 A) [H]" "$lth" "$2" 1e-7
awk '/^analysis/{print "tempco = 2 3.9e-3 20"} {print}' "$WORK/tacb_a0.ofe" > "$WORK/tacb_a1.ofe"
th_run tacb_a1.ofe
th_energy "B-H layer, alpha = 3.9e-3"
rnl=$(th_r); tnl=$(th_t)
mueff=$(awk -v f=1e2 -v mode=nl -v I=200 -f "$SRC/bar_layer.awk" | awk '{ print $4 }')
awk -v mu="$mueff" '/^bh = 3/{ if (!d) { print "mur = 3 " mu; d = 1 } next } {print}' "$WORK/tacb_a1.ofe" > "$WORK/tacb_lin.ofe"
th_run tacb_lin.ofe
compare "B-H layer, alpha = 3.9e-3 : R == the linear layer of mu_eff (closed form) [ohm]" "$rnl" "$(th_r)" 1e-7
compare "B-H layer, alpha = 3.9e-3 : T_max == the linear layer of mu_eff [degC]" "$tnl" "$(th_t)" 1e-7
#     ・導体が非線形 (10 Hz、0.5 A、B が表皮効果で厚さ方向に変わるので ν が σ(T) に依る)、k = 1e5 で側面の対流だけで冷やすと
#       温度が一様になる : R が熱連成なしの非線形の A を temperature = T_mean で解いた値に一致 (1e-6、実測 6e-8)。
#       **ν を熱連成の最初の回で凍らせる誤り (R +9.5e-5) はここでだけ落ちる** (層の H は σ に依らないので上の 2 つは素通り)。
#       外側の許容は内側の ν の許容 (1e-7) の 10 倍に自動で緩める (同じ 1e-10 のままだと dR/R が 1e-8 で停滞した)
grep -v '^#' "$SRC/bar_air_bh.ofe" | awk '/^bh = 3/{sub(/^bh = 3/, "bh = 2")} /^frequency/{print "frequency = 10"; next} /^current/{next}
	/^analysis/{print "tempco = 2 3.9e-3 20"; print "kthermal = 2 1e5"; print "convection = 0.1 20"; print "temperature = 20"; print "thermal = 0.5"} {print}' > "$WORK/tacb_c.ofe"
th_run tacb_c.ofe
rc=$(th_r)
tmc=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
grep -v '^#' "$SRC/bar_air_bh.ofe" | awk -v t="$tmc" '/^bh = 3/{sub(/^bh = 3/, "bh = 2")} /^frequency/{print "frequency = 10"; next}
	/^current/{print "current = 0.5"; next} /^analysis/{print "tempco = 2 3.9e-3 20"; print "temperature = " t} {print}' > "$WORK/tacb_cu.ofe"
(cd "$WORK" && "$OFE" -n 2 tacb_cu.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  tacb_cu : the run failed -> NG" >&2; status=1; }
compare "B-H conductor, uniform temperature : thermal R == the uncoupled nonlinear A at T_mean [ohm]" "$rc" \
	"$(awk -F, '$1 == "Rf" { a = 1; next } a == 1 && $1 == "1" { print $2; exit }' "$WORK/rlc.csv")" 1e-6
cp "$SRC/bar_air_p2.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_air_p2.msh/' "$WORK/tacb_a0.ofe" > "$WORK/tacbx_p2.ofe"
#     ・2 次 (bar_air_p2、eddy3d_p2.c) と 3 次 (bar_air_ho3c、eddy3d_pr.c) の辺要素も同じ入れ子 (ν は積分点ごと) : α = 0 の熱連成が
#       非連成の非線形の A と一致、導体が非線形で温度が一様な棒が temperature = T_mean の非連成の A と一致 (2 次 9e-8、
#       3 次は CI の時間のため ν の許容を 1e-5 にして 4.4e-6 ≤ 3e-5。ν を最初の回で凍らせる誤りは 1e-4 動く)
cp "$SRC/bar_air_p2.msh" "$SRC/bar_air_ho3c.msh" "$WORK/"
tacb_rf() { awk -F, '$1 == "Rf" { a = 1; next } a == 1 && $1 == "1" { print $2; exit }' "$WORK/rlc.csv"; }
for m in bar_air_p2 bar_air_ho3c; do
	sed "s/^mesh = .*/mesh = $m.msh/" "$WORK/tacb_a0.ofe" > "$WORK/tacbh_a0.ofe"
	(cd "$WORK" && "$OFE" -n 2 tacbh_a0.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  $m tacbh_a0 : the run failed -> NG" >&2; status=1; }
	r0=$(tacb_rf)
	grep -v '^#' "$SRC/bar_air_bh.ofe" | sed "s/^mesh = .*/mesh = $m.msh/" > "$WORK/tacbh_u.ofe"
	(cd "$WORK" && "$OFE" -n 2 tacbh_u.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  $m tacbh_u : the run failed -> NG" >&2; status=1; }
	compare "$m : B-H layer, alpha = 0 : thermal R == the uncoupled nonlinear A [ohm]" "$r0" "$(tacb_rf)" 1e-7
	tl=1e-6; nls=""
	[ "$m" = bar_air_ho3c ] && { tl=3e-5; nls="nlsolver = 100 1e-5 1.0"; }
	awk -v m="$m.msh" -v nls="$nls" '/^mesh/{print "mesh = " m; next} /^nlsolver/{ if (nls != "") { print nls; next } } {print}' "$WORK/tacb_c.ofe" > "$WORK/tacbh_c.ofe"
	th_run tacbh_c.ofe
	rc=$(th_r)
	tmc=$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")
	awk -v m="$m.msh" -v nls="$nls" -v t="$tmc" '/^mesh/{print "mesh = " m; next} /^nlsolver/{ if (nls != "") { print nls; next } } /^temperature/{print "temperature = " t; next} {print}' "$WORK/tacb_cu.ofe" > "$WORK/tacbh_cu.ofe"
	(cd "$WORK" && "$OFE" -n 2 tacbh_cu.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  $m tacbh_cu : the run failed -> NG" >&2; status=1; }
	compare "$m : B-H conductor, uniform temperature : thermal R == the uncoupled nonlinear A at T_mean [ohm]" "$rc" "$(tacb_rf)" "$tl"
done
awk '/^kthermal/{print; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; print "heatcap = 2 3.4e6"; print "transient = 1 4"; next} {print}' "$SRC/thermal_ac.ofe" > "$WORK/tacx_ja.ofe"
th_reject "AC heating with a J-A (hysteresis) material" tacx_ja.ofe "does not support ja (hysteresis) materials"
#     ピラミッドの格子 (bar_pyr_b : 六面体 - ピラミッド - 四面体) : 1 Hz の交流 (波高値 I√2) が DC の熱連成 (I) と一致する。
#     損失の節点への配り方はピラミッドだけ ∫N_a dV / V (底面 3/16、頂点 1/4)。均等の 1/5 にすると T_max が 3e-5 ずれる (実測)
cp "$SRC/bar_pyr_b.msh" "$WORK/"
sed -e 's/^mesh = .*/mesh = bar_pyr_b.msh/' -e 's/^thermal = 7.5/thermal = 0.75/' "$SRC/thermal_tet.ofe" > "$WORK/tpyr_dc.ofe"
th_run tpyr_dc.ofe
rdc=$(th_r); tdc=$(th_t)
awk '/^analysis/{print "frequency = 1"; print "awall = 20"; print "analysis = A"; next} /^thermal/{print "thermal = 1.0606601717798213"; next} {print}' "$WORK/tpyr_dc.ofe" > "$WORK/tpyr_ac.ofe"
th_run tpyr_ac.ofe
compare "pyramids : AC at 1 Hz (I sqrt 2 peak) == DC thermal : R [ohm]" "$(th_r)" "$rdc" 1e-8
compare "pyramids : AC at 1 Hz == DC thermal : T_max [degC]" "$(th_t)" "$tdc" 1e-8

# ---- 交流の発熱 (thermal + analysis = F、断面 2 次元・単位長あたり) ----
#
# 1 次三角形の熱 (剛性・質量・露出辺の対流 / 輻射、ヒートシンクは導体の三角形の節点) と、
# 要素ごとの σ(T) で単一ポートの F を電流で駆動して解く eddy2d_heat_solve (solve.c の注釈)。
# 発熱は組み立てと同じ質量行列の上の ½∫σ|V' - jωAz|² なので Σf = ½|I|²R(f) が厳密。
echo "[thermal F 2-D] AC heating on a 2-D cross-section (per unit length)"
cp "$SRC/thermal_f2d.ofe" "$SRC/plate2d.msh" "$SRC/plate2d_p2.msh" "$SRC/plate_line_ac.ofe" "$WORK/"
# (0) 非線形 (B-H) の磁性体 (3 次元の A と同じ入れ子、要素ごとの ν を回をまたいで持ち越す):
#     ・板間が非線形、α = 0 : R・L が非連成の非線形の F (current = 4.5) と一致
#     ・板が非線形 (1 kHz、板の中の B が表皮効果で変わる)、k = 1e5 で温度が一様 : R が非連成の非線形の F を temperature = T_mean で
#       解いた値に 4e-7 (実測 7e-8)。**ν を熱連成の最初の回で凍らせる誤り (R +1.4e-6) はここでだけ落ちる**
f2bh_r() { awk -F, -v k="$1" '$1 == k { a = 1; next } a == 1 && $1 == "1" { print $2; exit }' "$WORK/rlc.csv"; }
awk '/^region = 1 2/{print; print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; print "bh = 2 10000 1.2"; next} /^conductortempco/{next}
	/^analysis/{print "nlsolver = 100 1e-8 1.0"} {print}' "$SRC/thermal_f2d.ofe" > "$WORK/f2bh_a0.ofe"
(cd "$WORK" && "$OFE" -n 2 f2bh_a0.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  f2bh_a0 : the run failed -> NG" >&2; status=1; }
r0=$(f2bh_r Rf); l0=$(f2bh_r Lf)
awk '/^kthermal|^convection|^conductortempco|^thermal/{next} /^analysis/{print "current = 4.5"} {print}' "$WORK/f2bh_a0.ofe" > "$WORK/f2bh_a0u.ofe"
(cd "$WORK" && "$OFE" -n 2 f2bh_a0u.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  f2bh_a0u : the run failed -> NG" >&2; status=1; }
compare "2-D, B-H gap, alpha = 0 : thermal R == the uncoupled nonlinear F [ohm/m]" "$r0" "$(f2bh_r Rf)" 1e-7
compare "2-D, B-H gap, alpha = 0 : thermal L == the uncoupled nonlinear F [H/m]" "$l0" "$(f2bh_r Lf)" 1e-7
awk '/^region = 10 3/{print; print "bh = 3 100 0.5"; print "bh = 3 1000 1.0"; print "bh = 3 10000 1.2"; next} /^kthermal/{print "kthermal = 3 1e5"; next}
	/^frequency/{print "frequency = 1000"; next} /^thermal/{print "thermal = 4.5 200 1e-6"; next} /^analysis/{print "nlsolver = 100 1e-8 1.0"} {print}' \
	"$SRC/thermal_f2d.ofe" > "$WORK/f2bh_c.ofe"
th_run f2bh_c.ofe
rc=$(th_r)
tmc=$(awk '/T_mean/ { for (i = 1; i <= NF; i++) if ($i == "=") v = $(i + 1) } END { print v }' "$WORK/ofe.log")
awk -v t="$tmc" '/^kthermal|^convection|^thermal/{next} /^temperature/{print "temperature = " t; next} /^analysis/{print "current = 4.5"} {print}' \
	"$WORK/f2bh_c.ofe" > "$WORK/f2bh_cu.ofe"
(cd "$WORK" && "$OFE" -n 2 f2bh_cu.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  f2bh_cu : the run failed -> NG" >&2; status=1; }
compare "2-D, B-H plates, uniform temperature : thermal R == the uncoupled nonlinear F at T_mean [ohm/m]" "$rc" "$(f2bh_r Rf)" 4e-7
f2_tm() { awk '/^  T_max = / { print $(NF-1); exit }' "$WORK/ofe.log"; }
# (1) 100 Hz、h = 50 : 等温の板の閉形式 (thermal_f2d.ofe の注釈)。許容は板の中の温度差
#     (Bi = ht/k = 6e-6 と端の効果、実測 2e-6) から ΔT に 1e-5、R に 1e-6
set -- $(awk 'BEGIN { I = 4.5; s0 = 5.8e7; a = 3.9e-3; W = 1e-3; t = 0.05e-3; h = 50; L = 2 * (W + t)
	c = 0.5 * I * I / s0 / (W * t * h * L); dT = c / (1 - a * c)
	printf "%.12e %.12e", dT, 2 * (1 + a * dT) / (s0 * W * t) }')
dtex=$1; rex=$2
th_run thermal_f2d.ofe
compare "2-D AC heating, isothermal plates : T_mean - T_a [K]" "$(awk -v t="$(f2_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$dtex" 1e-5
compare "2-D AC heating, isothermal plates : R(f) = 2 rho(T) / (W t) [ohm/m]" "$(th_r)" "$rex" 1e-6
th_nface "2-D AC heating : exposed edges 2 x (2 x 40 + 2 x 12)" 208
# (2) エネルギーの恒等式は h = 500 (I を √10 倍で同じ ΔT) で見る。h = 50 では k/h の比が
#     大きすぎて熱の CG の定数分の残差が 6e-10 残る (実測。許容 1e-9 の上限に近い)
awk '/^convection/{print "convection = 500 20"; next} /^thermal/{print "thermal = 14.230249470757707 200 1e-11"; next} {print}' \
	"$SRC/thermal_f2d.ofe" > "$WORK/f2_h500.ofe"
th_run f2_h500.ofe
th_energy "2-D AC heating, 100 Hz"
#     10 MHz (表皮効果・近接効果で発熱が間隙側に偏る)
awk '/^frequency/{print "frequency = 1e7"; next} {print}' "$WORK/f2_h500.ofe" > "$WORK/f2_10m.ofe"
th_run f2_10m.ofe
th_energy "2-D AC heating, 10 MHz"
r10=$(th_r)
# (3) α = 0 : 熱連成の R(f) は熱連成なしの F と一致 (σ(T) の配線の検査。rlc.csv の 8 桁)
for fq in 100 1e7; do
	awk -v f="$fq" '/^thermal|^convection/{next} /^frequency/{print "frequency = " f; next} {print}' \
		"$SRC/thermal_f2d.ofe" > "$WORK/f2_plain.ofe"
	(cd "$WORK" && "$OFE" -n 2 f2_plain.ofe > /dev/null && "$OFE_POST" > /dev/null)
	rp=$(value_of Rf)
	awk -v f="$fq" '/^frequency/{print "frequency = " f; next} /^conductortempco/{print "conductortempco = " $3 " 0 20"; next} {print}' \
		"$SRC/thermal_f2d.ofe" > "$WORK/f2_a0.ofe"
	th_run f2_a0.ofe
	compare "2-D AC heating, alpha = 0 == plain F : R(f = $fq) [ohm/m]" "$(th_r)" "$rp" 1e-8
	[ "$fq" = 1e7 ] && r10a0=$(th_r)
done
res=$(awk -v a="$r10" -v b="$r10a0" 'BEGIN { printf "%s (R %.6e with heating vs %.6e at alpha = 0)", (a > b) ? "OK" : "NG", a, b }')
echo "  2-D AC heating, 10 MHz : R(f) rises with the temperature : $res"
case "$res" in NG*) status=1 ;; esac
# (4) 輻射の辺 (2 点 Gauss の Newton) と、α = 0 での反復回数 (接線の検査)
awk '/^convection/{print; print "radiation = 0.8 20"; next} {print}' "$WORK/f2_h500.ofe" > "$WORK/f2_rad.ofe"
th_run f2_rad.ofe
th_energy "2-D AC heating, convection + radiation"
awk '/^conductortempco/{print "conductortempco = " $3 " 0 20"; next} {print}' "$WORK/f2_rad.ofe" > "$WORK/f2_rad0.ofe"
th_run f2_rad0.ofe
nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
if [ -n "$nit" ] && [ "$nit" -le 5 ]; then
	echo "  2-D : Newton on edge radiation (alpha = 0) : converged in $nit iterations (<= 5) -> OK"
else
	echo "  2-D : Newton on edge radiation (alpha = 0) : ${nit:-?} iterations (> 5) -> NG" >&2
	status=1
fi
# (5) ヒートシンク (導体 0 の三角形の節点を 20 degC に固定。導体 1 は間隙が k = 0 なので
#     対流でしか冷えない) と過渡 (CN) の収支
awk '/^convection/{print; print "heatsink = 0 20"; next} {print}' "$WORK/f2_h500.ofe" > "$WORK/f2_sink.ofe"
th_run f2_sink.ofe
th_energy "2-D AC heating, heat sink on conductor 0"
awk '/^thermal/{print; print "heatcap = 3 3.4e6"; print "transient = 0.05 20 0.5"; next} {print}' "$WORK/f2_h500.ofe" > "$WORK/f2_tr.ofe"
th_run f2_tr.ofe
th_balance "2-D AC heating, transient (CN)"
# (7) 熱伝導の剛性 : 間隙の誘電体に k_d = 0.5 を与え、導体 0 をヒートシンク、対流なし。
#     板 1 の熱はすべて間隙を 1 次元に通る (側面は断熱) ので
#       ΔT = c / (1 - α c),  c = ½ I² ρ0 d / (W t k_d W)
#     に板 1 の中の放物線 q t² / (2 k_cu) (q = 板 1 の発熱密度) を足したものが T_max。
#     面内で 90 度回した格子 (plate2d_rot.msh) でも同じ答え (剛性の面内 2 成分の両方を見る)。
#     許容は ΔT に 1e-5 (σ(T) を板の平均温度で取る近似の 1e-7 と、板の中の 1 次要素の誤差)
cp "$SRC/plate2d_rot.msh" "$WORK/"
set -- $(awk 'BEGIN { I = 4.5; s0 = 5.8e7; a = 3.9e-3; W = 1e-3; t = 0.05e-3; d = 0.2e-3; kd = 0.5; kc = 400
	c = 0.5 * I * I / s0 * d / (W * t * kd * W); dT = c / (1 - a * c)
	q = dT * kd * W / d / (W * t)
	printf "%.12e", dT + q * t * t / (2 * kc) }')
for m in plate2d plate2d_rot; do
	awk -v m="$m" '/^mesh/{print "mesh = " m ".msh"; next} /^kthermal/{print; print "kthermal = 2 0.5"; next}
		/^convection/{print "heatsink = 0 20"; next} {print}' "$SRC/thermal_f2d.ofe" > "$WORK/f2_kd.ofe"
	th_run f2_kd.ofe
	compare "2-D AC heating, conduction across the gap ($m) : T_max - T_sink [K]" \
		"$(awk -v t="$(th_t)" 'BEGIN { printf "%.12e", t - 20 }')" "$1" 1e-5
	th_energy "2-D AC heating, conduction across the gap ($m)"
done
#     断熱 (冷却なし)・α = 0 の過渡 (CN) : 面積加重の平均温度は質量の行和 1ᵀM T/ρc そのもの
#     なので、T_mean(t) = T_0 + ½ I² R t / (ρc 2 W t_p) が θ に依らず厳密 (質量の (1 + δ) の
#     重みの検査。収支の恒等式は質量の誤りを見ない)
awk '/^convection/{next} /^conductortempco/{print "conductortempco = " $3 " 0 20"; next}
	/^thermal/{print; print "heatcap = 3 3.4e6"; print "transient = 0.2 10 0.5"; next} {print}' \
	"$SRC/thermal_f2d.ofe" > "$WORK/f2_ad.ofe"
th_run f2_ad.ofe
compare "2-D AC heating, adiabatic transient (CN) : T_mean(t) - T_0 == I^2 R t / (2 rho c A) [K]" \
	"$(awk -v t="$(f2_tm)" 'BEGIN { printf "%.12e", t - 20 }')" \
	"$(awk -v r="$(th_r)" 'BEGIN { printf "%.12e", 0.5 * 4.5 * 4.5 * r * 0.2 / (3.4e6 * 2 * 1e-3 * 0.05e-3) }')" 1e-9
th_balance "2-D AC heating, adiabatic transient (CN)"
# (8) 高次の三角形 : 熱の剛性・質量・露出辺を F と同じ積分点・同じ形状関数で組む (tri_sip / tri_edge_point)
#     (a) 2 次 / 3 次 / 5 次 : 等温の板の閉形式 (R の差 1.8e-7 は板の中の温度差で、次数に依らない) と電力の恒等式、過渡 (断熱) の閉形式
#     (b) 板を円弧 (内半径 0.2 mm、中心角 2 rad) に曲げた 2 次の格子 : 断面積・周の長さが弧の閉形式になる
#         (R の実測 9e-7、同じ曲げの 1 次の格子は弦になるので 4.4e-4)。中間節点を直線に落とす誤りと辺の |dx/ds| の検査
#     (c) 10 MHz (表皮効果) の R が次数で収束する : 2 次と 3 次の差は 1 次と 2 次の差の半分以下
cp "$SRC/plate2d_p3.msh" "$SRC/plate2d_p5.msh" "$WORK/"
for m in plate2d_p2 plate2d_p3 plate2d_p5; do
	sed "s/^mesh = .*/mesh = $m.msh/" "$SRC/thermal_f2d.ofe" > "$WORK/f2h.ofe"
	th_run f2h.ofe
	compare "2-D AC heating, $m, isothermal plates : T_mean - T_a [K]" "$(awk -v t="$(f2_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$dtex" 1e-5
	compare "2-D AC heating, $m : R(f) = 2 rho(T) / (W t) [ohm/m]" "$(th_r)" "$rex" 3e-7
	sed "s/^mesh = .*/mesh = $m.msh/" "$WORK/f2_10m.ofe" > "$WORK/f2h_10m.ofe"
	th_run f2h_10m.ofe; r10h="${r10h:-} $(th_r)"
	th_energy "2-D AC heating, $m, 10 MHz"
done
res=$(echo "$r10 $r10h" | awk '{ a = $1 / $4 - 1; b = $2 / $4 - 1; c = $3 / $4 - 1; if (a < 0) a = -a; if (b < 0) b = -b; if (c < 0) c = -c
	printf "%s (vs order 5 : order 1 %.1e, order 2 %.1e, order 3 %.1e)", ((b < 0.6 * a) && (c < 0.1 * b)) ? "OK" : "NG", a, b, c }')
echo "  2-D AC heating, 10 MHz : R(f) converges with the element order : $res"
case "$res" in NG*) status=1 ;; esac
sed -e "s/^mesh = .*/mesh = plate2d_p3.msh/" "$WORK/f2_ad.ofe" > "$WORK/f2h_ad.ofe"
th_run f2h_ad.ofe
compare "2-D AC heating, order 3, adiabatic transient (CN) : T_mean(t) - T_0 [K]" \
	"$(awk -v t="$(f2_tm)" 'BEGIN { printf "%.12e", t - 20 }')" \
	"$(awk -v r="$(th_r)" 'BEGIN { printf "%.12e", 0.5 * 4.5 * 4.5 * r * 0.2 / (3.4e6 * 2 * 1e-3 * 0.05e-3) }')" 1e-8
th_balance "2-D AC heating, order 3, adiabatic transient (CN)"
for c in f2_sink f2_rad f2_kd; do
	sed "s/^mesh = .*/mesh = plate2d_p3.msh/" "$WORK/$c.ofe" > "$WORK/f2h.ofe"
	th_run f2h.ofe
	th_energy "2-D AC heating, order 3, $c"
	[ $c = f2_kd ] && compare "2-D AC heating, order 3, conduction across the gap : T_max - T_sink [K]" \
		"$(awk -v t="$(th_t)" 'BEGIN { printf "%.12e", t - 20 }')" "$1" 1e-5
done
awk 'BEGIN { th = 2.0; W = 1e-3 } /^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && (NF == 4) { a = th * $3 / W; r = 0.25e-3 + $4; printf "%s %s %.17g %.17g\n", $1, $2, r * cos(a), r * sin(a); next } { print }' "$SRC/plate2d_p2.msh" > "$WORK/f2_arc.msh"
sed -e "s/^mesh = .*/mesh = f2_arc.msh/" -e "s/^convection.*/convection = 500 20/" -e "s/^thermal.*/thermal = 4.5 20 1e-9/" "$SRC/thermal_f2d.ofe" > "$WORK/f2h_arc.ofe"
th_run f2h_arc.ofe
set -- $(awk 'BEGIN { I = 4.5; s0 = 5.8e7; a = 3.9e-3; h = 500; r0 = 0.2e-3; t = 0.05e-3; d = 0.2e-3; th = 2.0
	for (k = 0; k < 2; k++) { r = r0 + k * (t + d); A = th / 2 * ((r + t) ^ 2 - r ^ 2); P = th * (2 * r + t) + 2 * t
		c = 0.5 * I * I / s0 / (A * h * P); dT = c / (1 - a * c); R += (1 + a * dT) / (s0 * A); T += A * dT; S += A }
	printf "%.12e %.12e", R, T / S }')
compare "2-D AC heating, plates bent to arcs (order 2) : R [ohm/m]" "$(th_r)" "$1" 5e-6
compare "2-D AC heating, plates bent to arcs (order 2) : T_mean - T_a [K]" "$(awk -v t="$(f2_tm)" 'BEGIN { printf "%.12e", t - 20 }')" "$2" 5e-5
# (5b) 相互放射 (radiationexchange、断面 2 次元の形態係数は交差糸法の閉形式)。温度が一様になる大きな k で閉形式と比べる
#   ・黒体の平行板 : 向き合う面の F = (√(W² + d²) − d) / W。Σ A F∞ / Σ A と T が閉形式に一致
#   ・灰色の同心の環 (2 次の三角形、閉じた隙間) : 内側の環の発熱は隙間の放射だけで逃げるので
#     P1 = 2πr1 σ(T1⁴ − T2⁴) / (1/ε + (r1/r2)(1/ε − 1))。凹の面が自分を見る分 (F_ii) と曲がった面の見え隠れが要る
#   ・ε(T) : 温度が一様なら ε = ε(T_mean) の定数の ε と一致し、表と T を含む式も一致する
rx_sum() { awk '/sum A F_inf \/ sum A/ { print $NF; exit }' "$WORK/ofe.log"; }
f2_rx() {	# f2_rx <輻射の行 (| 区切り)> <出力>
	awk -v r="$1" '/^#/ { next } /^convection/ { n = split(r, q, "|"); for (i = 1; i <= n; i++) print q[i]; next } /^conductortempco/ { print "conductortempco = " $3 " 0"; next }
		/^kthermal/ { print "kthermal = 3 1e4"; next } /^thermal/ { print "thermal = 20 100 1e-8"; next } { print }' "$SRC/thermal_f2d.ofe" > "$WORK/$2"
}
f2_rx "radiation = 1.0 20|radiationexchange = 1" f2r1.ofe
th_run f2r1.ofe
set -- $(awk 'BEGIN { W = 1e-3; t = 0.05e-3; d = 0.2e-3; I = 20; F = (sqrt(W * W + d * d) - d) / W; A = 2 * (W + t) - W * F; P = 0.5 * I * I / 5.8e7 / (W * t)
	printf "%.12e %.10e", A / (2 * (W + t)), (P / A / 5.670374419e-8 + 293.15 ^ 4) ^ 0.25 - 273.15 }')
compare "2-D radiation exchange, black plates : sum A F_inf / sum A == crossed strings [-]" "$(rx_sum)" "$1" 1e-10
compare "2-D radiation exchange, black plates : T_mean == closed form [degC]" "$(f2_tm)" "$2" 1e-5
f2_rx "radiation = 0.5 20|radiationtemptable = 0 1 1000 1.8|radiationexchange = 1" f2r2.ofe
th_run f2r2.ofe; ttab=$(f2_tm)
f2_rx "radiation = 0.5 20|radiationexpr = 1 + 0.0008 * T|radiationexchange = 1" f2r3.ofe
th_run f2r3.ofe
compare "2-D radiation exchange, e(T) : expression == table, T_mean [degC]" "$(f2_tm)" "$ttab" 1e-7
f2_rx "radiation = $(awk -v t="$ttab" 'BEGIN { printf "%.10f", 0.5 * (1 + 0.0008 * t) }') 20|radiationexchange = 1" f2r4.ofe
th_run f2r4.ofe
compare "2-D radiation exchange, e(T) == constant e(T_mean) on isothermal plates : T_mean [degC]" "$(f2_tm)" "$ttab" 1e-6
awk 'BEGIN { th = 2 * 3.14159265358979 - 1e-5; W = 1e-3 } /^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && (NF == 4) { a = th * $3 / W; r = 0.25e-3 + $4; printf "%s %s %.17g %.17g\n", $1, $2, r * cos(a), r * sin(a); next } { print }' "$SRC/plate2d_p2.msh" > "$WORK/f2_ring.msh"
f2_rx "convection = 1e4 20|convectionexpr = step(sqrt(y * y + z * z) - 0.47e-3)|radiation = 0.6 20|radiationexpr = step(0.47e-3 - sqrt(y * y + z * z))|radiationexchange = 1" f2r5.ofe
sed -e "s/^mesh = .*/mesh = f2_ring.msh/" -e "s/^thermal = .*/thermal = 10 100 1e-7/" "$WORK/f2r5.ofe" > "$WORK/f2r6.ofe"
th_run f2r6.ofe
set -- $(awk 'BEGIN { pi = 3.14159265358979; I = 10; r1 = 0.25e-3; r2 = 0.45e-3; r3 = 0.5e-3; e = 0.6; P1 = 0.5 * I * I / 5.8e7 / (pi * (r1 ^ 2 - 0.2e-3 ^ 2)); P2 = 0.5 * I * I / 5.8e7 / (pi * (r3 ^ 2 - r2 ^ 2))
	T2 = 20 + (P1 + P2) / (1e4 * 2 * pi * r3); printf "%.8f", (P1 * (1 / e + r1 / r2 * (1 / e - 1)) / (2 * pi * r1 * 5.670374419e-8) + (T2 + 273.15) ^ 4) ^ 0.25 - 273.15 }')
compare "2-D radiation exchange, gray concentric rings (order 2) : T of the inner ring [degC]" "$(th_t)" "$1" 3e-4
# (6) 弾くべき入力
awk '/^conductor = 0/{print "material = 1.0 0"; print "kthermal = 2 400"} /^analysis/{print "convection = 50 20"; print "thermal = 1"} {print}' "$SRC/plate_line_ac.ofe" > "$WORK/f2x_grid.ofe"
mesh_reject "AC heating (F) on the structured grid" f2x_grid.ofe
if ! grep -q "needs a 2-D cross-section mesh of triangles" "$WORK/ofe.log"; then
	echo "  *** it was rejected for a different reason than the structured grid" >&2; status=1
fi

# ---- 対流の h(T) (convectiontemptable) ----
#
# h(T) = h f(T) (折れ線) で対流が非線形になり、輻射と同じく Picard の各回で Newton
# 線形化する。側面だけから冷やす一様な棒は温度が一様のままなので、釣り合いの
# 代数方程式 (f は同じ折れ線) を二分法で解いた値と機械精度で比べられる。
echo "[thermal h(T)] convection with a temperature-dependent h (convectiontemptable)"
cp "$SRC/thermal_natconv.ofe" "$WORK/"
th_convt() {	# th_convt <I> <α> <表 "T1 f1 T2 f2 ..."> -> "R T" (thermal_conv.ofe の棒)
	awk -v I="$1" -v a="$2" -v tab="$3" 'BEGIN {
		nt = split(tab, v, " ") / 2; for (k = 1; k <= nt; k++) { tt[k] = v[2 * k - 1]; ff[k] = v[2 * k] }
		r0 = 1e-6; T0 = 0; Ta = 30; h = 200; L = 0.01; A = 5e-7; P = 3e-3; J = I / A
		lo = Ta; hi = 5000
		for (it = 0; it < 300; it++) {
			T = (lo + hi) / 2
			if (T <= tt[1]) f = ff[1]; else if (T >= tt[nt]) f = ff[nt]; else { for (k = 1; k < nt; k++) if (T <= tt[k + 1]) { f = ff[k] + (T - tt[k]) / (tt[k + 1] - tt[k]) * (ff[k + 1] - ff[k]); break } }
			F = J * J * r0 * (1 + a * (T - T0)) * A - P * h * f * (T - Ta)
			if (F > 0) lo = T; else hi = T
		}
		printf "%.12e %.12e", r0 * (1 + a * (T - T0)) * L / A, T }'
}
nctab=$(awk '/^convectiontemptable/ { for (i = 3; i <= NF; i++) printf "%s ", $i; exit }' "$SRC/thermal_natconv.ofe")
# (1) 自然対流の表 (thermal_natconv.ofe)。許容 1e-9 : Picard 反復の打ち切りの分
th_run thermal_natconv.ofe
set -- $(th_convt 6 4e-3 "$nctab")
compare "h(T), natural convection, uniform bar : R [ohm]" "$(th_r)" "$1" 1e-9
compare "h(T), natural convection, uniform bar : T [degC]" "$(th_t)" "$2" 1e-9
th_energy "h(T), natural convection"
th_nface "h(T) (sides only)" 160
# (2) f ≡ 1 の表は表なし (線形の対流) と一致する (経路が違うので許容は反復の打ち切りの分)
th_run thermal_conv.ofe
rlin=$(th_r); tlin=$(th_t)
awk '/^convectiontemptable/{print "convectiontemptable = 0 1 1000 1"; next} {print}' \
	"$SRC/thermal_natconv.ofe" > "$WORK/thct1.ofe"
th_run thct1.ofe
compare "h(T) with f = 1 == constant h : R [ohm]" "$(th_r)" "$rlin" 1e-9
compare "h(T) with f = 1 == constant h : T [degC]" "$(th_t)" "$tlin" 1e-9
# (3) α = 0 なら非線形は対流だけ。Newton 線形化なら 6 回 (実測)。接線の f'(T)(T - T_a) を
#     落としても (割線にしても) 同じ不動点に遅く収束するだけなので、回数を assert する
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$SRC/thermal_natconv.ofe" > "$WORK/thct_a0.ofe"
th_run thct_a0.ofe
set -- $(th_convt 6 0 "$nctab")
compare "h(T), alpha = 0 : T [degC]" "$(th_t)" "$2" 1e-9
nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
if [ -n "$nit" ] && [ "$nit" -le 7 ]; then
	echo "  Newton on h(T) (alpha = 0) : converged in $nit iterations (<= 7) -> OK"
else
	echo "  Newton on h(T) (alpha = 0) : ${nit:-?} iterations (> 7) -> NG" >&2
	status=1
fi
# (4) 恒等式 : ヒートシンク + h(T) の対流 + 輻射の首のある導体 (構造格子)、
#     四面体のフィン、過渡 (CN)、面ごとの係数 (下面だけ冷やす板)
awk '/^thermal/{print "convection = 100 30"; print "convectiontemptable = 30 0.5 300 2"; print "radiation = 0.9 10"} {print}' \
	"$SRC/thermal_neck.ofe" > "$WORK/thct_neck.ofe"
th_run thct_neck.ofe
th_energy "h(T) : thermal_neck, sinks + h(T) convection + radiation"
th_nface "h(T) : thermal_neck" 552
awk '/^thermal/{print "convection = 20 30"; print "convectiontemptable = 20 0.5 120 3"} {print}' \
	"$SRC/thermal_tet.ofe" > "$WORK/thct_tet.ofe"
th_run thct_tet.ofe
th_energy "h(T) : tetrahedral fin"
awk '/^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 2 50 0.5"; next} {print}' \
	"$SRC/thermal_natconv.ofe" > "$WORK/thct_tr.ofe"
th_run thct_tr.ofe
th_balance "h(T) : transient (CN)"
awk '/^convection = 500/{print; print "convectiontemptable = 20 0.8 100 1.5"; next} {print}' \
	"$SRC/thermal_plate.ofe" > "$WORK/thct_plate.ofe"
th_run thct_plate.ofe
th_energy "h(T) : per-face convection (bottom face only)"
# (6) 放射率の温度依存 (radiationtemptable、ε(T) = ε f(T))。輻射だけで冷やす一様な棒の
#     釣り合い J²ρ0(1 + α(T - T0))A = P ε f(T) σ (T_K⁴ - T_r,K⁴) と 1e-9。
#     接線は q' = εσ (4 f T³ + f'(T⁴ - T_r⁴))。α = 0 で 9 回 (実測、折れ線の角のぶん
#     表なしの 7 回より多い)。f' の項を落とすと遅くなるので回数を assert する
awk '/^convection/{print "radiation = 0.8 10"; print "radiationtemptable = 0 0.5 300 1 600 1.2"; next}
	/^thermal/{print "thermal = 2"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thrt.ofe"
th_run thrt.ofe
set -- $(awk -v I=2 -v tab="0 0.5 300 1 600 1.2" -v a=4e-3 'BEGIN {
	nt = split(tab, v, " ") / 2; for (k = 1; k <= nt; k++) { tt[k] = v[2 * k - 1]; ff[k] = v[2 * k] }
	r0 = 1e-6; T0 = 0; Tr = 10; e = 0.8; L = 0.01; A = 5e-7; P = 3e-3; J = I / A; sb = 5.670374419e-8; K = 273.15
	lo = Tr; hi = 5000
	for (it = 0; it < 300; it++) {
		T = (lo + hi) / 2
		if (T <= tt[1]) f = ff[1]; else if (T >= tt[nt]) f = ff[nt]; else { for (k = 1; k < nt; k++) if (T <= tt[k + 1]) { f = ff[k] + (T - tt[k]) / (tt[k + 1] - tt[k]) * (ff[k + 1] - ff[k]); break } }
		F = J * J * r0 * (1 + a * (T - T0)) * A - P * e * f * sb * ((T + K) ^ 4 - (Tr + K) ^ 4)
		if (F > 0) lo = T; else hi = T
	}
	printf "%.12e %.12e", r0 * (1 + a * (T - T0)) * L / A, T }')
compare "e(T), radiation only, uniform bar : R [ohm]" "$(th_r)" "$1" 1e-9
compare "e(T), radiation only, uniform bar : T [degC]" "$(th_t)" "$2" 1e-9
th_energy "e(T), radiation only"
awk '/^radiationtemptable/{print "radiationtemptable = 0 1 1000 1"; next} {print}' "$WORK/thrt.ofe" > "$WORK/thrt1.ofe"
awk '!/^radiationtemptable/' "$WORK/thrt.ofe" > "$WORK/thrt0.ofe"
th_run thrt0.ofe
r0=$(th_r)
th_run thrt1.ofe
compare "e(T) with f = 1 == constant emissivity : R [ohm]" "$(th_r)" "$r0" 1e-9
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$WORK/thrt.ofe" > "$WORK/thrt_a0.ofe"
th_run thrt_a0.ofe
nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
if [ -n "$nit" ] && [ "$nit" -le 10 ]; then
	echo "  Newton on e(T) (alpha = 0) : converged in $nit iterations (<= 10) -> OK"
else
	echo "  Newton on e(T) (alpha = 0) : ${nit:-?} iterations (> 10) -> NG" >&2
	status=1
fi
awk '/^radiationtemptable/{print "radiationtemptable = 0 1.3 100 1"; next} {print}' "$WORK/thrt.ofe" > "$WORK/thrtx_gt1.ofe"
th_reject "radiationtemptable with emissivity x factor > 1" thrtx_gt1.ofe "exceeds 1"
awk '/^radiation =/{print "convection = 200 30"; next} {print}' "$WORK/thrt.ofe" > "$WORK/thrtx_norad.ofe"
# (5) 弾くべき入力と警告
awk '/^convectiontemptable/{print "convectiontemptable = 100 1 50 2"; next} {print}' \
	"$SRC/thermal_natconv.ofe" > "$WORK/thctx_dec.ofe"
th_reject "convectiontemptable with decreasing temperatures" thctx_dec.ofe "invalid convectiontemptable data"
awk '/^convectiontemptable/{print "convectiontemptable = 30 1 100"; next} {print}' \
	"$SRC/thermal_natconv.ofe" > "$WORK/thctx_odd.ofe"
th_reject "convectiontemptable with an odd number of values" thctx_odd.ofe "invalid convectiontemptable data"
awk '/^convectiontemptable/{print "convectiontemptable = 30 -1 100 1"; next} {print}' \
	"$SRC/thermal_natconv.ofe" > "$WORK/thctx_neg.ofe"
th_reject "convectiontemptable with a negative factor" thctx_neg.ofe "invalid convectiontemptable data"

# ---- 位置に依存する h / ε (convectionprofile / radiationprofile) ----
#
# h(r) = h f(r の軸成分) の折れ線 (範囲の外は端の値)。面の中心で引く (直方体で面を選ぶのと
# 同じ点。thermal.c の surf_bc)。
#   (a) 一定の倍率 f = 2 で h = 100 は h = 200 と同じ演算 -> ofe.out がバイト一致
#   (b) 急な段差 (x = L/2 の前後 1e-8 で 0.5 -> 2) は「左半分 h/2・右半分 2h の直方体 2 行」と
#       面ごとの係数が同じ -> ofe.out がバイト一致 (構造格子・六面体・四面体。輻射も)。
#       軸の取り違え・面の中心でない点で引く誤りはここで落ちる (面の境目が段差に乗らないので)
#   (c) 連続な 1 次の倍率 (f = 0.5 -> 1.5) を熱伝導の大きい棒 (k = 1e5、mL = 0.035) で :
#       温度はほぼ一様で T - T_a = I²R / (h P L <f>)、<f> = 1 (1 次の f は中点則で厳密に積分
#       される)。一様からのずれは f の勾配と (mL)² の積の 2 次で 1e-5 程度 (実測 1.0e-5) なので許容 1e-4。
#       k = 1e7 にすると系が悪条件になり、恒等式が CG の残差 (2e-8) で落ちる (実測)
#   (d) 鏡映 : f を x について裏返しても棒は左右対称なので R・T_max が一致 (1e-9)
echo "[thermal h(x)] position-dependent convection / emissivity (convectionprofile / radiationprofile)"
cp "$SRC/thermal_conv.ofe" "$SRC/thermal_hex.ofe" "$SRC/thermal_tet.ofe" "$SRC/thermal_hex40.msh" "$SRC/thermal_tet40.msh" "$WORK/"
pf_same() {	# pf_same <ラベル> <ofe a> <ofe b> : 2 つの入力の ofe.out がバイト一致すること
	rm -rf "$WORK/pfa" "$WORK/pfb"; mkdir -p "$WORK/pfa" "$WORK/pfb"
	cp "$WORK/$2" "$WORK/pfa/"; cp "$WORK/$3" "$WORK/pfb/"
	cp "$WORK"/thermal_hex40.msh "$WORK"/thermal_tet40.msh "$WORK/pfa/"; cp "$WORK"/thermal_hex40.msh "$WORK"/thermal_tet40.msh "$WORK/pfb/"
	(cd "$WORK/pfa" && "$OFE" -n 2 "$2" > /dev/null 2>&1) || true
	(cd "$WORK/pfb" && "$OFE" -n 2 "$3" > /dev/null 2>&1) || true
	if [ -s "$WORK/pfa/ofe.out" ] && cmp -s "$WORK/pfa/ofe.out" "$WORK/pfb/ofe.out"; then
		echo "  $1 : ofe.out identical -> OK"
	else
		echo "  $1 : ofe.out differs (or missing) -> NG" >&2; status=1
	fi
}
# (a)
awk '/^convection/{print "convection = 100 30"; print "convectionprofile = x 0 2 1 2"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_a2.ofe"
pf_same "constant profile f = 2 x h = 100 == h = 200" thermal_conv.ofe thpf_a2.ofe
# (b) 構造格子 (対流 / 輻射)
awk '/^convection/{print "convection = 400 30"; print "convectionprofile = x 0.00499999 0.5 0.00500001 2"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_s.ofe"
awk '/^convection/{print "convection = 200 30"; print "convection = 800 30 0.005 0.01 0 1e-3 0 0.5e-3"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_b.ofe"
pf_same "step profile == two boxes (structured grid, convection)" thpf_s.ofe thpf_b.ofe
awk '/^convection/{print "radiation = 0.8 30"; print "radiationprofile = x 0.00499999 0.5 0.00500001 1"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_rs.ofe"
awk '/^convection/{print "radiation = 0.4 30"; print "radiation = 0.8 30 0.005 0.01 0 1e-3 0 0.5e-3"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_rb.ofe"
pf_same "step profile == two boxes (structured grid, radiation)" thpf_rs.ofe thpf_rb.ofe
#     y 向きの 3 段 (棒の幅方向) : y = 0 の面 0.5、y = 1e-3 の面 2、z の面 (中心 y = 0.5e-3) は
#     平らな区間の 1.25 (傾き 0 なので丸めずに 1.25)。直方体 3 行 (500 / 200 / 800) と同じ演算
awk '/^convection/{print "convection = 400 30"; print "convectionprofile = y 0.2e-3 0.5 0.3e-3 1.25 0.7e-3 1.25 0.8e-3 2"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_y.ofe"
awk '/^convection/{print "convection = 500 30"; print "convection = 200 30 0 0.01 0 0 0 0.5e-3"; print "convection = 800 30 0 0.01 1e-3 1e-3 0 0.5e-3"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_yb.ofe"
pf_same "y profile (three levels) == three boxes" thpf_y.ofe thpf_yb.ofe
# (b) 六面体・四面体
for m in thermal_hex thermal_tet; do
	awk '/^heatsink = 1/{next} /^thermal/{print "convection = 400 30"; print "convectionprofile = x 0.00499999 0.5 0.00500001 2"} {print}' \
		"$SRC/$m.ofe" > "$WORK/thpf_${m}_s.ofe"
	awk '/^heatsink = 1/{next} /^thermal/{print "convection = 200 30"; print "convection = 800 30 0.005 0.01 -1 1 -1 1"} {print}' \
		"$SRC/$m.ofe" > "$WORK/thpf_${m}_b.ofe"
	pf_same "step profile == two boxes ($m)" "thpf_${m}_s.ofe" "thpf_${m}_b.ofe"
done
# (c) 連続な 1 次の倍率、熱伝導の大きい棒 (α = 0)
awk '/^tempco/{print "tempco = 2 0 0"; next} /^kthermal/{print "kthermal = 2 1e5"; next}
	/^convection/{print "convection = 200 30"; print "convectionprofile = x 0 0.5 0.01 1.5"; next} {print}' \
	"$SRC/thermal_conv.ofe" > "$WORK/thpf_c.ofe"
th_run thpf_c.ofe
#     R = 1e-6 x 0.01 / 5e-7 = 0.02、P = 6² x 0.02 = 0.72 W、h P L <f> = 200 x 3e-3 x 0.01 = 6e-3
compare "linear profile, high k : T_mean - T_a = I^2 R / (h P L <f>) [K]" \
	"$(awk -v t="$(t3_tm)" 'BEGIN { printf "%.12e", t - 30 }')" 120 1e-4
th_energy "linear profile, high k"
grep -q "convection h(r) = h f(x), f : (0, 0.5) (0.01, 1.5) (at the face centre)" "$WORK/ofe.log" \
	&& echo "  the profile is echoed to the log -> OK" || { echo "  the profile is not in the log -> NG" >&2; status=1; }
# (d) 鏡映
awk '/^tempco/{print "tempco = 2 4e-3 0"; next} {print}' "$WORK/thpf_c.ofe" | awk '/^kthermal/{print "kthermal = 2 10"; next} {print}' > "$WORK/thpf_m1.ofe"
awk '/^convectionprofile/{print "convectionprofile = x 0 1.5 0.01 0.5"; next} {print}' "$WORK/thpf_m1.ofe" > "$WORK/thpf_m2.ofe"
th_run thpf_m1.ofe; r1=$(th_r); t1=$(th_t)
th_run thpf_m2.ofe
compare "mirrored profile : R (mirror symmetry) [ohm]" "$(th_r)" "$r1" 1e-9
compare "mirrored profile : T_max (mirror symmetry) [degC]" "$(th_t)" "$t1" 1e-9
#     対照 : 1 次の倍率は一定の h と違う答えになること (倍率が効いていない誤りの対)
th_run thermal_conv.ofe
res=$(awk -v a="$t1" -v b="$(th_t)" 'BEGIN { d = (a - b) / b; if (d < 0) d = -d; printf "%s (%.2e)", (d > 1e-3) ? "OK" : "NG", d }')
echo "  a linear profile changes T_max against a constant h (control) : $res"
case "$res" in NG*) status=1 ;; esac
# (e) 弾くべき入力
awk '/^convection/{print; print "convectionprofile = w 0 1 1 2"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thpfx_ax.ofe"
th_reject "convectionprofile with an unknown axis" thpfx_ax.ofe "invalid convectionprofile data"
awk '/^convection/{print; print "convectionprofile = x 0.01 1 0 2"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thpfx_dec.ofe"
th_reject "convectionprofile with decreasing positions" thpfx_dec.ofe "invalid convectionprofile data"
awk '/^convection/{print "radiation = 0.8 30"; print "radiationprofile = x 0 1 0.01 1.5"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thpfx_eps.ofe"
th_reject "radiationprofile with an emissivity above 1" thpfx_eps.ofe "exceeds 1"
awk '/^convection/{print; print "convectionprofile = x 0 0 1 0"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thpfx_zero.ofe"
th_reject "convectionprofile with all factors zero" thpfx_zero.ofe "all factors are zero"

# ---- 位置の式の h / ε (convectionexpr / radiationexpr、sol/expr.c) ----
#
# 面の中心 (x, y, z) で式 f を評価して h (ε) に掛ける (折れ線もあれば両方の積)。
#   (a) f = 1 と「折れ線 2 x 式 0.5」は式なしと同じ演算 -> ofe.out がバイト一致
#   (b) step() の式は 2 進で正確な倍率 (0.5 / 1.25 / 2) になるので、直方体の行とバイト一致
#       (x の段差 : 構造格子・六面体・四面体、y の 3 段、輻射、演算子の意味)。変数の取り違えはここで落ちる
#   (c) 滑らかな式 1 + 0.5 sin(300x + 0.3) を、面の中心 (x = (i + 1/2) dx) を節点にして awk で同じ式の値を
#       入れた折れ線と比べる。節点では折れ線が値そのものなので R・T_max が丸めの範囲で一致
#   (d) 構文の誤り (入力エラー) と、面で負になる式・ε f > 1 (実行時のエラー)
echo "[thermal h(r) expression] arbitrary position-dependent convection / emissivity (convectionexpr / radiationexpr)"
awk '/^convection/{print; print "convectionexpr = 1"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_1.ofe"
pf_same "expression f = 1 == no expression" thermal_conv.ofe thex_1.ofe
awk '/^convection/{print; print "convectionprofile = x 0 2 1 2"; print "convectionexpr = 0.5"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_pe.ofe"
pf_same "profile 2 x expression 0.5 == no profile / expression" thermal_conv.ofe thex_pe.ofe
# (b)
awk '/^convection/{print "convection = 400 30"; print "convectionexpr = 0.5 + 1.5 * step(x - 0.005)"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_s.ofe"
pf_same "step(x) expression == two boxes (structured grid, convection)" thex_s.ofe thpf_b.ofe
#     演算子の意味 (^ は右結合 : 2^3^2 = 2^9 = 512、左結合なら 64)・単項の負号・min / max / abs・割り算を
#     2 進で正確に同じ倍率になる形で : 2^3^2/1024 = 0.5、max(min(3/2, 7) step, -abs(-1)) = 1.5 step
awk '/^convection/{print "convection = 400 30"; print "convectionexpr = 2^3^2 / 1024 + max(min(3 / 2, 7) * step(x - 0.005), -abs(-1))"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_op.ofe"
pf_same "operators (right-associative ^, unary minus, min / max / abs) == two boxes" thex_op.ofe thpf_b.ofe
awk '/^convection/{print "radiation = 0.8 30"; print "radiationexpr = 0.5 + 0.5*step(x-0.005)"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_rs.ofe"
pf_same "step(x) expression == two boxes (structured grid, radiation)" thex_rs.ofe thpf_rb.ofe
awk '/^convection/{print "convection = 400 30"; print "convectionexpr = 0.5 + 0.75 * step(y - 0.4e-3) + 0.75 * step(y - 0.6e-3)"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_y.ofe"
pf_same "y expression (three levels) == three boxes" thex_y.ofe thpf_yb.ofe
for m in thermal_hex thermal_tet; do
	awk '/^heatsink = 1/{next} /^thermal/{print "convection = 400 30"; print "convectionexpr = 0.5 + 1.5 * step(x - 0.005)"} {print}' \
		"$SRC/$m.ofe" > "$WORK/thex_${m}_s.ofe"
	pf_same "step(x) expression == two boxes ($m)" "thex_${m}_s.ofe" "thpf_${m}_b.ofe"
done
# (c) x を 20 セルにして面の中心を 20 点 (折れ線の上限 32 点に収める)
awk '/^xmesh/{print "xmesh = 0 20 0.01"; next} /^convection/{print; print "convectionexpr = 1 + 0.5 * sin(300 * x + 0.3)"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_c.ofe"
awk 'BEGIN { s = "convectionprofile = x"; for (i = 0; i < 20; i++) { x = (i + 0.5) * (0.01 / 20); s = s sprintf(" %.17g %.17g", x, 1 + 0.5 * sin(300 * x + 0.3)) } print s }' > "$WORK/thex_pf.txt"
awk -v pf="$WORK/thex_pf.txt" '/^xmesh/{print "xmesh = 0 20 0.01"; next} /^convection/{print; while ((getline l < pf) > 0) print l; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thex_cp.ofe"
th_run thex_cp.ofe; r1=$(th_r); t1=$(th_t)
th_run thex_c.ofe
compare "smooth expression == profile through the face centres : R [ohm]" "$(th_r)" "$r1" 1e-12
compare "smooth expression == profile through the face centres : T_max [degC]" "$(th_t)" "$t1" 1e-12
th_energy "smooth expression"
grep -q "convection h(r) = h x f(x, y, z), f = 1 + 0.5 \* sin(300 \* x + 0.3) (at the face centre)" "$WORK/ofe.log" \
	&& echo "  the expression is echoed to the log -> OK" || { echo "  the expression is not in the log -> NG" >&2; status=1; }
th_run thermal_conv.ofe
res=$(awk -v a="$t1" -v b="$(th_t)" 'BEGIN { d = (a - b) / b; if (d < 0) d = -d; printf "%s (%.2e)", (d > 1e-3) ? "OK" : "NG", d }')
echo "  the smooth expression changes T_max against a constant h (control) : $res"
case "$res" in NG*) status=1 ;; esac
# (d)
for bad in "1 +" "sin(x" "foo(x)" "x y" "min(x)" "2 * (x + 1))"; do
	awk -v e="$bad" '/^convection/{print; print "convectionexpr = " e; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thexx.ofe"
	th_reject "convectionexpr '$bad'" thexx.ofe "invalid convectionexpr"
done
awk '/^convection/{print; print "convectionexpr = 1"; print "convectionexpr = 2"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thexx2.ofe"
th_reject "convectionexpr given twice" thexx2.ofe "invalid convectionexpr"
ex_runerr() {	# ex_runerr <ラベル> <ofe> <ログの文字列> : 実行時に止まり、ログに理由が出ること
	if (cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1); then
		echo "  $1 : not rejected -> NG"; status=1
	elif grep -q "$3" "$WORK/ofe.log"; then
		echo "  $1 : rejected -> OK"
	else
		echo "  $1 : rejected for a different reason -> NG"; status=1
	fi
}
awk '/^convection/{print; print "convectionexpr = x - 0.005"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thexx_neg.ofe"
ex_runerr "convectionexpr negative on some faces" thexx_neg.ofe "is negative or not finite on 80 exposed faces"
awk '/^convection/{print "radiation = 0.8 30"; print "radiationexpr = 1 + 100 * x"; next} {print}' "$SRC/thermal_conv.ofe" > "$WORK/thexx_eps.ofe"
ex_runerr "radiationexpr with e f > 1" thexx_eps.ofe "radiationexpr = 1 + 100 \* x is negative or not finite (or e f > 1)"

# ---- 温度と位置の両方に依る式 (convectionexpr / radiationexpr に T、sol/expr.c の expr_eval_t) ----
#
# T (面の温度 [degC]) を含む式は h(T) の表と同じ Newton の経路で面の位置・積分点の温度ごとに評価し、df/dT は
# 前進型の自動微分 (2 重数) で厳密に作る。同じ関数を表と式の 2 通りに書いて比べる (閉形式が要らない) :
#   (a) h(T) = h (1 + 0.002 (T − 20)) を直線の表 (−100..2000 の 2 点) と式で : R・T_max が 1e-11、反復回数が一致
#   (b) 位置と温度の積 (0.5 + 1.5 step(x − 0.005)) (1 + 0.002 (T − 20)) を「位置の式 × 温度の表」と 1 つの式で
#   (c) 輻射の ε(T) = 0.2 + 0.004 T を表と式で (傾きが小さいと接線の誤りが反復回数に出ないので急にしてある)
# 接線の q f' を落とす変異は答えを変えず反復回数だけを変える (20 -> 13、22 -> 16、14 -> 12。実測) ので回数を assert する。
#   (d) 弾くべき入力 : 面で負になる T の式 (実行時)、相互放射との併用
echo "[thermal h(T, r) expression] convection / emissivity expressions in the face temperature T"
cp "$SRC/thermal_conv.ofe" "$SRC/thermal_rad.ofe" "$WORK/"
txr() {	# txr <ofe> : "R T_max 反復回数"
	(cd "$WORK" && "$OFE" -n 2 "$1" > /dev/null 2>&1) || { echo "x x x"; return; }
	awk '/^  R = / && !r { r = $3 } /^  T_max = / && !t { t = $3 } /converged in/ { n = $(NF - 1) } END { printf "%s %s %s", r, t, n }' "$WORK/ofe.log"
}
tx_same() {	# tx_same <ラベル> <表の ofe> <式の ofe>
	set -- "$1" $(txr "$2") $(txr "$3")
	res=$(awk -v r1="$2" -v t1="$3" -v n1="$4" -v r2="$5" -v t2="$6" -v n2="$7" 'BEGIN { if ((r1 == "x") || (r2 == "x")) { print "NG (a run failed)"; exit }
		dr = r2 / r1 - 1; dt = t2 / t1 - 1; if (dr < 0) dr = -dr; if (dt < 0) dt = -dt
		ok = ((dr < 1e-11) && (dt < 1e-11) && (n1 == n2) && (n1 > 1)) ? "OK" : "NG"
		printf "%s (R %.1e, T_max %.1e, %d / %d iterations)", ok, dr, dt, n1, n2 }')
	echo "  $1 : table == expression in T : $res"
	case "$res" in NG*) status=1 ;; esac
}
awk '/^convection/{print; print "convectiontemptable = -100 0.76  2000 4.96"; next} {print}' "$WORK/thermal_conv.ofe" > "$WORK/txa_t.ofe"
awk '/^convection/{print; print "convectionexpr = 1 + 0.002 * (T - 20)"; next} {print}' "$WORK/thermal_conv.ofe" > "$WORK/txa_e.ofe"
tx_same "(a) h(T) = h (1 + 0.002 (T - 20))" txa_t.ofe txa_e.ofe
awk '/^convection/{print; print "convectiontemptable = -100 0.76  2000 4.96"; print "convectionexpr = 0.5 + 1.5 * step(x - 0.005)"; next} {print}' "$WORK/thermal_conv.ofe" > "$WORK/txb_t.ofe"
awk '/^convection/{print; print "convectionexpr = (0.5 + 1.5 * step(x - 0.005)) * (1 + 0.002 * (T - 20))"; next} {print}' "$WORK/thermal_conv.ofe" > "$WORK/txb_e.ofe"
tx_same "(b) h(x, T) = h (0.5 + 1.5 step(x - 0.005)) (1 + 0.002 (T - 20))" txb_t.ofe txb_e.ofe
awk '/^radiation =/{print; print "radiationtemptable = 0 0.2  200 1.0"; next} {print}' "$WORK/thermal_rad.ofe" > "$WORK/txc_t.ofe"
awk '/^radiation =/{print; print "radiationexpr = 0.2 + 0.004 * T"; next} {print}' "$WORK/thermal_rad.ofe" > "$WORK/txc_e.ofe"
tx_same "(c) e(T) = 0.2 + 0.004 T" txc_t.ofe txc_e.ofe
awk '/^convection/{print; print "convectionexpr = (T - 1000) / 1000"; next} {print}' "$WORK/thermal_conv.ofe" > "$WORK/txx_neg.ofe"
ex_runerr "convectionexpr in T that is negative on the faces (runtime)" txx_neg.ofe "is negative or not finite at 640 surface points"

# ---- 面どうしの相互放射 (radiationexchange、構造格子) ----
#
# 形態係数は閉形式 (周回積分 A_i F_ij = (1/2π) ∮∮ ln r dl_i・dl_j の平行な辺の対)、
# 放射度は密に一度だけ解く (thermal.c の rx_build の注釈)。検査は教科書の閉形式
# (平行な長方形・辺を共有する直交長方形) と、相互性から厳密に決まる面積の比。
echo "[thermal radiation exchange] gray-diffuse surface-to-surface radiation (view factors)"
cp "$SRC/thermal_cavity.ofe" "$SRC/thermal_rad.ofe" "$WORK/"
rx_row() { awk -v r="$1" '$0 ~ ("radiation exchange : row " r ",") { print $NF; exit }' "$WORK/ofe.log"; }
set -- $(awk 'BEGIN { pi = atan2(0, -1); X = 1; Y = 1
	F = (2 / (pi * X * Y)) * (log(sqrt((1 + X * X) * (1 + Y * Y) / (1 + X * X + Y * Y))) + X * sqrt(1 + Y * Y) * atan2(X, sqrt(1 + Y * Y)) + Y * sqrt(1 + X * X) * atan2(Y, sqrt(1 + X * X)) - X * atan2(X, 1) - Y * atan2(Y, 1))
	W = 1; H = 1
	G = (1 / (pi * W)) * (W * atan2(1, W) + H * atan2(1, H) - sqrt(H * H + W * W) * atan2(1, sqrt(H * H + W * W)) + 0.25 * log(((1 + W * W) * (1 + H * H) / (1 + W * W + H * H)) * ((W * W * (1 + W * W + H * H) / ((1 + W * W) * (W * W + H * H))) ^ (W * W)) * ((H * H * (1 + H * H + W * W) / ((1 + H * H) * (H * H + W * W))) ^ (H * H))))
	printf "%.15e %.15e", F, G }')
fpar=$1; fper=$2
# (1) 開いた立方体の空洞 (thermal_cavity.ofe) : 行ごとの F∞ が閉形式に機械精度で一致
th_run thermal_cavity.ofe
compare "cavity floor -> opening == parallel squares (Hottel) [-]" "$(rx_row 2)" "$fpar" 1e-10
compare "cavity wall -> opening == perpendicular squares, common edge [-]" "$(rx_row 3)" "$fper" 1e-10
compare "cavity : sum A F_inf / sum A == opening / wall area = 0.2 [-]" "$(rx_sum)" 0.2 1e-10
th_energy "radiation exchange, open cavity"
tex=$(th_t)
awk '!/^radiationexchange/' "$SRC/thermal_cavity.ofe" > "$WORK/thrx0.ofe"
th_run thrx0.ofe
res=$(awk -v a="$tex" -v b="$(th_t)" 'BEGIN { printf "%s (T_max %.6f with exchange vs %.6f without)", (a > b) ? "OK" : "NG", a, b }')
echo "  exchange inside the cavity reduces the heat lost to the ambient : $res"
case "$res" in NG*) status=1 ;; esac
# (2) 壁で隔てた 2 つの空洞 : 空洞 1 の奥の壁 (x = 2mm) は空洞 2 の奥の壁と向き合うが、
#     間の壁で遮られるので F∞ は 1 つの空洞のときと同じ閉形式のまま (遮蔽の検査)。
#     遮蔽を見ないと F∞ が減る。面積の比 12/44 も相互性から厳密
awk '/^geometry = 0 1 4e-3/{print "geometry = 0 1 2e-3 4e-3 0.5e-3 2.5e-3 1e-3 3e-3"; print "geometry = 0 1 6e-3 8e-3 0.5e-3 2.5e-3 1e-3 3e-3"; next}
	/^radiation = /{ if (!r) { print "radiation = 0.8 10  2e-3 8e-3  0.5e-3 2.5e-3  1e-3 3e-3"; print "radiation = 0.8 10  2e-3 2e-3  0.5e-3 2.5e-3  1e-3 3e-3" } r = 1; next } {print}' \
	"$SRC/thermal_cavity.ofe" > "$WORK/thrx2.ofe"
th_run thrx2.ofe
compare "two cavities : far wall -> opening unchanged (occlusion by the wall) [-]" "$(rx_row 2)" "$fper" 1e-10
compare "two cavities : sum A F_inf / sum A == 12/44 [-]" "$(rx_sum)" "$(awk 'BEGIN { printf "%.15e", 12 / 44 }')" 1e-10
th_energy "radiation exchange, two cavities"
# (3) 凸な棒 (thermal_rad.ofe) : 見える面の対が無いので、通常の輻射と全桁一致
th_run thermal_rad.ofe
rr=$(th_r); tr0=$(th_t)
awk '/^radiation /{print; print "radiationexchange = 1"; next} {print}' "$SRC/thermal_rad.ofe" > "$WORK/thrx_cv.ofe"
th_run thrx_cv.ofe
compare "convex bar with exchange == plain radiation : R [ohm]" "$(th_r)" "$rr" 1e-12
compare "convex bar with exchange == plain radiation : T_max [degC]" "$(th_t)" "$tr0" 1e-12
# (4) 閉じた空洞 (導体の中の空隙) : Σ_j F_ij = 1 なので周囲へ逃げる熱は 0
#     (内部で熱を運ぶだけ)。許容 1e-10 (I²R に対して)
awk '/^geometry = 0 1 4e-3/{print "geometry = 0 1 4e-3 6e-3 0.5e-3 2.5e-3 0.5e-3 2.2e-3"; next}
	/^radiation = /{ if (!r) print "radiation = 0.8 10  4e-3 6e-3  0.5e-3 2.5e-3  0.5e-3 2.2e-3"; r = 1; next } {print}' \
	"$SRC/thermal_cavity.ofe" > "$WORK/thrx_void.ofe"
th_run thrx_void.ofe
res=$(awk '/joule power/ { for (i = 1; i <= NF; i++) { if ($i == "R") a = $(i+2); if ($i == "radiation") g = $(i+2) + 0 } }
	END { d = g / a; if (d < 0) d = -d; printf "%s (to radiation / I^2 R = %.1e)", (d < 1e-10) ? "OK" : "NG", d }' "$WORK/ofe.log")
echo "  closed void : no heat leaves by radiation : $res"
case "$res" in NG*) status=1 ;; esac
compare "closed void : sum A F_inf / sum A == 0 [-]" "$(awk -v s="$(rx_sum)" 'BEGIN { printf "%.15e", 1 + s }')" 1 1e-12
th_energy "radiation exchange, closed void"
# (4b) 熱平衡 : 電流 0 (waveform = 0 0) で全体が T_r なら、どんな形・ε でも q = 0 なので
#      温度は T_r のまま動かない。**反射の項 (1 - ε) の取り違えはこれでしか落ちない**
#      (形態係数の検査は幾何だけ、閉じた空洞の恒等式は放射度の行列に依らない)
awk '/^radiation = /{ sub(/ 10 /, " 20 ") } /^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 0.5 10 0.5"; print "waveform = 0 0"; next} {print}' \
	"$SRC/thermal_cavity.ofe" > "$WORK/thrx_eq.ofe"
th_run thrx_eq.ofe
#      (T_max はヒートシンクの 20 degC に張り付くので見ない。平均温度で見る)
compare "radiation exchange, equilibrium (I = 0, all at T_r) : T_mean stays 20 degC [degC]" \
	"$(awk '/T_mean/ { print $8; exit }' "$WORK/ofe.log")" 20 1e-12
# (4c) α = 0 では対角を Newton、他の面の分を Picard で 5 回 (実測)。上限を assert する
#      (接線に Q_ii でなく ε を使う誤りは Q_ii = ε(1 - O(F²)) と近いので回数も変わらず、
#      不動点も同じ。検出できない等価な変異として README に記す)
awk '/^tempco/{print "tempco = 2 0 0"; next} {print}' "$SRC/thermal_cavity.ofe" > "$WORK/thrx_a0.ofe"
th_run thrx_a0.ofe
nit=$(awk '/converged in/ { print $3; exit }' "$WORK/ofe.log")
if [ -n "$nit" ] && [ "$nit" -le 6 ]; then
	echo "  radiation exchange (alpha = 0) : converged in $nit iterations (<= 6) -> OK"
else
	echo "  radiation exchange (alpha = 0) : ${nit:-?} iterations (> 6) -> NG" >&2
	status=1
fi
# (5) 過渡 (CN) の熱の収支
awk '/^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 0.5 20 0.5"; next} {print}' \
	"$SRC/thermal_cavity.ofe" > "$WORK/thrx_tr.ofe"
th_run thrx_tr.ofe
th_balance "radiation exchange, transient (CN)"
# (7) 非構造格子 (thermal.c の rx_build_tet の注釈)。六面体の空洞は面が軸に平行なので、
#     辺の対は平行 (閉形式) か直交 (寄与 0) だけになり、構造格子と同じ離散問題になる :
#     同じ格子点の構造格子 (x を 20 分割) と R・T_max・T_mean が全桁一致 (空洞・2 つの空洞・
#     閉じた空隙)。四面体の空洞は斜めの辺の対 (数値積分) を通り、行ごとの F∞ が
#     閉形式に 1e-10 で一致する (三角形に割っても面の和は同じ形態係数)
for m in thermal_cavity_hex thermal_cavity_tet thermal_cavity2_hex thermal_void_hex; do cp "$SRC/$m.msh" "$WORK/"; done
rx_unst() {	# rx_unst <格子> <構造格子の入力> <出力> : 同じ形の非構造格子の入力にする
	awk -v m="$1" '/^xmesh|^ymesh|^zmesh|^geometry|^conductor/{next}
		/^material/{print "mesh = " m ".msh"; print; print "region = 1 2"; print "electrode = 10 0"; print "electrode = 11 1"; next}
		{print}' "$WORK/$2" > "$WORK/$3"
}
rx_x20() { awk '/^xmesh/{print "xmesh = 0 20 0.01"; next} {print}' "$WORK/$1" > "$WORK/$2"; }
rx_same() {	# rx_same <ラベル> <構造格子の入力> <六面体の格子>
	rx_x20 "$2" rxg.ofe
	th_run rxg.ofe; r0=$(th_r); t0=$(th_t); m0=$(t3_tm); f0=$(rx_sum)
	rx_unst "$3" rxg.ofe rxh.ofe
	th_run rxh.ofe
	compare "$1 : hexahedra == structured grid : R [ohm]" "$(th_r)" "$r0" 1e-10
	compare "$1 : hexahedra == structured grid : T_max [degC]" "$(th_t)" "$t0" 1e-10
	compare "$1 : hexahedra == structured grid : T_mean [degC]" "$(t3_tm)" "$m0" 1e-10
	compare "$1 : hexahedra == structured grid : sum A F_inf / sum A [-]" "$(awk -v s="$(rx_sum)" 'BEGIN { printf "%.15e", 1 + s }')" \
		"$(awk -v s="$f0" 'BEGIN { printf "%.15e", 1 + s }')" 1e-12
	th_energy "$1, hexahedra"
}
cp "$WORK/thrx2.ofe" "$WORK/thrx2s.ofe"
rx_same "open cavity" thermal_cavity.ofe thermal_cavity_hex
compare "hexahedra : cavity floor -> opening == parallel squares [-]" "$(rx_row 2)" "$fpar" 1e-10
rx_same "two cavities (occlusion by the wall)" thrx2s.ofe thermal_cavity2_hex
compare "hexahedra : two cavities, far wall -> opening (occluded) [-]" "$(rx_row 2)" "$fper" 1e-10
rx_same "closed void" thrx_void.ofe thermal_void_hex
res=$(awk '/joule power/ { for (i = 1; i <= NF; i++) { if ($i == "R") a = $(i+2); if ($i == "radiation") g = $(i+2) + 0 } }
	END { d = g / a; if (d < 0) d = -d; printf "%s (to radiation / I^2 R = %.1e)", (d < 1e-10) ? "OK" : "NG", d }' "$WORK/ofe.log")
echo "  hexahedra : closed void, no heat leaves by radiation : $res"
case "$res" in NG*) status=1 ;; esac
#     四面体 : 斜めの辺を含む三角形の面
rx_x20 thermal_cavity.ofe rxg.ofe
rx_unst thermal_cavity_tet rxg.ofe rxt.ofe
th_run rxt.ofe
compare "tetrahedra : cavity floor -> opening == parallel squares (Hottel) [-]" "$(rx_row 2)" "$fpar" 1e-10
compare "tetrahedra : cavity wall -> opening == perpendicular squares [-]" "$(rx_row 3)" "$fper" 1e-10
compare "tetrahedra : sum A F_inf / sum A == 0.2 [-]" "$(rx_sum)" 0.2 1e-10
th_energy "radiation exchange, tetrahedra"
tex=$(th_t)
awk '!/^radiationexchange/' "$WORK/rxt.ofe" > "$WORK/rxt0.ofe"
th_run rxt0.ofe
res=$(awk -v a="$tex" -v b="$(th_t)" 'BEGIN { printf "%s (T_max %.6f with exchange vs %.6f without)", (a > b) ? "OK" : "NG", a, b }')
echo "  tetrahedra : exchange inside the cavity reduces the heat lost to the ambient : $res"
case "$res" in NG*) status=1 ;; esac
awk '/^thermal/{print; print "heatcap = 2 3.4e6"; print "transient = 0.5 20 0.5"; next} {print}' \
	"$WORK/rxt.ofe" > "$WORK/rxt_tr.ofe"
th_run rxt_tr.ofe
th_balance "radiation exchange, tetrahedra, transient (CN)"
#     2 値の判定 (向き合うか・遮られるか) が丸めで割れないこと : 節点の座標を 1 ulp 程度
#     揺らした格子でも同じ答え (同一平面の対の n・d = ±1e-20 や、共有辺を通る線分。
#     どちらも CI の Linux / macOS でだけ落ちたことがある)
rx_pert() {	# rx_pert <格子> : 座標に相対 2e-16 の乱数を掛けた <格子>_p.msh
	awk 'BEGIN { srand(11) } /^\$Nodes/ { n = 1; print; getline; print; next } /^\$EndNodes/ { n = 0 }
		n { printf "%d %.17g %.17g %.17g\n", $1, $2 * (1 + (rand() - 0.5) * 4e-16), $3 * (1 + (rand() - 0.5) * 4e-16), $4 * (1 + (rand() - 0.5) * 4e-16); next }
		{ print }' "$WORK/$1.msh" > "$WORK/$1_p.msh"
}
rx_pert thermal_cavity_tet
awk '/^mesh/{print "mesh = thermal_cavity_tet_p.msh"; next} {print}' "$WORK/rxt.ofe" > "$WORK/rxtp.ofe"
th_run rxtp.ofe
compare "tetrahedra, perturbed by 1 ulp : cavity floor -> opening (Hottel) [-]" "$(rx_row 2)" "$fpar" 1e-10
compare "tetrahedra, perturbed by 1 ulp : sum A F_inf / sum A == 0.2 [-]" "$(rx_sum)" 0.2 1e-10
rx_pert thermal_cavity2_hex
rx_x20 thrx2s.ofe rxg.ofe
th_run rxg.ofe; f0=$(rx_sum)
rx_unst thermal_cavity2_hex_p rxg.ofe rxhp.ofe
th_run rxhp.ofe
compare "two cavities, hexahedra perturbed by 1 ulp == structured grid : sum A F_inf / sum A [-]" \
	"$(awk -v s="$(rx_sum)" 'BEGIN { printf "%.15e", 1 + s }')" "$(awk -v s="$f0" 'BEGIN { printf "%.15e", 1 + s }')" 1e-12
# (8) 高次の四面体の曲がった面 (thermal.c の rx_build_tet)。境界は辺を 2p 分割した折れ線 (周回積分は境界だけで
#     決まる)、面積は曲がった面の積分、凹の面は自分を見る (F_ii を面の積分点の対で直接積分)、遮蔽物も曲がった面
#     ((2p)² 枚の三角形)。
#     (a) 平らな面の 2 次の格子 (thermal_cavity_tet2.msh、gmsh_cavity.py) : 行ごとの F∞ が Hottel に 1e-10
#         (折れ線が直線の上に乗るので周回積分は 1 次と同じ値)
#     (b) 閉じた球の空隙 (thermal_sphere_void.ofe) : Σ A F∞ / Σ A が 2 次 4e-3・3 次はその 0.6 倍以下 (実測 2.7e-3 /
#         1.3e-3)、周囲へ逃げる熱 / I²R が 1e-5 以下、熱の収支の恒等式。F_ii を落とすと 1.2e-2、遮蔽を平らな面で
#         見ると対の 96% が遮られ F∞ = 0.96 (どちらも実測)
cp "$SRC/thermal_cavity_tet2.msh" "$SRC/sphere_void_p2.msh" "$SRC/sphere_void_p3.msh" "$SRC/thermal_sphere_void.ofe" "$WORK/"
rx_x20 thermal_cavity.ofe rxg.ofe
rx_unst thermal_cavity_tet2 rxg.ofe rxt2.ofe
th_run rxt2.ofe
compare "second-order tetrahedra (flat faces) : cavity floor -> opening == parallel squares (Hottel) [-]" "$(rx_row 2)" "$fpar" 1e-10
compare "second-order tetrahedra (flat faces) : cavity wall -> opening == perpendicular squares [-]" "$(rx_row 3)" "$fper" 1e-10
compare "second-order tetrahedra (flat faces) : sum A F_inf / sum A == 0.2 [-]" "$(rx_sum)" 0.2 1e-10
th_energy "radiation exchange, second-order tetrahedra"
rxs_loss() {	# 周囲へ逃げる熱 / I²R
	awk '/joule power/ { for (i = 1; i <= NF; i++) { if ($i == "R") a = $(i+2); if ($i == "radiation") g = $(i+2) + 0 } }
		END { d = g / a; if (d < 0) d = -d; printf "%.3e", d }' "$WORK/ofe.log"
}
for o in 2 3; do
	sed "s/^mesh = .*/mesh = sphere_void_p$o.msh/" "$WORK/thermal_sphere_void.ofe" > "$WORK/rxs$o.ofe"
	th_run "rxs$o.ofe"
	th_energy "radiation exchange, spherical void, order $o"
	eval "rxs_c$o=\$(rx_sum); rxs_l$o=\$(rxs_loss)"
done
res=$(awk -v a="$rxs_c2" -v b="$rxs_c3" -v la="$rxs_l2" -v lb="$rxs_l3" 'function ab(x) { return (x < 0) ? -x : x }
	BEGIN { ok = (a != "") && (ab(a) <= 4e-3) && (ab(b) <= 0.6 * ab(a)) && (la <= 1e-5) && (lb <= 1e-5)
	printf "%s (sum A F_inf / sum A : P2 %.2e, P3 %.2e; to radiation / I^2 R : %.1e, %.1e)", ok ? "OK" : "NG", a, b, la, lb }')
echo "  closed spherical void (curved faces) : the enclosure closes as the order rises, no heat leaves : $res"
case "$res" in NG*) status=1 ;; esac
#     (c) 高次の六面体・角柱の平らな面 (thermal_cavity_hex2s.msh = 20 節点 / thermal_cavity_prism2s.msh = 15 節点、
#         mkmesh.py cavity_hex -nx 5 [-prism 1] を gmsh の setOrder(2) (SecondOrderIncomplete) で 2 次にしたもの) :
#         行ごとの F∞ が Hottel に 1e-10。角柱は底面・天井が三角形の面、壁が四角形の面 (面の角の参照座標の対応
#         elem3d_face_point の誤りはここで落ちる)
cp "$SRC/thermal_cavity_hex2s.msh" "$SRC/thermal_cavity_prism2s.msh" "$WORK/"
rx_x20 thermal_cavity.ofe rxg.ofe
for m in thermal_cavity_hex2s thermal_cavity_prism2s; do
	rx_unst "$m" rxg.ofe rxh2.ofe
	th_run rxh2.ofe
	compare "$m (flat faces) : cavity floor -> opening == parallel squares (Hottel) [-]" "$(rx_row 2)" "$fpar" 1e-10
	compare "$m (flat faces) : cavity wall -> opening == perpendicular squares [-]" "$(rx_row 3)" "$fper" 1e-10
	compare "$m (flat faces) : sum A F_inf / sum A == 0.2 [-]" "$(rx_sum)" 0.2 1e-10
	th_energy "radiation exchange, $m"
done
#     (d) 円環の穴の内面 (曲がった面、両端が開いた円筒) : 側面から両端の開口への形態係数は
#         F∞ = a (1 − F12) / L、F12 = ½ [X − √(X² − 4)]、X = 2 + L²/a² (円板どうし、面積の相互性)。
#         輻射を内面だけ (|x|, |y| < 0.6mm の直方体、外側の面の頂点の平均は 0.68mm 以上) に課す。
#         境界の折れ線 (各辺 2p 分割) の誤差は弧の中心角 θ の分割で (θ / 2p)² / 8 程度 (2 次の 12 分割・3 次の 8 分割で
#         2.1e-3) なので許容は 2e-3。実測 (1 次の六面体の折れ線は −7.0e-3 / −1.5e-2) :
#           2 次 (thermal_ann_h27 / _h27b、12 / 24 分割) −8.4e-4 / −3.0e-4、3 次 (ann_hex3a / 3b、8 / 16 分割)
#           −3.0e-4 / −1.3e-4、4 次 (ann_hex4a、8 分割) 1.5e-6
#         z に積んだ面は中心の法線が中心を結ぶ線と直交し、中心だけでは「同一平面」になるので、面の積分点で
#         向き合うかを見る (rx_vis_curved。それを落とすと積んだ対の F が抜けて 3 次 +3.7e-3、4 次 +4.0e-3、実測)。
#         六面体と角柱 (側面は四角形) は同じ頂点・同じ面なので F∞ が全桁一致する
for m in thermal_ann_h27 thermal_ann_h27b thermal_ann_p18 ann_hex1b ann_hex3a ann_hex3b ann_prism3a ann_prism3b ann_hex4a ann_prism4a; do
	cp "$SRC/$m.msh" "$WORK/"
	case "$m" in thermal_*) lz=2e-4 ;; *) lz=1e-4 ;; esac
	printf 'OpenFEM 1 0\ntitle = radiation exchange inside the hole of an annulus\nmesh = %s.msh\nmaterial = 1.0 1e6\ntempco = 2 0 0\nkthermal = 2 10\nregion = 1 2\nelectrode = 10 0\nelectrode = 11 1\nconvection = 2000 20\nradiation = 0.8 20 -0.6e-3 0.6e-3 -0.6e-3 0.6e-3 0 %s\nradiationexchange = 1\ntemperature = 20\nthermal = 10\nanalysis = R\nsolver = 100000 20000 1e-12\nend\n' "$m" "$lz" > "$WORK/rxan.ofe"
	th_run rxan.ofe
	th_energy "radiation exchange, hole of $m"
	e=$(awk -v s="$(rx_sum)" -v L="$lz" 'BEGIN { if (s == "") { print "nan"; exit }
		a = 0.5e-3; X = 2 + L * L / (a * a); f12 = 0.5 * (X - sqrt(X * X - 4)); f = a * (1 - f12) / L
		printf "%.6e", (s - f) / f }')
	eval "rxa_$m=\$e; rxs_$m=\$(rx_sum)"
	case "$m" in
	ann_hex1b) ;;
	*) res=$(awk -v e="$e" 'BEGIN { a = (e < 0) ? -e : e; printf "%s (%+.2e)", (a <= 2e-3) ? "OK" : "NG", e }')
	   echo "  $m : hole side -> both openings == a (1 - F12) / L : $res"
	   case "$res" in NG*) status=1 ;; esac ;;
	esac
done
res=$(awk -v a2="$rxa_thermal_ann_h27" -v b2="$rxa_thermal_ann_h27b" -v a3="$rxa_ann_hex3a" -v b3="$rxa_ann_hex3b" \
	-v l1="$rxa_ann_hex1b" -v a4="$rxa_ann_hex4a" 'function ab(x) { return (x < 0) ? -x : x }
	BEGIN { ok = (ab(b2) <= 0.5 * ab(a2)) && (ab(b3) <= 0.5 * ab(a3)) && (ab(b3) * 20 <= ab(l1)) && (ab(a4) < ab(a3))
	printf "%s (P2 %.1e -> %.1e, P3 %.1e -> %.1e, P1 facets %.1e, P4 %.1e)", ok ? "OK" : "NG", a2, b2, a3, b3, l1, a4 }')
echo "  hole of an annulus : the curved faces converge under refinement and beat the P1 facets : $res"
case "$res" in NG*) status=1 ;; esac
for p in thermal_ann_h27:thermal_ann_p18 ann_hex3a:ann_prism3a ann_hex3b:ann_prism3b ann_hex4a:ann_prism4a; do
	eval "x=\$rxs_${p%%:*}; y=\$rxs_${p#*:}"
	compare "${p#*:} == ${p%%:*} (same vertices, quadrilateral side faces) : sum A F_inf / sum A [-]" \
		"$(awk -v s="$y" 'BEGIN { printf "%.15e", 1 + s }')" "$(awk -v s="$x" 'BEGIN { printf "%.15e", 1 + s }')" 1e-12
done
#     (e) 係数は面を選んだ点 (頂点の平均) で引く : 直方体の境目が外側の面の頂点の平均 (0.683mm) と曲がった面の
#         中央 (0.707mm) の間にあると、中央で引いた係数は無い (実測 : 異常終了)。走り切って熱の収支が閉じること
sed 's/-0.6e-3 0.6e-3 -0.6e-3 0.6e-3/-0.7e-3 0.7e-3 -0.7e-3 0.7e-3/; s/^mesh = .*/mesh = thermal_ann_h27.msh/; s/ 0 1e-4$/ 0 2e-4/' "$WORK/rxan.ofe" > "$WORK/rxan7.ofe"
th_run rxan7.ofe
th_energy "radiation exchange, box edge between the corner mean and the curved centre"
# (6) 弾くべき入力
# (5) ε(T) : 値が一定の表は ε の倍率そのもの、T に依る表は構造格子と六面体の格子 (上の rxt.ofe と同じ格子点) で一致する
awk '/^radiationexchange/{print; print "radiationtemptable = 0 0.5 500 0.5"; next} {print}' "$SRC/thermal_cavity.ofe" > "$WORK/thrx_t1.ofe"
awk '/^radiation = /{ $3 = $3 / 2 } {print}' "$SRC/thermal_cavity.ofe" > "$WORK/thrx_t2.ofe"
th_run thrx_t1.ofe; r1=$(th_r)
th_run thrx_t2.ofe
compare "radiation exchange, constant e(T) table 0.5 == half the emissivity : R [ohm]" "$(th_r)" "$r1" 1e-12
awk '/^radiationexchange/{print; print "radiationtemptable = 0 0.2 200 1"; next} {print}' "$SRC/thermal_cavity.ofe" > "$WORK/thrx_t3.ofe"
th_run thrx_t3.ofe; r1=$(th_r)
th_energy "radiation exchange with e(T)"
awk '/^radiationexchange/{print; print "radiationexpr = 0.2 + 0.004 * T"; next} {print}' "$SRC/thermal_cavity.ofe" > "$WORK/thrx_t5.ofe"
th_run thrx_t5.ofe
compare "radiation exchange, e(T) expression == table : R [ohm]" "$(th_r)" "$r1" 1e-10
rx_same "open cavity with e(T)" thrx_t3.ofe thermal_cavity_hex
awk '/^radiationexchange/{print "radiationexchange = 2"; next} {print}' "$SRC/thermal_cavity.ofe" > "$WORK/thrxx_2.ofe"
th_reject "radiationexchange = 2" thrxx_2.ofe "invalid radiationexchange data"

# ---- 静磁場の過渡解析 (analysis = M + transient : 渦電流 + ヒステリシス) ----
#
# -∇・(ν∇A) + σ(∂A/∂t - c_k) = J_s(t) を後退 Euler で解く (solve.c の mag_transient の注釈)。
# 孤立した導電領域ごとに正味の電流 0 (c_k を射影質量で消去)。刻みに ΔA を掛けると
#   入力 b・ΔA = 磁気の仕事 ΔA・r_ja + 渦電流損 ΔA・M_eff ΔA/Δt
# が反復の打ち切りを除いて厳密 (ログの energy の行)。
echo "[transient M] eddy currents + hysteresis in the time domain (Az, backward Euler)"
cp "$SRC/lamination_step.ofe" "$SRC/plate_line_ja_eddy.ofe" "$SRC/plate_line_ja.ofe" "$WORK/"
mt_b() { awk -F, 'END { print $5 }' "$WORK/ofe_transient.csv"; }
mt_energy() {	# mt_energy <ラベル> <許容> : 入力 = 磁気の仕事 + 渦電流損
	res=$(awk -v tol="$2" '/energy \(per unit length\)/ { for (i = 1; i <= NF; i++) {
			if ($i == "input") a = $(i+2) + 0
			if ($i == "work") b = $(i+2) + 0
			if ($i == "loss") c = $(i+2) + 0 } got = 1 }
		END { if (!got) { printf "NG (no energy line)"; exit }
		      d = (a - b - c) / a; if (d < 0) d = -d
		      printf "%s (%.1e)", (d < tol) ? "OK" : "NG", d }' "$WORK/ofe.log")
	echo "  $1 : input = magnetic work + eddy loss : $res"
	case "$res" in NG*) status=1 ;; esac
}
mt_loss() { awk '/energy \(per unit length\)/ { for (i = 1; i <= NF; i++) if ($i == "loss") print $(i+2) + 0 }' "$WORK/ofe.log"; }
# (1) 線形の積層板のステップ応答 (lamination_step.ofe) : Fourier 級数解と、後退 Euler の
#     1 次の時間誤差。100 / 200 刻みの Richardson 補外 2 B200 - B100 は空間の h² 誤差だけ
#     (+6e-5) が残るので許容 2e-4
bex=$(awk 'BEGIN { pi = atan2(0, -1); mu = 4e-7 * pi * 1000; tau = 1e6 * mu * 0.2e-3 * 0.2e-3; t = 1e-5
	S = 0; for (k = 1; k < 4000; k += 2) S += 8 / (k * k * pi * pi) * exp(-k * k * pi * pi * t / tau)
	printf "%.12e", mu * 1000 * (1 - S) }')
th_run lamination_step.ofe
b100=$(mt_b)
mt_energy "lamination, 100 steps" 1e-9
awk '/^transient/{print "transient = 1e-5 200"; next} {print}' "$SRC/lamination_step.ofe" > "$WORK/lam200.ofe"
th_run lam200.ofe
b200=$(mt_b)
compare "lamination step : B_mean, Richardson 2 B(200) - B(100) vs Fourier series [T]" \
	"$(awk -v a="$b100" -v b="$b200" 'BEGIN { printf "%.12e", 2 * b - a }')" "$bex" 2e-4
res=$(awk -v a="$b100" -v b="$b200" -v e="$bex" 'BEGIN {
	e1 = (a - e) / e; if (e1 < 0) e1 = -e1
	e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 1.85) && (q < 2.25)) ? "OK" : "NG", e1, e2, q }')
echo "  lamination step : first-order in time (100 -> 200 steps) : $res"
case "$res" in NG*) status=1 ;; esac
#     正味の電流 0 の射影を外すと、板の電流が回路の外へ逃げて Fourier 級数から外れる
# (2) σ = 0 の J-A : 刻みを電流掃引の点 (plate_line_ja.ofe) に揃えると解の列が一致する
#     (刻みの式が静磁場そのものになる)。B の列を印字の全桁で比べる
th_run plate_line_ja.ofe
awk '/Jiles-Atherton hysteresis/ { f = 1; next } f && (NF == 6) && ($1 ~ /^[0-9]+$/) && ($2 ~ /e/) { print $1, $2, $4 }' "$WORK/ofe.log" > "$WORK/mt_sweep.txt"
awk '/^currentsweep|^jasub/{next} /^current =/{print; print "transient = 11 11"; print "waveform = 0 0 1 0.5 2 1 3 2 4 1 5 0 6 -1 7 -2 8 -1 9 0 10 1 11 2"; next}
	/^nlsolver/{print; print "jasub = 40"; next} {print}' "$SRC/plate_line_ja.ofe" > "$WORK/mt_ja0.ofe"
th_run mt_ja0.ofe
awk '/H_mean/ { f = 1; next } f && (NF == 7) && ($1 ~ /^[0-9]+$/) && ($3 ~ /e/) { print $1, $3, $6 }' "$WORK/ofe.log" > "$WORK/mt_tr.txt"
if [ -s "$WORK/mt_sweep.txt" ] && cmp -s "$WORK/mt_sweep.txt" "$WORK/mt_tr.txt"; then
	echo "  sigma = 0 transient == quasi-static current sweep (11 steps, all printed digits) -> OK"
else
	echo "  sigma = 0 transient differs from the quasi-static current sweep -> NG" >&2
	diff "$WORK/mt_sweep.txt" "$WORK/mt_tr.txt" | head -4 >&2
	status=1
fi
mt_energy "sigma = 0 hysteresis (input == loop work)" 1e-8
# (3) J-A + 渦電流 (plate_line_ja_eddy.ofe、1 区間 1 ms と 2 ms) : 恒等式、渦電流損が
#     周期に反比例 (比 2)、終わりの B が独立な ODE 積分の値 1.342754 T に 1/T で近づく
th_run plate_line_ja_eddy.ofe
mt_energy "hysteresis + eddy currents, 1 ms per segment" 1e-9
l1=$(mt_loss); bb1=$(mt_b)
awk '/^transient/{print "transient = 0.022 110"; next}
	/^waveform/{ s = "waveform ="; for (i = 3; i <= NF; i += 2) s = s " " (2 * $i) " " $(i+1); print s; next } {print}' \
	"$SRC/plate_line_ja_eddy.ofe" > "$WORK/mt_je2.ofe"
th_run mt_je2.ofe
mt_energy "hysteresis + eddy currents, 2 ms per segment" 1e-9
l2=$(mt_loss); bb2=$(mt_b)
res=$(awk -v a="$l1" -v b="$l2" 'BEGIN { q = (b > 0) ? a / b : 0
	printf "%s (%.4e -> %.4e J/m, ratio %.4f)", ((q > 1.98) && (q < 2.02)) ? "OK" : "NG", a, b, q }')
echo "  classical eddy loss halves when the period doubles : $res"
case "$res" in NG*) status=1 ;; esac
res=$(awk -v a="$bb1" -v b="$bb2" 'BEGIN { r = 1.342754
	e1 = a - r; if (e1 < 0) e1 = -e1
	e2 = b - r; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (|B - B_ODE| %.2e -> %.2e, ratio %.2f)", ((e1 < 5e-5) && (q > 1.7) && (q < 2.3)) ? "OK" : "NG", e1, e2, q }')
echo "  final B approaches the independent J-A ODE value as 1/T : $res"
case "$res" in NG*) status=1 ;; esac
# (4) 弾くべき入力
awk '/^transient/{print; print "currentsweep = 0.5 1"; next} {print}' "$SRC/lamination_step.ofe" > "$WORK/mtx_sw.ofe"
th_reject "transient M with currentsweep" mtx_sw.ofe "cannot be combined with currentsweep"

# ---- 断面 2 次元の三角形の格子 (1 次) の静磁場の過渡解析 (M + transient : 渦電流 + ヒステリシス) ----
#
# mag_transient の三角形の分岐 : σ の質量は導体でない要素の σ で組み (assemble_mass_tri_elem)、孤立した導電領域は
# 要素の節点をまとめ、行列は積分点ごとのテンソル (assemble_ja_tri_matrix)、J-A の状態は積分点ごと (assemble_ja_tri)。
# lam2d.msh は plate2d と同じ形で間隙を 40 分割した 1 次の三角形 (plate2d_p3.geo の NW 4 / NG 40 / NT 2):
#   (a) 積層板のステップ応答 : Richardson 2 B(200) − B(100) が Fourier 級数に 2e-4 ([transient M] と同じ根拠、実測 +4.4e-5)、
#       時間の 1 次 (誤差比 2.04)、入力 = 磁気の仕事 + 渦電流損。導体の要素にも σ の材料 (3) を置く — 導体は撚り線
#       (一様な電流密度) なので渦電流の質量に入れてはいけない (入れる誤りは導体の材料の σ が 0 だと等価)
#   (b) σ = 0 の J-A : 刻みを電流掃引の点に揃えると、三角形の電流掃引 ([M ja 2-D] の mj_s) と B の列が印字の全桁で一致
#   (c) J-A + 渦電流 (plate_line_ja_eddy と同じ材料・波形) : 恒等式、渦電流損が周期に反比例、終わりの B が ODE の値に
#       1/T で近づく、構造格子 (間隙 20 分割) の B_mean に各刻み 1e-5・渦電流損に 1e-4 (同じ 1 次元の場の 2 つの h² の
#       離散化。実測 B は印字の全桁、損 3e-7)
#   (d) ベクトル J-A の B がスカラーに 1e-6 (場は 1 方向)
#   (e) 面内に 30 度回した格子 (lam2d の節点を awk で回す、位相は同じ) のベクトル J-A : B と渦電流損が 1e-9 で、固定点の
#       反復の総数も 10% で一致 (ベクトルの行列の pq 成分は B が軸に沿わないときにしか効かず、行列の誤りは答えを変えない)
#   (f) 反転の直後に固定点が最良の 10 倍の内側で 2 値を往復する (r_k ≈ r_{k−2}) と、2 周期の往復とみなして傾きを
#       安全側にする (三角形の (c) で実測。検出しないと 31 刻み目で収束しない)。構造格子の出力は変わらない
#   (g) 2 次の三角形 (状態と行列のテンソルは積分点ごと) : 積層板の Richardson が 1e-5 (1 次の 40 分割では届かない)、ベクトル J-A +
#       渦電流が構造格子に 1e-5 T、σ = 0 の J-A (導体を J-A にした 2 次の格子) が電流掃引と全桁一致
#   (h) 2 次の三角形のスカラーの J-A + 渦電流 : 横の磁気抵抗率 max(ν, dh/db) と積分点ごとの接線のテンソルで収束し、ベクトル J-A に 1e-6
echo "[transient M 2-D] eddy currents + hysteresis in the time domain on triangles"
cp "$SRC/lam2d.msh" "$SRC/plate2d.msh" "$SRC/plate2d_p2.msh" "$SRC/plate2d_dc.ofe" "$SRC/plate_line_ja_eddy.ofe" "$WORK/"
mt2_lam() {	# mt2_lam <刻み数> <出力>
	printf 'OpenFEM 1 0\ntitle = lamination step on triangles\nmesh = lam2d.msh\nmaterial = 1.0 1e6\nmur = 2 1000\nmaterial = 1.0 5e6\nregion = 1 2\nregion = 10 3\nregion = 11 3\nelectrode = 10 0\nelectrode = 11 1\nconductorsigma = 0 5.8e7\nconductorsigma = 1 5.8e7\nanalysis = M\ntline = X\ncurrent = 1.0\ntransient = 1e-5 %s\nnlsolver = 50 1e-10 1.0\nsolver = 50000 5000 1e-13\nend\n' "$1" > "$WORK/$2"
}
mt2_lam 100 mt2_l100.ofe; mt2_lam 200 mt2_l200.ofe
th_run mt2_l100.ofe; b100=$(mt_b)
mt_energy "triangles, lamination, 100 steps" 1e-9
th_run mt2_l200.ofe; b200=$(mt_b)
compare "triangles, lamination step : B_mean, Richardson 2 B(200) - B(100) vs Fourier series [T]" \
	"$(awk -v a="$b100" -v b="$b200" 'BEGIN { printf "%.12e", 2 * b - a }')" "$bex" 2e-4
res=$(awk -v a="$b100" -v b="$b200" -v e="$bex" 'BEGIN { e1 = (a - e) / e; if (e1 < 0) e1 = -e1; e2 = (b - e) / e; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0; printf "%s (err %.2e -> %.2e, ratio %.3f)", ((q > 1.85) && (q < 2.25)) ? "OK" : "NG", e1, e2, q }')
echo "  triangles, lamination step : first-order in time (100 -> 200 steps) : $res"
case "$res" in NG*) status=1 ;; esac
# (b) σ = 0 の J-A == 三角形の電流掃引
awk '/^region = 1 2/{print; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; next}
	/^current/{print "current = 1.0"; print "currentsweep = 0.5 1.0 2.0 1.0 0.0 -1.0 -2.0 -1.0 0.0 1.0 2.0"; print "jasub = 40"; print "nlsolver = 200 1e-7 1.0"; next} {print}' \
	"$WORK/plate2d_dc.ofe" > "$WORK/mt2_sw.ofe"
th_run mt2_sw.ofe
awk '/Jiles-Atherton hysteresis/ { f = 1; next } f && (NF == 6) && ($1 ~ /^[0-9]+$/) && ($2 ~ /e/) { print $1, $2, $4 }' "$WORK/ofe.log" > "$WORK/mt2_sweep.txt"
awk '/^currentsweep/{print "transient = 11 11"; print "waveform = 0 0 1 0.5 2 1 3 2 4 1 5 0 6 -1 7 -2 8 -1 9 0 10 1 11 2"; next} {print}' "$WORK/mt2_sw.ofe" > "$WORK/mt2_ja0.ofe"
th_run mt2_ja0.ofe
awk '/H_mean/ { f = 1; next } f && (NF == 7) && ($1 ~ /^[0-9]+$/) && ($3 ~ /e/) { print $1, $3, $6 }' "$WORK/ofe.log" > "$WORK/mt2_tr.txt"
if [ "$(wc -l < "$WORK/mt2_sweep.txt")" -eq 11 ] && cmp -s "$WORK/mt2_sweep.txt" "$WORK/mt2_tr.txt"; then
	echo "  triangles : sigma = 0 transient == quasi-static current sweep (11 steps, all printed digits) -> OK"
else
	echo "  triangles : sigma = 0 transient differs from the quasi-static current sweep -> NG" >&2
	diff "$WORK/mt2_sweep.txt" "$WORK/mt2_tr.txt" | head -4 >&2
	status=1
fi
mt_energy "triangles, sigma = 0 hysteresis (input == loop work)" 1e-8
# (c) J-A + 渦電流
mt2_je() {	# mt2_je <格子> <javector 0|1> <区間の倍率 1|2> <出力>
	awk -v m="$1" -v jv="$2" -v seg="$3" '/^xmesh|^ymesh|^zmesh|^geometry|^conductor =|^tline/{next}
		/^material/{print "mesh = " m; print; next}
		/^ja =/{print; print "region = 1 2"; print "electrode = 10 0"; print "electrode = 11 1"; print "conductorsigma = 0 5.8e7"; print "conductorsigma = 1 5.8e7"; next}
		/^analysis/{print; print "tline = X"; next}
		/^transient/{ if (seg == 2) print "transient = 0.022 110"; else print; next}
		/^waveform/{ if (seg == 2) { s = "waveform ="; for (i = 3; i <= NF; i += 2) s = s " " (2 * $i) " " $(i+1); print s } else print; next}
		/^nlsolver/{print; if (jv) print "javector = 1"; next} {print}' "$WORK/plate_line_ja_eddy.ofe" > "$WORK/$4"
}
mt2_loss() { awk '/energy \(per unit length\)/ { for (i = 1; i <= NF; i++) if ($i == "loss") print $(i+2) }' "${1:-$WORK/ofe.log}"; }	# 全桁
mt2_csv() { th_run "$1"; cp "$WORK/ofe_transient.csv" "$WORK/$2.csv"; cp "$WORK/ofe.log" "$WORK/$2.log"; }
mt2_je lam2d.msh 0 1 mt2_je1.ofe; mt2_je lam2d.msh 0 2 mt2_je2.ofe; mt2_je lam2d.msh 1 1 mt2_jev.ofe
# 面内に 30 度回した格子 (2.2 の $Nodes の y, z だけを回す)
awk 'BEGIN { c = cos(atan2(1, 1) * 4 / 6); s = sin(atan2(1, 1) * 4 / 6) } /^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && (NF == 4) { printf "%s %s %.17g %.17g\n", $1, $2, c * $3 - s * $4, s * $3 + c * $4; next } { print }' "$WORK/lam2d.msh" > "$WORK/lam2d_r30.msh"
mt2_je lam2d_r30.msh 1 1 mt2_jevr.ofe
mt2_csv plate_line_ja_eddy.ofe mt2_st
mt2_csv mt2_je1.ofe mt2_je1; mt_energy "triangles, hysteresis + eddy currents, 1 ms per segment" 1e-9; l1=$(mt2_loss); bb1=$(mt_b)
mt2_csv mt2_je2.ofe mt2_je2; mt_energy "triangles, hysteresis + eddy currents, 2 ms per segment" 1e-9; l2=$(mt2_loss); bb2=$(mt_b)
mt2_csv mt2_jev.ofe mt2_jev; lv=$(mt2_loss)
mt2_csv mt2_jevr.ofe mt2_jevr; lvr=$(mt2_loss)
lst=$(mt2_loss "$WORK/mt2_st.log")
res=$(awk -v a="$l1" -v b="$l2" 'BEGIN { q = (b > 0) ? a / b : 0
	printf "%s (%.4e -> %.4e J/m, ratio %.4f)", ((q > 1.98) && (q < 2.02)) ? "OK" : "NG", a, b, q }')
echo "  triangles : classical eddy loss halves when the period doubles : $res"
case "$res" in NG*) status=1 ;; esac
res=$(awk -v a="$bb1" -v b="$bb2" 'BEGIN { r = 1.342754; e1 = a - r; if (e1 < 0) e1 = -e1; e2 = b - r; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0; printf "%s (|B - B_ODE| %.2e -> %.2e, ratio %.2f)", ((e1 < 5e-5) && (q > 1.7) && (q < 2.3)) ? "OK" : "NG", e1, e2, q }')
echo "  triangles : final B approaches the independent J-A ODE value as 1/T : $res"
case "$res" in NG*) status=1 ;; esac
mt2_cmp() {	# mt2_cmp <ラベル> <csv a> <csv b> <B の許容 [T]> [it : 反復の総数も 10% で一致 (刻みごとの一致は丸めで OS により 1 回ずれ得る)]
	res=$(paste -d, "$WORK/$2.csv" "$WORK/$3.csv" | awk -F, -v tol="$4" -v it="$5" 'NR > 1 { d = $5 - $11; if (d < 0) d = -d; if (d > m) m = d; ia += $6; ib += $12; n++ }
		END { di = ia - ib; if (di < 0) di = -di
		      printf "%s (%d steps, max %.1e T, iterations %d / %d)", ((n == 110) && (m <= tol) && ((it != "it") || (di <= 0.1 * ib))) ? "OK" : "NG", n, m, ia, ib }')
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
mt2_cmp "triangles == structured plate_line_ja_eddy : B_mean(t)" mt2_je1 mt2_st 1e-5
compare "triangles == structured : eddy loss [J/m]" "$l1" "$lst" 1e-4
mt2_cmp "triangles : vector J-A == scalar : B_mean(t)" mt2_jev mt2_je1 1e-6
mt2_cmp "triangles rotated 30 degrees (vector J-A) == unrotated : B_mean(t) and iterations" mt2_jevr mt2_jev 1e-9 it
compare "triangles rotated 30 degrees (vector J-A) == unrotated : eddy loss [J/m]" "$lvr" "$lv" 1e-9
# (g) 2 次の三角形 (lam2d_p2.msh : 同じ形で間隙を 10 分割の 2 次)。状態と行列のテンソルは積分点ごと
cp "$SRC/lam2d_p2.msh" "$SRC/plate2d_nt8_p2.msh" "$WORK/"
for st in 100 200; do sed 's/^mesh = .*/mesh = lam2d_p2.msh/' "$WORK/mt2_l$st.ofe" > "$WORK/mt2_q$st.ofe"; done
th_run mt2_q100.ofe; q100=$(mt_b)
mt_energy "order 2, lamination, 100 steps" 1e-9
th_run mt2_q200.ofe; q200=$(mt_b)
#     Richardson の残りは 1 次 (間隙 40 分割) の +4.4e-5 に対し 2 次 (10 分割) は 1.9e-6 なので 1e-5 で 1 次と区別する
compare "order 2, lamination step : B_mean, Richardson 2 B(200) - B(100) vs Fourier series [T]" \
	"$(awk -v a="$q100" -v b="$q200" 'BEGIN { printf "%.12e", 2 * b - a }')" "$bex" 1e-5
mt2_je lam2d_p2.msh 1 1 mt2_jeq.ofe
mt2_csv mt2_jeq.ofe mt2_jeq; mt_energy "order 2, vector J-A + eddy currents" 1e-9; lq=$(mt2_loss)
mt2_cmp "order 2 (vector J-A) == structured plate_line_ja_eddy : B_mean(t)" mt2_jeq mt2_st 1e-5
compare "order 2 (vector J-A) == structured : eddy loss [J/m]" "$lq" "$lst" 1e-4
#     スカラーの J-A + 渦電流 (h) : 離散の ∇A には横成分があり、横の磁気抵抗率が割線 ν = h/b のままだと第 2 象限 (ν < 0) で負の剛性に
#     なって固定点が 1 回 1.1 倍で発散した (52 刻み目、残差 2.5e-8)。横を max(ν, dh/db) にし、行列は積分点ごとに真の接線のテンソル
#     (保磁力の近くの ν > dh/db では横を ν)。どちらか一方を外すと 52 / 94 刻み目で収束しない (実測)。場は 1 方向なのでベクトル J-A に
#     1e-6 (1 次と同じ)
mt2_je lam2d_p2.msh 0 1 mt2_jeqs.ofe
#     恒等式は反復の打ち切り (nlsolver 1e-8) の分だけ残る (実測 1.8e-9) ので 5e-9
mt2_csv mt2_jeqs.ofe mt2_jeqs; mt_energy "order 2, scalar J-A + eddy currents" 5e-9; lqs=$(mt2_loss)
mt2_cmp "order 2 : scalar J-A == vector J-A : B_mean(t)" mt2_jeqs mt2_jeq 1e-6
compare "order 2 : scalar J-A == vector J-A : eddy loss [J/m]" "$lqs" "$lq" 1e-5
#     σ = 0 の J-A (導体を J-A にして B が厚さ方向に変わる 2 次の格子、単調) : 刻みを掃引の点に揃えると電流掃引と B の列が全桁一致
printf 'OpenFEM 1 0\ntitle = J-A in the conductors\nmesh = plate2d_nt8_p2.msh\nmaterial = 1.0 0\nja = 2 1.6e6 1100 1.6e-3 400 0.2\nregion = 10 2\nregion = 11 2\nelectrode = 10 0\nelectrode = 11 1\nanalysis = M\ntline = X\ncurrent = 1.0\ncurrentsweep = 0.5 1.0 2.0\njasub = 40\nnlsolver = 200 1e-8 1.0\nsolver = 200000 5000 1e-12\nend\n' > "$WORK/mt2_qsw.ofe"
th_run mt2_qsw.ofe
awk '/Jiles-Atherton hysteresis/ { f = 1; next } f && (NF == 6) && ($1 ~ /^[0-9]+$/) && ($2 ~ /e/) { print $1, $2, $4 }' "$WORK/ofe.log" > "$WORK/mt2_qsweep.txt"
awk '/^currentsweep/{print "transient = 3 3"; print "waveform = 0 0 1 0.5 2 1 3 2"; next} {print}' "$WORK/mt2_qsw.ofe" > "$WORK/mt2_qja0.ofe"
th_run mt2_qja0.ofe
awk '/H_mean/ { f = 1; next } f && (NF == 7) && ($1 ~ /^[0-9]+$/) && ($3 ~ /e/) { print $1, $3, $6 }' "$WORK/ofe.log" > "$WORK/mt2_qtr.txt"
if [ "$(wc -l < "$WORK/mt2_qsweep.txt")" -eq 3 ] && cmp -s "$WORK/mt2_qsweep.txt" "$WORK/mt2_qtr.txt"; then
	echo "  order 2 : sigma = 0 transient == quasi-static current sweep (J-A conductors, 3 steps, all printed digits) -> OK"
else
	echo "  order 2 : sigma = 0 transient differs from the quasi-static current sweep -> NG" >&2
	diff "$WORK/mt2_qsweep.txt" "$WORK/mt2_qtr.txt" | head -4 >&2
	status=1
fi

echo ""
echo "[per-axis B-H] per-axis curves in F / A and an anisotropic linear mu (anisomur) next to nonlinear materials"
# 軸ごとの曲線を**直線**にすると、線形の異方性 anisomur と厳密に同じ問題になる (構成則が軸ごとに独立)。非線形の経路の軸の
# 対応・∇Az の基底での入れ替え・積分点ごとの状態の並びをすべて見る。場が 1 軸に沿うと軸の取り違えが一部しか見えないので、
# 角のある断面 (構造格子)、面内に 30 度回した三角形の格子、剛体回転した棒で見る。
# もう 1 つの検査は「使っていない B-H 曲線の材料を足しても線形の異方性の答えが変わらない」: 以前は M の Newton と F の
# 実効磁気抵抗率が線形の材料を要素ごとのスカラーで持っていて、anisomur が黙って先頭の成分の等方性になっていた
PX_BH=$(awk 'BEGIN { split("50 400 9", u, " "); split("x y z", a, " "); m = 4e-7 * 3.14159265358979323846
	for (d = 1; d <= 3; d++) for (j = 1; j <= 2; j++) printf "bh = 2 %s %d %.17g|", a[d], 1000 * j * j, 1000 * j * j * u[d] * m }')
px_mat() {	# px_mat <in> <out> <lin|bh|mix> [sigma] : 材料 2 を異方性の線形 / 直線の曲線 / 線形 + 使わない曲線 にする
	awk -v k="$3" -v BH="$PX_BH" -v s="${4:-0}" '/^material/ { print "material = 1.0 " s
		if (k == "bh") { n = split(BH, b, "|"); for (i = 1; i < n; i++) print b[i] } else print "anisomur = 2 50 400 9"
		if (k == "mix") { print "material = 1.0 0"; print "bh = 3 100 0.5" } next }
		/^nlsolver/ { next } /^solver/ && (k != "lin") { print "nlsolver = 60 1e-9 1.0" } { print }' "$WORK/$1" > "$WORK/$2"
}
px_z() { awk '/^(Series resistance|Series inductance|Inductance|Resistance) matrix/ { getline; printf "%s ", $1 }' "$WORK/ofe.log"; }
px_same() {	# px_same <ラベル> <許容> <値の組 1> <値の組 2>
	res=$(echo "$3 | $4" | awk -v tol="$2" '{ n = (NF - 1) / 2; for (i = 1; i <= n; i++) { d = $i / $(i + n + 1) - 1; if (d < 0) d = -d; if (d > m) m = d }
		printf "%s (%d values, max %.1e)", ((n >= 1) && (NF == 2 * n + 1) && (m <= tol)) ? "OK" : "NG", n, m + 0 }')
	echo "  $1 : $res"
	case "$res" in OK*) ;; *) status=1 ;; esac
}
cat > "$WORK/px_two.ofe" <<'EOT'
OpenFEM 1 0
xmesh = 0 6 1e-3 6 2e-3
ymesh = 0 6 0.2e-3 6 0.6e-3 6 1.2e-3
zmesh = 0 1 1e-4
material = 1.0 0
geometry = 2 1 0 2e-3 0.6e-3 1.2e-3 0 1e-4
geometry = 2 1 1.5e-3 2e-3 0 1.2e-3 0 1e-4
conductor = 0 1 0 1e-3 0 0.2e-3 0 1e-4
conductor = 1 1 1e-3 1.5e-3 0.4e-3 0.6e-3 0 1e-4
conductorsigma = 0 5.8e7
conductorsigma = 1 5.8e7
analysis = F
frequency = 1e5
tline = Z
current = 1.0
solver = 50000 5000 1e-12
end
EOT
sed -e 's/^analysis.*/analysis = M/' -e '/^frequency/d' -e '/^conductorsigma/d' "$WORK/px_two.ofe" > "$WORK/px_twom.ofe"
grep -v '^#' "$SRC/plate2d_r30.ofe" > "$WORK/px_tri.ofe"
awk '/^analysis/ { print "analysis = F"; print "frequency = 1e7"; next } { print }' "$WORK/px_tri.ofe" > "$WORK/px_trif.ofe"
cp "$SRC/plate2d_r30.msh" "$WORK/"
for c in px_two px_twom px_tri px_trif; do
	for k in lin bh mix; do
		px_mat $c.ofe pxr.ofe $k
		th_run pxr.ofe
		eval "px_$k=\"\$(px_z)\""
	done
	px_same "$c : straight per-axis curves == anisomur" 1e-8 "$px_bh" "$px_lin"
	px_same "$c : anisomur next to an unused bh material == anisomur alone" 1e-8 "$px_mix" "$px_lin"
done
# J-A の芯のとなりに線形の異方性 (同じ直線の曲線と一致)。横に場が曲がる px_two の形で、線形の部分だけ異方性にする
for k in lin bh; do
	px_mat px_twom.ofe pxr.ofe $k
	awk '/^geometry/ && !f { print "material = 1.0 0"; print "ja = 3 1.6e6 1100 1.6e-3 400 0.2"; f = 1 } /^geometry = 2 1 1.5e-3/ { sub(/= 2/, "= 3") }
		/^current/ { print; print "currentsweep = 1.0 2.0 4.0 3.0 2.0"; next } /^nlsolver/ { next } /^solver/ { print "nlsolver = 400 1e-8 1.0" } { print }' "$WORK/pxr.ofe" > "$WORK/pxj.ofe"
	th_run pxj.ofe
	cp "$WORK/ofe.log" "$WORK/pxj_$k.log"
	eval "px_$k=\"\$(awk '/^ *[0-9]+ +-?[0-9.]+e[-+][0-9]+ +-?[0-9.]+e/ && (NF >= 4) { v = \$3; if (v != 0) printf \"%s \", v }' \"\$WORK/ofe.log\")\""
done
px_same "a Jiles-Atherton core next to anisomur == next to straight per-axis curves (current sweep)" 1e-6 "$px_bh" "$px_lin"
# 本当に非線形 : B が沿う軸にだけ曲線を、他の軸に硬い曲線を与えると等方性と同じ (構造格子の F は場が厳密に 1 方向)
px_ax() {	# px_ax <曲線を与える軸> <入力> <材料> : その軸だけ元の曲線、他の軸は硬い曲線
	awk -v soft="$1" 'BEGIN { split("x y z", a, " ") } /^bh/ { if (!f) { f = 1; for (d = 1; d <= 3; d++) {
	n = split((a[d] == soft) ? "100 0.5 1000 1.0 10000 1.2" : "2000 0.1 20000 0.2 200000 0.24", c, " ")
	for (i = 1; i < n; i += 2) print "bh = '"$3"' " a[d] " " c[i] " " c[i + 1] } } next } { print }' "$SRC/$2" > "$WORK/pxa.ofe"
	th_run pxa.ofe
}
(cd "$WORK" && "$OFE" -n 2 "$SRC/plate_line_bh_ac.ofe" > /dev/null 2>&1); z0=$(px_z)
px_ax x plate_line_bh_ac.ofe 2; px_same "plate_line_bh_ac, the curve along B (x), stiff curves elsewhere == isotropic" 1e-8 "$(px_z)" "$z0"
# 3 次元 (剛体回転した棒、導体そのものが異方性の磁性体) : 1 次・2 次の四面体と 2 次の六面体、周波数領域・過渡解析・交流の発熱
for m in bar_tet_c bar_tet2c bar_hex2; do
	awk 'BEGIN { ca = cos(0.5); sa = sin(0.5); cb = cos(0.7); sb = sin(0.7) } /^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
		f && (NF == 4) { x = ca * $2 - sa * $3; y = sa * $2 + ca * $3; printf "%s %.17g %.17g %.17g\n", $1, x, cb * y - sb * $4, sb * y + cb * $4; next } { print }' "$SRC/$m.msh" > "$WORK/pxr_$m.msh"
	for ex in fr tr th; do
		for k in lin bh; do
			awk -v m="pxr_$m.msh" -v ex=$ex '/^#/ { next } /^mesh/ { print "mesh = " m; next } /^frequency/ { print ((ex == "tr") ? "transient = 2e-5 4" : "frequency = 2e4"); next }
				/^voltage/ { if (ex == "th") print "current = 1.0" } /^solver/ { print "gauge = 1"; print "direct = 1"
				if (ex == "th") { print "kthermal = 2 400"; print "convection = 500 20"; print "tempco = 2 3.9e-3 20"; print "thermal = 20.0 20 1e-7" } } { print }' "$SRC/bar_eddy.ofe" > "$WORK/pxb.ofe"
			px_mat pxb.ofe pxr.ofe $k 5.8e7
			th_run pxr.ofe
			case $ex in
				tr) v=$(awk -F, 'NR > 1 { printf "%s ", $3 }' "$WORK/ofe_transient.csv") ;;
				th) v="$(th_r) $(th_t)" ;;
				*) v=$(px_z) ;;
			esac
			eval "px_$k=\"\$v\""
		done
		px_same "$m rotated in space, $ex : straight per-axis curves == anisomur" 1e-6 "$px_bh" "$px_lin"
	done
done

# ---- 静磁場の過渡解析の B-H 曲線、J-A と B-H 曲線の混在 ----
#
# 以前は M + transient の bh を入力エラーにし、ja と別の材料に付けた bh は電流掃引で黙って線形 (mur の値) として解いていた。
# 残差は assemble_ja / assemble_ja_tri の中で bh_point2 (H と厳密な接線) を使い、行列は assemble_ja_matrix。
#   (a) 導電性の B-H の積層板 (σ = 1e7、折れ線の節点をまたぐ ±2 A の往復) : 独立に書いた 1 次元の後退 Euler + Newton
#       (lam_bh.awk) の B(t)・H(t) に印字の桁 (構造格子は同じ離散化なので丸めまで同じ)、三角形 (1 次 / 2 次) は 1e-3 T
#   (b) 接線の誤りは答えを変えず反復回数だけを増やすので反復の総数を見る (実測 245 / 291 / 285、上限 1 刻み平均 3 回)。
#       2・dν/dB² の rank-1 項の非対角は軸に平行な格子では効かないので、面内に 30 度回した格子の回数も一致させる
#   (c) σ = 0 の単調な 1 刻みの終わりが静磁場の Newton (B-H、軸ごとの曲線) の L に一致
#   (d) J-A の層 + B-H の層 (直列) : H = I/W は両方の層で同じなので、J-A の層の B は J-A だけの線路と全桁一致し、
#       磁束の増えた分は曲線の値 (B(H) − μ0 H) d。ベクトル J-A・三角形・過渡解析 (σ = 0 と渦電流) でも成り立つ
echo "[transient M + bh] B-H curves in the time domain and next to a hysteretic material"
cp "$SRC/plate_line_ja.ofe" "$SRC/plate_line_ja_eddy.ofe" "$SRC/plate_line_bh.ofe" "$SRC/plate_line_bh_aniso.ofe" "$SRC/lam_bh.awk" "$WORK/"
tbw="0 0 0.001 0.5 0.002 1 0.003 2 0.004 1 0.005 0 0.006 -1 0.007 -2 0.008 -1 0.009 0 0.01 1 0.011 2"
awk '/^material/{print "material = 1.0 1e7"; next} /^ja =/{print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; print "bh = 2 10000 1.2"; next} /^jasub/{next} {print}' \
	"$WORK/plate_line_ja_eddy.ofe" > "$WORK/tb_s.ofe"
tb_tri() {	# tb_tri <格子> <出力>
	awk -v m="$1" '/^xmesh|^ymesh|^zmesh|^geometry|^conductor =|^tline/{next} /^material/{print "mesh = " m; print; next}
		/^bh = 2 10000/{print; print "region = 1 2"; print "electrode = 10 0"; print "electrode = 11 1"; print "conductorsigma = 0 5.8e7"; print "conductorsigma = 1 5.8e7"; next}
		/^analysis/{print; print "tline = X"; next} {print}' "$WORK/tb_s.ofe" > "$WORK/$2"
}
tb_tri lam2d.msh tb_t1.ofe; tb_tri lam2d_p2.msh tb_t2.ofe; tb_tri lam2d_r30.msh tb_tr.ofe
for n in 10 80; do
	awk -v d=0.2e-3 -v n=$n -v sig=1e7 -v W=1e-3 -v T=0.011 -v ns=110 -v wave="$tbw" -v bh="100 0.5 1000 1 10000 1.2" -f "$WORK/lam_bh.awk" > "$WORK/tb_ref$n.txt"
done
tb_cmp() {	# tb_cmp <ラベル> <ofe の名前> <参照の n> <B の許容 [T]> <H の許容 [A/m]>
	mt2_csv "$2.ofe" "$2"
	res=$(tail -n +2 "$WORK/$2.csv" | tr -d '\r' | tr ',' ' ' | paste -d' ' "$WORK/tb_ref$3.txt" - | awk -v tb="$4" -v th="$5" '
		{ d = $2 - $8; if (d < 0) d = -d; if (d > m) m = d; d = $3 - $7; if (d < 0) d = -d; if (d > h) h = d; it += $9; if (NF == 9) n++ }
		END { printf "%s (%d steps, max %.1e T, %.1e A/m, %d iterations)", ((n == 110) && (m <= tb) && (h <= th) && (it <= 330)) ? "OK" : "NG", n, m, h, it }')
	echo "  $1 vs 1-D reference : $res"
	case "$res" in NG*) status=1 ;; esac
	mt_energy "$1" 1e-8
}
tb_cmp "B-H lamination + eddy currents, structured grid" tb_s 10 2e-8 2e-5
tb_cmp "B-H lamination + eddy currents, triangles" tb_t1 80 1e-3 0.2
tb_cmp "B-H lamination + eddy currents, order-2 triangles" tb_t2 80 1e-3 0.2
mt2_csv tb_tr.ofe tb_tr
mt2_cmp "B-H lamination, triangles rotated 30 degrees == unrotated : B_mean(t) and iterations" tb_tr tb_t1 1e-8 it
# (c) σ = 0 : 終わりの L == 静磁場
for c in plate_line_bh plate_line_bh_aniso; do
	th_run $c.ofe; ls0=$(awk '/Inductance matrix/ { getline; print $1 }' "$WORK/ofe.log")
	sed 's/^end$/transient = 1 5\nwaveform = 0 0 1 1\nend/' "$WORK/$c.ofe" | awk '/^nlsolver/{print "nlsolver = 50 1e-10 1.0"; next} {print}' > "$WORK/tb_0.ofe"
	th_run tb_0.ofe; ls1=$(awk '/Inductance matrix/ { getline; print $1 }' "$WORK/ofe.log")
	compare "$c : sigma = 0 transient ends at the static B-H solution : L [H/m]" "$ls1" "$ls0" 1e-6
done
# (d) J-A の層 + B-H の層
tb_mix() {	# tb_mix <入力> <材料 3 : bh | lin> <出力> : 芯の上半分 (0.15〜0.25 mm) を材料 3 にする
	awk -v v="$2" '/^geometry/{print "geometry = 2 1 0 1e-3 0.05e-3 0.15e-3 0 1e-4"; print "material = 1.0 0"
		if (v == "bh") { print "bh = 3 100 0.5"; print "bh = 3 1000 1.0"; print "bh = 3 10000 1.2" }
		print "geometry = 3 1 0 1e-3 0.15e-3 0.25e-3 0 1e-4"; next} {print}' "$WORK/$1" > "$WORK/$3"
}
tb_sw() { awk '/Jiles-Atherton hysteresis/ { f = 1; next } f && (NF == 6) && ($1 ~ /^[0-9]+$/) && ($2 ~ /e/) { print $1, $2, $4, $5 }' "$WORK/ofe.log" > "$WORK/$1"; }
# 磁束の差 : 線形 (μr = 1) の材料 3 との差が (B(H) − μ0 H) d (H = I/W、d = 0.1 mm)、J-A の層の B は全桁一致
tb_chk() {	# tb_chk <ラベル> <bh の表> <lin の表> <点の数>
	res=$(paste -d' ' "$WORK/$2" "$WORK/$3" | awk -v np="$4" '
		function bh(h) { return (h < 100) ? h * 0.005 : (h < 1000) ? 0.5 + (h - 100) / 1800 : 1 + (h - 1000) / 45000 }
		{ n++; if ($3 != $7) bad++; i = $2; if (i < 0) i = -i; if (i > 0) { h = i / 1e-3; e = (bh(h) - 4e-7 * atan2(0, -1) * h) * 1e-4; d = ($4 - $8) * i / e - 1; if (d < 0) d = -d; if (d > m) m = d } }
		END { printf "%s (%d points, B of the J-A layer differs at %d, flux of the B-H layer err %.1e)", ((n == np) && !bad && (m <= 2e-5)) ? "OK" : "NG", n, bad, m }')
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
tb_mix plate_line_ja.ofe bh tb_mb.ofe; tb_mix plate_line_ja.ofe lin tb_ml.ofe
th_run tb_mb.ofe; tb_sw tb_mb.txt
# 横の磁気抵抗率の手当て (max(ν, dh/db)) が無いと 0 A の点が 58 / 64 回 (実測。手当てありで 21 / 24)
res=$(awk '/Jiles-Atherton hysteresis/ { f = 1; next } f && (NF == 6) && ($1 ~ /^[0-9]+$/) && ($2 ~ /e/) { if ($6 > m) m = $6; n++ }
	END { printf "%s (%d points, at most %d iterations)", ((n == 11) && (m <= 40)) ? "OK" : "NG", n, m }' "$WORK/ofe.log")
echo "  J-A layer + B-H layer : iterations per sweep point : $res"
case "$res" in NG*) status=1 ;; esac
res=$(awk '/hysteresis work/ { for (i = 1; i <= NF; i++) { if ($i == "terminals") a = $(i + 2); if ($i == "H.dB)") b = $(i + 2) } }
	END { d = (b != 0) ? a / b - 1 : 1; if (d < 0) d = -d; printf "%s (rel %.1e)", (d < 1e-7) ? "OK" : "NG", d }' "$WORK/ofe.log")
echo "  J-A layer + B-H layer : work of the terminals == int H.dB : $res"
case "$res" in NG*) status=1 ;; esac
th_run tb_ml.ofe; tb_sw tb_ml.txt
tb_chk "J-A layer + B-H layer, current sweep" tb_mb.txt tb_ml.txt 11
# 過渡解析 (σ = 0、刻みを掃引の点に) は同じ材料の掃引と全桁一致
awk '/^currentsweep/{print "transient = 11 11"; print "waveform = 0 0 1 0.5 2 1 3 2 4 1 5 0 6 -1 7 -2 8 -1 9 0 10 1 11 2"; next} {print}' "$WORK/tb_mb.ofe" > "$WORK/tb_m0.ofe"
th_run tb_m0.ofe
res=$(tail -n +2 "$WORK/ofe_transient.csv" | tr -d '\r' | tr ',' ' ' | paste -d' ' "$WORK/tb_mb.txt" - | awk '
	{ n++ } $2 == 0 { next }		# 0 A の L は定義できない
	{ d = $4 * $2 - $7; if (d < 0) d = -d; if (d > m) m = d; if ($7 > x) x = $7 } END { printf "%s (%d steps, max %.1e of %.1e Wb/m)", ((n == 11) && (m <= 2e-6 * x)) ? "OK" : "NG", n - 0, m, x }')
echo "  J-A layer + B-H layer : sigma = 0 transient == current sweep, flux : $res"
case "$res" in NG*) status=1 ;; esac
mt_energy "J-A layer + B-H layer, sigma = 0 transient" 1e-7
# 三角形 (導体を J-A、間隙を B-H) : 導体の J-A の B は間隙を線形にしたときと同じ
awk '/^material/{print; next} /^region = 10 2/{print "material = 1.0 0"; if (v == "bh") { print "bh = 3 100 0.5"; print "bh = 3 1000 1.0"; print "bh = 3 10000 1.2" }; print "region = 1 3"} {print}' v=bh "$WORK/mt2_qsw.ofe" > "$WORK/tb_qb.ofe"
awk '/^region = 10 2/{print "material = 1.0 0"; print "region = 1 3"} {print}' "$WORK/mt2_qsw.ofe" > "$WORK/tb_ql.ofe"
th_run tb_qb.ofe; tb_sw tb_qb.txt; th_run tb_ql.ofe; tb_sw tb_ql.txt
res=$(paste -d' ' "$WORK/tb_qb.txt" "$WORK/tb_ql.txt" | awk '
	function bh(h) { return (h < 100) ? h * 0.005 : (h < 1000) ? 0.5 + (h - 100) / 1800 : 1 + (h - 1000) / 45000 }
	{ n++; d = $3 / $7 - 1; if (d < 0) d = -d; if (d > b) b = d; h = $2 / 1e-3; d = ($4 - $8) * $2 / ((bh(h) - 4e-7 * atan2(0, -1) * h) * 0.2e-3) - 1; if (d < 0) d = -d; if (d > m) m = d }
	END { printf "%s (%d points, B of the J-A conductors %.1e, flux of the B-H gap err %.1e)", ((n == 3) && (b <= 1e-6) && (m <= 1e-5)) ? "OK" : "NG", n, b, m }')
echo "  order-2 triangles, J-A conductors + B-H gap : $res"
case "$res" in NG*) status=1 ;; esac

# ---- 3 次四面体 (20 節点、gmsh の tet20 / tri10) ----
#
# 局所節点の並びは gmsh 4.15.2 の出力を重心座標で分類した実測の表 (unstruct.c の
# TET3_A)。形状関数はその多重指数から次数によらない Lagrange の式で作る。
#   (a) 箱 (box_p3.msh) の平行平板 : C が閉形式に全桁一致 (φ が 1 次なので厳密)
#   (b) 2.2 / 4.1 の ASCII とバイナリ : rlc.csv が完全一致 (型 29 / 21 の節点数表)
#   (c) analysis = P : 3 次の φ の恒等式 (機械精度)。**3 次特有の基底を検査できるのは
#       これだけ** (1 次・2 次の場は 2 次の基底でも厳密に表せる)
#   (d) 曲がった同軸 : 3 次が h⁴ で収束すること (体積と C')。2 次に勝つことは
#       assert しない (円の等間隔補間の面積誤差は 2 次も 3 次も h⁴、実測で 2 次の方が
#       小さい。ここを取り違えると正しい実装が落ちる偽陽性になる)
#   (e) 弾くべき入力 (理由の文字列まで)
echo "[order-3 tet] 20-node tetrahedra (gmsh tet20 / tri10)"
for m in "$SRC"/box_p3*.msh "$SRC"/coax_p3*.msh; do cp "$m" "$WORK/"; done
run_case box_p3
compare "C (tet20 box) [F]" "$(value_of C)" 1.77083756e-13 1e-8
bin_same "order-3 tetrahedra, binary 2.2" box_p3.ofe box_p3_bin.msh box_p3_bin_22.msh
bin_same "order-3 tetrahedra, binary 4.1" box_p3.ofe box_p3_bin.msh box_p3_bin_41.msh
sed 's/^mesh = .*/mesh = box_p3_41.msh/' "$SRC/box_p3.ofe" > "$WORK/p3_41.ofe"
(cd "$WORK" && "$OFE" -n 2 p3_41.ofe > /dev/null && "$OFE_POST" > /dev/null)
grep -v '^title' "$WORK/rlc.csv" > "$WORK/p3_41.csv"
if cmp -s "$WORK/bm_a.csv" "$WORK/p3_41.csv"; then echo "  order-3 tetrahedra, ASCII 4.1 : identical -> OK"
else echo "  order-3 tetrahedra, ASCII 4.1 : differ -> NG" >&2; status=1; fi
run_case nodal_test_p3
if grep -q "(f) cubic" "$WORK/ofe.log" && grep -q "result : passed" "$WORK/ofe.log"; then
	echo "  P3 self test (cubic field identity, machine precision) : $(awk '/\(f\) cubic/ { print $NF; exit }' "$WORK/ofe.log") -> OK"
else
	echo "  P3 self test : the cubic-field identity was not run or failed -> NG" >&2
	status=1
fi
# (d) 同軸 : 閉形式と比べ (h = 0.4mm で 0.032%、0.2mm で 0.0017%)、誤差比と体積の比が h⁴
run_case coax_p3
cp3=$(value_of C)
compare "C (tet20 coax, h = 0.4 mm) [F/m]" "$cp3" 1.063417e-10 0.0005
compare "L (tet20 coax, h = 0.4 mm) [H/m]" "$(value_of L)" 2.1972246e-07 0.0005
sed 's/^mesh = .*/mesh = coax_p3f.msh/' "$SRC/coax_p3.ofe" > "$WORK/coax_p3f.ofe"
(cd "$WORK" && "$OFE" -n 2 coax_p3f.ofe > /dev/null && "$OFE_POST" > /dev/null)
cp3f=$(value_of C)
compare "C (tet20 coax, h = 0.2 mm) [F/m]" "$cp3f" 1.063417e-10 0.0001
res=$(awk -v a="$cp3" -v b="$cp3f" 'BEGIN { ce = 2 * atan2(0, -1) * 8.8541878128e-12 * 2.1 / log(3)
	e1 = (a - ce) / ce; if (e1 < 0) e1 = -e1
	e2 = (b - ce) / ce; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.1f, h^4 = 16)", ((q > 12) && (q < 28)) ? "OK" : "NG", e1, e2, q }')
echo "  tet20 coax, C' converges as h^4 (0.4 -> 0.2 mm) : $res"
case "$res" in NG*) status=1 ;; esac
for h in coax_p3 coax_p3f; do
	sed -e "s/^mesh = .*/mesh = $h.msh/" -e 's/^analysis = .*/analysis = P/' -e '/^tline/d' \
		"$SRC/coax_p3.ofe" > "$WORK/${h}_vol.ofe"
	(cd "$WORK" && "$OFE" -n 2 "${h}_vol.ofe" > /dev/null 2>&1)
	eval "v_$h=\$(awk '/integrated volume/ { print \$4; exit }' \"\$WORK/ofe.log\")"
done
res=$(awk -v a="$v_coax_p3" -v b="$v_coax_p3f" 'BEGIN { ve = atan2(0, -1) * (1.5e-3 ^ 2 - 0.5e-3 ^ 2) * 0.1e-3
	e1 = (a - ve) / ve; if (e1 < 0) e1 = -e1
	e2 = (b - ve) / ve; if (e2 < 0) e2 = -e2
	q = (e2 > 0) ? e1 / e2 : 0
	printf "%s (err %.2e -> %.2e, ratio %.1f)", ((e1 < 1e-4) && (q > 13) && (q < 19)) ? "OK" : "NG", e1, e2, q }')
echo "  tet20 coax, isoparametric volume vs pi (b^2 - a^2) lz, h^4 : $res"
case "$res" in NG*) status=1 ;; esac
# (e) 弾くべき入力
# 3 次元の格子で 10 節点の三角形が 3 次でない四面体と混ざる (四面体だけ 4 節点にする)
awk 'BEGIN { e = 0 } /^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 } e && ($2 == 29) { s = $1 " 4"; for (i = 3; i <= 3 + $3 + 4; i++) s = s " " $i; print s; next } { print }' "$WORK/box_p3.msh" > "$WORK/box_p3_tet4.msh"
sed 's/^mesh = .*/mesh = box_p3_tet4.msh/' "$SRC/box_p3.ofe" > "$WORK/p3x_t4.ofe"
th_reject "10-node triangles on 4-node tetrahedra" p3x_t4.ofe "supported only as the faces of 20-node tetrahedra"
#   analysis E (辺要素の自己検証) は [A order 3+] の (h) で通す
awk 'BEGIN { e = 0 } /^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 } e && ($2 == 21) { s = $1 " 2"; for (i = 3; i <= 3 + $3 + 3; i++) s = s " " $i; print s; next } { print }' "$WORK/box_p3.msh" > "$WORK/box_p3_tri3.msh"
sed 's/^mesh = .*/mesh = box_p3_tri3.msh/' "$SRC/box_p3.ofe" > "$WORK/p3x_tri.ofe"
th_reject "20-node tetrahedra with 3-node electrode triangles" p3x_tri.ofe "triangle is not"
awk '/^material/{print "material = 1.0 1e6"; print "kthermal = 2 10"; next}
	/^analysis/{print "heatsink = 0 20"; print "thermal = 1"; print "analysis = R"; next} {print}' \
	"$SRC/box_p3.ofe" > "$WORK/p3x_th.ofe"
th_run p3x_th.ofe
th_energy "thermal on a 20-node tetrahedral mesh"

# ---- ベクトルヒステリシス (javector = 1、等方性のベクトル J-A、回転磁界) ----
#
# assemble.c の ja_chi_vec / ja_eval_vec (B 駆動の逆。dH = (μ0 (I + χ))⁻¹ dB、dM = χ dH を Heun 法で積分)。
#   (a) 場が 1 方向の板 (plate_line_ja.ofe) ではスカラーの J-A の表と B・L・反復回数が印字の全桁で一致
#       (テンソルの行列は場が 1 方向なら縦方向がスカラーの dH/dB そのもの)。H は I = 0 の点が
#       ±6e-8 A/m の丸めの雑音なので絶対値 1e-6 A/m で比べる
#   (b) 端子の仕事 Σ Ī ΔΛ = 磁気の仕事 ∫ H・ΔB (台形則。収束した各点で Galerkin の残差が 0 なので
#       反復の打ち切りを除いて厳密)。線形のセルの分は最後の状態の ½∫ν|B|² (台形則が telescoping)
#   (c) 回転磁界 (ja_rotating.ofe、2 ポート) : japrobe の Gauss 点の H の列を折れ線でつなぎ、**H 駆動の
#       順方向**のベクトル J-A を awk で独立に積分した B (ja_vector_fwd.awk) が FEM の B に近づく。
#       FEM は B を、awk は H を刻みの中で直線にするので経路の差が刻みの 2 乗で残る (1 回転 24 点で
#       1.8e-2、48 点で 4.4e-3、比 4.2、実測)。許容は 48 点で 1e-2、比 > 3
echo "[javector] vector Jiles-Atherton hysteresis (rotating field, two-port sweep)"
cp "$SRC/plate_line_ja.ofe" "$SRC/ja_rotating.ofe" "$WORK/"
jv_table() { sed -n '/Jiles-Atherton hysteresis/,/hysteresis work/p' "$WORK/ofe.log" | awk '$1 ~ /^[0-9]+$/'; }
jv_work() {	# jv_work <ラベル> : 端子の仕事 = 磁気の仕事
	res=$(awk '/hysteresis work/ { a = $6 + 0; b = $11 + 0 }
		END { if (a == 0) { printf "NG (no work line)"; exit }
		      d = (a - b) / a; if (d < 0) d = -d
		      printf "%s (terminals %.6e, magnetic %.6e, %.1e)", (d < 1e-6) ? "OK" : "NG", a, b, d }' "$WORK/ofe.log")
	echo "  $1 : terminal work = magnetic work (int H.dB) : $res"
	case "$res" in NG*) status=1 ;; esac
}
# (a) (b)
(cd "$WORK" && "$OFE" -n 2 plate_line_ja.ofe > /dev/null 2>&1) || { echo "  plate_line_ja : the run failed -> NG" >&2; status=1; }
jv_table > "$WORK/jv_s.txt"
jv_work "scalar J-A, plate line"
awk '/^analysis/{print "javector = 1"} {print}' "$SRC/plate_line_ja.ofe" > "$WORK/jv_plate.ofe"
(cd "$WORK" && "$OFE" -n 2 jv_plate.ofe > /dev/null 2>&1) || { echo "  jv_plate : the run failed -> NG" >&2; status=1; }
jv_table > "$WORK/jv_v.txt"
jv_work "vector J-A, plate line"
res=$(awk 'NR == FNR { b[FNR] = $4; l[FNR] = $5; it[FNR] = $6; h[FNR] = $3; n = FNR; next }
	{ m++; dh = $3 - h[FNR]; if (dh < 0) dh = -dh; s = h[FNR]; if (s < 0) s = -s
	  if (($4 != b[FNR]) || ($5 != l[FNR]) || ($6 != it[FNR]) || !(dh <= 1e-6 + 1e-6 * s)) bad++ }
	END { if ((n == 0) || (m != n)) printf "NG (%d vs %d rows)", n, m; else printf "%s (%d rows, %d differ)", bad ? "NG" : "OK", n, bad + 0 }' \
	"$WORK/jv_s.txt" "$WORK/jv_v.txt")
echo "  one-directional field : vector J-A == scalar J-A (B, L, iterations; H to 1e-6 A/m) : $res"
case "$res" in NG*) status=1 ;; esac
#     過渡解析 (渦電流 + J-A、plate_line_ja_eddy.ofe) でも 1 方向の場ならスカラーと一致する
#     (反復の経路が少し違うので打ち切りの範囲、実測 4e-9。許容 1e-6)
cp "$SRC/plate_line_ja_eddy.ofe" "$WORK/"
(cd "$WORK" && "$OFE" -n 2 plate_line_ja_eddy.ofe > /dev/null 2>&1) || { echo "  plate_line_ja_eddy : the run failed -> NG" >&2; status=1; }
cp "$WORK/ofe_transient.csv" "$WORK/jv_ts.csv"
awk '/^analysis/{print "javector = 1"} {print}' "$SRC/plate_line_ja_eddy.ofe" > "$WORK/jv_eddy.ofe"
(cd "$WORK" && "$OFE" -n 2 jv_eddy.ofe > /dev/null 2>&1) || { echo "  jv_eddy : the run failed -> NG" >&2; status=1; }
res=$(awk -F, 'NR == FNR { if (FNR > 1) { l[FNR] = $3; b[FNR] = $5 }; n = FNR; next }
	FNR > 1 { m++; for (k = 0; k < 2; k++) { a = (k ? b[FNR] : l[FNR]); c = (k ? $5 : $3); d = a - c; if (d < 0) d = -d; s = (a < 0) ? -a : a
	          r = (s > 0) ? d / s : d; if (!(r <= e)) e = r } }
	END { if ((n < 2) || (m != n - 1)) printf "NG (rows %d vs %d)", n - 1, m; else printf "%s (%d steps, max rel diff %.1e)", (e <= 1e-6) ? "OK" : "NG", m, e }' \
	"$WORK/jv_ts.csv" "$WORK/ofe_transient.csv")
echo "  transient (eddy currents + J-A), one-directional field : vector == scalar (Lambda, B_mean) : $res"
case "$res" in NG*) status=1 ;; esac
# (c) 回転磁界
jv_rot() {	# jv_rot <1 回転の点数> > ofe : ja_rotating.ofe の掃引を書き換える (A = 1000、2 回転)
	awk -v N="$1" 'BEGIN { pi = atan2(0, -1); A = 1000
		for (k = 1; k <= 4; k++) { s1 = s1 " " A * k / 4; s2 = s2 " 0" }
		for (k = 1; k <= 2 * N; k++) { t = 2 * pi * k / N; s1 = s1 " " sprintf("%.15g", A * cos(t)); s2 = s2 " " sprintf("%.15g", A * sin(t)) } }
		/^currentsweep =/ { print "currentsweep =" s1; next } /^currentsweep2 =/ { print "currentsweep2 =" s2; next } { print }' "$SRC/ja_rotating.ofe"
}
for N in 24 48; do
	jv_rot "$N" > "$WORK/jv_rot$N.ofe"
	(cd "$WORK" && "$OFE" -n 2 "jv_rot$N.ofe" > /dev/null 2>&1) || { echo "  jv_rot$N : the run failed -> NG" >&2; status=1; }
	if grep -q "did not converge" "$WORK/ofe.log"; then
		echo "  rotating field ($N points per turn) : the hysteresis iteration did not converge -> NG" >&2; status=1
	fi
	jv_work "rotating field ($N points per turn)"
	if [ "$N" = 24 ]; then
		#   行列のテンソルの誤り (非対角の符号など) は答えを変えずに反復を遅くするだけなので
		#   (実測 476 回 -> 769 回、仕事の恒等式は打ち切りの分 1.1e-6 で際どく落ちるだけ)、
		#   反復の総数そのものを assert する (上限 600)
		res=$(jv_table | awk '{ s += $NF } END { printf "%s (%d iterations, at most 600)", ((s > 0) && (s <= 600)) ? "OK" : "NG", s }')
		echo "  rotating field (24 points per turn) : total fixed-point iterations (tensor tangent) : $res"
		case "$res" in NG*) status=1 ;; esac
	fi
	set -- $(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -f "$SRC/ja_vector_fwd.awk" "$WORK/ofe.log")
	eval "jv_e$N=\$1"
	echo "  rotating field ($N points per turn) : |B_FEM - B_H-driven| / max|B| = $1 (max |B| = $2 T)"
done
#     異方性の J-A (jaaxis、成分ごとの Ms / a / α / k / c) : 全軸を ja と同じにすると等方性の掃引と表が一致し、
#     q 軸 (y) だけ別のパラメータにした回転磁界が、同じ式を H 駆動の順方向で独立に積分した awk
#     (ja_vector_fwd_aniso.awk) に刻みの 2 乗で近づく (実測 2.1e-2 -> 5.9e-3、比 3.6)。等方性の awk とは 0.47 ずれる
#     (パラメータが効いている)。α の添字の取り違えは 48 点で 8.3e-3、k の射影・q 軸の χ_an・c の添字の誤りは
#     24 点で 6e-2 以上になる (どれも実測)
awk '/^ja =/{print; print "jaaxis = 2 x 1.6e6 1100 1.6e-3 400 0.2"; print "jaaxis = 2 y 1.6e6 1100 1.6e-3 400 0.2"; next} {print}' "$WORK/jv_rot24.ofe" > "$WORK/jva_eq.ofe"
(cd "$WORK" && "$OFE" -n 2 jv_rot24.ofe > /dev/null 2>&1 && grep -E "^  probe" ofe.log > jva_iso.txt) || true
(cd "$WORK" && "$OFE" -n 2 jva_eq.ofe > /dev/null 2>&1 && grep -E "^  probe" ofe.log > jva_eq.txt) || true
if [ -s "$WORK/jva_iso.txt" ] && cmp -s "$WORK/jva_iso.txt" "$WORK/jva_eq.txt"; then
	echo "  anisotropic J-A with every axis equal to ja == isotropic : the probe table is identical -> OK"
else
	echo "  anisotropic J-A with every axis equal to ja == isotropic : the probe tables differ -> NG" >&2; status=1
fi
for N in 24 48; do
	awk '/^ja =/{print; print "jaaxis = 2 y 1.2e6 800 1.0e-3 250 0.3"; next} {print}' "$WORK/jv_rot$N.ofe" > "$WORK/jva_rot$N.ofe"
	(cd "$WORK" && "$OFE" -n 2 "jva_rot$N.ofe" > /dev/null 2>&1) || { echo "  jva_rot$N : the run failed -> NG" >&2; status=1; }
	set -- $(awk -v msp=1.6e6 -v aap=1100 -v alp=1.6e-3 -v kkp=400 -v ccp=0.2 -v msq=1.2e6 -v aaq=800 -v alq=1.0e-3 -v kkq=250 -v ccq=0.3 \
		-f "$SRC/ja_vector_fwd_aniso.awk" "$WORK/ofe.log")
	eval "jva_e$N=\$1"
	[ "$N" = 48 ] && jva_iso=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -f "$SRC/ja_vector_fwd.awk" "$WORK/ofe.log" | awk '{ print $1 }')
done
res=$(awk -v a="$jva_e24" -v b="$jva_e48" -v c="$jva_iso" 'BEGIN { ok = (b <= 7e-3) && (a >= 3 * b) && (c > 0.1)
	printf "%s (24 points %.2e, 48 points %.2e, ratio %.2f; isotropic awk %.2f)", ok ? "OK" : "NG", a, b, (b > 0) ? a / b : 0, c }')
echo "  anisotropic J-A, rotating field : FEM -> independent H-driven anisotropic vector J-A (awk) : $res"
case "$res" in NG*) status=1 ;; esac
awk '/^javector/{next} /^ja =/{print; print "jaaxis = 2 y 1.2e6 800 1.0e-3 250 0.3"; next} {print}' "$SRC/ja_rotating.ofe" > "$WORK/jvax_s.ofe"
th_reject "jaaxis with the scalar J-A" jvax_s.ofe "needs javector = 1"
awk '/^ja =/{print "jaaxis = 2 y 1.2e6 800 1.0e-3 250 0.3"; next} {print}' "$SRC/ja_rotating.ofe" > "$WORK/jvax_n.ofe"
th_reject "jaaxis without a ja line" jvax_n.ofe "has no ja line"
#     sample の 24 点は jv_rot 24 と同じ掃引 (書き換えで同じ入力になること)
awk '/^currentsweep/' "$SRC/ja_rotating.ofe" > "$WORK/jv_a.txt"
awk '/^currentsweep/' "$WORK/jv_rot24.ofe" > "$WORK/jv_b.txt"
cmp -s "$WORK/jv_a.txt" "$WORK/jv_b.txt" || { echo "  ja_rotating.ofe is not the 24-point sweep -> NG" >&2; status=1; }
res=$(awk -v a="$jv_e24" -v b="$jv_e48" 'BEGIN { ok = (b <= 1e-2) && (a > 3 * b)
	printf "%s (24 points %.2e, 48 points %.2e, ratio %.2f)", ok ? "OK" : "NG", a, b, (b > 0) ? a / b : 0 }')
echo "  rotating field : FEM (B-driven) -> independent H-driven vector J-A as the turn is refined : $res"
case "$res" in NG*) status=1 ;; esac
# (d) 弾くべき入力 (理由まで grep する)
awk '!/^conductor = 2/' "$SRC/ja_rotating.ofe" > "$WORK/jvx_1p.ofe"
th_reject "currentsweep2 with one port" jvx_1p.ofe "needs exactly two ports"
awk '/^currentsweep2/{print "currentsweep2 = 0 0"; next} {print}' "$SRC/ja_rotating.ofe" > "$WORK/jvx_n.ofe"
th_reject "currentsweep2 with a different number of points" jvx_n.ofe "as many points as currentsweep"
awk '/^ja =/{next} /^currentsweep =/{next} /^javector/{next} /^japrobe/{next} /^jasub/{next} {print}' "$SRC/ja_rotating.ofe" > "$WORK/jvx_noja.ofe"
th_reject "currentsweep2 without a hysteretic material" jvx_noja.ofe "currentsweep2 needs a hysteretic"

# ---- 3 次元渦電流の 2 次の要素 (analysis = A、10 節点四面体、2 次の Nedelec + 2 次の節点、eddy3d_p2.c) ----
#
# bar_eddy と同じ棒を gmsh が 2 次にした格子 (bar_tet2.msh、gmsh_bar_p2.py) で解き、1 次元の厳密解
# (bar_eddy_z.awk) と比べる。
#   (a) 100 Hz : DC の場 (B が厚さ方向に 1 次) は 2 次の空間に厳密に入るので R・L が 1e-7 以内 (実測 1e-9)
#   (b) 100 kHz (t/δ = 4.8) : 2 次は 3e-5 以内 (実測 8e-6)、同じ頂点の 1 次 (1e-2) より 100 倍以上よい
#   (c) 剛体回転した格子 (J が対角でない) で R・L が 9 桁一致
#   (d) 内部の中間節点をずらした曲がった要素 : R の DC 極限 (1 次の φ は等パラメトリックな 2 次の空間に入る)
#       が 1e-7、100 kHz が 3e-5 以内。ずらしすぎて裏返った要素は setup で弾く (飛ばすと R +8.7%、実測)
echo "[A order 2] 3-D eddy current on 10-node tetrahedra (second-order Nedelec / nodal elements)"
cp "$SRC/bar_eddy.ofe" "$SRC/bar_tet.msh" "$SRC/bar_tet2.msh" "$WORK/"
p2_rl() {	# p2_rl <ofe> : 実行して "R L" (rlc.csv の Rf / Lf)
	(cd "$WORK" && "$OFE" -n 2 "$1" > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "x x"; return; }
	awk -F, '$1 == "Rf" { a = 1; next } a == 1 && $1 == "1" { r = $2; a = 0 } $1 == "Lf" { b = 1; next } b == 1 && $1 == "1" { l = $2; b = 0 }
		END { printf "%s %s", r, l }' "$WORK/rlc.csv"
}
p2_case() {	# p2_case <ラベル> <格子> <周波数> <許容> : 厳密解との R・L の相対誤差
	grep -v '^#' "$WORK/bar_eddy.ofe" | awk -v m="$2" -v f="$3" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = " f; next} {print}' > "$WORK/p2c.ofe"
	set -- "$1" "$2" "$3" "$4" $(p2_rl p2c.ofe) $(awk -v f="$3" -f "$SRC/bar_eddy_z.awk")
	res=$(awk -v r="$5" -v l="$6" -v re="$7" -v le="$8" -v tol="$4" 'BEGIN { if (r == "x") { print "NG (the run failed)"; exit }
		er = r / re - 1; el = l / le - 1; ok = "NG"; if ((er < tol) && (er > -tol) && (el < tol) && (el > -tol)) ok = "OK"
		printf "%s (R %+.2e, L %+.2e)", ok, er, el }')
	echo "  $1 : R, L == 1-D exact solution within $4 : $res"
	case "$res" in NG*) status=1 ;; esac
	P2R=$5; P2L=$6
}
p2_case "order 2, 100 Hz" bar_tet2.msh 1e2 1e-7
p2_case "order 2, 10 kHz" bar_tet2.msh 1e4 1e-6
p2_case "order 2, 100 kHz" bar_tet2.msh 1e5 3e-5
r2=$P2R; l2=$P2L
p2_case "order 1 (same vertices), 100 kHz (reference only)" bar_tet.msh 1e5 3e-2
set -- $(awk -v f=1e5 -f "$SRC/bar_eddy_z.awk")
res=$(awk -v r1="$P2R" -v l1="$P2L" -v r2="$r2" -v l2="$l2" -v re="$1" -v le="$2" 'BEGIN {
	e1 = r1 / re - 1; e2 = r2 / re - 1; f1 = l1 / le - 1; f2 = l2 / le - 1
	if (e1 < 0) e1 = -e1; if (e2 < 0) e2 = -e2; if (f1 < 0) f1 = -f1; if (f2 < 0) f2 = -f2
	ok = "NG"; if ((e2 * 100 < e1) && (f2 * 100 < f1)) ok = "OK"
	printf "%s (R %.0fx, L %.0fx)", ok, e1 / e2, f1 / f2 }')
echo "  order 2 beats order 1 on the same vertices at 100 kHz by more than 100x : $res"
case "$res" in NG*) status=1 ;; esac
# (c)
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_tet2.msh" > "$WORK/bar_tet2_rot.msh"
p2_case "order 2, rigidly rotated mesh, 100 kHz" bar_tet2_rot.msh 1e5 3e-5
res=$(awk -v a="$P2R" -v b="$r2" -v c="$P2L" -v d="$l2" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  rigidly rotated mesh : R, L == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
# (d) 内部の中間節点 (要素の 10 節点のうち 5..10 番目) だけを決まった擬似乱数でずらす
awk '/\$Elements/{f=1;getline;next} /\$EndElements/{f=0} f && $2==11 { nt = $3; for (k = 4 + nt + 4; k <= 4 + nt + 9; k++) print $k }' "$WORK/bar_tet2.msh" | sort -u > "$WORK/p2mid.txt"
p2_bend() {	# p2_bend <振幅 [m]> <出力>
	awk -v amp="$1" -v mf="$WORK/p2mid.txt" 'BEGIN { s = 12345; while ((getline l < mf) > 0) mid[l] = 1 }
		function rnd() { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 }
		/^\$Nodes/ { f = 1; print; getline; print; next } /^\$EndNodes/ { f = 0 }
		f && NF == 4 { x = $2; y = $3; z = $4; e = 1e-12
			inner = (x > e) && (x < 2e-3 - e) && (y > e) && (y < 0.25e-3 - e) && (z > e) && (z < 1e-3 - e)
			if (inner && ($1 in mid)) { x += (rnd() - 0.5) * amp; y += (rnd() - 0.5) * amp; z += (rnd() - 0.5) * amp }
			printf "%s %.17g %.17g %.17g\n", $1, x, y, z; next } { print }' "$WORK/bar_tet2.msh" > "$WORK/$2"
}
p2_bend 2e-6 bar_tet2_cm.msh
p2_case "order 2, curved elements (interior mid-edge nodes moved), 100 Hz R / L" bar_tet2_cm.msh 1e2 1e-5
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_tet2_cm.msh"; next} /^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/p2r.ofe"
(cd "$WORK" && "$OFE" -n 2 p2r.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  p2r : the run failed -> NG" >&2; status=1; }
compare "curved elements : analysis R == L / (sigma W t) (a linear phi is in the isoparametric space) [ohm]" \
	"$(awk -F, '$1 == "R" { a = 1; next } a && $1 == "1" { print $2; exit }' "$WORK/rlc.csv")" 1.3793103448e-04 1e-8
p2_case "order 2, curved elements, 100 kHz" bar_tet2_cm.msh 1e5 3e-5
p2_bend 2e-5 bar_tet2_fold.msh
sed 's/^mesh = .*/mesh = bar_tet2_fold.msh/' "$WORK/p2r.ofe" > "$WORK/p2x_fold.ofe"
th_reject "10-node mesh with folded elements" p2x_fold.ofe "is degenerate or inverted"
# (e) 対応しない組み合わせ
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_tet2.msh"; next} {print}' > "$WORK/p2base.ofe"
cp "$SRC/bar_tet2c.msh" "$SRC/edge_test.ofe" "$WORK/"
awk '/^mesh/{print "mesh = bar_tet2c.msh"; next} /^analysis/{print "gauge = 1"} {print}' "$WORK/edge_test.ofe" > "$WORK/p2x_g.ofe"
th_reject "order-2 E with gauge = 1" p2x_g.ofe "gauge = 0 and the iterative solver with analysis E"
# (f) 場の出力 (重心の B・J、ゲージ不変)。100 Hz では J が一様なので 1 次と同じ恒等式が使える :
#     体積・|J| = σV/L・符号つきの平均・場の損失 Σ|J|²V/(2σ) = ½Re(V I)
sed -e "s/^frequency = .*/frequency = 1e2/" -e "s/^analysis = A/fieldout = 1\nanalysis = A/" "$WORK/p2base.ofe" > "$WORK/p2_fld.ofe"
(cd "$WORK" && "$OFE" -n 2 p2_fld.ofe > /dev/null 2>&1) || { echo "  p2_fld : the run failed -> NG" >&2; status=1; }
compare "order 2, field output : volume of the 10-node cells [m^3]" "$(vtk vol J_A_re)" 5.0e-10 1e-9
compare "order 2, field output : |J| max (sigma V / L) [A/m^2]" "$(vtk vmax J_A_re)" 2.9e10 1e-4
compare "order 2, field output : |J| min [A/m^2]" "$(vtk vmin J_A_re)" 2.9e10 1e-4
compare "order 2, field output : mean J_x (signed) [A/m^2]" "$(vtk mean0 J_A_re)" -2.9e10 1e-4
pf=$(awk -v r="$(vtk int2 J_A_re)" -v m="$(vtk int2 J_A_im)" 'BEGIN{ printf "%.10e", (r + m) / (2 * 5.8e7) }')
pt=$(awk '/port 1 : I =/{ printf "%.10e", 0.5 * $6 }' "$WORK/ofe.log")
compare "order 2, field output : ohmic loss from the field == 1/2 Re(V I) [W]" "$pf" "$pt" 1e-6
# (g) 辺要素の自己検証の 2 次版 (analysis = E、box_p2.msh) : 2 次の Nedelec 空間に入る場の L2 射影の誤差 0 と
#     回転のエネルギー。(P2a) 一般の 1 次の場、(P2b) それに S2 の 2 次の場 (面の関数が要る)。等方・異方性の ν
#     (anisomur) と剛体回転した格子で
cp "$SRC/edge_test.ofe" "$SRC/edge_test_aniso.ofe" "$SRC/box_p2.msh" "$WORK/"
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/box_p2.msh" > "$WORK/box_p2_rot.msh"
for c in "edge_test box_p2" "edge_test_aniso box_p2" "edge_test box_p2_rot"; do
	set -- $c
	sed "s/^mesh = .*/mesh = $2.msh/" "$WORK/$1.ofe" > "$WORK/p2e_$1_$2.ofe"
	(cd "$WORK" && "$OFE" -n 2 "p2e_$1_$2.ofe" > /dev/null 2>&1) || true
	np=$(grep -c "^  (P2[ab]) .* passed$" "$WORK/ofe.log" || true)
	if [ "$np" = 2 ] && grep -q "second-order edge self test : passed" "$WORK/ofe.log"; then
		echo "  second-order edge self test ($1 on $2) : (P2a) linear field, (P2b) + S2 quadratic : passed -> OK"
	else
		echo "  second-order edge self test ($1 on $2) : $np of 2 identities passed -> NG" >&2; status=1
		grep "(P2" "$WORK/ofe.log" | cut -c1-160 >&2
	fi
done
#     恒等式が厳密なのは直線の要素だけなので、曲がった格子 (coax_p2) は理由をつけて弾く (誤りと区別できるように)
cp "$SRC/coax_p2.msh" "$WORK/"
sed "s/^mesh = .*/mesh = coax_p2.msh/" "$WORK/edge_test.ofe" > "$WORK/p2x_ecurv.ofe"
mesh_reject "second-order edge self test on a curved mesh" p2x_ecurv.ofe
grep -q "needs straight-sided elements" "$WORK/ofe.log" || { echo "  *** it was rejected for a different reason than: needs straight-sided elements" >&2; status=1; }

# (h) B-H 曲線 (周波数領域の実効磁気抵抗率法、ν は**積分点ごと**)。bar_air_bh を粗い格子 (bar_air_c.msh、
#     mkmesh.py bar_air -nx 8 -ny 1 -nz 8 -nza 2) を gmsh が 2 次にした bar_air_p2.msh (gmsh_bar_p2.py) で解く:
#     ・層が非線形 (H が一様) : 自己無撞着な閉形式 (bar_layer.awk) に 3 つの電流で 1e-7 (実測 4e-9。
#       層の A は 1 次なので 2 次の空間に入る。同じ頂点の 1 次は L −0.25%)
#     ・導体が非線形 (10 Hz、0.5 A。B が厚さ方向に変わり曲線の 3 区間を通る) : 独立な 1 次元の参照解
#       (bar_cond_bh.awk、n = 4000 で h² の 1e-8) に R 2e-4・L 1e-3 (実測 −6.5e-5 / −3.6e-4。曲線の折れ目で ν が
#       滑らかでないので h の 1 次でしか縮まない)、同じ頂点の 1 次 (+5.2e-3 / −7.1e-3) より 10 倍以上よい。
#       **ν を要素の 1 点で代表させる誤り (R +1.8e-3) と B の虚部を落とす誤り (R +5.0e-4) はこちらでだけ落ちる**
#       (層の B は一様なので層の検査は素通りする)
cp "$SRC/bar_air_bh.ofe" "$SRC/bar_air_c.msh" "$SRC/bar_air_p2.msh" "$WORK/"
for I in 150 200 250; do
	grep -v '^#' "$WORK/bar_air_bh.ofe" | sed -e 's/^mesh = .*/mesh = bar_air_p2.msh/' -e "s/^current = .*/current = $I/" > "$WORK/p2bh.ofe"
	set -- $(p2_rl p2bh.ofe) $(awk -v f=1e2 -v mode=nl -v I="$I" -f "$SRC/bar_layer.awk")
	compare "order 2, nonlinear layer, I = $I A : R == self-consistent closed form [ohm]" "$1" "$3" 1e-7
	compare "order 2, nonlinear layer, I = $I A : L == self-consistent closed form [H]" "$2" "$4" 1e-7
done
p2bhc() {	# p2bhc <格子> : 導体を非線形にした 10 Hz、0.5 A の "R L"
	grep -v '^#' "$WORK/bar_air_bh.ofe" | awk -v m="$1" '/^mesh/{print "mesh = " m; next} /^bh = 3/{sub(/^bh = 3/, "bh = 2")}
		/^frequency/{print "frequency = 10"; next} /^current/{print "current = 0.5"; next} {print}' > "$WORK/p2bhc.ofe"
	p2_rl p2bhc.ofe
}
set -- $(p2bhc bar_air_p2.msh) $(p2bhc bar_air_c.msh) $(awk -v f=10 -v I=0.5 -v n=4000 -f "$SRC/bar_cond_bh.awk")
res=$(awk -v r2="$1" -v l2="$2" -v r1="$3" -v l1="$4" -v re="$5" -v le="$6" 'function ab(x) { return (x < 0) ? -x : x }
	BEGIN { if ((r2 == "x") || (r1 == "x")) { print "NG (a run failed)"; exit }
	e2 = r2 / re - 1; f2 = l2 / le - 1; e1 = r1 / re - 1; f1 = l1 / le - 1
	ok = (ab(e2) <= 2e-4) && (ab(f2) <= 1e-3) && (10 * ab(e2) < ab(e1)) && (10 * ab(f2) < ab(f1))
	printf "%s (order 2 : R %+.2e, L %+.2e; order 1 : R %+.2e, L %+.2e)", ok ? "OK" : "NG", e2, f2, e1, f1 }')
echo "  order 2, nonlinear conductor (10 Hz, 0.5 A) : R, L == 1-D reference (2e-4 / 1e-3) and 10x better than order 1 : $res"
case "$res" in NG*) status=1 ;; esac
awk '/^analysis/{print "bh = 2 100 0.5"} {print}' "$WORK/edge_test.ofe" | sed 's/^mesh = .*/mesh = box_p2.msh/' > "$WORK/p2x_ebh.ofe"
th_reject "order-2 edge self test (E) with a bh material" p2x_ebh.ofe "supports linear materials"
# (i) ゲージ固定 (gauge = 1) と直接解法 (direct = 1)。Whitney は awall 優先の全域木、∇(λaλb) の自由度は全部 0。
#     Z はゲージ不変なので gauge = 0 と一致する (反復の打ち切りの範囲)。**直接解法 (ピボットなし LDLᵀ) が通ることが
#     零空間が消えた検査**: 勾配の自由度か木のどちらかを固定し忘れると特異なピボットで落ちる (どちらも実測)。
#     bar_air (空気の層つき) を粗い 2 次の格子で、100 kHz
grep -v '^#' "$SRC/bar_air.ofe" | awk '/^mesh/{print "mesh = bar_air_p2.msh"; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/p2g0.ofe"
awk '/^analysis/{print "gauge = 1"} {print}' "$WORK/p2g0.ofe" > "$WORK/p2g1.ofe"
awk '/^analysis/{print "gauge = 1"; print "direct = 1"} {print}' "$WORK/p2g0.ofe" > "$WORK/p2g2.ofe"
set -- $(p2_rl p2g0.ofe) $(p2_rl p2g1.ofe)
compare "order 2, gauge = 1 (tree + edge gradients) == gauge = 0 : R [ohm]" "$3" "$1" 1e-7
compare "order 2, gauge = 1 (tree + edge gradients) == gauge = 0 : L [H]" "$4" "$2" 1e-7
r0=$1; l0=$2
set -- $(p2_rl p2g2.ofe)
compare "order 2, gauge = 1 + direct = 1 (LDL^T, no pivoting) == gauge = 0 : R [ohm]" "$1" "$r0" 1e-6
compare "order 2, gauge = 1 + direct = 1 (LDL^T, no pivoting) == gauge = 0 : L [H]" "$2" "$l0" 1e-6
awk '/^awall/{next} /^analysis/{print "gauge = 1"} {print}' "$WORK/p2g0.ofe" > "$WORK/p2x_gw.ofe"
#     電極の面を awall にしない格子 (bar_air_yw_p2.msh、mkmesh.py bar_air -nx 4 -ny 1 -nz 4 -nza 2 -yawall 1 を
#     gmsh が 2 次に) : 電極の辺の ∇(λaλb) は ψ の泡が 0 に縛られていてゲージの自由度でないので固定しない。
#     固定すると Z が黙って変わる (この格子で R −2.7%、実測)。bar_air_p2 は電極の面も awall なので該当する辺が無い
cp "$SRC/bar_air_yw_p2.msh" "$WORK/"
for g in 0 1 2; do
	awk -v g="$g" '/^mesh/{print "mesh = bar_air_yw_p2.msh"; next} /^analysis/{ if (g > 0) print "gauge = 1"; if (g > 1) print "direct = 1" } {print}' \
		"$WORK/p2g0.ofe" > "$WORK/p2y$g.ofe"
done
set -- $(p2_rl p2y0.ofe) $(p2_rl p2y1.ofe) $(p2_rl p2y2.ofe)
compare "order 2, electrodes off awall : gauge = 1 == gauge = 0 : R [ohm]" "$3" "$1" 1e-7
compare "order 2, electrodes off awall : gauge = 1 == gauge = 0 : L [H]" "$4" "$2" 1e-7
compare "order 2, electrodes off awall : gauge = 1 + direct = 1 == gauge = 0 : R [ohm]" "$5" "$1" 1e-6
compare "order 2, electrodes off awall : gauge = 1 + direct = 1 == gauge = 0 : L [H]" "$6" "$2" 1e-6
mesh_reject "order-2 A, gauge = 1 with electrodes not connected through awall" p2x_gw.ofe
grep -q "not connected through awall" "$WORK/ofe.log" || { echo "  *** it was rejected for a different reason than: not connected through awall" >&2; status=1; }
# ---- 3 次以上の Nedelec 要素 (analysis = A / E、3〜7 次の四面体、eddy3d_pr.c) ----
#
# A を次数 r の Nedelec (第 1 種、Arnold-Falk-Winther の基底 λ^α φ_σ)、φ を次数 r の節点要素で解く。格子は
# bar_eddy と同じ棒を gmsh が幾何から次数 r で切ったもの (gmsh_bar_ho.py、h = 0.25 mm。離散の格子は gmsh が
# 3 次以上に上げられない)。bar_ho2.msh は同じ頂点の 2 次 (eddy3d_p2.c で解く対照)。
#   (a) 100 Hz : DC の場は空間に入るので R・L が 1e-7 (実測 1.5e-9)
#   (b) 100 kHz (t/δ = 4.8) : 3 次は 1e-4 以内 (実測 −1.9e-5) で同じ頂点の 2 次 (+2.7e-3) より 30 倍以上よい。
#       4 次は 2e-6 以内 (実測 2e-7) で 3 次より 30 倍以上よい (誤差は次数で指数的に減る。5 次は 3e-10 で CI では回さない)
#   (c) 剛体回転した格子 (J が対角でない) で R・L が 8 桁一致
#   (d) 内部の節点 (頂点以外) をずらした曲がった要素 : 100 Hz が 1e-5、100 kHz が 1e-4、analysis R が閉形式に 1e-8
#   (e) 空気層 (導体と空気の 2 材料、bar_air の閉形式) : 3 次が 1e-4 以内 (実測 −2.1e-5) で同じ頂点の 2 次より 30 倍よい
#   (f) 磁性導体 (mur = 50、100 Hz、t/δ = 1.1) : 閉形式に 1e-5
#   (g) 場の出力 (100 Hz、重心の B・J) : 2 次と同じ恒等式 (体積・|J| = σV/L・符号つき平均・損失 = ½Re(V I))
#   (h) 辺要素の自己検証 (analysis = E) : 3〜7 次の直線の箱 (box_p3..p7) で、次数 r − 1 の一般の場 (Pra) と
#       r' × q (q は r − 1 次の同次式、P_{r−1}³ に入らない、Prb) の σ 重み L2 射影の誤差 0・回転のエネルギー。
#       3 次は異方性の ν と剛体回転した格子でも。曲がった格子 (coax_p3) は理由をつけて弾く
#   (i) 対応しない組み合わせ (時間領域・熱連成のゲージ / 直接解法) は理由をつけて弾く (直接解法はゲージなしの A を入力段が弾く)。
#   (i') ゲージ固定と直接解法 (3 次・4 次) が gauge = 0 と一致し、LDLᵀ のピボットに零空間が残らない
echo "[A order 3+] 3-D eddy current on tetrahedra of order 3 and up (order-r Nedelec / nodal elements)"
cp "$SRC/bar_ho2.msh" "$SRC/bar_ho3.msh" "$SRC/bar_ho4.msh" "$SRC/bar_air_ho2.msh" "$SRC/bar_air_ho3.msh" "$WORK/"
pr_ratio() {	# pr_ratio <ラベル> <R の誤差 (低)> <L の誤差 (低)> <R の誤差 (高)> <L の誤差 (高)> <倍率>
	res=$(awk -v a="$2" -v b="$3" -v c="$4" -v d="$5" -v k="$6" 'BEGIN { if (a < 0) a = -a; if (b < 0) b = -b; if (c < 0) c = -c; if (d < 0) d = -d
		ok = "NG"; if ((c * k < a) && (d * k < b)) ok = "OK"; printf "%s (R %.0fx, L %.0fx)", ok, a / c, b / d }')
	echo "  $1 by more than $6x : $res"
	case "$res" in NG*) status=1 ;; esac
}
pr_err() {	# pr_err <R> <L> <R 厳密> <L 厳密> : "R の相対誤差 L の相対誤差"
	awk -v r="$1" -v l="$2" -v re="$3" -v le="$4" 'BEGIN { if (r == "x") { print "1 1"; exit } printf "%.6e %.6e", r / re - 1, l / le - 1 }'
}
p2_case "order 3, 100 Hz" bar_ho3.msh 1e2 1e-7
p2_case "order 2 (same vertices), 100 kHz (reference only)" bar_ho2.msh 1e5 1e-2
set -- $(awk -v f=1e5 -f "$SRC/bar_eddy_z.awk"); bre=$1; ble=$2
set -- $(pr_err "$P2R" "$P2L" "$bre" "$ble"); e2r=$1; e2l=$2
p2_case "order 3, 100 kHz" bar_ho3.msh 1e5 1e-4
r3=$P2R; l3=$P2L
set -- $(pr_err "$P2R" "$P2L" "$bre" "$ble"); e3r=$1; e3l=$2
pr_ratio "order 3 beats order 2 on the same vertices at 100 kHz" "$e2r" "$e2l" "$e3r" "$e3l" 30
p2_case "order 4, 100 kHz" bar_ho4.msh 1e5 2e-6
set -- $(pr_err "$P2R" "$P2L" "$bre" "$ble"); e4r=$1; e4l=$2
pr_ratio "order 4 beats order 3 on the same vertices at 100 kHz" "$e3r" "$e3l" "$e4r" "$e4l" 30
# (c)
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_ho3.msh" > "$WORK/bar_ho3_rot.msh"
p2_case "order 3, rigidly rotated mesh, 100 kHz" bar_ho3_rot.msh 1e5 1e-4
res=$(awk -v a="$P2R" -v b="$r3" -v c="$P2L" -v d="$l3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  order 3, rigidly rotated mesh : R, L == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
# (d) 内部の頂点以外の節点 (20 節点の 5..20 番目) を決まった擬似乱数でずらす
awk '/\$Elements/{f=1;getline;next} /\$EndElements/{f=0} f && $2==29 { nt = $3; for (k = 4 + nt + 4; k <= 4 + nt + 19; k++) print $k }' "$WORK/bar_ho3.msh" | sort -u > "$WORK/p3mid.txt"
awk -v amp=2e-6 -v mf="$WORK/p3mid.txt" 'BEGIN { s = 12345; while ((getline l < mf) > 0) mid[l] = 1 }
	function rnd() { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 }
	/^\$Nodes/ { f = 1; print; getline; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; e = 1e-12
		inner = (x > e) && (x < 2e-3 - e) && (y > e) && (y < 0.25e-3 - e) && (z > e) && (z < 1e-3 - e)
		if (inner && ($1 in mid)) { x += (rnd() - 0.5) * amp; y += (rnd() - 0.5) * amp; z += (rnd() - 0.5) * amp; nm++ }
		printf "%s %.17g %.17g %.17g\n", $1, x, y, z; next } { print }
	END { if (nm < 100) print "*** only " nm " nodes moved" > "/dev/stderr" }' "$WORK/bar_ho3.msh" > "$WORK/bar_ho3_cm.msh"
p2_case "order 3, curved elements (interior nodes moved), 100 Hz" bar_ho3_cm.msh 1e2 1e-5
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_ho3_cm.msh"; next} /^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/p3r.ofe"
(cd "$WORK" && "$OFE" -n 2 p3r.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  p3r : the run failed -> NG" >&2; status=1; }
compare "order 3, curved elements : analysis R == L / (sigma W t) [ohm]" \
	"$(awk -F, '$1 == "R" { a = 1; next } a && $1 == "1" { print $2; exit }' "$WORK/rlc.csv")" 1.3793103448e-04 1e-8
p2_case "order 3, curved elements, 100 kHz" bar_ho3_cm.msh 1e5 1e-4
# (e) 空気層 (bar_air.ofe の閉形式、100 kHz : R = 4.7930357804e-04, L = 9.7419014024e-10)
for o in 2 3; do
	grep -v '^#' "$SRC/bar_air.ofe" | awk -v m="bar_air_ho$o.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/pra$o.ofe"
	set -- $(p2_rl "pra$o.ofe")
	set -- $(pr_err "$1" "$2" 4.7930357804e-04 9.7419014024e-10)
	eval "ea${o}r=$1; ea${o}l=$2"
done
res=$(awk -v r="$ea3r" -v l="$ea3l" 'BEGIN { ok = "NG"; if ((r < 1e-4) && (r > -1e-4) && (l < 1e-4) && (l > -1e-4)) ok = "OK"; printf "%s (R %+.2e, L %+.2e)", ok, r, l }')
echo "  order 3, conductor + air (2 materials), 100 kHz : R, L == bar_air closed form within 1e-4 : $res"
case "$res" in NG*) status=1 ;; esac
pr_ratio "order 3 beats order 2 with the air layer at 100 kHz" "$ea2r" "$ea2l" "$ea3r" "$ea3l" 30
# (f)
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_ho3.msh"; next} /^frequency/{print "frequency = 1e2"; next} /^region = 1 2/{print; print "mur = 2 50"; next} {print}' > "$WORK/prmu.ofe"
set -- $(p2_rl prmu.ofe) $(awk -v f=1e2 -v mur=50 -f "$SRC/bar_eddy_z.awk")
set -- $(pr_err "$1" "$2" "$3" "$4")
res=$(awk -v r="$1" -v l="$2" 'BEGIN { ok = "NG"; if ((r < 1e-5) && (r > -1e-5) && (l < 1e-5) && (l > -1e-5)) ok = "OK"; printf "%s (R %+.2e, L %+.2e)", ok, r, l }')
echo "  order 3, magnetic conductor (mur = 50), 100 Hz : R, L == closed form within 1e-5 : $res"
case "$res" in NG*) status=1 ;; esac
# (g)
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_ho3.msh"; next} /^frequency/{print "frequency = 1e2"; next} /^analysis = A/{print "fieldout = 1"} {print}' > "$WORK/pr_fld.ofe"
(cd "$WORK" && "$OFE" -n 2 pr_fld.ofe > /dev/null 2>&1) || { echo "  pr_fld : the run failed -> NG" >&2; status=1; }
compare "order 3, field output : volume of the cells [m^3]" "$(vtk vol J_A_re)" 5.0e-10 1e-9
compare "order 3, field output : |J| max (sigma V / L) [A/m^2]" "$(vtk vmax J_A_re)" 2.9e10 1e-4
compare "order 3, field output : |J| min [A/m^2]" "$(vtk vmin J_A_re)" 2.9e10 1e-4
compare "order 3, field output : mean J_x (signed) [A/m^2]" "$(vtk mean0 J_A_re)" -2.9e10 1e-4
pf=$(awk -v r="$(vtk int2 J_A_re)" -v m="$(vtk int2 J_A_im)" 'BEGIN{ printf "%.10e", (r + m) / (2 * 5.8e7) }')
pt=$(awk '/port 1 : I =/{ printf "%.10e", 0.5 * $6 }' "$WORK/ofe.log")
compare "order 3, field output : ohmic loss from the field == 1/2 Re(V I) [W]" "$pf" "$pt" 1e-6
# (h)
for m in box_p3 box_p4 box_p5 box_p6 box_p7 box_hex2 box_hex3 box_hex4 box_hex5 box_prism2 box_prism3 box_prism4 box_prism5; do cp "$SRC/$m.msh" "$WORK/"; done
cp "$SRC/edge_test.ofe" "$SRC/edge_test_aniso.ofe" "$WORK/"
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/box_p3.msh" > "$WORK/box_p3_rot.msh"
# 高次の六面体 (部分辺の Nedelec) と角柱 (層の三角形の Nedelec + ζ の部分辺) も同じ恒等式 : アフィンな要素で Q_{p−1,p,p} x ... /
# ND_p(三角形) ⊗ P_p + P_p ⊗ P_{p−1} ẑ は P_{p−1}³ ⊕ r × P̃_{p−1}³ を含む。剛体回転と異方性の ν は 3 次で
for m in box_hex3 box_prism3; do
	awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
		/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
		f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
		{ print }' "$WORK/$m.msh" > "$WORK/${m}_rot.msh"
done
for c in "edge_test box_p3 3" "edge_test_aniso box_p3 3" "edge_test box_p3_rot 3" "edge_test box_p4 4" "edge_test box_p5 5" "edge_test box_p6 6" "edge_test box_p7 7" \
	"edge_test box_hex2 2" "edge_test box_hex3 3" "edge_test_aniso box_hex3 3" "edge_test box_hex3_rot 3" "edge_test box_hex4 4" "edge_test box_hex5 5" \
	"edge_test box_prism2 2" "edge_test box_prism3 3" "edge_test_aniso box_prism3 3" "edge_test box_prism3_rot 3" "edge_test box_prism4 4" "edge_test box_prism5 5"; do
	set -- $c
	sed "s/^mesh = .*/mesh = $2.msh/" "$WORK/$1.ofe" > "$WORK/pre_$1_$2.ofe"
	(cd "$WORK" && "$OFE" -n 2 "pre_$1_$2.ofe" > /dev/null 2>&1) || true
	np=$(grep -c "^  (Pr[ab]) .* passed$" "$WORK/ofe.log" || true)
	if [ "$np" = 2 ] && grep -q "order-$3 edge self test : passed" "$WORK/ofe.log"; then
		echo "  order-$3 edge self test ($1 on $2) : (Pra) degree r-1, (Prb) + r x q : passed -> OK"
	else
		echo "  order-$3 edge self test ($1 on $2) : $np of 2 identities passed -> NG" >&2; status=1
		grep "(Pr\|\*\*\*" "$WORK/ofe.log" | cut -c1-160 >&2
	fi
done
cp "$SRC/coax_p3.msh" "$WORK/"
sed "s/^mesh = .*/mesh = coax_p3.msh/" "$WORK/edge_test.ofe" > "$WORK/prx_ecurv.ofe"
mesh_reject "order-3 edge self test on a curved mesh" prx_ecurv.ofe
grep -q "needs straight-sided elements" "$WORK/ofe.log" || { echo "  *** it was rejected for a different reason than: needs straight-sided elements" >&2; status=1; }
# (i)
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_ho3.msh"; next} {print}' > "$WORK/prbase.ofe"
awk '/^mesh/{print "mesh = bar_ho3.msh"; next} /^analysis/{print "gauge = 1"} {print}' "$WORK/edge_test.ofe" > "$WORK/prx_g.ofe"
th_reject "order-3 E with gauge = 1" prx_g.ofe "gauge = 0 and the iterative solver with analysis E"
# (i') ゲージ固定 (gauge = 1) と直接解法 (direct = 1)。ψ ∈ P_r の勾配は実体の次元について区分的に三角なので、
#     Whitney は 1 次・2 次と同じ awall 優先の全域木 (木の辺は r 個の関数を全部 0)、辺・面・内部の泡の勾配は
#     参照四面体で最小 2 乗に解いた対角ブロックの非特異な小行列の行 (辺 r−1・面 (r−1)(r−2)/2・内部
#     (r−1)(r−2)(r−3)/6 個) を 0 にする。Z はゲージ不変なので gauge = 0 と一致する。**3 次以上では固定し忘れても
#     丸めで厳密な 0 のピボットにならず、右辺が値域に入るので直接解法の残差も答えも正しいまま通る** (2 次と違う、実測)
#     ので、LDLᵀ のピボットの桁落ち |d_i|/|a_ii| の最小を assert する (正しい固定で 5e-2、辺・面・内部のどれを
#     落としても 2e-17〜8e-17、実測)。電極の面を awall にしない格子 (bar_air_yw_ho3c.msh、gmsh_bar_ho.py の yawall、
#     電極の面に内部の頂点が無い) で電極の上の辺・面の泡の勾配を固定しないことを見る (固定すると R +1.6% / +1.4%)
pv() { awk '/smallest pivot \/ diagonal/ { v = $NF } END { print v }' "$WORK/ofe.log"; }
pv_check() {	# pv_check <ラベル> : 直前の直接解法のピボットの桁落ち
	res=$(awk -v v="$(pv)" 'BEGIN { if (v == "") { print "NG (no value)"; exit } printf "%s (%s)", (v + 0 > 1e-6) ? "OK" : "NG", v }')
	echo "  $1 : smallest LDL^T pivot / diagonal > 1e-6 (no null space left) : $res"
	case "$res" in NG*) status=1 ;; esac
}
cp "$SRC/bar_air_yw_ho3c.msh" "$WORK/"
grep -v '^#' "$SRC/bar_air.ofe" | awk '/^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/prg.ofe"
for m in bar_air_ho3c bar_air_yw_ho3c; do
	for g in 0 1 2; do
		awk -v m="$m" -v g="$g" '/^mesh/{print "mesh = " m ".msh"; next} /^analysis/{ if (g > 0) print "gauge = 1"; if (g > 1) print "direct = 1" } {print}' \
			"$WORK/prg.ofe" > "$WORK/prg_${m}_$g.ofe"
	done
	set -- $(p2_rl "prg_${m}_0.ofe") $(p2_rl "prg_${m}_1.ofe")
	compare "order 3, $m : gauge = 1 (tree + bubble gradients) == gauge = 0 : R [ohm]" "$3" "$1" 1e-7
	compare "order 3, $m : gauge = 1 (tree + bubble gradients) == gauge = 0 : L [H]" "$4" "$2" 1e-7
	r0=$1; l0=$2
	set -- $(p2_rl "prg_${m}_2.ofe")
	pv_check "order 3, $m : gauge = 1 + direct = 1"
	compare "order 3, $m : gauge = 1 + direct = 1 (LDL^T, no pivoting) == gauge = 0 : R [ohm]" "$1" "$r0" 1e-6
	compare "order 3, $m : gauge = 1 + direct = 1 (LDL^T, no pivoting) == gauge = 0 : L [H]" "$2" "$l0" 1e-6
done
#     4 次 (内部の泡の勾配が初めて現れる) : bar_ho4 の 100 kHz の直接解法が (b) の反復解法 (gauge = 0) と一致
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_ho4.msh"; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/prg4_0.ofe"
awk '/^analysis/{print "gauge = 1"; print "direct = 1"} {print}' "$WORK/prg4_0.ofe" > "$WORK/prg4_2.ofe"
set -- $(p2_rl prg4_2.ofe)
pv_check "order 4, bar_ho4 : gauge = 1 + direct = 1"
r4=$1; l4=$2
set -- $(p2_rl prg4_0.ofe)
compare "order 4, bar_ho4 : gauge = 1 + direct = 1 == gauge = 0 : R [ohm]" "$r4" "$1" 1e-6
compare "order 4, bar_ho4 : gauge = 1 + direct = 1 == gauge = 0 : L [H]" "$l4" "$2" 1e-6
# (j) B-H 曲線 (周波数領域の実効磁気抵抗率法、ν は積分点ごと、2 次の (h) と同じ更新と Anderson 加速)。CI の時間のため
#     gmsh が幾何から h = 0.5 mm で切った粗い格子 (bar_air_ho3c.msh と同じ頂点の 2 次 bar_air_ho2c.msh) で見る:
#     ・層が非線形 (250 A、H が一様) : 自己無撞着な閉形式に 1e-7 (実測 1.4e-9 / 5.3e-9。層の A は 1 次なので空間に入る)
#     ・導体が非線形 (10 Hz、0.5 A、B が厚さ方向に変わる) : 独立な 1 次元の参照解 (bar_cond_bh.awk) に R 1e-3・L 5e-3、
#       同じ頂点の 2 次 (eddy3d_p2.c) より誤差が小さく、**同じ側から**近づく (実測 3 次 R −3.4e-4 / L −2.0e-3、2 次
#       −4.2e-4 / −2.7e-3。h = 0.25 mm の 3 次 −1.8e-4 / −9.1e-4・2 次 −3.8e-4 / −2.1e-3 と bar_air_p2 −6.5e-5 / −3.6e-4 もすべて下から)。
#       **B の虚部を落とす誤りは R +2.1e-4 / L +2.2e-3 と参照解の反対側に出るので向きでだけ落ちる** (大きさは許容に入る)。
#       ν を要素の 1 点で代表させる誤りは非線形の反復が発散する (層の検査はどちらも素通りする)
cp "$SRC/bar_air_ho3c.msh" "$SRC/bar_air_ho2c.msh" "$WORK/"
grep -v '^#' "$WORK/bar_air_bh.ofe" | sed -e 's/^mesh = .*/mesh = bar_air_ho3c.msh/' -e "s/^current = .*/current = 250/" > "$WORK/prbh.ofe"
set -- $(p2_rl prbh.ofe) $(awk -v f=1e2 -v mode=nl -v I=250 -f "$SRC/bar_layer.awk")
compare "order 3, nonlinear layer, I = 250 A : R == self-consistent closed form [ohm]" "$1" "$3" 1e-7
compare "order 3, nonlinear layer, I = 250 A : L == self-consistent closed form [H]" "$2" "$4" 1e-7
set -- $(p2bhc bar_air_ho3c.msh) $(p2bhc bar_air_ho2c.msh) $(awk -v f=10 -v I=0.5 -v n=4000 -f "$SRC/bar_cond_bh.awk")
res=$(awk -v r3="$1" -v l3="$2" -v r2="$3" -v l2="$4" -v re="$5" -v le="$6" 'function ab(x) { return (x < 0) ? -x : x }
	BEGIN { if ((r3 == "x") || (r2 == "x")) { print "NG (a run failed)"; exit }
	e3 = r3 / re - 1; f3 = l3 / le - 1; e2 = r2 / re - 1; f2 = l2 / le - 1
	ok = (ab(e3) <= 1e-3) && (ab(f3) <= 5e-3) && (ab(e3) < ab(e2)) && (ab(f3) < ab(f2)) && (e3 * e2 > 0) && (f3 * f2 > 0)
	printf "%s (order 3 : R %+.2e, L %+.2e; order 2 : R %+.2e, L %+.2e)", ok ? "OK" : "NG", e3, f3, e2, f2 }')
echo "  order 3, nonlinear conductor (10 Hz, 0.5 A) : R, L == 1-D reference, closer than order 2 from the same side : $res"
case "$res" in NG*) status=1 ;; esac
cp "$SRC/box_p3.msh" "$WORK/"
awk '/^analysis/{print "bh = 2 100 0.5"} {print}' "$WORK/edge_test.ofe" | sed 's/^mesh = .*/mesh = box_p3.msh/' > "$WORK/prx_ebh.ofe"
th_reject "order-3 edge self test (E) with a bh material" prx_ebh.ofe "supports linear materials with analysis E"

# ---- 高次の六面体の辺要素 (analysis = A、27 / 64 / 125 / 216 節点、eddy3d_pr.c の部分辺の Nedelec) ----
#
# A を次数 p の Nedelec (第 1 種、Q_{p−1,p,p} x ...)、φ を六面体の節点で解く。自由度は格子の隣り合う節点を結ぶ部分辺で、基底は
# histopolation の e_i = −Σ_{m≤i} ℓ_m' と Lagrange の積 (∇N が接続行列に厳密に一致)。格子は bar_eddy と同じ棒を gmsh が幾何から
# 4 x 1 x 4 の六面体で切ったもの (gmsh_bar_hex.py、空気層つきは z に 2 区間足す)。
#   (a) 100 Hz : DC の場は空間に入るので R・L が 1e-7
#   (b) 100 kHz : 2 次は 1e-2、3 次は 2e-4 以内で 2 次より 30 倍、4 次は 1e-5 以内で 3 次より 10 倍よい (実測 +7.8e-3 / −7.0e-5 / −1.9e-6)
#   (c) 剛体回転した格子 (J が対角でない) で R・L が 8 桁一致。(c') 要素ごとに局所の座標系を回した格子 (隣と向きが違う) も 8 桁一致
#   (d) 滑らかに曲げた要素 : 100 Hz が 2e-4、h/2 で 100 倍よい (収束)、100 kHz が 5e-4、analysis R が閉形式に 1e-8
#   (e) 空気層 (2 材料、bar_air の閉形式) : 3 次が 2e-4 以内で 2 次より 30 倍よい
#   (f) ゲージ固定と直接解法 : gauge = 0 と一致、LDLᵀ のピボットに零空間が残らない (2 次は反復解法の gauge = 1 も)。電極の面が awall でない格子
#       (bar_air_yw_hex3、yawall) でも通る (電極の節点を木の根にするので、1 次と違い awall でつながっている必要は無い)
#   (g) 場の出力 (100 Hz、中心の B・J) : 四面体と同じ恒等式
#   (h) B-H 曲線 (周波数領域の実効磁気抵抗率法、層が非線形で H が一様) : 自己無撞着な閉形式に 1e-7
#   (i) 対応しない組み合わせ (時間領域・熱連成のゲージ固定) は理由をつけて弾く。
#       過渡解析は [A transient] の (g)、交流の発熱は [thermal_ac] の (2d)
echo "[A hex order 2+] 3-D eddy current on hexahedra of order 2 and up (sub-edge Nedelec / nodal elements)"
for m in bar_hex2 bar_hex3 bar_hex4 bar_air_hex2 bar_air_hex3 bar_air_yw_hex3; do cp "$SRC/$m.msh" "$WORK/"; done
set -- $(awk -v f=1e5 -f "$SRC/bar_eddy_z.awk"); hbre=$1; hble=$2
# (a) (b)
p2_case "hexahedra order 3, 100 Hz" bar_hex3.msh 1e2 1e-7
p2_case "hexahedra order 2, 100 kHz" bar_hex2.msh 1e5 1e-2
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); h2r=$1; h2l=$2
p2_case "hexahedra order 3, 100 kHz" bar_hex3.msh 1e5 2e-4
hr3=$P2R; hl3=$P2L
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); h3r=$1; h3l=$2
# (a') serendipity の格子 (面心・体心を落とした bar_hex2 / bar_prismy2f) は 27 / 18 節点に上げるので、元の格子と 1e-9 で一致
ser_same() {	# ser_same <ラベル> <格子> <完全形の型> <serendipity の型> <節点数>
	awk -v t0="$3" -v t1="$4" -v nn="$5" '/^\$Elements/ { e = 1; print; next } /^\$EndElements/ { e = 0 }
		e && ($2 == t0) { s = $1 " " t1; for (i = 3; i <= 3 + $3 + nn; i++) s = s " " $i; print s; next }
		e && ($2 == 10) { s = $1 " 16"; for (i = 3; i <= 3 + $3 + 8; i++) s = s " " $i; print s; next } { print }' "$SRC/$2.msh" > "$WORK/ser_b.msh"
	cp "$SRC/$2.msh" "$WORK/ser_a.msh"
	for i in a b; do grep -v '^#' "$WORK/bar_eddy.ofe" | awk -v m="ser_$i.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/ser_$i.ofe"; done
	set -- "$1" $(p2_rl ser_a.ofe) $(p2_rl ser_b.ofe)
	res=$(awk -v a="$2" -v b="$4" -v c="$3" -v d="$5" 'BEGIN { x = (a > 0) ? b / a - 1 : 1; y = (c > 0) ? d / c - 1 : 1; if (x < 0) x = -x; if (y < 0) y = -y
		printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
	echo "  $1 : R, L == the full Lagrange mesh : $res"
	case "$res" in NG*) status=1 ;; esac
}
ser_same "20-node serendipity hexahedra (raised to 27 nodes), A at 100 kHz" bar_hex2 12 17 20
ser_same "15-node serendipity prisms (raised to 18 nodes), A at 100 kHz" bar_prismy2f 13 18 15
pr_ratio "hexahedra : order 3 beats order 2 at 100 kHz" "$h2r" "$h2l" "$h3r" "$h3l" 30
p2_case "hexahedra order 4, 100 kHz" bar_hex4.msh 1e5 1e-5
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); h4r=$1; h4l=$2
pr_ratio "hexahedra : order 4 beats order 3 at 100 kHz" "$h3r" "$h3l" "$h4r" "$h4l" 10
# (c)
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_hex3.msh" > "$WORK/bar_hex3_rot.msh"
p2_case "hexahedra order 3, rigidly rotated mesh, 100 kHz" bar_hex3_rot.msh 1e5 2e-4
res=$(awk -v a="$P2R" -v b="$hr3" -v c="$P2L" -v d="$hl3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  hexahedra order 3, rigidly rotated mesh : R, L == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
# (c') 要素ごとに局所の座標系を参照立方体の 90° 回転で振り直した格子 (gmsh_bar_hex.py の twist、gmsh の API で節点の並びを
#      付け替える)。transfinite の格子は全要素の局所の向きが揃っていて**辺の向きの符号を全部 +1 にする誤りが等価**になるので
#      (実測、全検査が通った)、隣と向きが食い違うこの格子で同じ答え (8 桁) を見る
cp "$SRC/bar_hex3t.msh" "$WORK/"
p2_case "hexahedra order 3, local frames rotated per element, 100 kHz" bar_hex3t.msh 1e5 2e-4
res=$(awk -v a="$P2R" -v b="$hr3" -v c="$P2L" -v d="$hl3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  hexahedra order 3, local frames rotated per element : R, L == the original numbering : $res"
case "$res" in NG*) status=1 ;; esac
# (d) 曲がった要素 : 境界を動かさない滑らかな変形 x += d (L, 0.7 W, 0.5 t) sin(πx/L) sin(πy/W) sin(πz/t) (d = 0.05) を全節点に掛け、
#     4 x 1 x 4 と 8 x 2 x 8 (bar_hex3f.msh) で解く。100 Hz の L が 2e-4 以内で、細かい方が 100 倍よい (実測 −6.2e-5 → −1.2e-7)。
#     **節点を要素ごとにばらばらに (h に比例して) ずらした格子は細かくしても収束しない** (細かくしても要素がアフィンに
#     近づかず、引き戻した空間に物理空間の 1 次の場が入らないため。実測 L −1.4e-3 のまま。四面体も振幅の 2 乗で同じ)
cp "$SRC/bar_hex3f.msh" "$WORK/"
for m in bar_hex3 bar_hex3f; do
	awk -v d=0.05 'BEGIN { pi = 3.141592653589793; L = 2e-3; W = 0.25e-3; T = 1e-3 }
		/^\$Nodes/ { f = 1; print; getline; print; next } /^\$EndNodes/ { f = 0 }
		f && NF == 4 { x = $2; y = $3; z = $4; s = sin(pi * x / L) * sin(pi * y / W) * sin(pi * z / T); printf "%s %.17g %.17g %.17g\n", $1, x + d * L * s, y + d * W * s * 0.7, z + d * T * s * 0.5; next }
		{ print }' "$WORK/$m.msh" > "$WORK/${m}_sm.msh"
done
p2_case "hexahedra order 3, smoothly curved elements (4 x 1 x 4), 100 Hz" bar_hex3_sm.msh 1e2 2e-4
set -- $(pr_err "$P2R" "$P2L" $(awk -v f=1e2 -f "$SRC/bar_eddy_z.awk")); hc1r=$1; hc1l=$2
p2_case "hexahedra order 3, smoothly curved elements (8 x 2 x 8), 100 Hz" bar_hex3f_sm.msh 1e2 1e-6
set -- $(pr_err "$P2R" "$P2L" $(awk -v f=1e2 -f "$SRC/bar_eddy_z.awk")); hc2r=$1; hc2l=$2
res=$(awk -v a="$hc1l" -v b="$hc2l" 'BEGIN { if (a < 0) a = -a; if (b < 0) b = -b; printf "%s (%.0fx)", (b * 100 < a) ? "OK" : "NG", a / b }')
echo "  hexahedra order 3, smoothly curved elements : L converges (h/2 better by more than 100x) : $res"
case "$res" in NG*) status=1 ;; esac
p2_case "hexahedra order 3, smoothly curved elements (4 x 1 x 4), 100 kHz" bar_hex3_sm.msh 1e5 5e-4
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_hex3_sm.msh"; next} /^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/hx3r.ofe"
(cd "$WORK" && "$OFE" -n 2 hx3r.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  hx3r : the run failed -> NG" >&2; status=1; }
compare "hexahedra order 3, smoothly curved elements : analysis R == L / (sigma W t) [ohm]" \
	"$(awk -F, '$1 == "R" { a = 1; next } a && $1 == "1" { print $2; exit }' "$WORK/rlc.csv")" 1.3793103448e-04 1e-8
# (e) 空気層 (bar_air.ofe の閉形式、100 kHz : R = 4.7930357804e-04, L = 9.7419014024e-10)
for o in 2 3; do
	grep -v '^#' "$SRC/bar_air.ofe" | awk -v m="bar_air_hex$o.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/hxa$o.ofe"
	set -- $(p2_rl "hxa$o.ofe")
	eval "har$o=\$1; hal$o=\$2"
done
set -- $(pr_err "$har2" "$hal2" 4.7930357804e-04 9.7419014024e-10) $(pr_err "$har3" "$hal3" 4.7930357804e-04 9.7419014024e-10)
compare "hexahedra order 3, air layer (2 materials), 100 kHz : R [ohm]" "$har3" 4.7930357804e-04 2e-4
compare "hexahedra order 3, air layer (2 materials), 100 kHz : L [H]" "$hal3" 9.7419014024e-10 2e-4
pr_ratio "hexahedra : air layer, order 3 beats order 2" "$1" "$2" "$3" "$4" 30
# (f) 2 次は反復解法の gauge = 1 も (反復は 4 倍、実測 151 -> 637)。**3 次以上の gauge = 1 の反復解法は部分辺の木の
#     悪条件で 20000 回でも収束しない** (細かい格子の全域木と同じ。実測) ので直接解法で見る
grep -v '^#' "$SRC/bar_air.ofe" | awk '/^mesh/{print "mesh = bar_air_hex2.msh"; next} /^frequency/{print "frequency = 1e5"; next} /^analysis/{print "gauge = 1"} {print}' > "$WORK/hxg2_1.ofe"
set -- $(p2_rl hxg2_1.ofe)
compare "hexahedra order 2 : gauge = 1 (sub-edge tree, iterative) == gauge = 0 : R [ohm]" "$1" "$har2" 1e-7
compare "hexahedra order 2 : gauge = 1 (sub-edge tree, iterative) == gauge = 0 : L [H]" "$2" "$hal2" 1e-7
for m in bar_air_hex2 bar_air_hex3 bar_air_yw_hex3; do
	for g in 0 2; do
		awk -v m="$m" -v g="$g" '/^mesh/{print "mesh = " m ".msh"; next} /^analysis/{ if (g > 0) { print "gauge = 1"; print "direct = 1" } } {print}' \
			"$WORK/hxa3.ofe" > "$WORK/hxg_${m}_$g.ofe"
	done
	set -- $(p2_rl "hxg_${m}_0.ofe")
	r0=$1; l0=$2
	set -- $(p2_rl "hxg_${m}_2.ofe")
	pv_check "hexahedra, $m : gauge = 1 + direct = 1"
	compare "hexahedra, $m : gauge = 1 + direct = 1 == gauge = 0 : R [ohm]" "$1" "$r0" 1e-6
	compare "hexahedra, $m : gauge = 1 + direct = 1 == gauge = 0 : L [H]" "$2" "$l0" 1e-6
done
# (g)
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_hex3.msh"; next} /^frequency/{print "frequency = 1e2"; next} /^analysis = A/{print "fieldout = 1"} {print}' > "$WORK/hx_fld.ofe"
(cd "$WORK" && "$OFE" -n 2 hx_fld.ofe > /dev/null 2>&1) || { echo "  hx_fld : the run failed -> NG" >&2; status=1; }
compare "hexahedra order 3, field output : volume of the cells [m^3]" "$(vtk vol J_A_re)" 5.0e-10 1e-9
compare "hexahedra order 3, field output : |J| max (sigma V / L) [A/m^2]" "$(vtk vmax J_A_re)" 2.9e10 1e-4
compare "hexahedra order 3, field output : |J| min [A/m^2]" "$(vtk vmin J_A_re)" 2.9e10 1e-4
compare "hexahedra order 3, field output : mean J_x (signed) [A/m^2]" "$(vtk mean0 J_A_re)" -2.9e10 1e-4
pf=$(awk -v r="$(vtk int2 J_A_re)" -v m="$(vtk int2 J_A_im)" 'BEGIN{ printf "%.10e", (r + m) / (2 * 5.8e7) }')
pt=$(awk '/port 1 : I =/{ printf "%.10e", 0.5 * $6 }' "$WORK/ofe.log")
compare "hexahedra order 3, field output : ohmic loss from the field == 1/2 Re(V I) [W]" "$pf" "$pt" 1e-6
# (h)
grep -v '^#' "$WORK/bar_air_bh.ofe" | sed -e 's/^mesh = .*/mesh = bar_air_hex3.msh/' -e "s/^current = .*/current = 250/" > "$WORK/hxbh.ofe"
set -- $(p2_rl hxbh.ofe) $(awk -v f=1e2 -v mode=nl -v I=250 -f "$SRC/bar_layer.awk")
compare "hexahedra order 3, nonlinear layer, I = 250 A : R == self-consistent closed form [ohm]" "$1" "$3" 1e-7
compare "hexahedra order 3, nonlinear layer, I = 250 A : L == self-consistent closed form [H]" "$2" "$4" 1e-7
# (i)

# ---- 高次の角柱の辺要素 (analysis = A、18 / 40 / 75 / 126 節点、eddy3d_pr.c の角柱) ----
#
# 層ごとの三角形の Nedelec (AFW の λ^α φ_σ、四面体の面と同じ) x ℓ_k(ζ) と、ζ 方向の部分辺の histopolation e_k(ζ) x 三角形の
# Lagrange。格子は gmsh_bar_prism.py が x-z の長方形を三角形で切って y に 1 層で押し出したもの (bar_prismy*、場が三角形の
# 面内で変わる。h = 0.25 mm、粗い方は h = 0.5 mm) と、x-y を切って z に押し出したもの (bar_prismz3、場が ζ 方向に変わる)。
#   (a) 100 Hz : 3 次は DC の場が空間に入るので 1e-7 (2 次は三角形の 2 次の Nedelec に z² x̂ が入らないので入らない)
#   (b) 100 kHz : 2 次は 1e-2、3 次は 1e-4 以内で 2 次より 30 倍よい (実測 +3.0e-3 / −2.4e-5、126 倍 / 56 倍)
#   (c) ζ 方向に押し出した格子 (ζ の部分辺と層の関数の ℓ_k' の項が効く) : 100 kHz の 3 次が 2e-4
#   (d) 要素ごとに局所の座標系を参照角柱の対称で振り直した格子 (gmsh が 1 次で付け替えてから次数を上げる) と剛体回転した格子で 8 桁一致。
#       (d') 電流の向きに押し出した格子 (ζ の部分辺に A_x と ∇φ が載る) とその振り直しでも 8 桁一致
#   (e) 空気層 (2 材料) : 3 次が 1e-4 以内で 2 次より 30 倍よい (実測 −2.7e-5 / +2.2e-5)
#   (f) 場の出力 (1 Hz、中心の B・J)、(g) B-H の層の閉形式、(h) 過渡解析と交流の発熱の恒等式、(i) ゲージ固定と直接解法
echo "[A prism order 2+] 3-D eddy current on prisms of order 2 and up (layered triangle Nedelec + zeta sub-edges)"
for m in bar_prismy2f bar_prismy3f bar_prismy3ft bar_air_prismy2f bar_air_prismy3f bar_prismz3 bar_prismy3 bar_air_prismy3 bar_prismx3 bar_prismx3t; do cp "$SRC/$m.msh" "$WORK/"; done
# (a) (b)
p2_case "prisms order 3, 100 Hz" bar_prismy3f.msh 1e2 1e-7
p2_case "prisms order 2, 100 kHz" bar_prismy2f.msh 1e5 1e-2
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); q2r=$1; q2l=$2
p2_case "prisms order 3, 100 kHz" bar_prismy3f.msh 1e5 1e-4
qr3=$P2R; ql3=$P2L
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); q3r=$1; q3l=$2
pr_ratio "prisms : order 3 beats order 2 at 100 kHz" "$q2r" "$q2l" "$q3r" "$q3l" 30
# (c)
p2_case "prisms order 3, extruded along the field gradient (zeta), 100 kHz" bar_prismz3.msh 1e5 2e-4
# (d)
p2_case "prisms order 3, local frames rotated per element, 100 kHz" bar_prismy3ft.msh 1e5 1e-4
res=$(awk -v a="$P2R" -v b="$qr3" -v c="$P2L" -v d="$ql3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  prisms order 3, local frames rotated per element : R, L == the original numbering : $res"
case "$res" in NG*) status=1 ;; esac
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_prismy3f.msh" > "$WORK/bar_prismy3f_rot.msh"
p2_case "prisms order 3, rigidly rotated mesh, 100 kHz" bar_prismy3f_rot.msh 1e5 1e-4
res=$(awk -v a="$P2R" -v b="$qr3" -v c="$P2L" -v d="$ql3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  prisms order 3, rigidly rotated mesh : R, L == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
# (d') 電流の向き (x) に押し出した格子 (bar_prismx3、電極は三角形の面)。y / z に押し出した格子では A に ζ 成分が無く ζ 方向の
#      部分辺の係数が全部 0 なので、**その向きの符号を全部 +1 にする誤りが等価** (実測、全検査が通った)。ここでは A_x と ∇φ が
#      ζ の部分辺に載るので、局所の座標系を振り直した格子 (bar_prismx3t、21 / 64 個の ζ が逆向き) との一致で見る
p2_case "prisms order 3, extruded along the current (x), 100 kHz" bar_prismx3.msh 1e5 1e-4
xr3=$P2R; xl3=$P2L
p2_case "prisms order 3, extruded along x, local frames rotated per element, 100 kHz" bar_prismx3t.msh 1e5 1e-4
res=$(awk -v a="$P2R" -v b="$xr3" -v c="$P2L" -v d="$xl3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  prisms order 3, extruded along x, local frames rotated per element : R, L == the original numbering : $res"
case "$res" in NG*) status=1 ;; esac
# (e)
for o in 2 3; do
	grep -v '^#' "$SRC/bar_air.ofe" | awk -v m="bar_air_prismy${o}f.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/pxa$o.ofe"
	set -- $(p2_rl "pxa$o.ofe")
	eval "qar$o=\$1; qal$o=\$2"
done
set -- $(pr_err "$qar2" "$qal2" 4.7930357804e-04 9.7419014024e-10) $(pr_err "$qar3" "$qal3" 4.7930357804e-04 9.7419014024e-10)
compare "prisms order 3, air layer (2 materials), 100 kHz : R [ohm]" "$qar3" 4.7930357804e-04 1e-4
compare "prisms order 3, air layer (2 materials), 100 kHz : L [H]" "$qal3" 9.7419014024e-10 1e-4
pr_ratio "prisms : air layer, order 3 beats order 2" "$1" "$2" "$3" "$4" 30
# (f) 1 Hz : 損失の恒等式は要素の中心の 1 点の |J|² で積分するので、100 Hz のわずかな表皮効果の不均一でこの粗い角柱では
#     −1.6e-6 になる (1 Hz では 1.9e-9。積分点の近似で、要素の誤りではない)
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_prismy3.msh"; next} /^frequency/{print "frequency = 1"; next} /^analysis = A/{print "fieldout = 1"} {print}' > "$WORK/px_fld.ofe"
(cd "$WORK" && "$OFE" -n 2 px_fld.ofe > /dev/null 2>&1) || { echo "  px_fld : the run failed -> NG" >&2; status=1; }
compare "prisms order 3, field output : volume of the cells [m^3]" "$(vtk vol J_A_re)" 5.0e-10 1e-9
compare "prisms order 3, field output : |J| max (sigma V / L) [A/m^2]" "$(vtk vmax J_A_re)" 2.9e10 1e-4
compare "prisms order 3, field output : |J| min [A/m^2]" "$(vtk vmin J_A_re)" 2.9e10 1e-4
compare "prisms order 3, field output : mean J_x (signed) [A/m^2]" "$(vtk mean0 J_A_re)" -2.9e10 1e-4
pf=$(awk -v r="$(vtk int2 J_A_re)" -v m="$(vtk int2 J_A_im)" 'BEGIN{ printf "%.10e", (r + m) / (2 * 5.8e7) }')
pt=$(awk '/port 1 : I =/{ printf "%.10e", 0.5 * $6 }' "$WORK/ofe.log")
compare "prisms order 3, field output : ohmic loss from the field == 1/2 Re(V I) [W]" "$pf" "$pt" 1e-7
# (g)
grep -v '^#' "$WORK/bar_air_bh.ofe" | sed -e 's/^mesh = .*/mesh = bar_air_prismy3.msh/' -e "s/^current = .*/current = 250/" > "$WORK/pxbh.ofe"
set -- $(p2_rl pxbh.ofe) $(awk -v f=1e2 -v mode=nl -v I=250 -f "$SRC/bar_layer.awk")
compare "prisms order 3, nonlinear layer, I = 250 A : R == self-consistent closed form [ohm]" "$1" "$3" 1e-7
compare "prisms order 3, nonlinear layer, I = 250 A : L == self-consistent closed form [H]" "$2" "$4" 1e-7
# (h) 過渡解析 (電圧の段差 : 仕事の恒等式と DC の極限) と交流の発熱 (1 Hz == DC の熱連成、損失の恒等式)
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_prismy3.msh"; next} /^frequency/{next} /^analysis/{print "transient = 2e-4 50"} {print}' > "$WORK/px_tr.ofe"
(cd "$WORK" && "$OFE" -n 2 px_tr.ofe > /dev/null 2>&1) || { echo "  px_tr : the run failed -> NG" >&2; status=1; }
res=$(awk '/^  energy : terminals/ { a = $5 + 0; b = $9 + 0; c = $12 + 0 }
	END { if (a == 0) { printf "NG (no energy line)"; exit }
	      d = (a - b - c) / a; if (d < 0) d = -d
	      printf "%s (%.1e)", (d < 1e-8) ? "OK" : "NG", d }' "$WORK/ofe.log")
echo "  prisms order 3, voltage step : terminal work = magnetic work + joule loss : $res"
case "$res" in NG*) status=1 ;; esac
compare "prisms order 3, voltage step held : I(t_end) == G_dc V [A]" "$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")" 7250 1e-9
sed 's/^mesh = .*/mesh = bar_prismy3.msh/' "$SRC/thermal_ac.ofe" > "$WORK/pxh.ofe"
awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} /^thermal/{print "thermal = 7.5"; next} {print}' "$WORK/pxh.ofe" > "$WORK/pxh_dc.ofe"
(cd "$WORK" && "$OFE" -n 2 pxh_dc.ofe > /dev/null 2>&1) || { echo "  pxh_dc : the run failed -> NG" >&2; status=1; }
rdcq=$(awk '/^  R = / { print $3; exit }' "$WORK/ofe.log"); tdcq=$(awk '/^  T_max = / { print $3; exit }' "$WORK/ofe.log")
awk '/^frequency/{print "frequency = 1"; next} /^thermal/{print "thermal = 10.606601717798213"; next} {print}' "$WORK/pxh.ofe" > "$WORK/pxh_lf.ofe"
(cd "$WORK" && "$OFE" -n 2 pxh_lf.ofe > /dev/null 2>&1) || { echo "  pxh_lf : the run failed -> NG" >&2; status=1; }
compare "prisms order 3 : AC heating at 1 Hz (7.5 sqrt 2 A peak) == DC thermal (7.5 A) : R [ohm]" "$(awk '/^  R = / { print $3; exit }' "$WORK/ofe.log")" "$rdcq" 1e-8
compare "prisms order 3 : AC heating at 1 Hz == DC thermal : T_max [degC]" "$(awk '/^  T_max = / { print $3; exit }' "$WORK/ofe.log")" "$tdcq" 1e-8
# (i) ゲージ固定 (gauge = 1) と直接解法 : 節点を三角形の格子点の種類 (頂点 / 辺の泡 / 面の泡) に分け、下から順に ζ の部分辺の木・
#     層の辺の木 (p 個を全部 0)・辺の泡の行 (GTe)・面の泡の行 (GTf) を 0 にする。gauge = 0 と一致し、LDLᵀ のピボットに零空間が
#     残らない (y に押し出した格子は層の辺・面の行を、x に押し出した格子は ζ の部分辺だけを使う)。時間領域のゲージは弾く
for c in "bar_air bar_air_prismy2f" "bar_air bar_air_prismy3" "bar_eddy bar_prismx3t"; do
	set -- $c
	[ -f "$WORK/$1.ofe" ] || cp "$SRC/$1.ofe" "$WORK/"
	for g in 0 1 2; do
		grep -v '^#' "$WORK/$1.ofe" | awk -v m="$2.msh" -v g="$g" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next}
			/^analysis/{ if (g > 0) print "gauge = 1"; if (g > 1) print "direct = 1" } {print}' > "$WORK/pxg_$2_$g.ofe"
	done
	set -- "$2" $(p2_rl "pxg_$2_0.ofe") $(p2_rl "pxg_$2_1.ofe")
	compare "prisms, $1 : gauge = 1 (zeta / layer trees + bubble rows, iterative) == gauge = 0 : R [ohm]" "$4" "$2" 1e-7
	compare "prisms, $1 : gauge = 1 (zeta / layer trees + bubble rows, iterative) == gauge = 0 : L [H]" "$5" "$3" 1e-7
	m=$1; r0=$2; l0=$3
	set -- $(p2_rl "pxg_${m}_2.ofe")
	pv_check "prisms, $m : gauge = 1 + direct = 1"
	compare "prisms, $m : gauge = 1 + direct = 1 == gauge = 0 : R [ohm]" "$1" "$r0" 1e-6
	compare "prisms, $m : gauge = 1 + direct = 1 == gauge = 0 : L [H]" "$2" "$l0" 1e-6
done

# ---- 高次の辺要素の種別の混在 (analysis = A / E、四面体・六面体・角柱が同じ次数 2〜5、eddy3d_pr.c の混在の分岐) ----
#
# 辺の自由度をすべて格子の隣り合う節点を結ぶ部分辺にそろえる (六面体の部分辺はそのまま、四面体・角柱の層の AFW の辺の関数は
# 部分辺の線積分が双対になるよう M_ij = ∫_{i/p}^{(i+1)/p} (1−s)^{a_j} s^{b_j} ds の逆で変換)。三角形の面の関数は頂点の全体番号の
# 昇順の組を鍵に隣と共有、四面体の内部の関数は要素ごと。格子は bar_eddy と同じ棒を gmsh_bar_mix.py で切ったもの (h = 0.25 mm) :
#   hp : z < t/2 を六面体、z > t/2 を角柱 (どちらも x-z を y に押し出す)。界面は四角形の面で、電流 (x) が界面の接線方向に流れる
#   pt : z < t/2 を角柱 (x-y の三角形を z に 2 層)、z > t/2 を四面体。界面は三角形の面
#   tri : 六面体・角柱・四面体の 3 種別 (x > L/2 の下を z に押し出した角柱、その上を四面体、x < L/2 を x に押し出した六面体と角柱)
#   (a) 100 Hz : DC の場は空間に入るので R・L が 1e-7
#   (b) 100 kHz : 2 次は 1e-2、3 次は 2e-4 以内で 2 次より 20 倍よい (実測 hp R +6.2e-3 -> −5.1e-5、L +3.1e-3 -> +9.2e-5 (33 倍)。
#       pt もほぼ同じ)。辺の変換 (PXC) を恒等にすると 100 Hz から崩れる
#   (c) 局所の座標系を擬似乱数で振り直した格子 (twist、1 次で付け替えてから次数を上げる) で R・L が 8 桁一致
#   (d) 空気層 (2 材料。hp は空気が角柱、pt は四面体で、導体と種別の組が違う。bar_air の閉形式) : 3 次が 2e-4 以内で 2 次より 20 倍
#   (e) ゲージ固定と直接解法 : 電極を根・awall (壁の三角形の面の泡も) を先にした union-find で部分辺の木、残った面の泡・四面体の
#       内部の泡の行 (GTf / GTi) を 0。gauge = 0 と一致し、LDLᵀ のピボットに零空間が残らない。電極の面が awall でない格子 (yawall) も
#   (f) 辺要素の自己検証 (E) : アフィンな要素で (Pra) (Prb) が厳密 (異方性の ν も)
#   (g) 過渡解析 (仕事の恒等式・DC の極限)、交流の発熱 (1 Hz == DC の熱連成)、場の出力 (3 種別の格子で体積・損失の恒等式。
#       六面体・角柱の中心の添字の変換 (pr_mix_center) はここでだけ効く)
#   (h) B-H の層 (周波数領域の実効磁気抵抗率法) : 自己無撞着な閉形式に 1e-7
#   (i) 時間領域のゲージ固定・E の非線形材料は弾く
echo "[A mixed order 2+] 3-D eddy current on high-order meshes that mix tetrahedra, hexahedra and prisms (sub-edge Nedelec)"
for m in bar_mix_hp2 bar_mix_hp3 bar_mix_hp3t bar_mix_pt2 bar_mix_pt3 bar_mix_pt3t bar_mix_tri1 bar_mix_tri2 bar_mix_tri3 bar_mix_tri3t bar_air_mix_hp2 bar_air_mix_hp3 bar_air_mix_pt2 bar_air_mix_pt3 \
	bar_air_yw_mix_hp3 bar_air_yw_mix_pt3; do cp "$SRC/$m.msh" "$WORK/"; done
[ -f "$WORK/bar_air.ofe" ] || cp "$SRC/bar_air.ofe" "$WORK/"
for k in hp pt; do
	# (a) (b)
	p2_case "mixed $k order 3, 100 Hz" bar_mix_${k}3.msh 1e2 1e-7
	p2_case "mixed $k order 2, 100 kHz" bar_mix_${k}2.msh 1e5 1e-2
	set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); m2r=$1; m2l=$2
	p2_case "mixed $k order 3, 100 kHz" bar_mix_${k}3.msh 1e5 2e-4
	mr3=$P2R; ml3=$P2L
	set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble")
	pr_ratio "mixed $k : order 3 beats order 2 at 100 kHz" "$m2r" "$m2l" "$1" "$2" 20
	# (c)
	p2_case "mixed $k order 3, local frames rotated per element, 100 kHz" bar_mix_${k}3t.msh 1e5 2e-4
	res=$(awk -v a="$P2R" -v b="$mr3" -v c="$P2L" -v d="$ml3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
		printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
	echo "  mixed $k order 3, local frames rotated per element : R, L == the original numbering : $res"
	case "$res" in NG*) status=1 ;; esac
	# (d)
	for o in 2 3; do
		grep -v '^#' "$WORK/bar_air.ofe" | awk -v m="bar_air_mix_$k$o.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next} {print}' > "$WORK/mxa$o.ofe"
		set -- $(p2_rl "mxa$o.ofe")
		eval "mar$o=\$1; mal$o=\$2"
	done
	compare "mixed $k order 3, air layer (2 materials), 100 kHz : R [ohm]" "$mar3" 4.7930357804e-04 2e-4
	compare "mixed $k order 3, air layer (2 materials), 100 kHz : L [H]" "$mal3" 9.7419014024e-10 2e-4
	set -- $(pr_err "$mar2" "$mal2" 4.7930357804e-04 9.7419014024e-10) $(pr_err "$mar3" "$mal3" 4.7930357804e-04 9.7419014024e-10)
	pr_ratio "mixed $k : air layer, order 3 beats order 2" "$1" "$2" "$3" "$4" 20
done
# (a') 3 種別 (tri : 六面体・角柱・四面体、六面体と四面体は角柱を挟む) : (a) (b) (c) と同じ。種別ごとの添字の変換 (e − NTet − NHex) は
#      2 種別の格子ではどちらかのずらしが 0 で等価になるので、この格子でだけ効く。DC (analysis R) は 1 次〜3 次で閉形式に厳密
p2_case "mixed tri order 3, 100 Hz" bar_mix_tri3.msh 1e2 1e-7
p2_case "mixed tri order 2, 100 kHz" bar_mix_tri2.msh 1e5 1e-2
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble"); m2r=$1; m2l=$2
p2_case "mixed tri order 3, 100 kHz" bar_mix_tri3.msh 1e5 2e-4
mr3=$P2R; ml3=$P2L
set -- $(pr_err "$P2R" "$P2L" "$hbre" "$hble")
pr_ratio "mixed tri : order 3 beats order 2 at 100 kHz" "$m2r" "$m2l" "$1" "$2" 20
p2_case "mixed tri order 3, local frames rotated per element, 100 kHz" bar_mix_tri3t.msh 1e5 2e-4
res=$(awk -v a="$P2R" -v b="$mr3" -v c="$P2L" -v d="$ml3" 'BEGIN { x = a / b - 1; y = c / d - 1; if (x < 0) x = -x; if (y < 0) y = -y
	printf "%s (%.1e, %.1e)", ((x < 1e-8) && (y < 1e-8)) ? "OK" : "NG", x, y }')
echo "  mixed tri order 3, local frames rotated per element : R, L == the original numbering : $res"
case "$res" in NG*) status=1 ;; esac
for o in 1 3; do
	grep -v '^#' "$WORK/bar_eddy.ofe" | awk -v m="bar_mix_tri$o.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/mxr$o.ofe"
	(cd "$WORK" && "$OFE" -n 2 "mxr$o.ofe" > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  mxr$o : the run failed -> NG" >&2; status=1; }
	compare "mixed tri order $o (hexahedra + prisms + tetrahedra), analysis R : R == L / (sigma W t) [ohm]" "$(awk -F, '$1 == "R" { f = 1; next } f && $1 == "1" { print $2; exit }' "$WORK/rlc.csv")" 1.3793103448e-04 1e-8
done
# (e) ゲージ固定と直接解法 (反復解法の gauge = 1 も 1 つ)
for c in "bar_eddy bar_mix_pt3 1" "bar_eddy bar_mix_tri3 0" "bar_air bar_air_mix_hp3 0" "bar_air bar_air_mix_pt2 0" "bar_air bar_air_yw_mix_hp3 0" "bar_air bar_air_yw_mix_pt3 0"; do
	set -- $c
	[ -f "$WORK/$1.ofe" ] || cp "$SRC/$1.ofe" "$WORK/"
	for g in 0 1 2; do
		grep -v '^#' "$WORK/$1.ofe" | awk -v m="$2.msh" -v g="$g" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequency = 1e5"; next}
			/^analysis/{ if (g > 0) print "gauge = 1"; if (g > 1) print "direct = 1" } {print}' > "$WORK/mxg_$2_$g.ofe"
	done
	m=$2; it=$3
	set -- $(p2_rl "mxg_${m}_0.ofe"); r0=$1; l0=$2
	if [ "$it" = 1 ]; then
		set -- $(p2_rl "mxg_${m}_1.ofe")
		compare "mixed, $m : gauge = 1 (sub-edge tree + bubble rows, iterative) == gauge = 0 : R [ohm]" "$1" "$r0" 1e-7
		compare "mixed, $m : gauge = 1 (sub-edge tree + bubble rows, iterative) == gauge = 0 : L [H]" "$2" "$l0" 1e-7
	fi
	set -- $(p2_rl "mxg_${m}_2.ofe")
	pv_check "mixed, $m : gauge = 1 + direct = 1"
	compare "mixed, $m : gauge = 1 + direct = 1 == gauge = 0 : R [ohm]" "$1" "$r0" 1e-6
	compare "mixed, $m : gauge = 1 + direct = 1 == gauge = 0 : L [H]" "$2" "$l0" 1e-6
done
# (f) 辺要素の自己検証 (E)
for c in "edge_test bar_mix_hp3 3" "edge_test_aniso bar_mix_hp3 3" "edge_test bar_mix_pt3 3" "edge_test_aniso bar_mix_pt3 3" "edge_test bar_mix_pt2 2" "edge_test bar_mix_tri3 3"; do
	set -- $c
	[ -f "$WORK/$1.ofe" ] || cp "$SRC/$1.ofe" "$WORK/"
	sed "s/^mesh = .*/mesh = $2.msh/" "$WORK/$1.ofe" > "$WORK/mxe_$1_$2.ofe"
	(cd "$WORK" && "$OFE" -n 2 "mxe_$1_$2.ofe" > /dev/null 2>&1) || true
	np=$(grep -c "^  (Pr[ab]) .* passed$" "$WORK/ofe.log" || true)
	if [ "$np" = 2 ] && grep -q "order-$3 edge self test : passed" "$WORK/ofe.log"; then
		echo "  mixed, order-$3 edge self test ($1 on $2) : (Pra) degree r-1, (Prb) + r x q : passed -> OK"
	else
		echo "  mixed, order-$3 edge self test ($1 on $2) : $np of 2 identities passed -> NG" >&2; status=1
		grep "(Pr\|\*\*\*" "$WORK/ofe.log" | cut -c1-160 >&2
	fi
done
# 1 次の 3 種別 (Whitney の辺要素の混在の経路) : 恒等式 (a)〜(g) と、(g) が種別をまたぐ面を本当に見たこと
sed "s/^mesh = .*/mesh = bar_mix_tri1.msh/" "$WORK/edge_test.ofe" > "$WORK/mxe1.ofe"
(cd "$WORK" && "$OFE" -n 2 mxe1.ofe > /dev/null 2>&1) || true
res=$(awk '/edge element self test passed/ { ok = 1 } /tangential continuity/ { for (i = 1; i <= NF; i++) if ($i == "between") n = substr($(i - 1), 2) + 0 }
	END { printf "%s (%d faces between different kinds)", (ok && (n > 0)) ? "OK" : "NG", n }' "$WORK/ofe.log")
echo "  mixed tri order 1 (Whitney), edge self test (a)-(g) : $res"
case "$res" in NG*) status=1 ;; esac
# (g) 過渡解析・交流の発熱・場の出力
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_mix_pt3.msh"; next} /^frequency/{next} /^analysis/{print "transient = 2e-4 50"} {print}' > "$WORK/mx_tr.ofe"
(cd "$WORK" && "$OFE" -n 2 mx_tr.ofe > /dev/null 2>&1) || { echo "  mx_tr : the run failed -> NG" >&2; status=1; }
res=$(awk '/^  energy : terminals/ { a = $5 + 0; b = $9 + 0; c = $12 + 0 }
	END { if (a == 0) { printf "NG (no energy line)"; exit }
	      d = (a - b - c) / a; if (d < 0) d = -d
	      printf "%s (%.1e)", (d < 1e-8) ? "OK" : "NG", d }' "$WORK/ofe.log")
echo "  mixed pt order 3, voltage step : terminal work = magnetic work + joule loss : $res"
case "$res" in NG*) status=1 ;; esac
compare "mixed pt order 3, voltage step held : I(t_end) == G_dc V [A]" "$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")" 7250 1e-9
sed 's/^mesh = .*/mesh = bar_mix_hp3.msh/' "$SRC/thermal_ac.ofe" > "$WORK/mxh.ofe"
awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} /^thermal/{print "thermal = 7.5"; next} {print}' "$WORK/mxh.ofe" > "$WORK/mxh_dc.ofe"
(cd "$WORK" && "$OFE" -n 2 mxh_dc.ofe > /dev/null 2>&1) || { echo "  mxh_dc : the run failed -> NG" >&2; status=1; }
rdcm=$(awk '/^  R = / { print $3; exit }' "$WORK/ofe.log"); tdcm=$(awk '/^  T_max = / { print $3; exit }' "$WORK/ofe.log")
awk '/^frequency/{print "frequency = 1"; next} /^thermal/{print "thermal = 10.606601717798213"; next} {print}' "$WORK/mxh.ofe" > "$WORK/mxh_lf.ofe"
(cd "$WORK" && "$OFE" -n 2 mxh_lf.ofe > /dev/null 2>&1) || { echo "  mxh_lf : the run failed -> NG" >&2; status=1; }
compare "mixed hp order 3 : AC heating at 1 Hz (7.5 sqrt 2 A peak) == DC thermal (7.5 A) : R [ohm]" "$(awk '/^  R = / { print $3; exit }' "$WORK/ofe.log")" "$rdcm" 1e-8
compare "mixed hp order 3 : AC heating at 1 Hz == DC thermal : T_max [degC]" "$(awk '/^  T_max = / { print $3; exit }' "$WORK/ofe.log")" "$tdcm" 1e-8
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_mix_tri3.msh"; next} /^frequency/{print "frequency = 1"; next} /^analysis = A/{print "fieldout = 1"} {print}' > "$WORK/mx_fld.ofe"
(cd "$WORK" && "$OFE" -n 2 mx_fld.ofe > /dev/null 2>&1) || { echo "  mx_fld : the run failed -> NG" >&2; status=1; }
compare "mixed tri order 3, field output : volume of the cells [m^3]" "$(vtk vol J_A_re)" 5.0e-10 1e-9
compare "mixed tri order 3, field output : mean J_x (signed) [A/m^2]" "$(vtk mean0 J_A_re)" -2.9e10 1e-4
pf=$(awk -v r="$(vtk int2 J_A_re)" -v m="$(vtk int2 J_A_im)" 'BEGIN{ printf "%.10e", (r + m) / (2 * 5.8e7) }')
pt=$(awk '/port 1 : I =/{ printf "%.10e", 0.5 * $6 }' "$WORK/ofe.log")
compare "mixed tri order 3, field output : ohmic loss from the field == 1/2 Re(V I) [W]" "$pf" "$pt" 1e-7
# (h)
[ -f "$WORK/bar_air_bh.ofe" ] || cp "$SRC/bar_air_bh.ofe" "$WORK/"
grep -v '^#' "$WORK/bar_air_bh.ofe" | sed -e 's/^mesh = .*/mesh = bar_air_mix_pt3.msh/' -e "s/^current = .*/current = 250/" > "$WORK/mxbh.ofe"
set -- $(p2_rl mxbh.ofe) $(awk -v f=1e2 -v mode=nl -v I=250 -f "$SRC/bar_layer.awk")
compare "mixed pt order 3, nonlinear layer, I = 250 A : R == self-consistent closed form [ohm]" "$1" "$3" 1e-7
compare "mixed pt order 3, nonlinear layer, I = 250 A : L == self-consistent closed form [H]" "$2" "$4" 1e-7
# (i)
awk '/^analysis/{print "bh = 2 100 0.5"} {print}' "$WORK/edge_test.ofe" | sed 's/^mesh = .*/mesh = bar_mix_pt3.msh/' > "$WORK/mxx_ebh.ofe"
th_reject "mixed order 3, edge self test (E) with a bh material" mxx_ebh.ofe "on a mixed high-order mesh supports linear materials only"
# 角柱があれば六面体と四面体の同居を許すが、直接接する面 (四角形を三角形 2 枚が覆う) は位相の検査 (elem_face_check) で弾く
cat > "$WORK/badj_prism.msh" << 'MSH'
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
15
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
5 0 0 1
6 1 0 1
7 1 1 1
8 0 1 1
9 0.5 0.5 2
10 3 0 0
11 4 0 0
12 3 1 0
13 3 0 1
14 4 0 1
15 3 1 1
$EndNodes
$Elements
6
1 3 2 10 10 1 2 3 4
2 5 2 1 1 1 2 3 4 5 6 7 8
3 4 2 1 1 5 6 7 9
4 4 2 1 1 5 7 8 9
5 6 2 1 1 10 11 12 13 14 15
6 2 2 11 11 13 14 15
$EndElements
MSH
grep -v '^#' "$WORK/bar_eddy.ofe" | awk '/^mesh/{print "mesh = badj_prism.msh"; next} /^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/badjp.ofe"
th_reject "hexahedra and tetrahedra sharing a face with prisms present" badjp.ofe "covered by triangular"

# ---- 3 次元渦電流の過渡解析 (analysis = A + transient、後退 Euler、電圧駆動) ----
#
# χ = Δt φ を未知数にすると係数行列が実対称・半正定値になる (eddy3d.c の solve_eddy3d_transient)。
#   (a) 電圧の段差を十分長く保つと I -> V / R_dc。DC の極限の節点の式は analysis R の導電行列
#       そのもの (Whitney の恒等式) なので、R の G に反復の打ち切りの範囲で一致する
#   (b) 刻みの仕事の恒等式 : Σ V I Δt = 磁気の仕事 Σ (ΔA)ᵀ S A^{n+1} + Joule 損 Σ zᵀ M z (厳密)
#   (c) 正弦波の定常 : 最後の周期の I の sin / cos 成分が周波数領域 (analysis A) の Y = G + jB に
#       後退 Euler の 1 次で近づく (1 周期 32 -> 64 点で誤差の比 1.9〜2.0)。Richardson 補外
#       2 I_64 - I_32 は |Y| の 1e-3 以内 (実測 9.5e-4)
echo "[A transient] 3-D eddy current in the time domain (backward Euler, voltage drive)"
cp "$SRC/bar_eddy.ofe" "$SRC/bar_tet.msh" "$WORK/"
a3_energy() {	# a3_energy <ラベル>
	res=$(awk '/^  energy : terminals/ { a = $5 + 0; b = $9 + 0; c = $12 + 0 }
		END { if (a == 0) { printf "NG (no energy line)"; exit }
		      d = (a - b - c) / a; if (d < 0) d = -d
		      printf "%s (terminals %.6e, magnetic %.6e, joule %.6e, %.1e)", (d < 1e-8) ? "OK" : "NG", a, b, c, d }' "$WORK/ofe.log")
	echo "  $1 : terminal work = magnetic work + joule loss : $res"
	case "$res" in NG*) status=1 ;; esac
}
# (a) (b)
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 100"} {print}' > "$WORK/a3t_step.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t_step.ofe > /dev/null 2>&1) || { echo "  a3t_step : the run failed -> NG" >&2; status=1; }
a3_energy "voltage step"
ilast=$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^awall/{next} /^analysis/{print "analysis = R"; next} {print}' > "$WORK/a3t_r.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t_r.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || { echo "  a3t_r : the run failed -> NG" >&2; status=1; }
gdc=$(awk -F, '$1 == "G" { f = 1; next } f && $1 == "1" { print $2; exit }' "$WORK/rlc.csv")
compare "voltage step held : I(t_end) == G_dc V (analysis R on the same mesh) [A]" "$ilast" "$gdc" 1e-9
# (c) 10 kHz の正弦波、4 周期
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{print "frequency = 1e4"; print "fieldout = 1"; next} {print}' > "$WORK/a3t_fd.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t_fd.ofe > /dev/null 2>&1) || { echo "  a3t_fd : the run failed -> NG" >&2; status=1; }
a3_vec() { awk -v nm="$2" '$1 == "VECTORS" { f = ($2 == nm); next } f && /^[A-Z]/ { f = 0 } f && (NF == 3) { print }' "$1"; }	# a3_vec <vtk> <名前>
a3_vec "$WORK/ofe_field.vtk" J_A_im > "$WORK/a3t_jim.txt"
set -- $(awk '/port 1 : I =/ { print $6, $7; exit }' "$WORK/ofe.log")
yre=$1; yim=$2
for N in 32 64; do
	awk -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4; T = 1 / f; s = "waveform ="
		for (k = 0; k <= 4 * N; k++) { t = k * T / N; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * f * t)) } print s }' > "$WORK/a3t_wf.txt"
	grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v wf="$WORK/a3t_wf.txt" -v ns=$((4 * N)) '/^frequency/{next}
		/^analysis/{ while ((getline l < wf) > 0) print l; print "transient = 4e-4 " ns; print "fieldout = 1" } {print}' > "$WORK/a3t_sin.ofe"
	(cd "$WORK" && "$OFE" -n 2 a3t_sin.ofe > /dev/null 2>&1) || { echo "  a3t_sin ($N) : the run failed -> NG" >&2; status=1; }
	a3_vec "$WORK/ofe_field.vtk" J_A > "$WORK/a3t_j$N.txt"
	[ "$N" = 64 ] && a3_energy "sine, 64 steps per period"
	set -- $(awk -F, -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4 } NR > 1 { k = NR - 1
		if (k > 3 * N) { a += $3 * sin(2 * pi * f * $1); b += $3 * cos(2 * pi * f * $1) } } END { printf "%.12e %.12e", 2 * a / N, 2 * b / N }' "$WORK/ofe_transient.csv")
	eval "ar$N=\$1; ai$N=\$2"
done
res=$(awk -v gr="$yre" -v gi="$yim" -v a1="$ar32" -v b1="$ai32" -v a2="$ar64" -v b2="$ai64" 'BEGIN {
	y = sqrt(gr * gr + gi * gi)
	e1 = sqrt((a1 - gr) ^ 2 + (b1 - gi) ^ 2) / y; e2 = sqrt((a2 - gr) ^ 2 + (b2 - gi) ^ 2) / y
	ra = 2 * a2 - a1; rb = 2 * b2 - b1; er = sqrt((ra - gr) ^ 2 + (rb - gi) ^ 2) / y
	q = (e2 > 0) ? e1 / e2 : 0; ok = (q >= 1.7) && (q <= 2.3) && (er <= 2e-3)
	printf "%s (32 steps %.2e, 64 steps %.2e, ratio %.2f; Richardson %.2e)", ok ? "OK" : "NG", e1, e2, q, er }')
echo "  sine at 10 kHz : steady state -> frequency-domain Y (backward Euler, first order) : $res"
case "$res" in NG*) status=1 ;; esac
# (c') 場の出力 (fieldout = 1) : 過渡解析は終了時刻の B = ∇×A^{n+1} と J = -σ(ΔA + ∇χ)/Δt (後退 Euler の刻みの電流密度) を書く。
#      sin の駆動の 4 周期目の終わり (sin = 0, cos = 1) の J は周波数領域の Im J (J_A_im) に 1 次で近づく (32 -> 64 点で比 1.7〜2.3、
#      Richardson 2e-3 は電流の検査と同じ根拠、実測 7.7e-2 -> 3.9e-2、比 2.00、Richardson 1.6e-4)。ΔA の項 (符号・1/Δt) は
#      DC の極限では 0 なのでここでだけ落ちる
if [ -s "$WORK/a3t_j32.txt" ] && [ -s "$WORK/a3t_j64.txt" ] && [ -s "$WORK/a3t_jim.txt" ]; then
	res=$(paste "$WORK/a3t_j32.txt" "$WORK/a3t_j64.txt" "$WORK/a3t_jim.txt" | awk '{ for (c = 1; c <= 3; c++) { r = $(c + 6); a = $c - r; b = $(c + 3) - r; q = 2 * $(c + 3) - $c - r
			if (a < 0) a = -a; if (b < 0) b = -b; if (q < 0) q = -q; if (a > m1) m1 = a; if (b > m2) m2 = b; if (q > mq) mq = q; x = (r < 0) ? -r : r; if (x > mx) mx = x } n++ }
		END { if ((n == 0) || (mx <= 0) || (m2 <= 0)) { print "NG (no field)"; exit } e1 = m1 / mx; e2 = m2 / mx; er = mq / mx; q = e1 / e2
		      printf "%s (%d cells, 32 steps %.2e, 64 steps %.2e, ratio %.2f; Richardson %.2e)", ((q >= 1.7) && (q <= 2.3) && (er <= 2e-3)) ? "OK" : "NG", n, e1, e2, q, er }')
else
	res="NG (no field output)"
fi
echo "  sine at 10 kHz : field J(t = 4T) -> frequency-domain Im J (first order) : $res"
case "$res" in NG*) status=1 ;; esac
#      2 次の四面体 (粗い棒、eddy3d_p2.c) と 3 次の六面体 (eddy3d_pr.c) でも同じ (高次の経路は ω を -1/Δt に置き換えて周波数領域の
#      場の関数を呼ぶので、ω を戻し忘れる・置き換え忘れる誤りは DC の極限では見えずここでだけ落ちる)
cp "$SRC/bar_tet2c.msh" "$SRC/bar_hex3.msh" "$WORK/"
for m in bar_tet2c bar_hex3; do
	grep -v '^#' "$SRC/bar_eddy.ofe" | sed "s/^mesh = .*/mesh = $m.msh/" | awk '/^frequency/{print "frequency = 1e4"; print "fieldout = 1"; next} {print}' > "$WORK/a3s_fd.ofe"
	(cd "$WORK" && "$OFE" -n 2 a3s_fd.ofe > /dev/null 2>&1) || { echo "  a3s_fd ($m) : the run failed -> NG" >&2; status=1; }
	a3_vec "$WORK/ofe_field.vtk" J_A_im > "$WORK/a3s_jim.txt"
	for N in 32 64; do
		awk -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4; T = 1 / f; s = "waveform ="
			for (k = 0; k <= 4 * N; k++) { t = k * T / N; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * f * t)) } print s }' > "$WORK/a3t_wf.txt"
		grep -v '^#' "$SRC/bar_eddy.ofe" | sed "s/^mesh = .*/mesh = $m.msh/" | awk -v wf="$WORK/a3t_wf.txt" -v ns=$((4 * N)) '/^frequency/{next}
			/^analysis/{ while ((getline l < wf) > 0) print l; print "transient = 4e-4 " ns; print "fieldout = 1" } {print}' > "$WORK/a3s_sin.ofe"
		(cd "$WORK" && "$OFE" -n 2 a3s_sin.ofe > /dev/null 2>&1) || { echo "  a3s_sin ($m, $N) : the run failed -> NG" >&2; status=1; }
		a3_vec "$WORK/ofe_field.vtk" J_A > "$WORK/a3s_j$N.txt"
	done
	res=$(paste "$WORK/a3s_j32.txt" "$WORK/a3s_j64.txt" "$WORK/a3s_jim.txt" | awk 'NF == 9 { for (c = 1; c <= 3; c++) { r = $(c + 6); a = $c - r; b = $(c + 3) - r; q = 2 * $(c + 3) - $c - r
			if (a < 0) a = -a; if (b < 0) b = -b; if (q < 0) q = -q; if (a > m1) m1 = a; if (b > m2) m2 = b; if (q > mq) mq = q; x = (r < 0) ? -r : r; if (x > mx) mx = x } n++ }
		END { if ((n == 0) || (mx <= 0) || (m2 <= 0)) { print "NG (no field)"; exit } e1 = m1 / mx; e2 = m2 / mx; er = mq / mx; q = e1 / e2
		      printf "%s (%d cells, 32 steps %.2e, 64 steps %.2e, ratio %.2f; Richardson %.2e)", ((q >= 1.7) && (q <= 2.3) && (er <= 2e-3)) ? "OK" : "NG", n, e1, e2, q, er }')
	echo "  $m : sine at 10 kHz, field J(t = 4T) -> frequency-domain Im J (first order) : $res"
	case "$res" in NG*) status=1 ;; esac
done
#      DC の極限 : 段差を保った終了時刻の B / J が周波数領域の 1 Hz の B_A_re / J_A_re に 1e-7 (電流の DC の検査が 1e-9。1 次の四面体、
#      2 次の四面体 (粗い棒)、3 次の六面体 = eddy3d.c / eddy3d_p2.c / eddy3d_pr.c の 3 つの経路。実測 2.8e-9 以下)
cp "$SRC/bar_tet2c.msh" "$SRC/bar_hex3.msh" "$WORK/"
for m in bar_tet bar_tet2c bar_hex3; do
	grep -v '^#' "$SRC/bar_eddy.ofe" | sed "s/^mesh = .*/mesh = $m.msh/" > "$WORK/a3f_base.ofe"
	awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 100"; print "fieldout = 1"} {print}' "$WORK/a3f_base.ofe" > "$WORK/a3f_t.ofe"
	awk '/^frequency/{print "frequency = 1"; print "fieldout = 1"; next} {print}' "$WORK/a3f_base.ofe" > "$WORK/a3f_f.ofe"
	(cd "$WORK" && "$OFE" -n 2 a3f_t.ofe > /dev/null 2>&1 && cp ofe_field.vtk a3f_t.vtk) || { echo "  a3f_t ($m) : the run failed -> NG" >&2; status=1; }
	(cd "$WORK" && "$OFE" -n 2 a3f_f.ofe > /dev/null 2>&1 && cp ofe_field.vtk a3f_f.vtk) || { echo "  a3f_f ($m) : the run failed -> NG" >&2; status=1; }
	for p in B_A:B_A_re J_A:J_A_re; do
		a3_vec "$WORK/a3f_t.vtk" "${p%%:*}" > "$WORK/a3f_a.txt"; a3_vec "$WORK/a3f_f.vtk" "${p#*:}" > "$WORK/a3f_b.txt"
		res=$(paste "$WORK/a3f_a.txt" "$WORK/a3f_b.txt" | awk 'NF == 6 { for (c = 1; c <= 3; c++) { d = $c - $(c + 3); if (d < 0) d = -d; if (d > m) m = d; x = $(c + 3); if (x < 0) x = -x; if (x > mx) mx = x } n++ }
			END { if ((n == 0) || (mx <= 0)) { print "NG (no field)"; exit } printf "%s (%d cells, %.1e)", (m / mx <= 1e-7) ? "OK" : "NG", n, m / mx }')
		echo "  $m : voltage step held, field ${p%%:*} == 1 Hz ${p#*:} : $res"
		case "$res" in NG*) status=1 ;; esac
	done
done
# (d) 弾くべき入力
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 10 0.4"} {print}' > "$WORK/a3tx_cn.ofe"
th_reject "A + transient with theta < 0.5 (conditionally stable)" a3tx_cn.ofe "invalid transient data"
# (e) 10 節点四面体 (bar_tet2.msh) : 2 次の Nedelec の過渡解析 (eddy3d_p2.c の solve_eddy3d_p2_transient)。
#     同じ 3 つの検査 : 段差を保つと I = G_dc V (G = 7250 S、1e-9)、仕事の恒等式、10 kHz の正弦波の
#     2 周期目が 2 次の周波数領域の Y に 1 次で近づく (1 周期 16 -> 32 点で比 1.7〜2.3、Richardson 1e-2 以内、
#     実測 6.3e-2 -> 3.3e-2、比 1.93、Richardson 3.5e-3。CI の時間のため 1 次より刻みを粗く周期を短くした)
cp "$SRC/bar_tet2.msh" "$WORK/"
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_tet2.msh"; next} {print}' > "$WORK/a3t2_base.ofe"
awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 50"} {print}' "$WORK/a3t2_base.ofe" > "$WORK/a3t2_step.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t2_step.ofe > /dev/null 2>&1) || { echo "  a3t2_step : the run failed -> NG" >&2; status=1; }
a3_energy "order 2, voltage step"
compare "order 2, voltage step held : I(t_end) == G_dc V [A]" "$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")" 7250 1e-9
awk '/^frequency/{print "frequency = 1e4"; next} {print}' "$WORK/a3t2_base.ofe" > "$WORK/a3t2_fd.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t2_fd.ofe > /dev/null 2>&1) || { echo "  a3t2_fd : the run failed -> NG" >&2; status=1; }
set -- $(awk '/port 1 : I =/ { print $6, $7; exit }' "$WORK/ofe.log")
yre=$1; yim=$2
for N in 16 32; do
	awk -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4; T = 1 / f; s = "waveform ="
		for (k = 0; k <= 2 * N; k++) { t = k * T / N; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * f * t)) } print s }' > "$WORK/a3t2_wf.txt"
	awk -v wf="$WORK/a3t2_wf.txt" -v ns=$((2 * N)) '/^frequency/{next}
		/^analysis/{ while ((getline l < wf) > 0) print l; print "transient = 2e-4 " ns } {print}' "$WORK/a3t2_base.ofe" > "$WORK/a3t2_sin.ofe"
	(cd "$WORK" && "$OFE" -n 2 a3t2_sin.ofe > /dev/null 2>&1) || { echo "  a3t2_sin ($N) : the run failed -> NG" >&2; status=1; }
	[ "$N" = 32 ] && a3_energy "order 2, sine, 32 steps per period"
	set -- $(awk -F, -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4 } NR > 1 { k = NR - 1
		if (k > N) { a += $3 * sin(2 * pi * f * $1); b += $3 * cos(2 * pi * f * $1) } } END { printf "%.12e %.12e", 2 * a / N, 2 * b / N }' "$WORK/ofe_transient.csv")
	eval "br$N=\$1; bi$N=\$2"
done
res=$(awk -v gr="$yre" -v gi="$yim" -v a1="$br16" -v b1="$bi16" -v a2="$br32" -v b2="$bi32" 'BEGIN {
	y = sqrt(gr * gr + gi * gi)
	e1 = sqrt((a1 - gr) ^ 2 + (b1 - gi) ^ 2) / y; e2 = sqrt((a2 - gr) ^ 2 + (b2 - gi) ^ 2) / y
	ra = 2 * a2 - a1; rb = 2 * b2 - b1; er = sqrt((ra - gr) ^ 2 + (rb - gi) ^ 2) / y
	q = (e2 > 0) ? e1 / e2 : 0; ok = "NG"; if ((q >= 1.7) && (q <= 2.3) && (er <= 1e-2)) ok = "OK"
	printf "%s (16 steps %.2e, 32 steps %.2e, ratio %.2f; Richardson %.2e)", ok, e1, e2, q, er }')
echo "  order 2, sine at 10 kHz : steady state -> frequency-domain Y (backward Euler, first order) : $res"
case "$res" in NG*) status=1 ;; esac
# (f) 3 次の四面体 (bar_ho3.msh) : 次数 r の Nedelec の過渡解析 (eddy3d_pr.c の solve_eddy3d_pr_transient)。
#     (e) と同じ 3 つの検査。電極の**全節点**を χ = Δt V にして端子電流もその行から取る (頂点だけだと
#     DC の極限が崩れる)。10 kHz の正弦波は空間の誤差が時間の誤差よりずっと小さいので 2 次と同じ数字になる
#     (実測 6.3e-2 -> 3.3e-2、比 1.93、Richardson 3.5e-3)。一時的に 2 次の格子をこの経路に通すと
#     eddy3d_p2.c の I(t) と ofe_transient.csv の桁 (1.5e-10) で一致した (同じ空間)。変異: 右辺を引き忘れる・
#     M の T/Δt や φ の行の結合を落とす・χ = V (Δt を掛け忘れ) は DC の極限で、電圧を刻みの始めで取る誤りは
#     正弦波でだけ落ちる (2 次・1 次と同じ)
cp "$SRC/bar_ho3.msh" "$WORK/"
awk '/^mesh/{print "mesh = bar_ho3.msh"; next} {print}' "$WORK/a3t2_base.ofe" > "$WORK/a3t3_base.ofe"
awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 50"} {print}' "$WORK/a3t3_base.ofe" > "$WORK/a3t3_step.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t3_step.ofe > /dev/null 2>&1) || { echo "  a3t3_step : the run failed -> NG" >&2; status=1; }
a3_energy "order 3, voltage step"
compare "order 3, voltage step held : I(t_end) == G_dc V [A]" "$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")" 7250 1e-9
awk '/^frequency/{print "frequency = 1e4"; next} {print}' "$WORK/a3t3_base.ofe" > "$WORK/a3t3_fd.ofe"
(cd "$WORK" && "$OFE" -n 2 a3t3_fd.ofe > /dev/null 2>&1) || { echo "  a3t3_fd : the run failed -> NG" >&2; status=1; }
set -- $(awk '/port 1 : I =/ { print $6, $7; exit }' "$WORK/ofe.log")
yre=$1; yim=$2
for N in 16 32; do
	awk -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4; T = 1 / f; s = "waveform ="
		for (k = 0; k <= 2 * N; k++) { t = k * T / N; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * f * t)) } print s }' > "$WORK/a3t3_wf.txt"
	awk -v wf="$WORK/a3t3_wf.txt" -v ns=$((2 * N)) '/^frequency/{next}
		/^analysis/{ while ((getline l < wf) > 0) print l; print "transient = 2e-4 " ns } {print}' "$WORK/a3t3_base.ofe" > "$WORK/a3t3_sin.ofe"
	(cd "$WORK" && "$OFE" -n 2 a3t3_sin.ofe > /dev/null 2>&1) || { echo "  a3t3_sin ($N) : the run failed -> NG" >&2; status=1; }
	[ "$N" = 32 ] && a3_energy "order 3, sine, 32 steps per period"
	set -- $(awk -F, -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4 } NR > 1 { k = NR - 1
		if (k > N) { a += $3 * sin(2 * pi * f * $1); b += $3 * cos(2 * pi * f * $1) } } END { printf "%.12e %.12e", 2 * a / N, 2 * b / N }' "$WORK/ofe_transient.csv")
	eval "cr$N=\$1; ci$N=\$2"
done
res=$(awk -v gr="$yre" -v gi="$yim" -v a1="$cr16" -v b1="$ci16" -v a2="$cr32" -v b2="$ci32" 'BEGIN {
	y = sqrt(gr * gr + gi * gi)
	e1 = sqrt((a1 - gr) ^ 2 + (b1 - gi) ^ 2) / y; e2 = sqrt((a2 - gr) ^ 2 + (b2 - gi) ^ 2) / y
	ra = 2 * a2 - a1; rb = 2 * b2 - b1; er = sqrt((ra - gr) ^ 2 + (rb - gi) ^ 2) / y
	q = (e2 > 0) ? e1 / e2 : 0; ok = "NG"; if ((q >= 1.7) && (q <= 2.3) && (er <= 1e-2)) ok = "OK"
	printf "%s (16 steps %.2e, 32 steps %.2e, ratio %.2f; Richardson %.2e)", ok, e1, e2, q, er }')
echo "  order 3, sine at 10 kHz : steady state -> frequency-domain Y (backward Euler, first order) : $res"
case "$res" in NG*) status=1 ;; esac
# (g) 3 次の六面体 (bar_hex3.msh) : 部分辺の Nedelec の過渡解析 (同じ solve_eddy3d_pr_transient)。(f) と同じ 3 つの検査
cp "$SRC/bar_hex3.msh" "$WORK/"
awk '/^mesh/{print "mesh = bar_hex3.msh"; next} {print}' "$WORK/a3t2_base.ofe" > "$WORK/a3th_base.ofe"
awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 50"} {print}' "$WORK/a3th_base.ofe" > "$WORK/a3th_step.ofe"
(cd "$WORK" && "$OFE" -n 2 a3th_step.ofe > /dev/null 2>&1) || { echo "  a3th_step : the run failed -> NG" >&2; status=1; }
a3_energy "order-3 hexahedra, voltage step"
compare "order-3 hexahedra, voltage step held : I(t_end) == G_dc V [A]" "$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")" 7250 1e-9
awk '/^frequency/{print "frequency = 1e4"; next} {print}' "$WORK/a3th_base.ofe" > "$WORK/a3th_fd.ofe"
(cd "$WORK" && "$OFE" -n 2 a3th_fd.ofe > /dev/null 2>&1) || { echo "  a3th_fd : the run failed -> NG" >&2; status=1; }
set -- $(awk '/port 1 : I =/ { print $6, $7; exit }' "$WORK/ofe.log")
yre=$1; yim=$2
for N in 16 32; do
	awk -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4; T = 1 / f; s = "waveform ="
		for (k = 0; k <= 2 * N; k++) { t = k * T / N; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * f * t)) } print s }' > "$WORK/a3th_wf.txt"
	awk -v wf="$WORK/a3th_wf.txt" -v ns=$((2 * N)) '/^frequency/{next}
		/^analysis/{ while ((getline l < wf) > 0) print l; print "transient = 2e-4 " ns } {print}' "$WORK/a3th_base.ofe" > "$WORK/a3th_sin.ofe"
	(cd "$WORK" && "$OFE" -n 2 a3th_sin.ofe > /dev/null 2>&1) || { echo "  a3th_sin ($N) : the run failed -> NG" >&2; status=1; }
	[ "$N" = 32 ] && a3_energy "order-3 hexahedra, sine, 32 steps per period"
	set -- $(awk -F, -v N="$N" 'BEGIN { pi = atan2(0, -1); f = 1e4 } NR > 1 { k = NR - 1
		if (k > N) { a += $3 * sin(2 * pi * f * $1); b += $3 * cos(2 * pi * f * $1) } } END { printf "%.12e %.12e", 2 * a / N, 2 * b / N }' "$WORK/ofe_transient.csv")
	eval "hr$N=\$1; hi$N=\$2"
done
res=$(awk -v gr="$yre" -v gi="$yim" -v a1="$hr16" -v b1="$hi16" -v a2="$hr32" -v b2="$hi32" 'BEGIN {
	y = sqrt(gr * gr + gi * gi)
	e1 = sqrt((a1 - gr) ^ 2 + (b1 - gi) ^ 2) / y; e2 = sqrt((a2 - gr) ^ 2 + (b2 - gi) ^ 2) / y
	ra = 2 * a2 - a1; rb = 2 * b2 - b1; er = sqrt((ra - gr) ^ 2 + (rb - gi) ^ 2) / y
	q = (e2 > 0) ? e1 / e2 : 0; ok = "NG"; if ((q >= 1.7) && (q <= 2.3) && (er <= 1e-2)) ok = "OK"
	printf "%s (16 steps %.2e, 32 steps %.2e, ratio %.2f; Richardson %.2e)", ok, e1, e2, q, er }')
echo "  order-3 hexahedra, sine at 10 kHz : steady state -> frequency-domain Y (backward Euler, first order) : $res"
case "$res" in NG*) status=1 ;; esac

echo ""
echo "[transient theta] Crank-Nicolson and several ports in the transient eddy-current solvers (M / A)"
# θ 法は「刻み θΔt の後退 Euler + 外挿」と同じなので、線形の経路だけでなく J-A・B-H の固定点もそのまま使う。
#   (a) 滑らかな波形で時間の次数 : 仕事 W_joule(t_end) の差の比が後退 Euler で 2、CN で 4 (1 次・2 次の四面体、3 次の六面体、M)
#   (b) 仕事の恒等式 (端子 = 磁気 + Joule) は θ に依らず厳密。刻みの仕事の 1/θ 倍を忘れる誤りはここでなく (a) と (c) で落ちる
#   (c) 直線の B-H 曲線 == 線形の μr = 50 (θ = 0.5 で): 非線形の要素の磁気の仕事は刻みの始めの B (外挿した値) から取る
#   (d) 3 端子の棒 : 相反 I_2 (ポート 1 を駆動) == I_1 (ポート 2 を駆動)、長い時間の極限 == analysis R の G 行列
tt_wave=$(awk 'BEGIN { printf "waveform ="; for (i = 0; i <= 100; i++) printf " %.9g %.12g", i * 4e-7, (1 - cos(atan2(0, -1) * i / 100)) / 2 }')
tt_mk() {	# tt_mk <格子> <transient の値> <材料に足す行 (| 区切り)> <出力>
	awk -v m="$1" -v tr="$2" -v ex="$3" -v w="$tt_wave" '/^#/ || /^frequency/ { next } /^mesh/ { print "mesh = " m; next }
		/^region/ { n = split(ex, e, "|"); for (i = 1; i <= n; i++) if (e[i] != "") print e[i] }
		/^analysis/ { print "transient = " tr; print w; print "gauge = 1"; print "direct = 1"; print "nlsolver = 100 1e-10 1" } { print }' "$SRC/bar_eddy.ofe" > "$WORK/$4"
}
tt_ratio() {	# tt_ratio <ラベル> <値 N> <値 2N> <値 4N> <下限> <上限>
	res=$(awk -v a="$2" -v b="$3" -v c="$4" -v lo="$5" -v hi="$6" 'BEGIN { q = (b != c) ? (a - b) / (b - c) : 0
		printf "%s (%.8e %.8e %.8e, ratio %.2f)", ((q > lo) && (q < hi)) ? "OK" : "NG", a, b, c, q }')
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
cp "$SRC/bar_tet_c.msh" "$SRC/bar_tet2c.msh" "$SRC/bar_hex3.msh" "$SRC/plate_line_ja_eddy.ofe" "$WORK/"
for m in bar_tet_c bar_tet2c bar_hex3; do
	for th in 1 0.5; do
		v=""
		for ns in 10 20 40; do
			tt_mk $m.msh "4e-5 $ns $th" "" tt.ofe
			th_run tt.ofe
			v="$v $(awk -F, 'END { print $6 }' "$WORK/ofe_transient.csv")"
		done
		if [ $th = 1 ]; then set -- 1.6 2.4; n="backward Euler, first order"; else set -- 3.6 4.4; n="Crank-Nicolson, second order"; fi
		tt_ratio "$m, $n : Joule loss, dt -> dt/2 -> dt/4" $v "$1" "$2"
	done
	a3_energy "$m, Crank-Nicolson"
done
# (c)
tt_bh=$(awk 'BEGIN { m = 50 * 4e-7 * 3.14159265358979323846; for (i = 1; i <= 4; i++) printf "bh = 2 %d %.17g|", 100 * 10 ^ i, 100 * 10 ^ i * m }')
for m in bar_tet_c bar_tet2c bar_hex3; do
	tt_mk $m.msh "4e-5 8 0.5" "mur = 2 50" tt.ofe; sed 's/^mur = .*/anisomur = 2 50 50 50/' "$WORK/tt.ofe" > "$WORK/tt_l.ofe"
	th_run tt_l.ofe; cp "$WORK/ofe_transient.csv" "$WORK/tt_l.csv"
	tt_mk $m.msh "4e-5 8 0.5" "$tt_bh" tt_b.ofe
	th_run tt_b.ofe
	res=$(paste -d, "$WORK/tt_l.csv" "$WORK/ofe_transient.csv" | awk -F, 'NR > 1 { for (i = 3; i <= 6; i++) { s = $i; if (s < 0) s = -s; if (s > x[i]) x[i] = s; d = $i - $(i + 7); if (d < 0) d = -d; if (d > m[i]) m[i] = d } n++ }
		END { for (i = 3; i <= 6; i++) if (x[i] > 0) { r = m[i] / x[i]; if (r > w) w = r } printf "%s (%d steps, max %.1e)", ((n == 8) && (w < 1e-7)) ? "OK" : "NG", n, w }')
	echo "  $m, Crank-Nicolson : straight B-H curve == mur 50 (I and the three works) : $res"
	case "$res" in NG*) status=1 ;; esac
done
# M : 積層板 (1 次の三角形ではなく構造格子) に滑らかな電流を掛ける。J-A も θ = 0.5 で端子の仕事の恒等式が残る
v1=""; v2=""
for ns in 20 40 80; do
	for th in 1 0.5; do
		awk -v n=$ns -v th=$th '/^transient/ { print "transient = 1e-5 " n " " th; printf "waveform ="; for (i = 0; i <= 100; i++) printf " %.9g %.12g", i * 1e-7, (1 - cos(atan2(0, -1) * i / 100)) / 2; print ""; next } /^waveform/ { next } { print }' \
			"$SRC/lamination_step.ofe" > "$WORK/tt_m.ofe"
		th_run tt_m.ofe
		w=$(mt2_loss "$WORK/ofe.log")
		if [ $th = 1 ]; then v1="$v1 $w"; else v2="$v2 $w"; fi
	done
done
mt_energy "M, lamination, Crank-Nicolson" 1e-9
tt_ratio "M, lamination, backward Euler, first order : eddy loss" $v1 1.6 2.4
tt_ratio "M, lamination, Crank-Nicolson, second order : eddy loss" $v2 3.6 4.4
awk '/^transient/ { print $0 " 0.5"; next } { print }' "$SRC/plate_line_ja_eddy.ofe" > "$WORK/tt_ja.ofe"
th_run tt_ja.ofe
mt_energy "M, hysteresis + eddy currents, Crank-Nicolson" 1e-8
compare "M, hysteresis + eddy currents : eddy loss, Crank-Nicolson vs backward Euler (110 steps) [J/m]" "$(mt2_loss "$WORK/ofe.log")" "$(th_run plate_line_ja_eddy.ofe > /dev/null; mt2_loss "$WORK/ofe.log")" 4e-2
# (d) x = L の電極を z で 2 つに割る (間の三角形は電極から外す)
awk '/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 } /^\$Elements/ { g = 1; print; next } /^\$EndElements/ { g = 0 }
	f && (NF == 4) { z[$1] = $4; if ($4 > zm) zm = $4 }
	g && ($2 == 2) && ($4 == 11) { c = (z[$6] + z[$7] + z[$8]) / 3 / zm; t = (c < 0.36) ? 11 : (c > 0.64) ? 12 : 99; $4 = t; $5 = t } { print }' "$SRC/bar_tet.msh" > "$WORK/tt_3.msh"
awk '/^#/ || /^frequency/ { next } /^mesh/ { print "mesh = tt_3.msh"; next } /^electrode = 11/ { print; print "electrode = 12 2"; next }
	/^analysis/ { print "transient = 2e-4 40 0.6" } { print }' "$SRC/bar_eddy.ofe" > "$WORK/tt_3.ofe"
th_run tt_3.ofe
awk '/^transient/ || /^awall/ { next } /^analysis/ { print "analysis = R"; next } { print }' "$WORK/tt_3.ofe" > "$WORK/tt_3r.ofe"
cp "$WORK/ofe_transient.csv" "$WORK/tt_3.csv"; cp "$WORK/ofe.log" "$WORK/tt_3.log"
th_run tt_3r.ofe; (cd "$WORK" && "$OFE_POST" > /dev/null 2>&1)
res=$(awk -F, 'NR == FNR { if ($1 == "G") { f = 2; next } if (f && ($1 ~ /^[12]$/)) { g[$1, 1] = $2; g[$1, 2] = $3; f-- } next }
	FNR > 1 { a[$1, $2, 1] = $4; a[$1, $2, 2] = $5; if ($1 == 1) { t[++n] = $2 } }
	END { for (i = 1; i <= n; i++) { d = a[1, t[i], 2] - a[2, t[i], 1]; s = a[1, t[i], 2]; if (s < 0) s = -s; if (d < 0) d = -d; if (s > x) x = s; if (d > m) m = d }
		for (i = 1; i <= 2; i++) for (j = 1; j <= 2; j++) { d = (g[i, j] != 0) ? a[j, t[n], i] / g[i, j] - 1 : 1; if (d < 0) d = -d; if (d > w) w = d }
		printf "%s (%d steps, reciprocity %.1e, DC limit %.1e, G12/G11 = %.3f)", ((n == 40) && (x > 0) && (m < 1e-7 * x) && (w < 1e-6)) ? "OK" : "NG", n, m / x, w, g[1, 2] / g[1, 1] }' "$WORK/rlc.csv" "$WORK/tt_3.csv")
echo "  three-terminal bar : I_2(port 1 driven) == I_1(port 2 driven), long-time limit == G of analysis R : $res"
case "$res" in NG*) status=1 ;; esac
awk '/^analysis/ { print "bh = 2 100 0.5" } { print }' "$WORK/tt_3.ofe" > "$WORK/tt_3x.ofe"
th_reject "three-terminal bar with a bh material" tt_3x.ofe "requires exactly one port"

echo ""
echo "[A + transient, mixed first-order meshes] B-H and J-A with a state per integration point (tetrahedra, hexahedra, prisms, pyramids)"
# 状態は剛性の積分点ごと (eddy3d.c の ed_ja_*)。六面体・角柱だけの格子は別の実装 (eddy3d_pr.c の次数 1) に行くので、
# **離れた所にピラミッド 1 個 (導体でも電極でもない) を足すだけで経路が切り替わり、解く空間は同じ** : 2 つの実装の I(t) と仕事が一致する。
# ピラミッドを含む格子は直線の曲線 == 線形で見る (種別ごとの積分点・重み・∇×W の取り違えが落ちる)
tm_mk() {	# tm_mk <格子> <刻み> <材料に足す行 (| 区切り)> <出力> [電圧]
	awk -v vo="${5:-1}" -v m="$1" -v n="$2" -v ex="$3" '/^#/ || /^frequency/ { next } /^mesh/ { print "mesh = " m; next }
		/^region/ { k = split(ex, e, "|"); for (i = 1; i <= k; i++) if (e[i] != "") print e[i]; print; print "region = 77 0"; next }
		/^voltage/ { next } /^analysis/ { print "voltage = " vo; print "transient = 4e-5 " n; printf "waveform ="; for (i = 0; i <= 40; i++) printf " %.9g %.12g", i * 1e-6, sin(atan2(0, -1) * i / 40); print ""
			print "nlsolver = 100 1e-8 1" } { print }' "$SRC/bar_eddy.ofe" > "$WORK/$4"
}
tm_far() {	# tm_far <格子> <出力> : 離れたピラミッド 1 個を足す (四面体は六面体と同じ格子に置けない)
	awk '/^\$Nodes/ { print; getline; n = $1; print n + 5; f = 1; next } /^\$EndNodes/ { f = 0; print n + 1, 1, 0, 0; print n + 2, 1.0001, 0, 0; print n + 3, 1.0001, 1e-4, 0; print n + 4, 1, 1e-4, 0; print n + 5, 1.00005, 5e-5, 1e-4 }
		/^\$Elements/ { print; getline; m = $1; print m + 1; next } /^\$EndElements/ { print m + 1, 7, 2, 77, 77, n + 1, n + 2, n + 3, n + 4, n + 5 } { print }' "$WORK/$1" > "$WORK/$2"
}
tm_box() {	# tm_box <1 = 角柱 (x-z 面を対角線で割る) / 0 = 六面体> <出力> : bar_hex.msh と似た棒を 4 x 2 x 4 に切った粗い格子。
	# 厚さを x と z で変える (まっすぐな棒は場が z だけに依り、積分点の y と z を取り違えても等価になる。実測)
	awk -v pr="$1" 'function id(i, j, k) { return 1 + k + 5 * (j + 3 * i) }
		function q(t, a, b, c, d) { e[++m] = "3 2 " t " " t " " a " " b " " c " " d }
		BEGIN { for (i = 0; i <= 4; i++) for (j = 0; j <= 2; j++) for (k = 0; k <= 4; k++) nd[id(i, j, k)] = sprintf("%.17g %.17g %.17g", i * 5e-4, j * 1.25e-4 * (1 + 0.4 * i / 4 * k / 4 + 0.3 * k / 4), k * 2.5e-4)
			for (j = 0; j < 2; j++) for (k = 0; k < 4; k++) for (s = 0; s < 2; s++) { i = 4 * s
				q(10 + s, id(i, j, k), id(i, j, k + 1), id(i, j + 1, k + 1), id(i, j + 1, k)); q(20, id(i, j, k), id(i, j, k + 1), id(i, j + 1, k + 1), id(i, j + 1, k)) }
			for (i = 0; i < 4; i++) for (j = 0; j < 2; j++) for (s = 0; s < 2; s++) { k = 4 * s; q(20, id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k)) }
			for (i = 0; i < 4; i++) for (j = 0; j < 2; j++) for (k = 0; k < 4; k++) {
				if (!pr) { e[++m] = "5 2 1 1 " id(i, j, k) " " id(i + 1, j, k) " " id(i + 1, j + 1, k) " " id(i, j + 1, k) " " id(i, j, k + 1) " " id(i + 1, j, k + 1) " " id(i + 1, j + 1, k + 1) " " id(i, j + 1, k + 1); continue }
				e[++m] = "6 2 1 1 " id(i, j, k) " " id(i, j, k + 1) " " id(i + 1, j, k) " " id(i, j + 1, k) " " id(i, j + 1, k + 1) " " id(i + 1, j + 1, k)
				e[++m] = "6 2 1 1 " id(i + 1, j, k) " " id(i, j, k + 1) " " id(i + 1, j, k + 1) " " id(i + 1, j + 1, k) " " id(i, j + 1, k + 1) " " id(i + 1, j + 1, k + 1) }
			printf "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n75\n"; for (i = 1; i <= 75; i++) print i, nd[i]
			printf "$EndNodes\n$Elements\n%d\n", m; for (i = 1; i <= m; i++) print i, e[i]; print "$EndElements" }' > "$WORK/$2"
}
tm_same() {	# tm_same <ラベル> <csv a> <刻み> <許容>
	res=$(paste -d, "$WORK/$2" "$WORK/ofe_transient.csv" | awk -F, -v ns="$3" -v tol="$4" 'NR > 1 { for (i = 3; i <= 6; i++) { s = $i; if (s < 0) s = -s; if (s > x[i]) x[i] = s; d = $i - $(i + 7); if (d < 0) d = -d; if (d > m[i]) m[i] = d } n++ }
		END { for (i = 3; i <= 6; i++) if (x[i] > 0) { r = m[i] / x[i]; if (r > w) w = r } printf "%s (%d steps, max %.1e)", ((n == ns) && (x[3] > 0) && (w < tol)) ? "OK" : "NG", n, w }')
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
cp "$SRC/bar_pyr_a.msh" "$SRC/bar_mix_tri1.msh" "$WORK/"; tm_box 0 tm_hex.msh; tm_box 1 tm_prism.msh
for m in bar_pyr_a bar_mix_tri1; do
	tm_mk $m.msh 8 "anisomur = 2 50 50 50" tm.ofe; th_run tm.ofe; cp "$WORK/ofe_transient.csv" "$WORK/tm_l.csv"
	tm_mk $m.msh 8 "$tt_bh" tm.ofe; th_run tm.ofe
	tm_same "$m : straight B-H curve == mur 50 (I and the three works)" tm_l.csv 8 1e-7
	tm_mk $m.msh 20 "ja = 2 1.6e6 1100 1.6e-3 400 0.2" tm.ofe 0.01; th_run tm.ofe
	a3_energy "$m, J-A"
done
for m in tm_hex tm_prism; do
	tm_far $m.msh tm_far.msh
	for k in bh ja; do
		if [ $k = bh ]; then ex="bh = 2 100 0.1|bh = 2 1000 0.5|bh = 2 10000 1.0"; n=8; else ex="ja = 2 1.6e6 1100 1.6e-3 400 0.2"; n=20; fi
		tm_mk $m.msh $n "$ex" tm.ofe 0.01; sed '/^region = 77/d' "$WORK/tm.ofe" > "$WORK/tm_p.ofe"; th_run tm_p.ofe; cp "$WORK/ofe_transient.csv" "$WORK/tm_l.csv"
		tm_mk tm_far.msh $n "$ex" tm.ofe 0.01; th_run tm.ofe
		grep -q "nonlinear : 0 tetrahedra" "$WORK/ofe.log" || { echo "  $m + a remote pyramid : did not take the mixed-mesh path -> NG"; status=1; }
		tm_same "$m, $k : a remote pyramid switches the solver, same I(t) and works" tm_l.csv $n 1e-6
	done
done

# ---- 3 次元渦電流の過渡解析のゲージ固定と直接解法 (gauge = 1 + direct = 1、1〜7 次) ----
#
# (A, χ) → (A + Gψ, χ − Δψ) で不変なので I(t) と仕事はゲージに依らず、反復解法 (gauge = 0) と一致する。線形なら係数行列が
# 全刻みで同じなので分解は 1 回だけ。1 次の格子は gauge を黙って無視していて direct = 1 が特異な系を分解して必ず失敗していた
# (ピボット −2e-5、実測)。零空間が残っていないことはピボットの桁落ちで見る。6 次以上の反復解法は実用にならない
# (同じ 8 刻みの棒が六面体 59 秒 / 角柱 100 秒以上、直接解法なら 3 / 4 秒) ので、互いに別の空間の 6 次の六面体と角柱を比べる
echo "[A + transient, direct] gauge = 1 + direct = 1 in the time domain (one factorization for all steps)"
trd_run() {	# trd_run <名前> <格子> <0 | 1 (gauge) | 2 (gauge + direct)> <元の入力> [追加の行]
	cp "$SRC/$2.msh" "$WORK/"
	grep -v '^#' "$SRC/$4.ofe" | awk -v m="$2" -v g="$3" -v x="${5:-}" -v v="${TRDV:-1e-2}" '/^mesh/{print "mesh = " m ".msh"; next} /^(frequency|current|solver|bh)/{next}
		/^voltage/ && (x ~ /ja = /) { print "voltage = " v; next }		# 1 V (深い飽和) は下の [J-A, strong drive] で見る
		/^analysis/{ if (g > 0) print "gauge = 1"; if (g > 1) print "direct = 1"; if (x != "") { nx = split(x, xa, ";"); for (i = 1; i <= nx; i++) print xa[i] }
			print "solver = 100000 20000 1e-11"; print "transient = 2e-6 8" } {print}' > "$WORK/$1.ofe"
	(cd "$WORK" && "$OFE" -n 2 "$1.ofe" > /dev/null 2>&1 && cp ofe_transient.csv "$1.csv" && cp ofe.log "$1.log") || { echo "  $1 : the run failed -> NG" >&2; status=1; : > "$WORK/$1.csv"; : > "$WORK/$1.log"; }
}
trd_cmp() {	# trd_cmp <ラベル> <a> <b> <許容> : I(t) と 3 つの仕事の最大の相対差
	res=$(paste -d, "$WORK/$2.csv" "$WORK/$3.csv" | awk -F, -v tol="$4" 'NR > 1 { n++; for (k = 3; k <= 6; k++) { d = $k - $(k + 7); if (d < 0) d = -d
			r = (k == 3) ? $k : $4; if (r < 0) r = -r; if (r > 0) { d /= r; pos = 1 } if (!(d <= m)) m = d } }
		END { printf "%s (%d steps, max %.1e)", ((n == 8) && pos && (m <= tol)) ? "OK" : "NG", n, m + 0 }')
	echo "  $1 : I(t), W_in, W_mag, W_joule : $res"
	case "$res" in NG*) status=1 ;; esac
}
trd_fact() {	# trd_fact <ラベル> <名前> : 分解は 1 回だけ、ピボットに桁落ちが無い
	res=$(awk '/smallest pivot \/ diagonal/ { v = $NF; n++ } /1 factorization for 8 steps/ { f = 1; r = $NF }
		END { printf "%s (pivot %s, residual %s)", ((n == 1) && f && (v + 0 > 1e-6) && (r + 0 < 1e-9)) ? "OK" : "NG", v, r }' "$WORK/$2.log")
	echo "  $1 : one factorization, smallest pivot / diagonal > 1e-6 : $res"
	case "$res" in NG*) status=1 ;; esac
}
# (a) 1 次 : 反復解法のゲージ固定も (木の辺が固定されたことはログで見る)
trd_run trd_t1_0 bar_tet 0 bar_eddy
trd_run trd_t1_1 bar_tet 1 bar_eddy
trd_run trd_t1_2 bar_tet 2 bar_eddy
trd_cmp "order 1, gauge = 1 (iterative) == gauge = 0" trd_t1_0 trd_t1_1 1e-7
if grep -q "gauge : [1-9][0-9]* tree edges ([1-9][0-9]* beyond the wall)" "$WORK/trd_t1_1.log"; then
	echo "  order 1 : gauge = 1 fixes tree edges in the time domain -> OK"
else
	echo "  order 1 : gauge = 1 was silently ignored in the time domain -> NG" >&2; status=1
fi
trd_cmp "order 1, direct == iterative" trd_t1_0 trd_t1_2 1e-7
trd_fact "order 1" trd_t1_2
# (b) 空気層 (2 材料) と 2 次 / 3 次の四面体・六面体・角柱・混在
for c in "air1 bar_air bar_air" "air3 bar_air_ho3c bar_air" "t2 bar_tet2c bar_eddy" "t3 bar_ho3c bar_eddy" "h3 bar_hex3 bar_eddy" \
	"p3 bar_prismy3 bar_eddy" "m3 bar_mix_tri3 bar_eddy"; do
	set -- $c
	trd_run "trd_$1_0" "$2" 0 "$3"
	trd_run "trd_$1_2" "$2" 2 "$3"
	trd_cmp "$2, direct == iterative" "trd_$1_0" "trd_$1_2" 1e-7
	trd_fact "$2" "trd_$1_2"
done
# (c) 非線形 (接線が変わるので反復ごとに分解) : B-H の導体 (1〜3 次) と J-A (1 次の四面体・六面体の積分点ごとの状態・3 次)。刻みごとの反復回数 (最後の列) も同じ
for c in "bh1 bar_tet bh" "bh2 bar_tet2c bh" "bh3 bar_ho3c bh" "ja1 bar_tet ja" "jah bar_hex ja" "ja3 bar_ho3c ja"; do
	set -- $c
	case "$3" in bh) x="bh = 2 100 0.5" ;; *) x="ja = 2 1.6e6 1100 1.6e-3 400 0.2" ;; esac
	x="$x;nlsolver = 50 1e-9 1"
	trd_run "trd_$1_0" "$2" 0 bar_eddy "$x"
	trd_run "trd_$1_2" "$2" 2 bar_eddy "$x"
	trd_cmp "$2 + $3, direct == iterative" "trd_$1_0" "trd_$1_2" 1e-6
done
# (d) 6 次
trd_run trd_h6 bar_hex6c 2 bar_eddy
trd_run trd_p6 bar_prismy6c 2 bar_eddy
trd_fact "order-6 hexahedra" trd_h6
trd_fact "order-6 prisms" trd_p6
compare "order-6 hexahedra == order-6 prisms : I(t_end) [A]" "$(awk -F, 'END { print $3 }' "$WORK/trd_h6.csv")" "$(awk -F, 'END { print $3 }' "$WORK/trd_p6.csv")" 1e-5
# (e) 電極が awall の辺でつながらない格子は端子電圧がずれるので失敗させる
grep -v '^awall' "$WORK/trd_t1_1.ofe" > "$WORK/trdx_nw.ofe"
(cd "$WORK" && "$OFE" -n 2 trdx_nw.ofe > /dev/null 2>&1) && rc=0 || rc=$?
if [ "$rc" != 0 ] && grep -q "electrodes are not connected through awall edges" "$WORK/ofe.log"; then
	echo "  order 1, gauge = 1 without awall : rejected -> OK"
else
	echo "  order 1, gauge = 1 without awall : not rejected for the expected reason -> NG" >&2; status=1
fi

# ---- 周波数掃引 + 非線形 (B-H) / 交流の発熱 ----
#
# どちらも反復の状態 (ν・Anderson の履歴・温度) を持つので、**掃引の各点が単独の実行と印字の全桁で一致すること**を見る
# (前の周波数の ν から始めると、同じ不動点へ別の経路で近づくので末尾の桁が変わる)。周波数の順を入れ替えた掃引でも同じ。
# 全桁の一致を見るので 1 スレッド (OpenMP の総和の順で末尾が揺れない)。物理の検査は閉形式 : 板間の H = I/W は周波数に依らない / 層のある棒 (bar_layer.awk)
echo "[frequencysweep + bh / thermal] every point equals a separate run"
mkdir -p "$WORK/fs1"
cp "$SRC/bar_air_c.msh" "$SRC/bar_air_ho2c.msh" "$SRC/bar_air_hex2.msh" "$SRC/bar_tet.msh" "$SRC/bar_tet2c.msh" "$SRC/plate2d.msh" "$WORK/fs1/"
fs_run() {	# fs_run <名前> <入力> <frequencysweep の値> : 掃引の表を fs1/<名前>.csv に
	sed "s/^frequency = .*/frequencysweep = $3/" "$2" > "$WORK/fs1/$1.ofe"
	rm -f "$WORK/fs1/ofe_sweep.csv"
	if ! (cd "$WORK/fs1" && "$OFE" -n 1 "$1.ofe" > /dev/null 2>&1); then
		echo "  $1 : the run failed -> NG" >&2; status=1
	fi
	cp "$WORK/fs1/ofe_sweep.csv" "$WORK/fs1/$1.csv" 2> /dev/null || : > "$WORK/fs1/$1.csv"
}
fs_case() {	# fs_case <名前> <入力> <掃引の周波数> <単独で解く周波数> : 掃引の行 == 単独の実行 (rlc.csv とログの温度)
	fs_run "$1" "$2" "$3"
	n=0; bad=0
	for f in $4; do
		sed "s/^frequency = .*/frequency = $f/" "$2" > "$WORK/fs1/one.ofe"
		rm -f "$WORK/fs1/rlc.csv" "$WORK/fs1/ofe.log"
		(cd "$WORK/fs1" && "$OFE" -n 1 one.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1) || bad=$((bad + 1))
		one=$(awk -F, 'FNR == 1 { fl++ } fl == 1 { if ((NF == 2) && (($1 == "Rf") || ($1 == "Lf"))) { k = $1; next }
				if ((k != "") && ($1 == "1")) { v[k] = $2; k = "" } next }
			/^  T_max = / { split($0, w, " "); t = sprintf(",%.8e", w[3]); for (i = 1; i in w; i++) if (w[i] == "(conductor)") t = t sprintf(",%.8e", w[i + 2]) }
			END { printf "%.8e,%.8e%s", v["Rf"], v["Lf"], t }' "$WORK/fs1/rlc.csv" "$WORK/fs1/ofe.log")
		row=$(awk -F, -v ff="$f" 'NR > 1 && ($1 + 0 == ff + 0) { sub(/^[^,]*,/, ""); print; exit }' "$WORK/fs1/$1.csv")
		if [ -n "$row" ] && [ "$row" = "$one" ]; then n=$((n + 1)); else bad=$((bad + 1)); echo "    $f Hz : sweep $row / single $one"; fi
	done
	if [ "$bad" = 0 ] && [ "$n" -ge 1 ]; then echo "  $1 : $n sweep points == separate runs in every printed digit -> OK"
	else echo "  $1 : $bad points differ from the separate runs -> NG" >&2; status=1; fi
}
# (1) F + bh、1 次元の板間 : R は空気の板間と同じ、L の差は B(I/W) だけ (周波数に依らない)
fs_case fs_f1 "$SRC/plate_line_bh_ac.ofe" "1e3 1e5 1e6" "1e3 1e5 1e6"
awk '/^material|^bh|^geometry|^current|^nlsolver/{next} {print}' "$SRC/plate_line_bh_ac.ofe" > "$WORK/fs1/air.in"
fs_run fs_f1air "$WORK/fs1/air.in" "1e3 1e5 1e6"
res=$(awk -F, 'FNR == 1 { fl++; next } fl == 1 { r[$1] = $2; l[$1] = $3; next }
	{ d = $2 / r[$1] - 1; if (d < 0) d = -d; e = ($3 - l[$1]) / 1.9974867259e-04 - 1; if (e < 0) e = -e
	  if (d > md) md = d; if (e > me) me = e; n++ }
	END { printf "%s (%d points, R %.1e, L %.1e)", ((n == 3) && (md < 1e-7) && (me < 1e-6)) ? "OK" : "NG", n, md, me }' "$WORK/fs1/fs_f1air.csv" "$WORK/fs1/fs_f1.csv")
echo "  F + bh, 1-D gap : R == air, L - L_air == (B - mu0 H) d / I at every frequency : $res"
case "$res" in NG*) status=1 ;; esac
# (2) F + bh、2 次元の飽和域 (Anderson の履歴が効く)。周波数の順を逆にしても同じ行
awk '/^xmesh/{print "xmesh = 0 8 1e-3"; next}
	/^conductor = 0/{print "conductor = 0 1 0.25e-3 0.75e-3 0 0.05e-3 0 1e-4"; next}
	/^conductor = 1/{print "conductor = 1 1 0.25e-3 0.75e-3 0.25e-3 0.30e-3 0 1e-4"; next}
	/^current/{print "current = 5"; next} /^nlsolver/{print "nlsolver = 100 1e-10 1.0"; next} {print}' "$SRC/plate_line_bh_ac.ofe" > "$WORK/fs1/f2.in"
fs_case fs_f2 "$WORK/fs1/f2.in" "1e3 1e5 1e6" "1e3 1e5 1e6"
fs_run fs_f2r "$WORK/fs1/f2.in" "1e6 1e5 1e3"
if [ "$(tail -n +2 "$WORK/fs1/fs_f2.csv" | sort)" = "$(tail -n +2 "$WORK/fs1/fs_f2r.csv" | sort)" ] && [ "$(wc -l < "$WORK/fs1/fs_f2r.csv")" -eq 4 ]; then
	echo "  F + bh : the sweep in the reverse order gives the same rows -> OK"
else echo "  F + bh : the order of the frequencies changes the answer -> NG" >&2; status=1; fi
# (3) A + bh : 1 次 / 2 次の四面体、2 次の六面体 (3 つの経路)。2 次の四面体は閉形式とも比べる
for m in bar_air_c bar_air_ho2c bar_air_hex2; do sed "s/^mesh = .*/mesh = $m.msh/" "$SRC/bar_air_bh.ofe" > "$WORK/fs1/$m.in"; done
fs_case fs_a1 "$WORK/fs1/bar_air_c.in" "1e2 5e3 2e4" "1e2 5e3 2e4"
fs_case fs_a2 "$WORK/fs1/bar_air_ho2c.in" "1e2 5e3 2e4" "2e4"
fs_case fs_ah "$WORK/fs1/bar_air_hex2.in" "1e2 2e4" "2e4"
for f in 1e2 5e3 2e4; do
	set -- $(awk -v f=$f -v mode=nl -v I=200 -f "$SRC/bar_layer.awk")
	row=$(awk -F, -v ff=$f 'NR > 1 && ($1 + 0 == ff + 0) { print $2, $3 }' "$WORK/fs1/fs_a2.csv")
	compare "A + bh, order-2 tetrahedra, sweep point $f Hz == 1-D closed form : R [ohm]" "${row% *}" "$1" 4e-3
	compare "A + bh, order-2 tetrahedra, sweep point $f Hz == 1-D closed form : L [H]" "${row#* }" "$2" 4e-3
done
# (4) 交流の発熱 : 温度の列 (T_max, T_mean) も単独の実行と一致。A (1 次 / 2 次の四面体、B-H の層) と F (B-H の板)
fs_case fs_ta "$SRC/thermal_ac.ofe" "1e5 1e3" "1e3"
sed "s/^mesh = .*/mesh = bar_tet2c.msh/" "$SRC/thermal_ac.ofe" > "$WORK/fs1/ta2.in"
fs_case fs_ta2 "$WORK/fs1/ta2.in" "1e5 1e3" "1e3"
awk '/^current/{next} /^analysis/{print "tempco = 2 3.9e-3 20"; print "kthermal = 2 400"; print "heatsink = 0 20"; print "heatsink = 1 20"; print "temperature = 20"; print "thermal = 200"} {print}' \
	"$WORK/fs1/bar_air_c.in" > "$WORK/fs1/tab.in"
fs_case fs_tab "$WORK/fs1/tab.in" "1e2 5e3 2e4" "1e2 5e3 2e4"
awk '/^region = 10 3/{print; print "bh = 3 100 0.5"; print "bh = 3 1000 1.0"; print "bh = 3 10000 1.2"; next}
	/^thermal/{print "thermal = 4.5 200 1e-6"; next} /^analysis/{print "nlsolver = 100 1e-6 1.0"} {print}' "$SRC/thermal_f2d.ofe" > "$WORK/fs1/tfb.in"
fs_case fs_tfb "$WORK/fs1/tfb.in" "1e2 1e3 1e4" "1e2 1e3 1e4"
if [ "$(head -1 "$WORK/fs1/fs_tfb.csv")" = "frequency [Hz],Rf(1;1),Lf(1;1),T_max [degC],T_mean [degC]" ] \
	&& [ "$(head -1 "$WORK/fs1/fs_f1.csv")" = "frequency [Hz],Rf(1;1),Lf(1;1)" ]; then
	echo "  the temperature columns are written with thermal and only then -> OK"
else echo "  header of ofe_sweep.csv is wrong -> NG" >&2; status=1; fi

# ---- 1 刻みで深い飽和まで進む J-A (断面 2 次元の電流掃引 / 過渡解析、3 次元の A) ----
#
# 以前は cosh / sinh の桁あふれで NaN になるか、B の等分割が飽和の膝をまたいで H が 100 倍ずれ、固定点が往復して
# 収束しなかった (2 次元の掃引は残差 1e3 のまま警告だけで B = 273 T を出していた、実測)。今は粗すぎる刻みを H の
# 変化を抑えた刻み (JaHstep) で積分し、差分の傾きと直線探索で解く。
#   (a) 板間は H = I / W が厳密 (Ampere)。磁化曲線は左右対称なので B(-I) = -B(I)、仕事の収支も合う
#   (b) 1 方向の場ではベクトル J-A がスカラーと一致する。横成分の硬い項の抑えを外すと横の B の丸めだけで H が跳ぶ
#   (c) 同じパラメータの異方性 = 等方性 (Langevin の式が別の関数)
#   (d) 3 次元の 1 V の段差 : 直接 = 反復、2 次の四面体と 1 次の六面体 (別の空間・別の経路) が近い
echo "[J-A, strong drive] steps that go from the virgin state into deep saturation"
jsd_run() {	# jsd_run <名前> <元の入力> <期待する終了コード> <sed の式>
	sed -e "$4" "$SRC/$2.ofe" > "$WORK/$1.ofe"
	(cd "$WORK" && "$OFE" -n 1 "$1.ofe" > /dev/null 2>&1) && rc=0 || rc=$?
	cp "$WORK/ofe.log" "$WORK/$1.log"; cp "$WORK/ofe_transient.csv" "$WORK/$1.csv" 2> /dev/null
	if [ "$rc" != "$3" ]; then echo "  $1 : exit code $rc (expected $3) -> NG" >&2; status=1; fi
}
jsd_table() { awk '/^ +step +I \[A\] +H \[A/ { f = 1; next } /hysteresis work/ { f = 0; gsub(/,/, ""); print "W", $6, $11 } f && ($1 + 0 > 0) && (NF == 6) { print $1, $2, $3, $4 }' "$WORK/$1.log"; }
JSD='s/^currentsweep.*/currentsweep = 1000 0 -1000 20 -20/'
jsd_run jsd_s plate_line_ja 0 "$JSD"
jsd_run jsd_v plate_line_ja 0 "$JSD;s/^jasub.*/&\njavector = 1/"
jsd_run jsd_a plate_line_ja 0 "$JSD;s/^jasub.*/&\njavector = 1\njaaxis = 2 x 1.6e6 1100 1.6e-3 400 0.2/"
for c in jsd_s jsd_v jsd_a; do jsd_table $c > "$WORK/$c.tab"; done
res=$(awk '$1 == "W" { if ($2 + 0 != 0) { w = ($2 - $3) / $2; if (w < 0) w = -w; nw++ } next } { n++; h = $2 / 1e-3; d = $3 - h; if (d < 0) d = -d; if ($2 != 0) { if (h < 0) h = -h; d /= h; if (d > e) e = d } b[n] = $4 }
	END { s = b[1] + b[3]; if (s < 0) s = -s; s /= (b[1] > 0) ? b[1] : 1
		printf "%s (H %.1e, symmetry %.1e, work %.1e, B = %s T)", ((n == 5) && (nw == 1) && (b[1] > 3) && (b[1] < 3.5) && (e <= 1e-6) && (s <= 1e-6) && (w <= 1e-6)) ? "OK" : "NG", e, s, w, b[1] }' "$WORK/jsd_s.tab")
echo "  current sweep to 1 MA/m in one step : H = I / W, B(-I) = -B(I), work balance : $res"
case "$res" in NG*) status=1 ;; esac
for c in "jsd_v vector == scalar (field along one direction)" "jsd_a anisotropic with equal parameters == scalar"; do
	set -- $c; k=$1; shift
	res=$(paste "$WORK/jsd_s.tab" "$WORK/$k.tab" | awk '$1 != "W" && ($2 != 0) { n++; for (k = 3; k <= 4; k++) { d = ($k - $(k + 4)) / $k; if (d < 0) d = -d; if (!(d <= m)) m = d } }
		END { printf "%s (%d points, max %.1e)", ((n == 4) && (m <= 1e-6)) ? "OK" : "NG", n, m + 0 }')
	echo "  $* : $res"
	case "$res" in NG*) status=1 ;; esac
done
# 収束はするが B の等分割が粗い刻み (既定の jasub = 20 で未磁化から 3 kA/m) : 解き直さないと B が −0.56% (実測)
jsd_run jsd_c plate_line_ja 0 's/^currentsweep.*/currentsweep = 3/;s/^jasub.*/jasub = 20/'
jsd_run jsd_f plate_line_ja 0 's/^currentsweep.*/currentsweep = 3/;s/^jasub.*/jasub = 5000/'
compare "one step to 3 kA/m, jasub = 20 == jasub = 5000 : B [T]" "$(jsd_table jsd_c | awk '$1 == 1 { print $4 }')" "$(jsd_table jsd_f | awk '$1 == 1 { print $4 }')" 1e-3
if grep -q "bounded H increments" "$WORK/jsd_c.log" && ! grep -q "bounded H increments" "$WORK/jsd_f.log"; then
	echo "  the coarse step is redone, the fine one is not -> OK"
else
	echo "  coarse step detection : wrong -> NG" >&2; status=1
fi
# 過渡解析 (渦電流 + J-A) : 100 A の刻みで 2000 A まで。準静的に近いので平均の H は I / W
jsd_run jsd_t plate_line_ja_eddy 0 's/^current = .*/current = 1000/;s/^transient.*/transient = 0.011 22/'
res=$(awk -F, 'NR > 1 { n++; h = $2 / 1e-3; d = $4 - h; if (d < 0) d = -d; if (d > e) e = d; b = $5 } END { printf "%s (%d steps, max |dH| / 2 MA/m = %.1e, B_end = %.4f T)", ((n == 22) && (e / 2e6 <= 1e-3) && (b > 4) && (b < 5)) ? "OK" : "NG", n, e / 2e6, b }' "$WORK/jsd_t.csv")
echo "  2-D transient with eddy currents to 2 MA/m : $res"
case "$res" in NG*) status=1 ;; esac
# 行列の傾き (積分の差分) の誤りは答えを変えず回数だけを増やす (実測 : 掃引 36、過渡 102。終点の χ の傾きだと 48 / 176)
res=$(awk 'FNR == NR { if ($0 ~ /^ +step +I/) { f = 1; next } if ($0 ~ /hysteresis work/) f = 0; if (f && (NF == 6)) a += $6; next } /^[0-9]/ { split($0, q, ","); b += q[6] }
	END { printf "%s (sweep %d, transient %d)", ((a > 0) && (a <= 44) && (b > 0) && (b <= 130)) ? "OK" : "NG", a, b }' "$WORK/jsd_s.log" "$WORK/jsd_t.csv")
echo "  number of iterations with the difference tangent : $res"
case "$res" in NG*) status=1 ;; esac
# 3 次元
JAX="ja = 2 1.6e6 1100 1.6e-3 400 0.2"
TRDV=1
trd_run jsd_1i bar_tet 0 bar_eddy "$JAX"
trd_run jsd_1d bar_tet 2 bar_eddy "$JAX"
trd_cmp "1 V, order 1, direct == iterative" jsd_1i jsd_1d 1e-5
trd_run jsd_2 bar_tet2c 2 bar_eddy "$JAX"
trd_run jsd_h bar_hex 2 bar_eddy "$JAX;nlsolver = 50 1e-7 1"
compare "1 V, order-2 tetrahedra == order-1 hexahedra (different spaces) : I(t_end) [A]" "$(awk -F, 'END { print $3 }' "$WORK/jsd_2.csv")" "$(awk -F, 'END { print $3 }' "$WORK/jsd_h.csv")" 1e-2
trd_run jsd_ha bar_hex 2 bar_eddy "$JAX;jaaxis = 2 x 1.6e6 1100 1.6e-3 400 0.2;nlsolver = 50 1e-7 1"
trd_cmp "1 V, hexahedra, anisotropic with equal parameters == isotropic" jsd_h jsd_ha 1e-6
if grep -q "J-A : [1-9][0-9]* steps were integrated with bounded H increments" "$WORK/jsd_h.log" && ! grep -q "bounded H increments" "$WORK/trd_jah_2.log"; then
	echo "  bounded H increments are used at 1 V and not at 10 mV -> OK"
else
	echo "  bounded H increments : used in the wrong case -> NG" >&2; status=1
fi
TRDV=
# ---- 3 次元渦電流 + ヒステリシスの過渡解析 (analysis = A + transient + ja、ベクトル J-A、四面体) ----
#
# 各刻みを固定点反復 (行列は dH/dB の対称部分のテンソル、残差は確定済みの状態から積分した H) で解く。
#   (a) ほぼ線形の J-A (c -> 1、k 大、|He| < 1e-4 a で Langevin が線形) は μr = 1 + c Ms/(3a) の線形の
#       過渡解析に反復の打ち切りの範囲で一致し、行列の傾きが厳密なので 1 刻み 2 回で収束する
#       (曲率・体積・残差の組み立ての検査。傾きの誤りは答えを変えず回数だけ増やす)
#   (b) 準静的 (σ を下げて 1 Hz、t/δ ~ 0.02) の正弦波の 2 周期目のヒステリシス損 Σ V_e H・ΔB が、
#       Ampere の H_y(z) = J (z − t/2) の各点で H 駆動の順方向の J-A を awk で独立に積分した損
#       (ja_bar_loop.awk、FEM と同じ刻みで H を取り同じ右端の和) に 0.5% 以内 (実測 −0.07%)。
#       状態の確定・反転の扱い・H の積分の向きの誤りはここで落ちる (線形の (a) は履歴を見ない)
#   (c) 電圧の段差を保つと I -> G_dc V (磁気が DC を壊さない)、(d) 仕事の恒等式
#   (e) 3 成分のベクトル J-A を向きを固定した経路で動かすとスカラーの J-A と H が丸めまで一致
#       (起動時の自己検証。Heun の刻みの次数の誤りは損では 1e-6 しか動かずここでだけ落ちる)
#   (f) 剛体回転した格子で I(t) と固定点の回数が変わらないこと (行列のテンソルの非対角の検査)
echo "[A + ja] 3-D eddy current with hysteresis (vector Jiles-Atherton on tetrahedra, backward Euler)"
# (a)
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^voltage/{print "voltage = 1e-4"; next}
	/^analysis/{print "transient = 2e-4 50"; print "mur = 2 50"} {print}' > "$WORK/aja_lin.ofe"
(cd "$WORK" && "$OFE" -n 2 aja_lin.ofe > /dev/null 2>&1 && cp ofe_transient.csv aja_lin.csv) || { echo "  aja_lin : the run failed -> NG" >&2; status=1; }
jms=$(awk 'BEGIN { printf "%.15g", 49 * 3e8 / 0.999999 }')
grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v ms="$jms" '/^frequency/{next} /^voltage/{print "voltage = 1e-4"; next}
	/^analysis/{print "transient = 2e-4 50"; print "ja = 2 " ms " 1e8 0 1e6 0.999999"; print "nlsolver = 50 1e-9 1"} {print}' > "$WORK/aja_nl.ofe"
(cd "$WORK" && "$OFE" -n 2 aja_nl.ofe > /dev/null 2>&1) || { echo "  aja_nl : the run failed -> NG" >&2; status=1; }
res=$(paste -d, "$WORK/aja_lin.csv" "$WORK/ofe_transient.csv" | awk -F, 'NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 50) && (m < 1e-7)) ok = "OK"; printf "%s (%d steps, max %.1e)", ok, n, m + 0 }')
echo "  near-linear J-A (c = 1 - 1e-6, |He| < 1e-4 a) == linear mur = 1 + c Ms/(3a) : I(t) : $res"
case "$res" in NG*) status=1 ;; esac
nfp=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
if [ "${nfp:-0}" -ge 50 ] && [ "${nfp:-0}" -le 100 ]; then
	echo "  near-linear J-A : fixed-point iterations = $nfp (exact tangent : at most 2 per step) -> OK"
else
	echo "  near-linear J-A : fixed-point iterations = ${nfp:-none} (expected 50..100) -> NG"; status=1
fi
a3_energy "near-linear J-A"
# (b) 2 周期、1 周期 32 刻み
awk 'BEGIN { pi = atan2(0, -1); s = "waveform ="
	for (k = 0; k <= 64; k++) { t = k / 32; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * t)) } print s }' > "$WORK/aja_wf.txt"
grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v wf="$WORK/aja_wf.txt" '/^frequency/{next} /^material/{print "material = 1.0 1e5"; next}
	/^voltage/{print "voltage = 0.04"; next}
	/^analysis/{ while ((getline l < wf) > 0) print l; print "transient = 2 64"; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; print "nlsolver = 200 1e-7 1" } {print}' > "$WORK/aja_qs.ofe"
(cd "$WORK" && "$OFE" -n 2 aja_qs.ofe > /dev/null 2>&1) || { echo "  aja_qs : the run failed -> NG" >&2; status=1; }
a3_energy "quasi-static sine, 2 periods"
wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/ofe_transient.csv")
# J0 = σ V0 / L (準静的なので電流密度は一様)、面積 = L W
wref=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=32 -f "$SRC/ja_bar_loop.awk")
compare "quasi-static hysteresis loss of the 2nd period == forward J-A along H_y(z) = J (z - t/2) (awk) [J]" "$wfem" "$wref" 5e-3
nfp=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
if [ "${nfp:-0}" -ge 64 ] && [ "${nfp:-0}" -le 1100 ]; then
	echo "  quasi-static sine : fixed-point iterations = $nfp (64 steps, at most 1100) -> OK"
else
	echo "  quasi-static sine : fixed-point iterations = ${nfp:-none} (expected 64..1100) -> NG"; status=1
fi
#   (g) 異方性の J-A (jaaxis) を粗い棒 (bar_tet_c.msh = mkmesh.py bar -nx 8 -ny 1 -nz 8) で:
#       全軸を ja と同じにすると I(t) が等方性と一致、B の向き (y) の軸だけを別のパラメータにすると損が
#       その軸のパラメータの awk に 1% (粗い格子の誤差。等方性でも −0.54%)、座標を巡回させた格子と
#       軸のパラメータを同じく巡回させた入力で I(t) と反復回数が一致 (成分と軸の対応の検査)
cp "$SRC/bar_tet_c.msh" "$WORK/"
awk '/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 } f && NF == 4 { printf "%s %.17g %.17g %.17g\n", $1, $4, $2, $3; next } { print }' \
	"$WORK/bar_tet_c.msh" > "$WORK/bar_tet_c_perm.msh"
jax() {	# jax <名前> <格子> <x の行> <y の行> <z の行> : aja_qs を粗い格子と jaaxis で解いて csv を残す
	awk -v m="$2" -v px="$3" -v py="$4" -v pz="$5" '/^mesh/{print "mesh = " m; next}
		/^ja =/{print; if (px != "") print "jaaxis = 2 x " px; if (py != "") print "jaaxis = 2 y " py; if (pz != "") print "jaaxis = 2 z " pz; next} {print}' \
		"$WORK/aja_qs.ofe" > "$WORK/jax_$1.ofe"
	(cd "$WORK" && "$OFE" -n 2 "jax_$1.ofe" > /dev/null 2>&1 && cp ofe_transient.csv "jax_$1.csv" && cp ofe.log "jax_$1.log") || { echo "  jax_$1 : the run failed -> NG" >&2; status=1; }
}
jaP="1.6e6 1100 1.6e-3 400 0.2"; jaQ="1.2e6 800 1.0e-3 250 0.3"; jaP1="2.0e6 1300 2.0e-3 500 0.15"; jaP2="1.0e6 900 1.2e-3 300 0.25"
jax iso bar_tet_c.msh "" "" ""
jax eq bar_tet_c.msh "$jaP" "$jaP" "$jaP"
jax ay bar_tet_c.msh "" "$jaQ" ""
jax a3 bar_tet_c.msh "$jaP1" "$jaQ" "$jaP2"
jax a3p bar_tet_c_perm.msh "$jaP2" "$jaP1" "$jaQ"
jax_same() {	# jax_same <ラベル> <a> <b> : I(t) と反復回数が一致
	res=$(paste -d, "$WORK/jax_$2.csv" "$WORK/jax_$3.csv" | awk -F, -v na="$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/jax_$2.log")" \
		-v nb="$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/jax_$3.log")" '
		NR > 1 { d = ($3 - $10) / 0.5; if (d < 0) d = -d; if (d > m) m = d; n++ }
		END { ok = "NG"; if ((n == 64) && (m < 1e-9) && (na + 0 > 0) && (na == nb)) ok = "OK"
		      printf "%s (max %.1e of the peak, iterations %d / %d)", ok, m + 0, na, nb }')
	echo "  anisotropic J-A : $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
jax_same "every axis equal to ja == isotropic" iso eq
jax_same "cyclically permuted mesh and axis parameters == original" a3 a3p
wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/jax_ay.csv")
set -- $jaQ
wq=$(awk -v ms="$1" -v aa="$2" -v al="$3" -v kk="$4" -v cc="$5" -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=32 -f "$SRC/ja_bar_loop.awk")
compare "anisotropic J-A, B along y with the y-axis parameters : loss == scalar J-A of those parameters (awk) [J]" "$wfem" "$wq" 1e-2
wiso=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/jax_iso.csv")
res=$(awk -v a="$wfem" -v b="$wiso" 'BEGIN { d = (a - b) / b; if (d < 0) d = -d; printf "%s (%.0f%%)", (d > 0.1) ? "OK" : "NG", 100 * d }')
echo "  anisotropic J-A : the y-axis parameters change the loss from the isotropic one : $res"
case "$res" in NG*) status=1 ;; esac
# (c) 段差を保つ (σ = 1e5、J-A の μr ~ 1000 で τ ~ 1.3e-5 s。20 刻み x 1e-4 s で DC)
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^material/{print "material = 1.0 1e5"; next} /^voltage/{print "voltage = 0.04"; next}
	/^analysis/{print "transient = 2e-3 20"; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; print "nlsolver = 200 1e-9 1"} {print}' > "$WORK/aja_dc.ofe"
(cd "$WORK" && "$OFE" -n 2 aja_dc.ofe > aja_dc.out 2>&1 && cp ofe_transient.csv aja_dc.csv && cp ofe.log aja_dc.log) || { echo "  aja_dc : the run failed -> NG" >&2; status=1; }
# 未使用キーの警告は両方向 : 正しいケースで 0 件、javector (3 次元は常にベクトル J-A) で 1 件
nw0=$(grep -c "\*\*\* warning" "$WORK/aja_dc.out" || true)
awk '/^analysis/{print "javector = 1"} {print}' "$WORK/aja_dc.ofe" > "$WORK/aja_jv.ofe"
nw1=$(cd "$WORK" && "$OFE" -n 2 aja_jv.ofe 2>&1 | grep -c "javector has no effect with analysis A" || true)
if [ "$nw0" = 0 ] && [ "$nw1" = 1 ]; then
	echo "  input lint : no warning for A + ja, one for javector with A -> OK"
else
	echo "  input lint : warnings A + ja = $nw0 (expected 0), javector with A = $nw1 (expected 1) -> NG"; status=1
fi
a3_energy "voltage step with hysteresis"
ilast=$(awk -F, 'NR > 1 { i = $3 } END { print i }' "$WORK/ofe_transient.csv")
idc=$(awk -v g="$gdc" 'BEGIN { printf "%.12e", g * (1e5 / 5.8e7) * 0.04 }')
compare "voltage step held with hysteresis : I(t_end) == G_dc V [A]" "$ilast" "$idc" 1e-9
res=$(awk '/J-A model check/ { v = $NF + 0; n++ } END { printf "%s (%.1e)", ((n == 1) && (v < 1e-12)) ? "OK" : "NG", v }' "$WORK/aja_dc.log")
echo "  3-D vector J-A along a fixed direction == scalar J-A (same Heun steps, H to rounding) : $res"
case "$res" in NG*) status=1 ;; esac
# (f) 剛体回転した格子 : 物理は同じなので I(t) が一致し、固定点の回数も増えない。軸に平行な格子では
#     B が 1 軸に揃って行列のテンソルの非対角が 0 になり、非対角の誤り (符号・添字) は答えも回数も
#     変えない (実測で素通り)。回すと非対角が効くので、誤りは回数の増加 (か非収束) で見える
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$SRC/bar_tet.msh" > "$WORK/bar_tet_rot.msh"
nfp0=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/aja_dc.log")
sed 's/^mesh = .*/mesh = bar_tet_rot.msh/' "$WORK/aja_dc.ofe" > "$WORK/aja_dcr.ofe"
(cd "$WORK" && "$OFE" -n 2 aja_dcr.ofe > /dev/null 2>&1) || { echo "  aja_dcr : the run failed -> NG" >&2; status=1; }
res=$(paste -d, "$WORK/aja_dc.csv" "$WORK/ofe_transient.csv" | awk -F, 'NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 20) && (m < 1e-6)) ok = "OK"; printf "%s (%d steps, max %.1e)", ok, n, m + 0 }')
echo "  rigidly rotated mesh (hysteresis, voltage step) : I(t) == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
nfp=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
res=$(awk -v a="${nfp:-0}" -v b="${nfp0:-0}" 'BEGIN { printf "%s", ((a > 0) && (b > 0) && (a <= 1.2 * b + 5)) ? "OK" : "NG" }')
echo "  rigidly rotated mesh : fixed-point iterations = ${nfp:-none} (axis-aligned ${nfp0:-none}, at most 1.2x + 5) -> $res"
case "$res" in NG*) status=1 ;; esac
# (e) 弾くべき入力
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^analysis/{print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"} {print}' > "$WORK/ajax_fd.ofe"
th_reject "ja with analysis A in the frequency domain" ajax_fd.ofe "needs transient"
cp "$SRC/bar_prismtet.ofe" "$SRC/bar_prismtet.msh" "$WORK/"

# ---- 3 次元渦電流の過渡解析 + B-H 曲線 (analysis = A + transient + bh、四面体) ----
#
# J-A と同じ固定点反復で、H = ν(|B|) B、行列は厳密なヤコビアン ν I + 2 (dν/dB²) B Bᵀ。
#   (a) 直線の曲線 (1 点) は μr の線形の過渡解析に一致し、1 刻み 2 回で収束する
#   (b) 準静的な正弦波の 2 周期目の Σ H^{n+1}ΔB (履歴が無いので連続の極限では 0、右端の和の分だけ残る) が、
#       Ampere の H_y(z) = J (z − t/2) の各点で曲線から B(H) を引いた awk の同じ和 (ja_bar_loop.awk) に 0.5% 以内
#   (c) 剛体回転した格子で I(t) と反復回数が変わらない (ヤコビアンの rank-1 項の非対角の検査)
echo "[A + bh] 3-D eddy current with a B-H curve in the time domain (tetrahedra, exact Jacobian)"
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^voltage/{print "voltage = 1e-4"; next}
	/^analysis/{print "transient = 2e-4 50"; printf "bh = 2 100 %.17g\n", 100 * 4e-7 * atan2(0, -1) * 50; print "nlsolver = 50 1e-9 1"} {print}' > "$WORK/abh_lin.ofe"
(cd "$WORK" && "$OFE" -n 2 abh_lin.ofe > /dev/null 2>&1) || { echo "  abh_lin : the run failed -> NG" >&2; status=1; }
res=$(paste -d, "$WORK/aja_lin.csv" "$WORK/ofe_transient.csv" | awk -F, 'NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 50) && (m < 1e-7)) ok = "OK"; printf "%s (%d steps, max %.1e)", ok, n, m + 0 }')
echo "  straight-line B-H curve == linear mur = 50 : I(t) : $res"
case "$res" in NG*) status=1 ;; esac
nfp=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
if [ "${nfp:-0}" -ge 50 ] && [ "${nfp:-0}" -le 100 ]; then
	echo "  straight-line B-H curve : fixed-point iterations = $nfp (at most 2 per step) -> OK"
else
	echo "  straight-line B-H curve : fixed-point iterations = ${nfp:-none} (expected 50..100) -> NG"; status=1
fi
awk '/^ja =/{print "bh = 2 100 0.5"; print "bh = 2 1000 1.0"; print "bh = 2 10000 1.2"; next} {print}' "$WORK/aja_qs.ofe" > "$WORK/abh_qs.ofe"
(cd "$WORK" && "$OFE" -n 2 abh_qs.ofe > /dev/null 2>&1 && cp ofe_transient.csv abh_qs.csv && cp ofe.log abh_qs.log) || { echo "  abh_qs : the run failed -> NG" >&2; status=1; }
a3_energy "B-H curve, quasi-static sine"
wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/abh_qs.csv")
wref=$(awk -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=32 -v bh="100 0.5 1000 1.0 10000 1.2" -f "$SRC/ja_bar_loop.awk")
compare "B-H curve, quasi-static sine : 2nd-period sum of H dB == the same sum along H_y(z) = J (z - t/2) (awk) [J]" "$wfem" "$wref" 5e-3
nfp0=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/abh_qs.log")
if [ "${nfp0:-0}" -ge 64 ] && [ "${nfp0:-0}" -le 400 ]; then
	echo "  B-H curve, quasi-static sine : fixed-point iterations = $nfp0 (64 steps, at most 400) -> OK"
else
	echo "  B-H curve, quasi-static sine : fixed-point iterations = ${nfp0:-none} (expected 64..400) -> NG"; status=1
fi
sed 's/^mesh = .*/mesh = bar_tet_rot.msh/' "$WORK/abh_qs.ofe" > "$WORK/abh_qsr.ofe"
(cd "$WORK" && "$OFE" -n 2 abh_qsr.ofe > /dev/null 2>&1) || { echo "  abh_qsr : the run failed -> NG" >&2; status=1; }
res=$(paste -d, "$WORK/abh_qs.csv" "$WORK/ofe_transient.csv" | awk -F, 'NR > 1 { d = ($3 - $10) / 0.5; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 64) && (m < 1e-6)) ok = "OK"; printf "%s (%d steps, max %.1e of the peak)", ok, n, m + 0 }')
echo "  B-H curve, rigidly rotated mesh : I(t) == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
nfp=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
res=$(awk -v a="${nfp:-0}" -v b="${nfp0:-0}" 'BEGIN { printf "%s", ((a > 0) && (b > 0) && (a <= 1.2 * b + 5)) ? "OK" : "NG" }')
echo "  B-H curve, rigidly rotated mesh : fixed-point iterations = ${nfp:-none} (axis-aligned ${nfp0:-none}, at most 1.2x + 5) -> $res"
case "$res" in NG*) status=1 ;; esac
# (d) 10 節点四面体 (bar_tet2c.msh = mkmesh.py bar -nx 8 -ny 1 -nz 8 を gmsh が 2 次に) : 2 次の Nedelec で
#     **積分点ごとの状態** (eddy3d_p2.c の p2nl_*)。同じ検査を同じ形で:
#     直線の B-H 曲線 / ほぼ線形の J-A == 線形の μr = 50 (1 刻み 2 回)、準静的な正弦波の B-H の和と J-A の損が
#     awk の独立な積分に 0.5% (実測 −0.08% / −0.04%)、仕事の恒等式、剛体回転した格子で I(t) と回数が不変。
#     J-A は CI の時間のため 1 周期 16 点 (awk も同じ刻み)。ヤコビアンの非対角の符号の誤りは回転した格子で
#     収束しなくなり、J-A の状態の確定漏れは損 −45%、仕事の H の取り違えは恒等式で落ちる (どれも実測)
cp "$SRC/bar_tet2c.msh" "$WORK/"
grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^mesh/{print "mesh = bar_tet2c.msh"; next} /^frequency/{next} /^voltage/{print "voltage = 1e-4"; next}
	/^analysis/{print "transient = 2e-4 50"; print "mur = 2 50"} {print}' > "$WORK/a2nl_lin.ofe"
(cd "$WORK" && "$OFE" -n 2 a2nl_lin.ofe > /dev/null 2>&1 && cp ofe_transient.csv a2nl_lin.csv) || { echo "  a2nl_lin : the run failed -> NG" >&2; status=1; }
a2nl_same() {	# a2nl_same <ラベル> <ofe> : a2nl_lin と I(t) が 1e-7、固定点は 1 刻み 2 回まで
	(cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1) || { echo "  $2 : the run failed -> NG" >&2; status=1; }
	res=$(paste -d, "$WORK/a2nl_lin.csv" "$WORK/ofe_transient.csv" | awk -F, -v nfp="$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")" '
		NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
		END { ok = "NG"; if ((n == 50) && (m < 1e-7) && (nfp + 0 >= 50) && (nfp + 0 <= 100)) ok = "OK"
		      printf "%s (%d steps, max %.1e, %d fixed-point iterations)", ok, n, m + 0, nfp + 0 }')
	echo "  order 2, $1 == linear mur = 50 : I(t) : $res"
	case "$res" in NG*) status=1 ;; esac
}
awk '/^mur = 2 50/{ printf "bh = 2 100 %.17g\n", 100 * 4e-7 * atan2(0, -1) * 50; print "nlsolver = 50 1e-9 1"; next } {print}' "$WORK/a2nl_lin.ofe" > "$WORK/a2nl_bhl.ofe"
a2nl_same "straight-line B-H curve" a2nl_bhl.ofe
awk -v ms="$jms" '/^mur = 2 50/{ print "ja = 2 " ms " 1e8 0 1e6 0.999999"; print "nlsolver = 50 1e-9 1"; next } {print}' "$WORK/a2nl_lin.ofe" > "$WORK/a2nl_jal.ofe"
a2nl_same "near-linear J-A" a2nl_jal.ofe
sed 's/^mesh = .*/mesh = bar_tet2c.msh/' "$WORK/abh_qs.ofe" > "$WORK/a2nl_bqs.ofe"
(cd "$WORK" && "$OFE" -n 2 a2nl_bqs.ofe > /dev/null 2>&1 && cp ofe_transient.csv a2nl_bqs.csv && cp ofe.log a2nl_bqs.log) || { echo "  a2nl_bqs : the run failed -> NG" >&2; status=1; }
a3_energy "order 2, B-H curve, quasi-static sine"
wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/a2nl_bqs.csv")
compare "order 2, B-H curve, quasi-static sine : 2nd-period sum of H dB == the same sum along H_y(z) (awk) [J]" "$wfem" "$wref" 5e-3
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_tet2c.msh" > "$WORK/bar_tet2c_rot.msh"
sed 's/^mesh = .*/mesh = bar_tet2c_rot.msh/' "$WORK/a2nl_bqs.ofe" > "$WORK/a2nl_bqsr.ofe"
(cd "$WORK" && "$OFE" -n 2 a2nl_bqsr.ofe > /dev/null 2>&1) || { echo "  a2nl_bqsr : the run failed -> NG" >&2; status=1; }
nfa=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/a2nl_bqs.log")
nfr=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
res=$(paste -d, "$WORK/a2nl_bqs.csv" "$WORK/ofe_transient.csv" | awk -F, -v a="${nfa:-0}" -v b="${nfr:-0}" '
	NR > 1 { d = ($3 - $10) / 0.5; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 64) && (m < 1e-6) && (a > 0) && (b > 0) && (b <= 1.2 * a + 5)) ok = "OK"
	      printf "%s (%d steps, max %.1e of the peak; iterations %d vs %d)", ok, n, m + 0, b, a }')
echo "  order 2, B-H curve, rigidly rotated mesh : I(t) and fixed-point iterations == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
awk 'BEGIN { pi = atan2(0, -1); s = "waveform ="
	for (k = 0; k <= 32; k++) { t = k / 16; s = s sprintf(" %.12e %.15g", t, sin(2 * pi * t)) } print s }' > "$WORK/a2nl_wf.txt"
awk -v wf="$WORK/a2nl_wf.txt" '/^waveform/{ while ((getline l < wf) > 0) print l; next } /^transient/{print "transient = 2 32"; next} {print}' \
	"$WORK/aja_qs.ofe" | sed 's/^mesh = .*/mesh = bar_tet2c.msh/' > "$WORK/a2nl_jqs.ofe"
(cd "$WORK" && "$OFE" -n 2 a2nl_jqs.ofe > /dev/null 2>&1) || { echo "  a2nl_jqs : the run failed -> NG" >&2; status=1; }
a3_energy "order 2, J-A, quasi-static sine (16 steps per period)"
wfem=$(awk -F, 'NR == 17 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/ofe_transient.csv")
wref=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=16 -f "$SRC/ja_bar_loop.awk")
compare "order 2, J-A, quasi-static hysteresis loss of the 2nd period == forward J-A along H_y(z) (awk) [J]" "$wfem" "$wref" 5e-3
# (e) 3 次の四面体 (bar_ho3c.msh = gmsh_bar_ho.py が幾何から h = 0.5 mm で切った 3 次の棒) : 次数 r の Nedelec で
#     積分点ごとの状態 (eddy3d_pr.c の prnl_*、2 次の p2nl_* と同じ固定点反復)。(d) と同じ検査:
#     直線の B-H 曲線 / ほぼ線形の J-A == 線形の μr = 50 (1 刻み 2 回)、準静的な正弦波の B-H の和と J-A の損が awk の
#     独立な積分に近い (この粗い格子で −0.24% / −0.63%、h = 0.25 mm の bar_ho3.msh では −0.09% / −0.02% に縮む。
#     J-A は格子の誤差の分だけ許容を 1% にした)、仕事の恒等式、剛体回転した格子で I(t) と回数が不変
cp "$SRC/bar_ho3c.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_ho3c.msh/' "$WORK/a2nl_lin.ofe" > "$WORK/a3nl_lin.ofe"
(cd "$WORK" && "$OFE" -n 2 a3nl_lin.ofe > /dev/null 2>&1 && cp ofe_transient.csv a3nl_lin.csv) || { echo "  a3nl_lin : the run failed -> NG" >&2; status=1; }
a3nl_same() {	# a3nl_same <ラベル> <ofe> : a3nl_lin と I(t) が 1e-7、固定点は 1 刻み 2 回まで
	(cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1) || { echo "  $2 : the run failed -> NG" >&2; status=1; }
	res=$(paste -d, "$WORK/a3nl_lin.csv" "$WORK/ofe_transient.csv" | awk -F, -v nfp="$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")" '
		NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
		END { ok = "NG"; if ((n == 50) && (m < 1e-7) && (nfp + 0 >= 50) && (nfp + 0 <= 100)) ok = "OK"
		      printf "%s (%d steps, max %.1e, %d fixed-point iterations)", ok, n, m + 0, nfp + 0 }')
	echo "  order 3, $1 == linear mur = 50 : I(t) : $res"
	case "$res" in NG*) status=1 ;; esac
}
sed 's/^mesh = .*/mesh = bar_ho3c.msh/' "$WORK/a2nl_bhl.ofe" > "$WORK/a3nl_bhl.ofe"
a3nl_same "straight-line B-H curve" a3nl_bhl.ofe
sed 's/^mesh = .*/mesh = bar_ho3c.msh/' "$WORK/a2nl_jal.ofe" > "$WORK/a3nl_jal.ofe"
a3nl_same "near-linear J-A" a3nl_jal.ofe
sed 's/^mesh = .*/mesh = bar_ho3c.msh/' "$WORK/abh_qs.ofe" > "$WORK/a3nl_bqs.ofe"
(cd "$WORK" && "$OFE" -n 2 a3nl_bqs.ofe > /dev/null 2>&1 && cp ofe_transient.csv a3nl_bqs.csv && cp ofe.log a3nl_bqs.log) || { echo "  a3nl_bqs : the run failed -> NG" >&2; status=1; }
a3_energy "order 3, B-H curve, quasi-static sine"
wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/a3nl_bqs.csv")
wref=$(awk -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=32 -v bh="100 0.5 1000 1.0 10000 1.2" -f "$SRC/ja_bar_loop.awk")
compare "order 3, B-H curve, quasi-static sine : 2nd-period sum of H dB == the same sum along H_y(z) (awk) [J]" "$wfem" "$wref" 5e-3
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_ho3c.msh" > "$WORK/bar_ho3c_rot.msh"
sed 's/^mesh = .*/mesh = bar_ho3c_rot.msh/' "$WORK/a3nl_bqs.ofe" > "$WORK/a3nl_bqsr.ofe"
(cd "$WORK" && "$OFE" -n 2 a3nl_bqsr.ofe > /dev/null 2>&1) || { echo "  a3nl_bqsr : the run failed -> NG" >&2; status=1; }
nfa=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/a3nl_bqs.log")
nfr=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
res=$(paste -d, "$WORK/a3nl_bqs.csv" "$WORK/ofe_transient.csv" | awk -F, -v a="${nfa:-0}" -v b="${nfr:-0}" '
	NR > 1 { d = ($3 - $10) / 0.5; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 64) && (m < 1e-6) && (a > 0) && (b > 0) && (b <= 1.2 * a + 5)) ok = "OK"
	      printf "%s (%d steps, max %.1e of the peak; iterations %d vs %d)", ok, n, m + 0, b, a }')
echo "  order 3, B-H curve, rigidly rotated mesh : I(t) and fixed-point iterations == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
sed 's/^mesh = .*/mesh = bar_ho3c.msh/' "$WORK/a2nl_jqs.ofe" > "$WORK/a3nl_jqs.ofe"
(cd "$WORK" && "$OFE" -n 2 a3nl_jqs.ofe > /dev/null 2>&1) || { echo "  a3nl_jqs : the run failed -> NG" >&2; status=1; }
a3_energy "order 3, J-A, quasi-static sine (16 steps per period)"
wfem=$(awk -F, 'NR == 17 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/ofe_transient.csv")
wref=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=16 -f "$SRC/ja_bar_loop.awk")
compare "order 3, J-A, quasi-static hysteresis loss of the 2nd period == forward J-A along H_y(z) (awk) [J]" "$wfem" "$wref" 1e-2
# (f) 3 次の六面体 (bar_hex3.msh、4 x 1 x 4) : 部分辺の Nedelec (eddy3d_pr.c の六面体の分岐) で同じ prnl_*。(e) と同じ検査:
#     直線の B-H 曲線 / ほぼ線形の J-A == 線形の μr = 50 (1 刻み 2 回)、準静的な正弦波の B-H の和と J-A の損が awk の
#     独立な積分に近い (この粗い格子で −0.24% / −0.63%、h = 0.25 mm の bar_ho3.msh では −0.09% / −0.02% に縮む。
#     J-A は格子の誤差の分だけ許容を 1% にした)、仕事の恒等式、剛体回転した格子で I(t) と回数が不変
cp "$SRC/bar_hex3.msh" "$WORK/"
sed 's/^mesh = .*/mesh = bar_hex3.msh/' "$WORK/a2nl_lin.ofe" > "$WORK/a3hx_lin.ofe"
(cd "$WORK" && "$OFE" -n 2 a3hx_lin.ofe > /dev/null 2>&1 && cp ofe_transient.csv a3hx_lin.csv) || { echo "  a3hx_lin : the run failed -> NG" >&2; status=1; }
a3hx_same() {	# a3hx_same <ラベル> <ofe> : a3hx_lin と I(t) が 1e-7、固定点は 1 刻み 2 回まで (a3nl_same の六面体版)
	(cd "$WORK" && "$OFE" -n 2 "$2" > /dev/null 2>&1) || { echo "  $2 : the run failed -> NG" >&2; status=1; }
	res=$(paste -d, "$WORK/a3hx_lin.csv" "$WORK/ofe_transient.csv" | awk -F, -v nfp="$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")" '
		NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
		END { ok = "NG"; if ((n == 50) && (m < 1e-7) && (nfp + 0 >= 50) && (nfp + 0 <= 100)) ok = "OK"
		      printf "%s (%d steps, max %.1e, %d fixed-point iterations)", ok, n, m + 0, nfp + 0 }')
	echo "  order-3 hexahedra, $1 == linear mur = 50 : I(t) : $res"
	case "$res" in NG*) status=1 ;; esac
}
sed 's/^mesh = .*/mesh = bar_hex3.msh/' "$WORK/a2nl_bhl.ofe" > "$WORK/a3hx_bhl.ofe"
a3hx_same "straight-line B-H curve" a3hx_bhl.ofe
sed 's/^mesh = .*/mesh = bar_hex3.msh/' "$WORK/a2nl_jal.ofe" > "$WORK/a3hx_jal.ofe"
a3hx_same "near-linear J-A" a3hx_jal.ofe
sed 's/^mesh = .*/mesh = bar_hex3.msh/' "$WORK/abh_qs.ofe" > "$WORK/a3hx_bqs.ofe"
(cd "$WORK" && "$OFE" -n 2 a3hx_bqs.ofe > /dev/null 2>&1 && cp ofe_transient.csv a3hx_bqs.csv && cp ofe.log a3hx_bqs.log) || { echo "  a3hx_bqs : the run failed -> NG" >&2; status=1; }
a3_energy "order-3 hexahedra, B-H curve, quasi-static sine"
wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/a3hx_bqs.csv")
wref=$(awk -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=32 -v bh="100 0.5 1000 1.0 10000 1.2" -f "$SRC/ja_bar_loop.awk")
compare "order-3 hexahedra, B-H curve, quasi-static sine : 2nd-period sum of H dB == the same sum along H_y(z) (awk) [J]" "$wfem" "$wref" 5e-3
awk 'BEGIN { a = 0.5; b = 0.7; ca = cos(a); sa = sin(a); cb = cos(b); sb = sin(b) }
	/^\$Nodes/ { f = 1; print; next } /^\$EndNodes/ { f = 0 }
	f && NF == 4 { x = $2; y = $3; z = $4; x1 = ca * x - sa * y; y1 = sa * x + ca * y; y2 = cb * y1 - sb * z; z2 = sb * y1 + cb * z; printf "%s %.17g %.17g %.17g\n", $1, x1, y2, z2; next }
	{ print }' "$WORK/bar_hex3.msh" > "$WORK/bar_hex3_rot2.msh"
sed 's/^mesh = .*/mesh = bar_hex3_rot2.msh/' "$WORK/a3hx_bqs.ofe" > "$WORK/a3hx_bqsr.ofe"
(cd "$WORK" && "$OFE" -n 2 a3hx_bqsr.ofe > /dev/null 2>&1) || { echo "  a3hx_bqsr : the run failed -> NG" >&2; status=1; }
nfa=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/a3hx_bqs.log")
nfr=$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")
res=$(paste -d, "$WORK/a3hx_bqs.csv" "$WORK/ofe_transient.csv" | awk -F, -v a="${nfa:-0}" -v b="${nfr:-0}" '
	NR > 1 { d = ($3 - $10) / 0.5; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { ok = "NG"; if ((n == 64) && (m < 1e-6) && (a > 0) && (b > 0) && (b <= 1.2 * a + 5)) ok = "OK"
	      printf "%s (%d steps, max %.1e of the peak; iterations %d vs %d)", ok, n, m + 0, b, a }')
echo "  order-3 hexahedra, B-H curve, rigidly rotated mesh : I(t) and fixed-point iterations == axis-aligned mesh : $res"
case "$res" in NG*) status=1 ;; esac
sed 's/^mesh = .*/mesh = bar_hex3.msh/' "$WORK/a2nl_jqs.ofe" > "$WORK/a3hx_jqs.ofe"
(cd "$WORK" && "$OFE" -n 2 a3hx_jqs.ofe > /dev/null 2>&1) || { echo "  a3hx_jqs : the run failed -> NG" >&2; status=1; }
a3_energy "order-3 hexahedra, J-A, quasi-static sine (16 steps per period)"
wfem=$(awk -F, 'NR == 17 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/ofe_transient.csv")
wref=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=16 -f "$SRC/ja_bar_loop.awk")
compare "order-3 hexahedra, J-A, quasi-static hysteresis loss of the 2nd period == forward J-A along H_y(z) (awk) [J]" "$wfem" "$wref" 1e-2

# (g) 1 次の六面体 (bar_hex.msh) と角柱 (bar_prism.msh) : 非線形の材料があると次数 1 の部分辺の Nedelec (eddy3d_pr.c の
#     六面体 / 角柱の分岐、pr_p1_nonlinear) で積分点ごとの状態を持つ prnl_* を通る (1 次の ed_ja_* は ∇×W が要素内一定の
#     四面体だけ)。**次数 1 の部分辺の空間は 1 次の六面体・角柱の辺要素 (eddy3d.c) と同じ**なので、直線の B-H 曲線 / ほぼ線形の
#     J-A が eddy3d.c の線形の μr = 50 と I(t) で 1e-7 一致する (経路をまたぐ恒等式)。準静的な正弦波の B-H の和と J-A の損は
#     awk の独立な積分に (f) と同じ許容、仕事の恒等式も
for c in bar_hex:hexahedra bar_prism:prisms; do
	m=${c%%:*}; lab="first-order ${c#*:}"
	cp "$SRC/$m.msh" "$WORK/"
	sed "s/^mesh = .*/mesh = $m.msh/; s/^analysis = /fieldout = 1\nanalysis = /" "$WORK/a2nl_lin.ofe" > "$WORK/a1p_lin.ofe"
	(cd "$WORK" && "$OFE" -n 2 a1p_lin.ofe > /dev/null 2>&1 && cp ofe_transient.csv a1p_lin.csv && cp ofe_field.vtk a1p_lin.vtk) || { echo "  a1p_lin ($m) : the run failed -> NG" >&2; status=1; }
	for k in bhl:"straight-line B-H curve" jal:"near-linear J-A"; do
		sed "s/^mesh = .*/mesh = $m.msh/; s/^analysis = /fieldout = 1\nanalysis = /" "$WORK/a2nl_${k%%:*}.ofe" > "$WORK/a1p_nl.ofe"
		(cd "$WORK" && "$OFE" -n 2 a1p_nl.ofe > /dev/null 2>&1) || { echo "  a1p_nl ($m) : the run failed -> NG" >&2; status=1; }
		# 場の出力 (pr_fields の次数 1 の六面体・角柱) も eddy3d.c (ed_fields) の線形と 1e-7
		for f in B_A J_A; do
			a3_vec "$WORK/a1p_lin.vtk" "$f" > "$WORK/a1p_fa.txt"; a3_vec "$WORK/ofe_field.vtk" "$f" > "$WORK/a1p_fb.txt"
			res=$(paste "$WORK/a1p_fa.txt" "$WORK/a1p_fb.txt" | awk 'NF == 6 { for (c = 1; c <= 3; c++) { d = $c - $(c + 3); if (d < 0) d = -d; if (d > m) m = d; x = $c; if (x < 0) x = -x; if (x > mx) mx = x } n++ }
				END { if ((n == 0) || (mx <= 0)) { print "NG (no field)"; exit } printf "%s (%d cells, %.1e)", (m / mx <= 1e-7) ? "OK" : "NG", n, m / mx }')
			echo "  $lab, ${k#*:} : field $f == linear mur = 50 (eddy3d.c) : $res"
			case "$res" in NG*) status=1 ;; esac
		done
		res=$(paste -d, "$WORK/a1p_lin.csv" "$WORK/ofe_transient.csv" | awk -F, -v nfp="$(awk '/fixed-point iterations =/ { print $(NF - 2) }' "$WORK/ofe.log")" '
			NR > 1 { d = ($3 - $10) / $3; if (d < 0) d = -d; if (d > m) m = d; n++ }
			END { ok = "NG"; if ((n == 50) && (m < 1e-7) && (nfp + 0 >= 50) && (nfp + 0 <= 100)) ok = "OK"
			      printf "%s (%d steps, max %.1e, %d fixed-point iterations)", ok, n, m + 0, nfp + 0 }')
		echo "  $lab, ${k#*:} (order-1 sub-edge path) == linear mur = 50 (eddy3d.c) : I(t) : $res"
		case "$res" in NG*) status=1 ;; esac
	done
	sed "s/^mesh = .*/mesh = $m.msh/" "$WORK/abh_qs.ofe" > "$WORK/a1p_bqs.ofe"
	(cd "$WORK" && "$OFE" -n 2 a1p_bqs.ofe > /dev/null 2>&1) || { echo "  a1p_bqs ($m) : the run failed -> NG" >&2; status=1; }
	a3_energy "$lab, B-H curve, quasi-static sine"
	wfem=$(awk -F, 'NR == 33 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/ofe_transient.csv")
	wref=$(awk -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=32 -v bh="100 0.5 1000 1.0 10000 1.2" -f "$SRC/ja_bar_loop.awk")
	compare "$lab, B-H curve, quasi-static sine : 2nd-period sum of H dB == the same sum along H_y(z) (awk) [J]" "$wfem" "$wref" 5e-3
	sed "s/^mesh = .*/mesh = $m.msh/" "$WORK/a2nl_jqs.ofe" > "$WORK/a1p_jqs.ofe"
	(cd "$WORK" && "$OFE" -n 2 a1p_jqs.ofe > /dev/null 2>&1) || { echo "  a1p_jqs ($m) : the run failed -> NG" >&2; status=1; }
	a3_energy "$lab, J-A, quasi-static sine (16 steps per period)"
	wfem=$(awk -F, 'NR == 17 { w = $5 } END { printf "%.10e", $5 - w }' "$WORK/ofe_transient.csv")
	wref=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -v j0=2e6 -v tt=1e-3 -v area=5e-7 -v ncyc=2 -v nstep=16 -f "$SRC/ja_bar_loop.awk")
	compare "$lab, J-A, quasi-static hysteresis loss of the 2nd period == forward J-A along H_y(z) (awk) [J]" "$wfem" "$wref" 1e-2
done

# 未使用キーの警告。σ の読み出しは Material[].sigma (R/A/E) と CondSigma[] (Rs/F) の
# 2 系統に分かれていて、取り違えても値が 0 になるだけで黙って通る。
# 警告が (a) 罠のケースで必ず出て (b) 正しいケースでは 1 件も出ないことを両方見る
echo "[input lint] keys the selected analysis cannot read"
lint_expect() {	# lint_expect <label> <ofe> <yes|no>
	nw=$(cd "$WORK" && "$OFE" -n 2 "$2" 2>&1 | grep -c "warning" || true)
	if [ "$3" = yes ]; then
		if [ "$nw" -gt 0 ]; then echo "  $1 : warned -> OK"
		else echo "  $1 : no warning -> NG" >&2; status=1; fi
	else
		if [ "$nw" -eq 0 ]; then echo "  $1 : silent -> OK"
		else echo "  $1 : $nw spurious warning(s) -> NG" >&2; status=1; fi
	fi
}
cp "$SRC"/*.ofe "$WORK/" 2>/dev/null || true
for m in "$SRC"/*.msh; do [ -f "$m" ] && cp "$m" "$WORK/"; done
awk '/^analysis = /{print "tempco = 0 3.93e-3 20"} {print}' \
    "$SRC/plate_line_ac.ofe" > "$WORK/lint_tempco_f.ofe"
awk '/^analysis = /{print "conductortempco = 1 3.93e-3 20"} {print}' \
    "$SRC/bar_eddy.ofe" > "$WORK/lint_ctempco_a.ofe"
awk '/^analysis = /{print "mur = 2 100"} {print}' \
    "$SRC/parallel_plate.ofe" > "$WORK/lint_mur_c.ofe"
sed "s/^material = .*/material = 4.0 1e3/" \
    "$SRC/parallel_plate.ofe" > "$WORK/lint_sigma_c.ofe"
sed "s/^analysis = .*/analysis = L/" "$SRC/coax.ofe" > "$WORK/lint_l_only.ofe"
lint_expect "tempco + analysis=F"          lint_tempco_f.ofe  yes
lint_expect "conductortempco + analysis=A" lint_ctempco_a.ofe yes
lint_expect "mur + analysis=C"             lint_mur_c.ofe     yes
lint_expect "material sigma + analysis=C"  lint_sigma_c.ofe   yes
lint_expect "analysis=L alone"             lint_l_only.ofe    yes
awk '!/^thermal/' "$SRC/thermal_bar.ofe" | awk '!/^heatsink/' > "$WORK/lint_kth.ofe"
awk '!/^thermal/' "$SRC/thermal_bar.ofe" | awk '!/^kthermal/' > "$WORK/lint_sink.ofe"
lint_expect "kthermal without thermal"     lint_kth.ofe       yes
lint_expect "heatsink without thermal"     lint_sink.ofe      yes
awk '/^analysis = /{print "convection = 10 20"} {print}' \
    "$SRC/resistor_bar.ofe" > "$WORK/lint_conv.ofe"
lint_expect "convection without thermal"   lint_conv.ofe      yes
awk '/^analysis = /{print "radiation = 0.5 20"} {print}' \
    "$SRC/resistor_bar.ofe" > "$WORK/lint_rad.ofe"
lint_expect "radiation without thermal"    lint_rad.ofe       yes
awk '/^thermal/{print "heatcap = 2 3.4e6"} {print}' \
    "$SRC/thermal_bar.ofe" > "$WORK/lint_heatcap.ofe"
lint_expect "heatcap without transient"    lint_heatcap.ofe   yes
sed "s/^epstempco = .*/mutemptable = 2 20 1 120 0.7/" "$SRC/temp_material.ofe" > "$WORK/lint_mutab.ofe"
lint_expect "mutemptable + analysis=C"     lint_mutab.ofe     yes
sed "s/^mutempco = .*/mutemptable = 2 20 1 120 0.7/" "$SRC/temp_mur.ofe" > "$WORK/lint_mutab_ok.ofe"
lint_expect "mutemptable + analysis=M (clean)" lint_mutab_ok.ofe no
sed "s/^epstempco = .*/tempcotable = 2 20 1 120 1.3/" "$SRC/temp_material.ofe" > "$WORK/lint_sigtab.ofe"
lint_expect "tempcotable + analysis=C"     lint_sigtab.ofe    yes
awk '/^analysis = /{print "conductortempcotable = 1 20 1 120 1.3"} {print}' \
    "$SRC/bar_eddy.ofe" > "$WORK/lint_ctab_a.ofe"
lint_expect "conductortempcotable + analysis=A" lint_ctab_a.ofe yes
awk '/^convection =/{next} /^thermal/{print "heatsink = 0 20"} {print}' "$SRC/thermal_natconv.ofe" > "$WORK/lint_ctt_noconv.ofe"
lint_expect "convectiontemptable without convection" lint_ctt_noconv.ofe yes
awk '/^thermal/{next} {print}' "$SRC/thermal_natconv.ofe" | awk '!/^kthermal|^convection = /' > "$WORK/lint_ctt_noth.ofe"
lint_expect "convectiontemptable without thermal" lint_ctt_noth.ofe yes
#   (thrt*.ofe は [thermal h(T)] 節で作ったもの)
lint_expect "radiationtemptable without radiation" thrtx_norad.ofe yes
lint_expect "radiationtemptable (clean)" thrt.ofe no
#   (thpf*.ofe は [thermal h(x)] 節で作ったもの)
lint_expect "convectionprofile (clean)" thpf_s.ofe no
lint_expect "radiationprofile (clean)" thpf_rs.ofe no
lint_expect "javector + currentsweep2 + japrobe (clean)" ja_rotating.ofe no
awk '/^ja =/{next} /^currentsweep/{next} /^jasub/{next} {print}' "$SRC/ja_rotating.ofe" | awk '!/^conductor = 2/' > "$WORK/lint_jv_noja.ofe"
lint_expect "javector / japrobe without ja" lint_jv_noja.ofe yes
awk '/^convection =/{next} /^thermal/{print "heatsink = 0 20"} {print}' "$WORK/thpf_s.ofe" > "$WORK/lint_pf_noconv.ofe"
lint_expect "convectionprofile without convection" lint_pf_noconv.ofe yes
awk '/^thermal/{next} {print}' "$WORK/thpf_s.ofe" | awk '!/^kthermal|^convection = /' > "$WORK/lint_pf_noth.ofe"
lint_expect "convectionprofile without thermal" lint_pf_noth.ofe yes
lint_expect "convectionexpr (clean)" thex_s.ofe no
lint_expect "radiationexpr (clean)" thex_rs.ofe no
awk '/^convection =/{next} /^thermal/{print "heatsink = 0 20"} {print}' "$WORK/thex_s.ofe" > "$WORK/lint_ex_noconv.ofe"
lint_expect "convectionexpr without convection" lint_ex_noconv.ofe yes
awk '/^thermal/{next} {print}' "$WORK/thex_s.ofe" | awk '!/^kthermal|^convection = /' > "$WORK/lint_ex_noth.ofe"
lint_expect "convectionexpr without thermal" lint_ex_noth.ofe yes
awk '/^thermal/{print "radiationexchange = 1"} {print}' "$SRC/thermal_bar.ofe" > "$WORK/lint_rx_norad.ofe"
lint_expect "radiationexchange without radiation" lint_rx_norad.ofe yes
# 正しいケースでは 1 件も出ないこと (誤検知は警告を無視させるので同じくらい悪い)
for c in parallel_plate resistor_bar coax microstrip plate_line_dc coax_loss \
         plate_line_ac plate_line_bh dispersive_plate drude_plate colecole_plate \
         temp_resistor aniso_plate box_tet coax_tet edge_test bar_eddy \
         box_p2 coax_p2 nodal_test_p2 plate2d_dc plate2d_ac plate2d_r30 \
         bertotti_core temp_material temp_mur hn_plate plate2d_p2 plate2d_p3 nodal_test_p4 thermal_f2d \
         box_tet_41 plate2d_41 coupled_microstrip thermal_bar thermal_neck \
         thermal_conv thermal_rad thermal_transient thermal_pulse thermal_plate \
         plate_line_bh_ac bar_air_bh thermal_tet thermal_ac thermal_natconv \
         box_p3 nodal_test_p3 coax_p3 thermal_cavity lamination_step plate_line_ja_eddy; do
	lint_expect "$c (clean)" "$c.ofe" no
done

# ヒステリシス (Jiles-Atherton) : H = I/W が Ampere の法則で厳密に決まるので、
# FEM の結果はスカラー J-A モデルを H 掃引で積分した ODE 解と一致しなければならない
# (期待値は data/sample/plate_line_ja.ofe のコメント参照)
echo "[plate_line_ja] hysteresis loop vs independent ODE integration"
run_case plate_line_ja
n=0
for bexp in 0.355138 0.912045 1.342832 1.260954 0.713845 \
            -0.908562 -1.342754 -1.260921 -0.713844 0.908562 1.342754; do
	n=$((n + 1))
	bval=$(awk -v s="$n" '/Jiles-Atherton hysteresis/ { inb = 1; next }
	                       inb && ($1 == s) && (NF == 6) { print $4; exit }' "$WORK/ofe.log")
	compare "B(step $n) [T]" "$bval" "$bexp" 0.005
done
if grep -q "did not converge" "$WORK/ofe.log"; then
	echo "  *** hysteresis iteration did not converge" >&2
	status=1
fi


# 断面 2 次元の三角形の格子 (1 次) のヒステリシス (M + ja、電流掃引)。∇A が要素内で一定なので J-A の状態は要素に 1 つ
# (assemble_ja_tri)。plate2d の板間に plate_line_ja と同じ材料を入れ、同じ掃引で:
#   (a) 掃引の B が独立な ODE の参照値に 0.5% (構造格子と同じ許容)、構造格子の plate_line_ja の B に 1e-5 (実測は表示の全桁)
#   (b) 端子の仕事 = ∫ H dB (+ 線形の要素の磁気エネルギー) が 1e-7 (要素の重み = 面積の検査)
#   (c) ベクトル J-A (javector) の B がスカラーに 1e-6 (板間の場はほぼ 1 方向)
#   (d) 面内に 30 度回した格子 (plate2d_r30) で B が一致、ベクトル J-A は固定点の反復の総数も 10% で一致 (ベクトルの行列の
#       非対角 (∇A の基底の pq 成分) は B が軸に沿わないときにしか効かない)
#   (e) 高次の三角形 (下の注釈)
echo "[M ja 2-D] Jiles-Atherton hysteresis on a 2-D triangular mesh"
cp "$SRC/plate2d.msh" "$SRC/plate2d_r30.msh" "$SRC/plate2d_p2.msh" "$SRC/plate2d_dc.ofe" "$SRC/plate2d_r30.ofe" "$WORK/"
mj_mk() {	# mj_mk <元の .ofe> <javector 0|1> <出力>
	awk -v jv="$2" '/^region = 1 2/{print; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; next}
		/^current/{print "current = 1.0"; print "currentsweep = 0.5 1.0 2.0 1.0 0.0 -1.0 -2.0 -1.0 0.0 1.0 2.0"; print "jasub = 40"
			print "nlsolver = 200 1e-7 1.0"; if (jv) print "javector = 1"; next} {print}' "$WORK/$1" > "$WORK/$3"
}
mj_tab() {	# mj_tab <.ofe> : 実行して "刻み:B:反復" の列を mj_<.ofe>.tab に
	(cd "$WORK" && "$OFE" -n 2 "$1" > /dev/null 2>&1) || { echo "  $1 : the run failed -> NG" >&2; status=1; }
	grep -q "did not converge" "$WORK/ofe.log" && { echo "  $1 : hysteresis iteration did not converge -> NG" >&2; status=1; }
	awk '/Jiles-Atherton hysteresis/ { inb = 1; next } inb && (NF == 6) && ($1 ~ /^[0-9]+$/) { print $1, $4, $6 }' "$WORK/ofe.log" > "$WORK/mj_$1.tab"
	cp "$WORK/ofe.log" "$WORK/mj_$1.log"
}
mj_mk plate2d_dc.ofe 0 mj_s.ofe; mj_mk plate2d_dc.ofe 1 mj_v.ofe; mj_mk plate2d_r30.ofe 0 mj_sr.ofe; mj_mk plate2d_r30.ofe 1 mj_vr.ofe
for c in mj_s mj_v mj_sr mj_vr; do mj_tab "$c.ofe"; done
cp "$SRC/plate_line_ja.ofe" "$WORK/"
mj_tab plate_line_ja.ofe
n=0
for bexp in 0.355138 0.912045 1.342832 1.260954 0.713845 -0.908562 -1.342754 -1.260921 -0.713844 0.908562 1.342754; do
	n=$((n + 1))
	compare "2-D triangles, B(step $n) [T]" "$(awk -v s="$n" '$1 == s { print $2 }' "$WORK/mj_mj_s.ofe.tab")" "$bexp" 0.005
done
res=$(paste -d' ' "$WORK/mj_mj_s.ofe.tab" "$WORK/mj_plate_line_ja.ofe.tab" | awk '{ d = ($2 - $5) / (($5 == 0) ? 1 : $5); if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { printf "%s (%d steps, max %.1e)", ((n == 11) && (m <= 1e-5)) ? "OK" : "NG", n, m }')
echo "  2-D triangles : B(step) == structured plate_line_ja : $res"
case "$res" in NG*) status=1 ;; esac
for c in mj_s mj_v; do
	res=$(awk '/hysteresis work : terminals =/ { a = $6 + 0; b = $11 + 0 } END { if (a == "") { print "NG (no work line)"; exit } d = (a - b) / a; if (d < 0) d = -d
		printf "%s (%.1e)", (d <= 1e-7) ? "OK" : "NG", d }' "$WORK/mj_$c.ofe.log")
	echo "  2-D triangles ($c) : terminal work == int H dB + linear energy : $res"
	case "$res" in NG*) status=1 ;; esac
done
res=$(paste -d' ' "$WORK/mj_mj_v.ofe.tab" "$WORK/mj_mj_s.ofe.tab" | awk '{ d = $2 - $5; if (d < 0) d = -d; if (d > m) m = d; n++ }
	END { printf "%s (%d steps, max %.1e T)", ((n == 11) && (m <= 1e-6)) ? "OK" : "NG", n, m }')
echo "  2-D triangles : vector J-A B(step) == scalar : $res"
case "$res" in NG*) status=1 ;; esac
# スカラーの行列は等方なので反復回数は回転に依らない量でなく、丸めで 1 刻みだけ 1 回ずれた (macOS の CI、実測) — B だけ比べる。
# ベクトルの行列の非対角を落とすと回した格子の反復の総数が 232 -> 719 になる (実測) ので、総数の 10% で比べる
for c in s v; do
	res=$(paste -d' ' "$WORK/mj_mj_${c}r.ofe.tab" "$WORK/mj_mj_$c.ofe.tab" | awk -v c="$c" '{ d = $2 - $5; if (d < 0) d = -d; if (d > m) m = d; ia += $3; ib += $6; n++ }
		END { di = ia - ib; if (di < 0) di = -di; ok = (n == 11) && (m <= 1e-9) && ((c == "s") || (di <= 0.1 * ib))
		      printf "%s (%d steps, max %.1e T, iterations %d / %d)", ok ? "OK" : "NG", n, m, ia, ib }')
	echo "  2-D triangles rotated 30 degrees ($c) : B(step) == unrotated$( [ "$c" = v ] && echo ', total fixed-point iterations within 10%') : $res"
	case "$res" in NG*) status=1 ;; esac
done
# (e) 高次の三角形 : 状態は積分点ごと (剛性と同じ則の点、tri_ja_ip)、固定点の行列は積分点ごとのテンソル (assemble_ja_tri_matrix)。
#   (e1) 板間の J-A (B が一様) : 2 次 / 3 次 (plate2d_p2 / _p3) のスカラー・ベクトル J-A の B が 1 次の mj_s に 1e-6、端子の仕事の恒等式。
#        B が一様なので積分点ごとの状態の誤り (点をまとめる、枠の幅を取り違える) はここでは等価
#   (e2) 導体を J-A の材料にする (B が厚さ方向に変わる) : 導体の中の H は Ampère で外側の面から内側の面へ H(s) = s I/W に決まり材料に
#        依らないので、導体の平均の B は H 駆動の順方向の J-A を s について平均した値 (ja_plate_cond.awk、独立に書いた参照解)。
#        同じ頂点の 1 次 / 2 次 / 3 次 (plate2d_nt8 / _p2 / _p3、gmsh) を単調な掃引 0.5 → 1 → 2 A で : 1 次は h² で 1e-2 (実測 3.6e-3)、
#        2 次・3 次は 3e-5 (J-A の部分刻み jasub = 200 の Heun の誤差が 1e-5 の桁、実測 2 次 1.2e-5 / 3 次 9.2e-6)、2 次が 1 次の 50 倍よい。
#        (電流を反転させると構造格子でも固定点が発散する — 導体の中で H が 0 を横切る — ので単調な掃引にした)
mj_ho() {	# mj_ho <格子> <javector 0|1> <出力>
	sed "s/^mesh = .*/mesh = $1/" "$WORK/mj_s.ofe" | awk -v jv="$2" '/^nlsolver/{print; if (jv) print "javector = 1"; next} /^javector/{next} {print}' > "$WORK/$3"
}
cp "$SRC/plate2d_p3.msh" "$SRC/plate2d_nt8.msh" "$SRC/plate2d_nt8_p2.msh" "$SRC/plate2d_nt8_p3.msh" "$WORK/"
for o in p2 p3; do
	mj_ho plate2d_$o.msh 0 mj_s_$o.ofe; mj_ho plate2d_$o.msh 1 mj_v_$o.ofe
	for c in s v; do
		mj_tab "mj_${c}_$o.ofe"
		res=$(paste -d' ' "$WORK/mj_mj_${c}_$o.ofe.tab" "$WORK/mj_mj_s.ofe.tab" | awk '{ d = $2 - $5; if (d < 0) d = -d; if (d > m) m = d; n++ }
			END { printf "%s (%d steps, max %.1e T)", ((n == 11) && (m <= 1e-6)) ? "OK" : "NG", n, m }')
		echo "  2-D triangles, order ${o#p} ($c) : B(step) == first-order (uniform B between the plates) : $res"
		case "$res" in NG*) status=1 ;; esac
		res=$(awk '/hysteresis work : terminals =/ { a = $6 + 0; b = $11 + 0 } END { if (a == "") { print "NG (no work line)"; exit } d = (a - b) / a; if (d < 0) d = -d
			printf "%s (%.1e)", (d <= 1e-7) ? "OK" : "NG", d }' "$WORK/mj_mj_${c}_$o.ofe.log")
		echo "  2-D triangles, order ${o#p} ($c) : terminal work == int H dB + linear energy : $res"
		case "$res" in NG*) status=1 ;; esac
	done
done
mjc_ref=$(awk -v ms=1.6e6 -v aa=1100 -v al=1.6e-3 -v kk=400 -v cc=0.2 -v w=1e-3 -v cur="0.5 1 2" -v nz=400 -v nsub=800 -f "$SRC/ja_plate_cond.awk" | awk '{ printf "%s ", $3 }')
for o in 1 2 3; do
	m=plate2d_nt8.msh; [ "$o" = 1 ] || m=plate2d_nt8_p$o.msh
	printf 'OpenFEM 1 0\ntitle = J-A in the conductors\nmesh = %s\nmaterial = 1.0 0\nja = 2 1.6e6 1100 1.6e-3 400 0.2\nregion = 10 2\nregion = 11 2\nelectrode = 10 0\nelectrode = 11 1\nanalysis = M\ntline = X\ncurrent = 1.0\ncurrentsweep = 0.5 1.0 2.0\njasub = 200\nnlsolver = 200 1e-8 1.0\nsolver = 200000 5000 1e-12\nend\n' "$m" > "$WORK/mjc_$o.ofe"
	mj_tab "mjc_$o.ofe"
	e=$(awk -v r="$mjc_ref" 'BEGIN { split(r, R, " ") } { d = ($2 - R[$1]) / R[$1]; if (d < 0) d = -d; if (d > m) m = d; n++ } END { printf "%.3e", (n == 3) ? m : 1 }' "$WORK/mj_mjc_$o.ofe.tab")
	eval "mjc_e$o=\$e"
done
res=$(awk -v a="$mjc_e1" -v b="$mjc_e2" -v c="$mjc_e3" 'BEGIN { ok = (a <= 1e-2) && (b <= 3e-5) && (c <= 3e-5) && (b * 50 <= a)
	printf "%s (max rel. error : order 1 %.1e, order 2 %.1e, order 3 %.1e)", ok ? "OK" : "NG", a, b, c }')
echo "  2-D triangles, J-A conductors (B varies through the thickness) : mean B == forward J-A over H(s) = s I/W : $res"
case "$res" in NG*) status=1 ;; esac
# (f) 未磁化から 1 刻みで深い飽和へ : 固定点の行列の横方向は飽和 (ν = h/b < dh/db) でも真の接線の ν。dh/db のままだと答えは同じまま
#     1 刻みに 41〜98 回かかり、既定の 50 回の上限に当たって止まった (nlsolver = 50 1e-7、実測)。回数以外では検出できないので 15 回を上限に assert する。
#     (f1) 1 次の三角形の板 (場は 1 方向) : 実測 5〜7 回 (直す前 41〜87 回)、H = I/W が厳密
#     (f2) 2 次元の場の構造格子 (strip_ja) : 100 A が 10 回、-100 A が 16 回 (直す前 65 / 95)。最初の磁化 (向きが未確定) は等方なので
#          ベクトル J-A と同じ式になる。(f3) は磁性体の B-H 曲線を混ぜたもの (実測 11 回、直す前 82 回)
sed 's/^nlsolver.*/nlsolver = 50 1e-7 1.0/' "$WORK/mj_s.ofe" > "$WORK/mj_big.ofe"
for i in 10 30 100; do
	sed "s/^currentsweep.*/currentsweep = $i/" "$WORK/mj_big.ofe" > "$WORK/mj_big$i.ofe"
	mj_tab "mj_big$i.ofe"
	res=$(awk -v i="$i" '/Jiles-Atherton hysteresis/ { f = 1; next } f && (NF == 6) && ($1 == "1") { h = $3 + 0; it = $6 + 0 }
		END { d = (h / (i / 1e-3)) - 1; if (d < 0) d = -d; printf "%s (H error %.1e, %d iterations)", ((it > 0) && (d <= 1e-5) && (it <= 15)) ? "OK" : "NG", d, it }' "$WORK/mj_mj_big$i.ofe.log")
	echo "  2-D triangles, one step from the virgin state to $i A : H == I/W, at most 15 iterations : $res"
	case "$res" in NG*) status=1 ;; esac
done
cp "$SRC/strip_ja.ofe" "$WORK/"
sed 's/^currentsweep.*/currentsweep = 100/; s/^nlsolver/javector = 1\nnlsolver/' "$SRC/strip_ja.ofe" > "$WORK/strip_ja_v.ofe"
awk '/^currentsweep/ { print "currentsweep = 100"; next } /^geometry/ { print "material = 1.0 0\nbh = 3 100 0.5\nbh = 3 1000 1.5\nbh = 3 100000 2.1"; print; print "geometry = 3 1 0 3e-3 0.6e-3 0.8e-3 0 1e-4"; next } { print }' \
	"$SRC/strip_ja.ofe" > "$WORK/strip_ja_bh.ofe"
for c in strip_ja strip_ja_v strip_ja_bh; do mj_tab "$c.ofe"; done
res=$(awk 'NR == 1 { b = $2; i1 = $3 } NR == 2 { c = $2; i2 = $3 } END { d = (b + c) / b; if (d < 0) d = -d
	printf "%s (%d / %d iterations, |B(-I) + B(I)| / B = %.1e)", ((NR == 2) && (i1 <= 15) && (i2 <= 30) && (d <= 1e-4)) ? "OK" : "NG", i1, i2, d }' "$WORK/mj_strip_ja.ofe.tab")
echo "  strip_ja (2-D field) : at most 15 / 30 iterations, both saturation tips agree : $res"
case "$res" in NG*) status=1 ;; esac
res=$(paste -d' ' "$WORK/mj_strip_ja_v.ofe.tab" "$WORK/mj_strip_ja.ofe.tab" | awk 'NR == 1 && NF == 6 { d = ($2 - $5) / $5; if (d < 0) d = -d; printf "%s (rel. diff %.1e)", (d <= 1e-6) ? "OK" : "NG", d; n = 1 } END { if (!n) print "NG" }')
echo "  strip_ja (2-D field) : first magnetisation, scalar J-A == vector J-A : $res"
case "$res" in NG*) status=1 ;; esac
res=$(awk 'NR == 1 { printf "%s (%d iterations)", (($3 > 0) && ($3 <= 20)) ? "OK" : "NG", $3; n = 1 } END { if (!n) print "NG" }' "$WORK/mj_strip_ja_bh.ofe.tab")
echo "  strip_ja + B-H curve : at most 20 iterations : $res"
case "$res" in NG*) status=1 ;; esac
# (g) 2 次元の場で保磁力を通るループ (strip_ja_loop、構造格子) : 横の磁気抵抗率を割線の ν = h/b のままにすると、第 2 象限で横が負の剛性に
#     なって固定点が発散する (直す前は途中の点で 50 回を越えて止まった、実測)。残差の dh/db に行列用の
#     傾き (直線探索では省く) を使うと strip_ja の 2 点目が残差 2.5e-5 で止まる (スレッド数で結果が変わる、実測)。全点の収束・ベクトル J-A との一致 (場の向きがほぼ変わらない所)・
#     仕事の恒等式・反復の総数を見る
cp "$SRC/strip_ja_loop.ofe" "$WORK/"
sed 's/^nlsolver.*/javector = 1\nnlsolver = 200 1e-7 1.0/' "$SRC/strip_ja_loop.ofe" > "$WORK/strip_ja_loopv.ofe"
for c in strip_ja_loop strip_ja_loopv; do mj_tab "$c.ofe"; done
res=$(paste -d' ' "$WORK/mj_strip_ja_loop.ofe.tab" "$WORK/mj_strip_ja_loopv.ofe.tab" | awk '{ d = $2 - $5; if (d < 0) d = -d; if (d > m) m = d; it += $3; n++ }
	END { printf "%s (%d steps, max %.1e T, %d iterations)", ((n == 12) && (m <= 1e-4) && (it <= 110)) ? "OK" : "NG", n, m, it }')
echo "  strip_ja_loop (2-D field through the coercive field) : B(step) == vector J-A : $res"
case "$res" in NG*) status=1 ;; esac
res=$(awk '/hysteresis work : terminals =/ { a = $6 + 0; b = $11 + 0 } END { if (a == "") { print "NG (no work line)"; exit } d = (a - b) / a; if (d < 0) d = -d
	printf "%s (%.1e)", (d <= 1e-3) ? "OK" : "NG", d }' "$WORK/mj_strip_ja_loop.ofe.log")
echo "  strip_ja_loop : terminal work == int H dB + linear energy (the component across the reference direction is not counted) : $res"
case "$res" in NG*) status=1 ;; esac

# 系列の HDF5 出力 (hdf5 = 1)。**HDF5 は任意依存**なので、
#   ・入っていないビルド : 「hdf5 = 1 が弾かれること」だけを見て残りは skip する
#     (黙って通すと、書けないのに気づかないまま緑になる)
#   ・入っているビルド   : 既存の出口 (ofe_sweep.csv / ofe.log / ofe_field.vtk) と
#     **同じ数字が入っていること**を恒等式にする。系列専用の閉形式は要らないし、
#     「2 つの出口が食い違う」という一番起きやすい壊れ方をそのまま検出できる
echo "[hdf5] the time-series output (ofe_series.h5)"
sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/parallel_plate.ofe" > "$WORK/h5probe.ofe"
h5msg=$(cd "$WORK" && "$OFE" -n 2 h5probe.ofe 2>&1 || true)
case "$h5msg" in
*"needs a build with HDF5"*)
	echo "  built without HDF5 : hdf5 = 1 is rejected -> OK (the rest is skipped)"
	;;
*)
	if ! command -v h5dump > /dev/null 2>&1; then
		echo "  *** the binary supports HDF5 but h5dump is missing; cannot verify" >&2
		status=1
	else

	# データセットを 1 行 1 値で取り出す。h5v <名前> [start] [count]
	#
	# **桁数は比べる相手に合わせること** ($H5FMT)。csv は %.8e、VTK は %.9e、
	# ログは %13.6e で書かれているので、同じ倍精度値を同じ桁で丸めれば
	# 文字列として一致する。取り出しと比較で桁が違うと二重丸めで
	# 最後の桁がずれ、正しい実装が落ちる (実際に踏んだ)
	H5FMT="%.8e"
	h5v() {
		if [ -n "$2" ]; then
			h5dump -d "$1" -s "$2" -c "$3" -m "$H5FMT" -y -w 1 -A 0 "$WORK/ofe_series.h5"
		else
			h5dump -d "$1" -m "$H5FMT" -y -w 1 -A 0 "$WORK/ofe_series.h5"
		fi 2>/dev/null | sed -n '/DATA {/,/}/p' | tr -d ' ,' | grep -E '^-?[0-9]' || true
		# データセットが無いときは空を返す。ここで落とすと set -e で
		# スクリプトごと死に、どの検査が NG なのか分からなくなる
	}
	# 2 つの数値列が (指定した桁で) 一致すること
	same_nums() {	# same_nums <ラベル> <file a> <file b> <printf 書式>
		# 空のファイルを awk の NR == FNR に食わせると 2 つ目が 1 つ目として
		# 読まれ、件数の報告が入れ替わる。先に弾いて診断を正直にする
		if [ ! -s "$2" ]; then
			echo "  $1 : NG (no values in the HDF5 file)" >&2
			status=1
			return
		fi
		if [ ! -s "$3" ]; then
			echo "  $1 : NG (no reference values)" >&2
			status=1
			return
		fi
		res=$(awk -v f="${4:-%.8e}" '
			NR == FNR { a[FNR] = sprintf(f, $1 + 0); na = FNR; next }
			{ b[FNR] = sprintf(f, $1 + 0); nb = FNR }
			END { if ((na == 0) || (na != nb)) { printf "NG (%d vs %d values)", na, nb; exit }
			      for (i = 1; i <= na; i++) if (a[i] != b[i]) {
			          printf "NG (row %d : %s vs %s)", i, a[i], b[i]; exit }
			      printf "OK (%d values)", na }' "$2" "$3")
		echo "  $1 : $res"
		case "$res" in NG*) status=1 ;; esac
	}

	# (a) 周波数掃引 : /sweep が ofe_sweep.csv と完全に一致すること
	sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/sweep_plate.ofe" > "$WORK/h5sw.ofe"
	(cd "$WORK" && "$OFE" -n 2 h5sw.ofe > /dev/null)
	h5v /sweep/frequency > "$WORK/h5f.txt"
	awk -F, 'NR > 1 { print $1 }' "$WORK/ofe_sweep.csv" > "$WORK/csvf.txt"
	same_nums "sweep frequency == ofe_sweep.csv" "$WORK/h5f.txt" "$WORK/csvf.txt"
	# 交流の発熱の掃引 : 温度の列 (/sweep/T_max, T_mean) も csv と一致
	cp "$SRC/plate2d.msh" "$WORK/"
	sed 's/^frequency = .*/frequencysweep = 1e2 1e4 1e5/; s/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/thermal_f2d.ofe" > "$WORK/h5st.ofe"
	(cd "$WORK" && "$OFE" -n 2 h5st.ofe > /dev/null)
	for c in "T_max 4" "T_mean 5"; do
		h5v "/sweep/${c% *}" > "$WORK/h5f.txt"
		awk -F, -v k="${c#* }" 'NR > 1 { print $k }' "$WORK/ofe_sweep.csv" > "$WORK/csvf.txt"
		same_nums "AC heating sweep ${c% *} == ofe_sweep.csv" "$WORK/h5f.txt" "$WORK/csvf.txt"
	done
	(cd "$WORK" && "$OFE" -n 2 h5sw.ofe > /dev/null)
	# 行列は 1 ポートなので (点数 x 1 x 1)。csv の列と 1 対 1 に並ぶ
	q=2
	for m in C G R; do
		h5v "/sweep/$m" > "$WORK/h5m.txt"
		awk -F, -v q="$q" 'NR > 1 { print $q }' "$WORK/ofe_sweep.csv" > "$WORK/csvm.txt"
		same_nums "sweep $m == ofe_sweep.csv" "$WORK/h5m.txt" "$WORK/csvm.txt"
		q=$((q + 1))
	done

	# (b) ヒステリシス履歴 : /hysteresis が ofe.log の表と一致すること。
	# **順序そのものが物理** (B は履歴依存) なので、並べ替えたら別の答えになる
	sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/plate_line_ja.ofe" > "$WORK/h5ja.ofe"
	(cd "$WORK" && "$OFE" -n 2 h5ja.ofe > /dev/null)
	H5FMT="%.6e"			# ログの表は %13.6e
	awk '$1 ~ /^[0-9]+$/ && NF == 6 { print $3 }' "$WORK/ofe.log" > "$WORK/logh.txt"
	awk '$1 ~ /^[0-9]+$/ && NF == 6 { print $4 }' "$WORK/ofe.log" > "$WORK/logb.txt"
	awk '$1 ~ /^[0-9]+$/ && NF == 6 { print $2 }' "$WORK/ofe.log" > "$WORK/logi.txt"
	h5v /hysteresis/H > "$WORK/h5h.txt"
	h5v /hysteresis/B > "$WORK/h5b.txt"
	h5v /hysteresis/current > "$WORK/h5i.txt"
	# ログは %13.6e なので 6 桁で比べる (HDF5 側は倍精度そのもの)
	same_nums "hysteresis H == ofe.log" "$WORK/h5h.txt" "$WORK/logh.txt" "%.6e"
	same_nums "hysteresis B == ofe.log" "$WORK/h5b.txt" "$WORK/logb.txt" "%.6e"
	same_nums "hysteresis current == ofe.log" "$WORK/h5i.txt" "$WORK/logi.txt" "%.6e"
	# 履歴の向きが保たれていること (B は行って戻る。並べ替えると必ず壊れる)
	res=$(awk 'NR <= 3 { up = ($1 > prev) } { prev = $1 }
		END { printf "%s", (up ? "OK" : "NG") }' "$WORK/h5b.txt")
	echo "  hysteresis order is the magnetisation history : $res"
	case "$res" in NG*) status=1 ;; esac

	# (c) 場のスナップショット。**表皮効果のある F の掃引**を使う:
	# 一様誘電体の C 掃引では φ が周波数に依らない (ε が一様なら ∇・(ε∇φ)=0 の
	# 解は ε に依らない) ので、「点ごとに場が違う」ことを検査できない
	sed -e 's/^analysis = /hdf5 = 1\nfieldout = 1\nanalysis = /' \
	    -e 's/^frequency = .*/frequencysweep = 1e3 1e5 1e7/' \
	    "$SRC/plate_line_ac.ofe" > "$WORK/h5ac.ofe"
	(cd "$WORK" && "$OFE" -n 2 h5ac.ofe > /dev/null)
	H5FMT="%.8e"
	h5v /field/axis > "$WORK/h5ax.txt"
	printf '1e3\n1e5\n1e7\n' > "$WORK/wantax.txt"
	same_nums "field axis == the swept frequencies" "$WORK/h5ax.txt" "$WORK/wantax.txt"
	# 最後のスナップショットが ofe_field.vtk (= 最後の点) と一致すること。
	# 並べ替え (構造格子は x が最内) と点の取り違えはここで落ちる
	awk '/^SCALARS Az_F_re_port1/ { f = 1; getline; next }
	     f && /^[A-Z]/ { f = 0 } f && (NF == 1) { print }' "$WORK/ofe_field.vtk" > "$WORK/vtkaz.txt"
	nn=$(wc -l < "$WORK/vtkaz.txt")
	H5FMT="%.9e"			# ofe_field.vtk は %.9e
	h5v /field/Az_F_re_port1 "2,0" "1,$nn" > "$WORK/h5az2.txt"
	same_nums "last field snapshot == ofe_field.vtk" "$WORK/h5az2.txt" "$WORK/vtkaz.txt" "%.9e"
	# **点ごとに中身が違うこと。** 全点に同じ配列を書く壊れ方は、点数も
	# 最後の点との一致も通ってしまうのでこれだけが捕まえる
	h5v /field/Az_F_re_port1 "0,0" "1,$nn" > "$WORK/h5az0.txt"
	res=$(paste "$WORK/h5az0.txt" "$WORK/h5az2.txt" | awk '
		{ d = $1 - $2; if (d < 0) d = -d; if (d > m) m = d
		  a = ($1 < 0) ? -$1 : $1; if (a > x) x = a }
		END { if (x <= 0) { printf "NG (the field is identically zero)"; exit }
		      printf "%s (max|d| / max|v| = %.2f)", ((m > 0.1 * x) ? "OK" : "NG"), m / x }')
	echo "  the snapshots differ from point to point (skin effect) : $res"
	case "$res" in NG*) status=1 ;; esac

	# (d) 要素種別が混在する格子の /mesh。均一な格子では cells が
	# [ncell][nen] の矩形だが、混在では要素ごとに節点数が違うので平坦化して
	# cell_offset[ncell+1] を添える。**この分岐は混在格子のファイルが無いと
	# 一度も実行されない** (形式の分岐は通るファイルが無いと死んだコードになる)。
	#
	# 閉形式は要らない。同じ連結を ofe_field.vtk にも書いているので、
	# **2 つの出口が食い違わないこと**を恒等式にすれば足りる (一番起きやすい
	# 壊れ方がまさにそれ)。VTK の CELLS は行頭に節点数が付くので、それを
	# 落とした並びが /mesh/cells に、累積和が /mesh/cell_offset に一致する。
	sed 's/^analysis = /hdf5 = 1\nfieldout = 1\nanalysis = /' \
	    "$SRC/box_mixed.ofe" > "$WORK/h5mix.ofe"
	(cd "$WORK" && "$OFE" -n 2 h5mix.ofe > /dev/null)
	awk '/^CELLS /{f = 1; next} f && /^CELL_TYPES/{exit}
	     f && NF { for (i = 2; i <= NF; i++) print $i }' \
	    "$WORK/ofe_field.vtk" > "$WORK/vtkcells.txt"
	awk '/^CELLS /{f = 1; s = 0; print s; next} f && /^CELL_TYPES/{exit}
	     f && NF { s += $1; print s }' "$WORK/ofe_field.vtk" > "$WORK/vtkoff.txt"
	H5FMT="%d"
	h5v /mesh/cells > "$WORK/h5cells.txt"
	h5v /mesh/cell_offset > "$WORK/h5off.txt"
	same_nums "mixed mesh: /mesh/cells == ofe_field.vtk" \
		"$WORK/h5cells.txt" "$WORK/vtkcells.txt" "%d"
	same_nums "mixed mesh: /mesh/cell_offset == ofe_field.vtk" \
		"$WORK/h5off.txt" "$WORK/vtkoff.txt" "%d"
	# **節点数が要素ごとに違うことそのもの**を見る。ここを見ないと、
	# 混在なのに全要素を同じ節点数として書く誤りが上の 2 つを通ってしまう
	# (offset も cells も自分自身と突き合わせているだけになるため)
	res=$(awk 'NR > 1 { d = $1 - p; if (d != f && NR > 2) mixed = 1; f = d }
	           { p = $1 } END { printf "%s (%d cells)", (mixed ? "OK" : "NG"), NR - 1 }' \
		"$WORK/h5off.txt")
	echo "  mixed mesh: the cells really have different node counts : $res"
	case "$res" in NG*) status=1 ;; esac

	# (e) 高次の辺要素の A (2 次 eddy3d_p2.c / 3 次 eddy3d_pr.c) の掃引と場。/sweep の Rf・Lf が ofe_sweep.csv と、
	# 最後のスナップショットの J_A_re が ofe_field.vtk (= 最後の点) と一致し、点ごとに中身が違う (表皮効果)
	cp "$SRC/bar_tet2c.msh" "$SRC/bar_ho3c.msh" "$WORK/"
	for m in bar_tet2c bar_ho3c; do
		grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="$m.msh" '/^mesh/{print "mesh = " m; next} /^frequency/{print "frequencysweep = 1e2 1e4 1e5"; next}
			/^analysis/{print "hdf5 = 1"; print "fieldout = 1"} {print}' > "$WORK/h5a_$m.ofe"
		(cd "$WORK" && "$OFE" -n 2 "h5a_$m.ofe" > /dev/null)
		H5FMT="%.8e"
		q=2
		for v in Rf Lf; do
			h5v "/sweep/$v" > "$WORK/h5m.txt"
			awk -F, -v q="$q" 'NR > 1 { print $q }' "$WORK/ofe_sweep.csv" > "$WORK/csvm.txt"
			same_nums "$m (A, high-order edge elements) : sweep $v == ofe_sweep.csv" "$WORK/h5m.txt" "$WORK/csvm.txt"
			q=$((q + 1))
		done
		awk '/^VECTORS J_A_re/ { f = 1; next } f && /^[A-Z]/ { f = 0 } f && (NF == 3) { print $1; print $2; print $3 }' "$WORK/ofe_field.vtk" > "$WORK/vtkja.txt"
		nc=$(($(wc -l < "$WORK/vtkja.txt") / 3))
		H5FMT="%.9e"
		h5v /field/J_A_re "2,0,0" "1,$nc,3" > "$WORK/h5ja2.txt"
		same_nums "$m (A) : last field snapshot J_A_re == ofe_field.vtk" "$WORK/h5ja2.txt" "$WORK/vtkja.txt" "%.9e"
		h5v /field/J_A_re "0,0,0" "1,$nc,3" > "$WORK/h5ja0.txt"
		res=$(paste "$WORK/h5ja0.txt" "$WORK/h5ja2.txt" | awk '
			{ d = $1 - $2; if (d < 0) d = -d; if (d > m) m = d
			  a = ($1 < 0) ? -$1 : $1; if (a > x) x = a }
			END { if (x <= 0) { printf "NG (the field is identically zero)"; exit }
			      printf "%s (max|d| / max|v| = %.2f)", ((m > 0.1 * x) ? "OK" : "NG"), m / x }')
		echo "  $m (A) : the snapshots differ from point to point (skin effect) : $res"
		case "$res" in NG*) status=1 ;; esac
	done

	# (f) 過渡解析の時系列 (/transient)。熱連成・静磁場 (M)・3 次元渦電流 (A) の 3 つの過渡解析で、ofe_transient.csv の
	# **すべての列**がデータセットとして入り (名前は見出しの名前)、csv と同じ数字であること (列の取り違え・行の欠けはここで落ちる)
	cp "$SRC/thermal_transient.ofe" "$SRC/lamination_step.ofe" "$WORK/"
	sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/thermal_transient.ofe" > "$WORK/h5t_th.ofe"
	sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$SRC/lamination_step.ofe" > "$WORK/h5t_m.ofe"
	grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 10"; print "hdf5 = 1"} {print}' > "$WORK/h5t_a.ofe"
	for c in th m a; do
		(cd "$WORK" && "$OFE" -n 2 "h5t_$c.ofe" > /dev/null)
		ncol=$(head -1 "$WORK/ofe_transient.csv" | awk -F, '{ print NF }')
		k=0
		for q in $(seq 1 "$ncol"); do
			nm=$(head -1 "$WORK/ofe_transient.csv" | awk -F, -v q="$q" '{ s = $q; sub(/ *\[.*/, "", s); print s }')
			fm="%.8e"
			[ "$nm" = iter ] && fm="%d"
			H5FMT="$fm"
			h5v "/transient/$nm" > "$WORK/h5c.txt"
			awk -F, -v q="$q" 'NR > 1 { print $q }' "$WORK/ofe_transient.csv" > "$WORK/csvc.txt"
			r=$(awk -v f="$fm" 'NR == FNR { a[FNR] = sprintf(f, $1 + 0); na = FNR; next } { b[FNR] = sprintf(f, $1 + 0); nb = FNR }
				END { ok = (na > 0) && (na == nb); for (i = 1; i <= na; i++) if (a[i] != b[i]) ok = 0; print ok ? "OK" : "NG" }' "$WORK/h5c.txt" "$WORK/csvc.txt")
			[ "$r" = OK ] && k=$((k + 1))
		done
		if [ "$k" = "$ncol" ] && [ "$ncol" -ge 6 ]; then
			echo "  transient ($c) : /transient has all $ncol columns of ofe_transient.csv with the same numbers : OK"
		else
			echo "  transient ($c) : /transient matches $k of $ncol columns of ofe_transient.csv -> NG" >&2
			status=1
		fi
	done

	# (g) 過渡解析の場のスナップショット (hdf5 = 1 + fieldout = 1)。熱連成 (T、時刻 0 を含む) と静磁場 (Az) で:
	#   ・/field/axis が ofe_transient.csv の t の列と同じ数字 (行と 1 対 1)、属性 axis_name = "time [s]"
	#   ・最後のスナップショットが ofe_field.vtk と同じ数字
	#   ・途中の刻み k のスナップショットが、t_end = k Δt・k 刻みで止めた別の実行の ofe_field.vtk に 1e-10
	#     (刻みの場を作り直す誤り・次の刻みの場や電流を混ぜる誤りはここで落ちる。Δt の 1 ulp の違いがあり得るので相対誤差で見る)
	vtk_node() { awk -v nm="$1" '$1 == "SCALARS" && $2 == nm { f = 1; getline; next } f && /^[A-Z]/ { f = 0 } f && (NF == 1) { print }' "$WORK/ofe_field.vtk"; }
	for c in th m; do
		if [ "$c" = th ]; then src=thermal_transient.ofe; flds="T phi_R_port1"; kk=100; tr="transient = 1 100 0.5"; row=100
		else src=lamination_step.ofe; flds=Az; kk=50; tr="transient = 5e-6 50"; row=49; fi
		sed 's/^analysis = /hdf5 = 1\nfieldout = 1\nanalysis = /' "$SRC/$src" > "$WORK/h5s_$c.ofe"
		awk -v tr="$tr" '/^transient/{ print tr; next } {print}' "$SRC/$src" | sed 's/^analysis = /fieldout = 1\nanalysis = /' > "$WORK/h5s_${c}k.ofe"
		(cd "$WORK" && "$OFE" -n 2 "h5s_${c}k.ofe" > /dev/null) || { echo "  h5s_${c}k : the run failed -> NG" >&2; status=1; }
		for fld in $flds; do vtk_node "$fld" > "$WORK/h5s_vk_$fld.txt"; done
		(cd "$WORK" && "$OFE" -n 2 "h5s_$c.ofe" > /dev/null) || { echo "  h5s_$c : the run failed -> NG" >&2; status=1; }
		# 終了時刻の場を最後のスナップショットに重ねて二重に書かない (VTK の同じ名前の場は 1 つ)
		res=$(awk '$1 == "SCALARS" { n[$2]++ } END { for (k in n) if (n[k] != 1) bad++; printf "%s", (bad == 0) ? "OK" : "NG" }' "$WORK/ofe_field.vtk")
		echo "  transient ($c) : each field appears once in ofe_field.vtk : $res"
		case "$res" in NG*) status=1 ;; esac
		H5FMT="%.8e"
		h5v /field/axis > "$WORK/h5s_ax.txt"
		awk -F, 'NR > 1 { print $1 }' "$WORK/ofe_transient.csv" > "$WORK/h5s_t.txt"
		same_nums "transient ($c) : /field/axis == the t column of ofe_transient.csv" "$WORK/h5s_ax.txt" "$WORK/h5s_t.txt"
		if h5dump -a /field/axis_name "$WORK/ofe_series.h5" 2>/dev/null | grep -q '"time \[s\]"'; then
			echo "  transient ($c) : /field has axis_name = \"time [s]\" : OK"
		else
			echo "  transient ($c) : /field has no axis_name = \"time [s]\" -> NG" >&2; status=1
		fi
		np=$(wc -l < "$WORK/h5s_t.txt")
		for fld in $flds; do
			vtk_node "$fld" > "$WORK/h5s_vl.txt"
			nn=$(wc -l < "$WORK/h5s_vl.txt")
			H5FMT="%.9e"
			h5v "/field/$fld" "$((np - 1)),0" "1,$nn" > "$WORK/h5s_last.txt"
			same_nums "transient ($c) : last field snapshot $fld == ofe_field.vtk" "$WORK/h5s_last.txt" "$WORK/h5s_vl.txt" "%.9e"
			h5v "/field/$fld" "$row,0" "1,$nn" > "$WORK/h5s_mid.txt"
			res=$(awk 'NR == FNR { a[FNR] = $1 + 0; na = FNR; next } { b[FNR] = $1 + 0; nb = FNR }
				END { if ((na == 0) || (na != nb)) { printf "NG (%d / %d values)", na, nb; exit }
				      for (i = 1; i <= na; i++) { d = a[i] - b[i]; if (d < 0) d = -d; if (d > m) m = d; x = (b[i] < 0) ? -b[i] : b[i]; if (x > mx) mx = x }
				      e = (mx > 0) ? m / mx : 1; printf "%s (%d values, %.1e)", (e <= 1e-10) ? "OK" : "NG", na, e }' "$WORK/h5s_mid.txt" "$WORK/h5s_vk_$fld.txt")
			echo "  transient ($c) : snapshot $fld of step $kk == ofe_field.vtk of a run stopped at step $kk : $res"
			case "$res" in NG*) status=1 ;; esac
		done
	done
	# 3 次元渦電流 (A) の過渡解析 : 要素のベクトル J_A のスナップショット ([np][ncell][3]) で同じ 2 つ (最後 == VTK、途中の刻み 5 == 5 刻みで
	# 止めた実行の VTK)。棒の 10 刻み (段差の電圧)
	vtk_vec() { awk -v nm="$1" '$1 == "VECTORS" { f = ($2 == nm); next } f && /^[A-Z]/ { f = 0 } f && (NF == 3) { print $1; print $2; print $3 }' "$WORK/ofe_field.vtk"; }
	grep -v '^#' "$SRC/bar_eddy.ofe" | awk '/^frequency/{next} /^analysis/{print "transient = 2e-4 10"; print "fieldout = 1"} {print}' > "$WORK/h5s_ak.ofe"
	awk '/^transient/{ print "transient = 1e-4 5"; next } {print}' "$WORK/h5s_ak.ofe" > "$WORK/h5s_a5.ofe"
	sed 's/^analysis = /hdf5 = 1\nanalysis = /' "$WORK/h5s_ak.ofe" > "$WORK/h5s_a.ofe"
	(cd "$WORK" && "$OFE" -n 2 h5s_a5.ofe > /dev/null) || { echo "  h5s_a5 : the run failed -> NG" >&2; status=1; }
	vtk_vec J_A > "$WORK/h5s_vk_J.txt"
	(cd "$WORK" && "$OFE" -n 2 h5s_a.ofe > /dev/null) || { echo "  h5s_a : the run failed -> NG" >&2; status=1; }
	vtk_vec J_A > "$WORK/h5s_vl.txt"
	nc=$(($(wc -l < "$WORK/h5s_vl.txt") / 3))
	H5FMT="%.8e"
	h5v /field/axis > "$WORK/h5s_ax.txt"
	awk -F, 'NR > 1 { print $1 }' "$WORK/ofe_transient.csv" > "$WORK/h5s_t.txt"
	same_nums "transient (a) : /field/axis == the t column of ofe_transient.csv" "$WORK/h5s_ax.txt" "$WORK/h5s_t.txt"
	H5FMT="%.9e"
	h5v /field/J_A "9,0,0" "1,$nc,3" > "$WORK/h5s_last.txt"
	same_nums "transient (a) : last field snapshot J_A == ofe_field.vtk" "$WORK/h5s_last.txt" "$WORK/h5s_vl.txt" "%.9e"
	h5v /field/J_A "4,0,0" "1,$nc,3" > "$WORK/h5s_mid.txt"
	res=$(awk 'NR == FNR { a[FNR] = $1 + 0; na = FNR; next } { b[FNR] = $1 + 0; nb = FNR }
		END { if ((na == 0) || (na != nb)) { printf "NG (%d / %d values)", na, nb; exit }
		      for (i = 1; i <= na; i++) { d = a[i] - b[i]; if (d < 0) d = -d; if (d > m) m = d; x = (b[i] < 0) ? -b[i] : b[i]; if (x > mx) mx = x }
		      e = (mx > 0) ? m / mx : 1; printf "%s (%d values, %.1e)", (e <= 1e-10) ? "OK" : "NG", na, e }' "$WORK/h5s_mid.txt" "$WORK/h5s_vk_J.txt")
	echo "  transient (a) : snapshot J_A of step 5 == ofe_field.vtk of a run stopped at step 5 : $res"
	case "$res" in NG*) status=1 ;; esac

	fi
	;;
esac

echo "[input checks] inputs that used to be ignored or misread in silence"
# 黙って読み飛ばされる・読み違える入力を、入力エラー (理由まで assert) か警告 (標準出力と ofe.log の両方) にしたもの。
# どれも「隣の正しい入力」が受理され、警告が 1 件も出ないことを対で見る
g1_add() {	# g1_add <元の .ofe> <出力> <足す行 ("|" 区切り)> : end の手前に足す
	awk -v l="$3" '/^end/ { n = split(l, a, "|"); for (i = 1; i <= n; i++) print a[i] } { print }' "$1" > "$WORK/$2"
}
g1_run() {	# g1_run <.ofe> : 標準出力は g1.out、終了コードは g1_rc
	rm -f "$WORK/ofe.log" "$WORK/ofe.out" "$WORK/ofe_sweep.csv" "$WORK/rlc.csv"
	g1_rc=0
	(cd "$WORK" && "$OFE" -n 1 "$1" > g1.out 2>&1) || g1_rc=$?
}
g1_reject() {	# g1_reject <ラベル> <.ofe> <メッセージの一部>
	g1_run "$2"
	if [ "$g1_rc" -eq 1 ] && grep -q -e "\*\*\* .*$3" "$WORK/g1.out"; then echo "  $1 : rejected -> OK"
	else echo "  $1 : exit $g1_rc, no input error \"$3\" -> NG"; status=1; fi
}
g1_warn() {	# g1_warn <ラベル> <.ofe> <メッセージの一部> : 走って、標準出力とログの両方に警告
	g1_run "$2"
	if [ "$g1_rc" -eq 0 ] && grep -q -e "warning : .*$3" "$WORK/g1.out" && grep -q -e "warning : .*$3" "$WORK/ofe.log"; then
		echo "  $1 : warned -> OK"
	else echo "  $1 : exit $g1_rc, no warning \"$3\" (stdout and ofe.log) -> NG"; status=1; fi
}
g1_quiet() {	# g1_quiet <ラベル> <.ofe> : 走って、警告が 1 件も無い
	g1_run "$2"
	if [ "$g1_rc" -eq 0 ] && ! grep -q "warning :" "$WORK/g1.out" && ! grep -q "warning :" "$WORK/ofe.log"; then
		echo "  $1 : accepted, silent -> OK"
	else echo "  $1 : exit $g1_rc or a spurious warning -> NG"; status=1; fi
}
cp "$SRC/coax_tet.msh" "$SRC/box_tet.msh" "$SRC/plate2d.msh" "$SRC/bar_tet.msh" "$WORK/"
cp "$SRC/nodal_test_p1.ofe" "$SRC/plate2d_dc.ofe" "$SRC/bertotti_core.ofe" "$WORK/"
# 小さい平行平板 (C、εr = 4)
sed -e 's/^xmesh = .*/xmesh = 0 2 1e-3/' -e 's/^ymesh = .*/ymesh = 0 2 1e-3/' -e 's/^zmesh = .*/zmesh = 0 4 0.2e-3/' \
	"$SRC/parallel_plate.ofe" > "$WORK/g1_pp.ofe"
g1_quiet "small parallel plate" g1_pp.ofe

# ---- 大きすぎる格子 (桁あふれ・メモリ不足で異常終了していた) ----
# 分割数の合計が int をあふれる / 節点数の積が int64_t をあふれる (2^21 点の 3 乗 = 2^63) / int の節点番号に入らない
sed 's/^xmesh = .*/xmesh = 0 2147483647 1e-3 6 2e-3/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "cell count beyond int in one direction" g1_a.ofe "too many nodes (3.22123e+10)"
sed 's/^\([xyz]mesh = 0\) .*/\1 2097151 1e-3/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "node count beyond 64-bit integers" g1_a.ofe "too many nodes (9.22337e+18)"
sed 's/^\([xyz]mesh = 0\) .*/\1 1300 1e-3/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "node count beyond int" g1_a.ofe "too many nodes (2.20207e+09)"
# 右辺のノルムが桁あふれする電圧 : 残差が NaN になった所で反復を止め、理由の場所を画面に出す (以前は上限まで黙って回った)
g1_nan() {	# g1_nan <ラベル> <.ofe>
	g1_run "$2"
	g1_it=$(awk '/NOT converged/ { print $2; exit }' "$WORK/ofe.log")
	if [ "$g1_rc" -eq 1 ] && [ "${g1_it:-9999}" -le 2 ] && grep -q "\*\*\* solver error : see the end of ofe.log" "$WORK/g1.out"; then
		echo "  $1 : stopped at iteration $g1_it, the screen names the log -> OK"
	else echo "  $1 : exit $g1_rc, iterations ${g1_it:-none} (expected at most 2) -> NG"; status=1; fi
}
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "voltage = 1e200"
g1_nan "residual that is not a number (CG)" g1_a.ofe
g1_add "$SRC/bar_eddy.ofe" g1_a.ofe "voltage = 1e200"
g1_nan "residual that is not a number (COCG)" g1_a.ofe
# 確保の失敗 : 2700 万節点 (行列 9.7 GB) を仮想記憶 1.5 GB で走らせる。**制限なしでは走らせないこと** (本当に確保しにいく)。
# macOS は ulimit -v を守らず、Windows には無いので Linux だけ
if [ "$(uname -s)" = Linux ]; then
	sed 's/^\([xyz]mesh = 0\) .*/\1 300 1e-3/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
	rm -f "$WORK/ofe.log"
	g1_rc=0
	(cd "$WORK" && ulimit -v 1500000 && "$OFE" -n 1 g1_a.ofe > g1.out 2>&1) || g1_rc=$?
	if [ "$g1_rc" -eq 1 ] && grep -q "\*\*\* out of memory : cannot allocate" "$WORK/g1.out" \
	 && grep -q "\*\*\* out of memory : cannot allocate" "$WORK/ofe.log"; then
		echo "  matrix larger than the memory : an error with the size (stdout and ofe.log), not a crash -> OK"
	else echo "  matrix larger than the memory : exit $g1_rc, no \"out of memory\" error -> NG"; status=1; fi
fi

# ---- 書式 ----
sed 's/^analysis = .*/analysis=C R/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_warn "line without spaces around =" g1_a.ofe "line ignored .* : analysis=C R"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "voltage 5"
g1_warn "line without =" g1_a.ofe "line ignored .* : voltage 5"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "anisoesp = 2 1 1 9"
g1_warn "unknown key" g1_a.ofe "unknown key ignored : anisoesp"
sed 's/^title = .*/title =/' "$WORK/g1_pp.ofe" | awk '{ print } /^end/ { print "text after the end line" }' > "$WORK/g1_a.ofe"
g1_quiet "empty title, text after end" g1_a.ofe
g1_quiet "nodal_test_p1 (its anisoeps is a known key)" nodal_test_p1.ofe
g1_n=$(cat "$SRC"/*.ofe | grep -c '^anisoepsr' || true)
if [ "$g1_n" -eq 0 ]; then echo "  no sample uses the unknown key anisoepsr -> OK"
else echo "  $g1_n samples use the unknown key anisoepsr -> NG"; status=1; fi

# 警告の表 (64 件) が溢れても落ちず、後から出る setup() の警告もログに残る
sed 's/^region = 1 2/region = 3 2/' "$SRC/coax_tet.ofe" | sed 's/^analysis = .*/analysis = C/' \
	| awk '/^end/ { for (i = 0; i < 70; i++) print "g1_key" i " = 1" } { print }' > "$WORK/g1_a.ofe"
g1_warn "70 unknown keys" g1_a.ofe "unknown key ignored : g1_key62"
if grep -q "too many warnings" "$WORK/ofe.log" && grep -q "no element of the mesh has the physical tag 3" "$WORK/ofe.log"; then
	echo "  70 unknown keys : the setup warning is still in ofe.log -> OK"
else echo "  70 unknown keys : the setup warning is lost -> NG"; status=1; fi

# ---- 数値 ----
sed -e 's/^material = .*/material = 1.0 0/' -e 's/^analysis = .*/analysis = R/' "$WORK/g1_pp.ofe" > "$WORK/g1_r.ofe"
g1_add "$WORK/g1_r.ofe" g1_a.ofe "tand = 2 0.02|frequency = 1GHz"
g1_reject "frequency = 1GHz" g1_a.ofe 'invalid number "1GHz" in the line : frequency = 1GHz'
# 0 と読んでも解ける欄 : メッセージだけでなく、止まることを見る
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "temperature = 20C"
g1_reject "temperature = 20C" g1_a.ofe 'invalid number "20C"'
g1_add "$WORK/g1_r.ofe" g1_a.ofe "tand = 2 0.02|frequency = +1.0E9"
g1_quiet "frequency = +1.0E9" g1_a.ofe
sed 's/^material = .*/material = nan 0/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "material = nan 0" g1_a.ofe 'invalid number "nan"'
sed 's/^solver = .*/solver = 1e4 500.0 1e-10/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_quiet "solver = 1e4 500.0 1e-10 (integral values)" g1_a.ofe
sed 's/^solver = .*/solver = 20000.5 500 1e-10/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "solver = 20000.5 (not an integer)" g1_a.ofe 'invalid integer "20000.5"'
sed 's/^solver = .*/solver = 1e10 500 1e-10/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "solver = 1e10 (out of the int range)" g1_a.ofe 'invalid integer "1e10"'

# ---- 長い行・長い名前 ----
g1_long=$(awk 'BEGIN { for (i = 0; i < 9000; i++) printf "a" }')
sed "s/^title = .*/title = $g1_long/" "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_warn "title of 9000 characters" g1_a.ofe "title is too long"
# 3 バイトの文字だけの表題 (先頭 2 バイト + 3 x 3000) : 8191 バイトに収まる文字の切れ目は 2 + 3 x 2729 = 8189
g1_jp=$(awk 'BEGIN { printf "aa"; for (i = 0; i < 3000; i++) printf "あ" }')
sed '/^title/d' "$WORK/g1_pp.ofe" | awk -v t="$g1_jp" '{ print } NR == 1 { print "title = " t }' > "$WORK/g1_a.ofe"
g1_warn "title is not cut inside a UTF-8 character" g1_a.ofe "title is too long and was cut to 8189 bytes"
sed "s/^mesh = .*/mesh = $g1_long.msh/" "$SRC/nodal_test_p1.ofe" > "$WORK/g1_a.ofe"
g1_reject "mesh file name of 9000 characters" g1_a.ofe "file name is too long"
{ echo "$g1_long$g1_long 1 0"; cat "$WORK/g1_pp.ofe"; } > "$WORK/g1_a.ofe"
g1_reject "first word of 18000 characters" g1_a.ofe "not OpenFEM data"
# 600 点の折れ線 f = 100 t : 最後の刻みの電流は 60 ms で 6 A (以前は 499 点で黙って切れて 4.98 A)
sed -e 's/^xmesh = .*/xmesh = 0 1 1e-3/' -e 's/^ymesh = .*/ymesh = 0 2 0.05e-3 2 0.25e-3 2 0.30e-3/' "$SRC/plate_line_dc.ofe" > "$WORK/g1_dc.ofe"
g1_add "$WORK/g1_dc.ofe" g1_a.ofe "transient = 0.06 6|$(awk 'BEGIN { printf "waveform ="; for (i = 0; i <= 600; i++) printf " %.4f %.2f", i * 1e-4, i * 0.01 }')"
g1_quiet "waveform with 601 points" g1_a.ofe
compare "waveform with 601 points : I at the last step [A]" "$(tail -n 1 "$WORK/ofe_transient.csv" | cut -d, -f2)" 6.0 1e-9

# ---- 形状・材料 ----
sed 's/^geometry = 2 1/geometry = 2 31/' "$WORK/g1_pp.ofe" > "$WORK/g1_a.ofe"
g1_reject "geometry with shape 31" g1_a.ofe "geometry #1 : unsupported shape number 31"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "conductor = -1 5 0 1e-3 0 1e-3 0 0"
g1_reject "conductor with shape 5" g1_a.ofe "conductor #3 : unsupported shape number 5"
for g1_s in 2 11 12 13; do
	g1_add "$WORK/g1_pp.ofe" g1_a.ofe "geometry = 2 $g1_s 0 1e-3 0 1e-3 0 0.2e-3|conductor = -1 $g1_s 0.4e-3 0.6e-3 0.4e-3 0.6e-3 0.05e-3 0.15e-3"
	g1_quiet "shape $g1_s" g1_a.ofe
done
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "geometry = 1 1 0 1e-3 0 1e-3 0 0.1e-3"
g1_reject "geometry with material 1 (PEC)" g1_a.ofe "material 1 (PEC) is reserved"
sed 's/^region = .*/region = 1 1/' "$SRC/nodal_test_p1.ofe" > "$WORK/g1_a.ofe"
g1_reject "region with material 1 (PEC)" g1_a.ofe "material 1 (PEC) is reserved"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "geometry = 0 1 0 1e-3 0 1e-3 0 0.1e-3"
g1_quiet "geometry with material 0 (vacuum)" g1_a.ofe
# 固有値 5, -1, -1 / 非対角が zx だけ (行列式だけで落ちる) / 正定値のテンソル
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "anisoeps = 2 1 1 1 2 2 2"
g1_reject "indefinite anisoeps (eigenvalues 5 -1 -1)" g1_a.ofe "not positive definite"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "anisoeps = 2 4 4 4 0 0 9"
g1_reject "indefinite anisoeps (zx only)" g1_a.ofe "not positive definite"
g1_add "$WORK/g1_dc.ofe" g1_a.ofe "material = 1.0 0|anisomur = 2 4 4 4 9 0 0"
g1_reject "indefinite anisomur (xy only)" g1_a.ofe "anisomur : the tensor of material 2 is not positive definite"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "anisoeps = 2 4 4 4 1 -1 3|tand = 2 0"
g1_quiet "positive definite anisoeps" g1_a.ofe
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "debye = 2 2 8 1e-9|anisoeps = 2 4 4 4|frequency = 1e8"
g1_reject "anisoeps and debye on one material" g1_a.ofe "cannot have both anisoeps and a dispersion"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "debye = 2 2 8 1e-9|material = 2.0 0|anisoeps = 3 4 4 4|frequency = 1e8"
g1_quiet "anisoeps and debye on different materials" g1_a.ofe

# ---- 非構造格子で抜けていた検査 ----
grep -v '^tline' "$SRC/coax_tet.ofe" | sed 's/^analysis = .*/analysis = L/' > "$WORK/g1_a.ofe"
g1_reject "analysis L on a mesh without tline" g1_a.ofe "analysis L requires the tline key"
sed 's/^mesh = .*/mesh = bar_tet_c.msh/; s/^analysis = .*/analysis = A R/; s/^frequency = .*/frequency = 1e3/' "$SRC/bar_eddy.ofe" > "$WORK/g1_ar.ofe"
cp "$SRC/bar_tet_c.msh" "$WORK/"
g1_quiet "analysis A R without tline" g1_ar.ofe
g1_add "$WORK/g1_ar.ofe" g1_a.ofe "tline = X"
g1_warn "analysis A R with tline (R would be in parallel with R(f))" g1_a.ofe "tline with analysis A and R"
sed 's/^analysis = .*/analysis = C/' "$SRC/coax_tet.ofe" > "$WORK/g1_cx.ofe"
g1_quiet "coax_tet, analysis C" g1_cx.ofe
sed 's/^region = 1 2/region = 3 2/' "$WORK/g1_cx.ofe" > "$WORK/g1_a.ofe"
g1_warn "region tag that is not in the mesh" g1_a.ofe "no element of the mesh has the physical tag 3"
g1_warn "volume tag without a region line" g1_a.ofe "elements with the physical tag 1 have no region line"
sed 's/^region = 1 2/region = 1 0/' "$WORK/g1_cx.ofe" > "$WORK/g1_a.ofe"
g1_quiet "vacuum stated with region = 1 0" g1_a.ofe
grep -v '^region' "$SRC/plate2d_dc.ofe" > "$WORK/g1_a.ofe"
g1_warn "2-D mesh, tag without a region line" g1_a.ofe "elements with the physical tag 1 have no region line"
if grep -q "physical tag 1[01]" "$WORK/g1.out"; then echo "  2-D mesh : warned about the electrodes -> NG"; status=1; fi
g1_quiet "plate2d_dc (the electrodes have no region line)" plate2d_dc.ofe
for g1_k in "bh = 2 100 0.5:the bh key needs" "ja = 2 1.6e6 1100 1.6e-3 400 0.2:the ja key needs" "currentsweep = 1 2:currentsweep" \
	"bertotti = 2 200 2 1.5:bertotti (iron loss) requires analysis M"; do
	g1_add "$WORK/g1_cx.ofe" g1_a.ofe "${g1_k%%:*}"
	g1_reject "analysis C on a mesh + ${g1_k%% *}" g1_a.ofe "${g1_k#*:}"
done
g1_add "$SRC/bar_eddy.ofe" g1_a.ofe "currentsweep = 1 2 3"
g1_reject "analysis A + currentsweep" g1_a.ofe "currentsweep"
g1_add "$SRC/bar_eddy.ofe" g1_a.ofe "bertotti = 2 200 2 1.5"
g1_reject "analysis A + bertotti" g1_a.ofe "bertotti (iron loss) requires analysis M"
sed 's/^analysis = .*/analysis = F/' "$SRC/plate2d_dc.ofe" > "$WORK/g1_f.ofe"
g1_add "$WORK/g1_f.ofe" g1_a.ofe "frequency = 1e3|bertotti = 2 200 2 1.5"
g1_reject "analysis F on triangles + bertotti" g1_a.ofe "bertotti (iron loss) requires analysis M"
g1_add "$SRC/bar_eddy.ofe" g1_a.ofe "bh = 2 100 0.5|ja = 2 1.6e6 1100 1.6e-3 400 0.2|transient = 1e-4 1"
g1_reject "analysis A, bh and ja on one material" g1_a.ofe "cannot have both bh and ja"
g1_add "$SRC/edge_test.ofe" g1_a.ofe "bh = 2 100 0.5"
g1_reject "analysis E + bh" g1_a.ofe "supports linear materials only"
g1_add "$SRC/plate2d_dc.ofe" g1_a.ofe "bertotti = 2 200 2 1.5"
g1_reject "bertotti on triangles without frequency" g1_a.ofe "bertotti (iron loss) requires the frequency key"
g1_add "$SRC/plate2d_dc.ofe" g1_a.ofe "bertotti = 2 200 2 1.5|frequency = 50"
g1_quiet "bertotti on triangles with frequency" g1_a.ofe

# ---- 読まれないキー ----
g1_add "$WORK/g1_cx.ofe" g1_a.ofe "awall = 77|geometry = 2 1 0 1 0 1 0 1|japrobe = 0 0 0"
g1_warn "geometry with mesh" g1_a.ofe "not read with the mesh key"
g1_warn "awall with analysis C" g1_a.ofe "only read by analysis A"
g1_warn "japrobe with analysis C on a mesh" g1_a.ofe "japrobe has no effect"
for g1_k in "xmesh = 0 1 1" "conductor = 0 1 0 1 0 1 0 1"; do
	g1_add "$WORK/g1_cx.ofe" g1_a.ofe "$g1_k"
	g1_warn "${g1_k%% *} with mesh" g1_a.ofe "not read with the mesh key"
done
g1_add "$WORK/g1_cx.ofe" g1_a.ofe "javector = 1|currentsweep2 = 1 2"
g1_reject "analysis C on a mesh + currentsweep2" g1_a.ofe "currentsweep2"
g1_add "$WORK/g1_cx.ofe" g1_a.ofe "javector = 1"
g1_warn "javector with analysis C on a mesh" g1_a.ofe "javector has no effect"
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "region = 1 2|gauge = 1|tand = 2 0.02|frequency = 1e6"
g1_warn "region without mesh" g1_a.ofe "no effect without the mesh key"
g1_warn "gauge with analysis C" g1_a.ofe "only read by analysis A"
g1_add "$WORK/g1_pp.ofe" g1_b.ofe "electrode = 10 0"
g1_warn "electrode without mesh" g1_b.ofe "no effect without the mesh key"
g1_warn "tand with analysis C alone" g1_a.ofe "tand (material 2) is not read"
g1_add "$WORK/g1_r.ofe" g1_a.ofe "conductorsigma = 1 5.8e7|tand = 2 0.02|frequency = 1e6"
g1_warn "conductorsigma without tline" g1_a.ofe "conductorsigma (conductor 1) is not read"
g1_add "$WORK/g1_cx.ofe" g1_a.ofe "conductorsigma = 1 5.8e7|conductortempco = 1 0.004|temperature = 120"
g1_warn "conductorsigma on a 3-D mesh with tline" g1_a.ofe "conductorsigma (conductor 1) is not read"
g1_warn "conductortempco on a 3-D mesh with conductorsigma" g1_a.ofe "conductortempco .* scales"
g1_add "$WORK/g1_dc.ofe" g1_a.ofe "conductortempco = 1 0.004|temperature = 120"
g1_quiet "conductorsigma / conductortempco with tline (Rs)" g1_a.ofe
sed 's/^ymesh = .*/ymesh = 0 2 0.05e-3 2 0.25e-3 2 0.30e-3/' "$SRC/plate_line_bh_ac.ofe" > "$WORK/g1_bac.ofe"
g1_add "$WORK/g1_bac.ofe" g1_a.ofe "bhtempco = 2 -0.002|temperature = 120"
g1_quiet "bhtempco with analysis F" g1_a.ofe
g1_add "$WORK/g1_pp.ofe" g1_a.ofe "bhtempco = 2 -0.002|temperature = 120"
g1_warn "bhtempco with analysis C" g1_a.ofe "only analysis M / F / A read"
sed 's/^solver = .*/solver = 1000 100 1e-5/' "$SRC/bar_eddy.ofe" > "$WORK/g1_be3.ofe"
g1_add "$WORK/g1_be3.ofe" g1_a.ofe "bh = 2 1e3 1.25e-3|bh = 2 1e6 1.25|nlsolver = 20 1e-3 1|bhtempco = 2 -0.002|temperature = 120"
g1_quiet "bhtempco / awall with analysis A" g1_a.ofe

# ---- 掃引 ----
g1_add "$WORK/g1_dc.ofe" g1_a.ofe "transient = 0.01 2|frequencysweep = 10 20"
g1_reject "analysis M, transient + frequencysweep" g1_a.ofe "transient with analysis M cannot be combined with frequencysweep"
sed 's/^frequency = .*/frequencysweep = 50 100/' "$SRC/bertotti_core.ofe" > "$WORK/g1_be.ofe"
g1_quiet "frequencysweep with bertotti" g1_be.ofe
cp "$WORK/ofe_sweep.csv" "$WORK/g1_be.csv"
g1_h=$(head -n 1 "$WORK/g1_be.csv" | tr -d '\r')
if [ "$g1_h" = "frequency [Hz],Pfe(1)" ]; then echo "  ofe_sweep.csv has a Pfe column -> OK"
else echo "  ofe_sweep.csv header \"$g1_h\" has no Pfe column -> NG"; status=1; fi
for g1_f in 50 100; do
	sed "s/^frequency = .*/frequency = $g1_f/" "$SRC/bertotti_core.ofe" > "$WORK/g1_a.ofe"
	g1_run g1_a.ofe
	(cd "$WORK" && "$OFE_POST" > /dev/null) || status=1
	compare "Pfe in the sweep == a separate run at $g1_f Hz [W/m]" \
		"$(awk -F, -v f="$g1_f" '(NR > 1) && ($1 + 0 == f) { sub(/\r$/, ""); print $2 }' "$WORK/g1_be.csv")" "$(value_of Pfe)" 1e-8
done
sed 's/^frequencysweep = .*/frequencysweep = 1e9 2e9/' "$SRC/sweep_plate.ofe" > "$WORK/g1_a.ofe"
g1_quiet "frequencysweep of a dispersive material" g1_a.ofe
if grep -q "Pfe" "$WORK/ofe_sweep.csv"; then echo "  a sweep without bertotti has a Pfe column -> NG"; status=1; fi
sed 's/^bertotti/#bertotti/' "$WORK/g1_be.ofe" > "$WORK/g1_a.ofe"
g1_warn "frequencysweep with nothing that depends on it" g1_a.ofe "frequencysweep has no effect"
# HDF5 / MPI のビルドなら /sweep/Pfe と分散した掃引も (無効なビルドでは飛ばす)
if command -v h5dump > /dev/null 2>&1; then
	g1_add "$WORK/g1_be.ofe" g1_a.ofe "hdf5 = 1"
	g1_run g1_a.ofe
	if ! grep -q "needs a build with HDF5" "$WORK/g1.out"; then
		g1_n=$(h5dump -d /sweep/Pfe -m "%.8e" -y -w 1 -A 0 "$WORK/ofe_series.h5" 2>/dev/null | sed -n '/DATA {/,/}/p' \
			| tr -d ' ,' | grep -E '^[0-9]' | tr '\n' ' ' || true)
		g1_h=$(awk -F, 'NR > 1 { printf "%s ", $2 }' "$WORK/g1_be.csv")
		if [ -n "$g1_h" ] && [ "$g1_n" = "$g1_h" ]; then echo "  /sweep/Pfe == ofe_sweep.csv -> OK"
		else echo "  /sweep/Pfe \"$g1_n\" != ofe_sweep.csv \"$g1_h\" -> NG"; status=1; fi
	fi
fi
if command -v mpirun > /dev/null 2>&1; then
	# [mpi] 節と同じ設定 (root での起動とスロット数)
	export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
	export OMPI_MCA_rmaps_base_oversubscribe=1
	export PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
	rm -f "$WORK/ofe_sweep.csv"
	g1_n=$( (cd "$WORK" && mpirun -np 2 "$OFE" -n 1 g1_be.ofe 2>&1) || true)
	case "$g1_n" in
	*"built without MPI"*) ;;
	*)
		if cmp -s "$WORK/g1_be.csv" "$WORK/ofe_sweep.csv"; then echo "  np = 2 : the Pfe column is byte-identical -> OK"
		else echo "  np = 2 : ofe_sweep.csv differs from the serial run -> NG"; status=1; fi
		;;
	esac
fi

# ofe.out の表題は 255 バイト。文字の途中で切ると rlc.csv が UTF-8 として読めなくなる ("a" + 3 バイトの文字 100 個 -> 253 バイト)
awk 'BEGIN { for (i = 0; i < 100; i++) s = s "\343\201\202"; print "OpenFEM 1 0"; print "title = a" s }
	/^(OpenFEM|title)/ { next } { print }' "$SRC/resistor_bar.ofe" > "$WORK/g1_t255.ofe"
if (cd "$WORK" && "$OFE" -n 1 g1_t255.ofe > /dev/null 2>&1 && "$OFE_POST" > /dev/null 2>&1); then :; fi
g1_n=$(head -1 "$WORK/rlc.csv" | LC_ALL=C tr -cd '\343' | wc -c | tr -d ' ')
g1_m=$(head -1 "$WORK/rlc.csv" | LC_ALL=C tr -cd '\343\201\202' | wc -c | tr -d ' ')
if [ "$g1_n" = 84 ] && [ "$g1_m" = 252 ]; then g1_r=OK; else g1_r=NG; status=1; fi
echo "  a long title is cut between characters in rlc.csv : $g1_n characters, $g1_m bytes (expected 84, 252) -> $g1_r"

echo "[malformed meshes] inverted elements, unsupported types, short lines and bad counts stop with a reason"
# 組み立ては裏返った要素を、読み手は読めない行・型を飛ばすので、弾かないと穴のあいた格子の誤答が
# 「normal end」で出る。弾かれ方は**終了コード 1 と理由** (シグナルで落ちるのは NG) まで見る
g2_run() {	# g2_run <ofe> : 出力は $WORK/g2_out.txt、終了コードは g2_rc
	g2_rc=0
	(cd "$WORK" && "$OFE" -n 1 "$1" > g2_out.txt 2>&1) || g2_rc=$?
}
g2_reject() {	# g2_reject <ラベル> <格子> <理由> [元の ofe]
	sed "s/^mesh = .*/mesh = $2/" "$SRC/${4:-box_tet}.ofe" > "$WORK/g2.ofe"
	g2_run g2.ofe
	if [ "$g2_rc" -eq 1 ] && grep -q "$3" "$WORK/g2_out.txt"; then
		echo "  $1 : rejected -> OK"
	else
		echo "  $1 : exit code $g2_rc, reason not found ($3) -> NG" >&2; status=1
	fi
}
g2_accept() {	# g2_accept <ラベル> <格子> [元の ofe] : 警告なしで解けて C が閉形式と一致すること
	sed "s/^mesh = .*/mesh = $2/" "$SRC/${3:-box_tet}.ofe" > "$WORK/g2.ofe"
	rm -f "$WORK/rlc.csv" "$WORK/ofe.out"
	g2_run g2.ofe
	if [ "$g2_rc" -ne 0 ] || grep -q -e '\*\*\*' "$WORK/g2_out.txt" "$WORK/ofe.log"; then
		echo "  $1 : exit code $g2_rc or a warning -> NG" >&2; status=1
	fi
	(cd "$WORK" && "$OFE_POST" > /dev/null 2>&1) || true
	compare "$1 : C [F]" "$(value_of C)" 1.770838e-13 1e-6
}
g2_move() {	# g2_move <元の格子> <節点> <x> <y> <z> <出力> : 節点を 1 個動かす
	awk -v n="$2" -v x="$3" -v y="$4" -v z="$5" '/^\$Nodes/ { f = 1 } /^\$EndNodes/ { f = 0 }
		f && (NF == 4) && ($1 == n) { print n, x, y, z; next } { print }' "$SRC/$1" > "$WORK/$6"
}

# 桁あふれする座標 (scanf は 1e308 も読む。反復解法が NaN のまま上限まで回っていた)
g2_move box_hex.msh 83 0.05e-3 1e308 0.01333e-3 g2_big.msh
g2_reject "coordinate that overflows" g2_big.msh "invalid coordinates of node 83 " box_hex

# (a) 裏返った要素。場は 1 次元なので、動かし方が小さければ C は厳密なまま
g2_move box_hex.msh 83 0.05e-3 0.05e-3 0.01333e-3 g2_hf.msh
g2_reject "8-node hexahedra, folded" g2_hf.msh "hexahedron .* is degenerate or inverted" box_hex
g2_move box_hex.msh 83 0.24e-3 0.26e-3 0.06e-3 g2_hm.msh
g2_accept "8-node hexahedra, mildly distorted" g2_hm.msh box_hex
g2_move box_hex2.msh 341 0.15e-3 0.15e-3 3.3333333333333333e-05 g2_h2f.msh
g2_reject "27-node hexahedra, folded" g2_h2f.msh "hexahedron .* is degenerate or inverted" box_hex2
g2_move box_hex2.msh 341 0.24e-3 0.26e-3 3.3333333333333333e-05 g2_h2m.msh
g2_accept "27-node hexahedra, mildly curved" g2_h2m.msh box_hex2
g2_move box_prism.msh 57 0.05e-3 0.05e-3 0.01333e-3 g2_pf.msh
g2_reject "6-node prisms, folded" g2_pf.msh "prism .* is degenerate or inverted" box_prism
# 要素の内側の節点 (内部にある最初の節点) を x, y とも 0.45 mm 動かす。高次の角柱・六面体とピラミッド
g2_inner() {	# g2_inner <元の格子> <出力>
	awk '/^\$Nodes/ { f = 1 } /^\$EndNodes/ { f = 0 }
		f && (NF == 4) && !d && ($2 > 1e-5) && ($2 < 0.99e-3) && ($3 > 1e-5) && ($3 < 0.99e-3) && ($4 > 1e-6) && ($4 < 0.199e-3) {
			print $1, $2 + (($2 < 0.5e-3) ? 0.45e-3 : -0.45e-3), $3 + (($3 < 0.5e-3) ? 0.45e-3 : -0.45e-3), $4; d = 1; next } { print }' "$SRC/$1" > "$WORK/$2"
}
g2_inner box_prism2.msh g2_p2f.msh
g2_reject "18-node prisms, folded" g2_p2f.msh "prism .* is degenerate or inverted" box_prism2
g2_inner box_prism3.msh g2_p3f.msh
g2_reject "40-node prisms, folded" g2_p3f.msh "prism .* is degenerate or inverted" box_prism2
g2_inner box_hex6.msh g2_h6f.msh
g2_reject "343-node hexahedra, folded" g2_h6f.msh "hexahedron .* is degenerate or inverted" box_hex2
g2_inner box_pyr.msh g2_yf.msh
g2_reject "pyramids, folded" g2_yf.msh "pyramid .* is degenerate or inverted" box_pyr
# 断面 2 次元の曲がった三角形 (要素 1 の辺の中間節点を 厚さ方向に 1 um 動かす。|det J| で積分すると黙って誤答)
awk '/^\$Nodes/ { f = 1 } /^\$EndNodes/ { f = 0 } f && (NF == 4) && ($1 == 1356) { print $1, $2, $3, $4 - 1e-6; next } { print }' \
	"$SRC/plate2d_p2.msh" > "$WORK/g2_t2f.msh"
g2_reject "6-node triangles, folded (2-D)" g2_t2f.msh "triangle .* is degenerate or inverted" plate2d_p2
# 節点の並びが逆 (det J が全部負) の要素は正しい入力
awk '($2 == 5) && (NF == 13) { print $1, $2, $3, $4, $5, $10, $11, $12, $13, $6, $7, $8, $9; next } { print }' \
	"$SRC/box_hex.msh" > "$WORK/g2_hneg.msh"
g2_accept "8-node hexahedra in the reversed node order" g2_hneg.msh box_hex

# (b) $Entities の数に上限が無いこと (物理タグつきの点を 5000 個足す。体積は表の最後に並ぶ)
awk '/^\$Entities/ { print; getline; print $1 + 5000, $2, $3, $4
		for (i = 0; i < 5000; i++) print 100000 + i, "0 0 0 1 77"; next } { print }' \
	"$SRC/box_tet_41.msh" > "$WORK/g2_ent41.msh"
g2_accept "Gmsh 4.1 with 5000 more entities" g2_ent41.msh
awk '/^\$Entities/ { print; getline; print $1 + 5000, $2, $3, $4
		for (i = 0; i < 5000; i++) print 100000 + i, "1 77"; next } { print }' \
	"$SRC/box_3.msh" > "$WORK/g2_ent3.msh"
g2_accept "Gmsh 3.0 with 5000 more entities" g2_ent3.msh
# 電極の面が 9 個目の物理グループとして電極に入っていても電極のままであること (以前は 8 個を越えた分が黙って落ちた)
awk '/^\$Entities/ { e = 1 } /^\$EndEntities/ { e = 0 }
	e && (NF == 10) && ($9 == 10) { print $1, $2, $3, $4, $5, $6, $7, "9 71 72 73 74 75 76 77 78 10 0"; next } { print }' \
	"$SRC/box_tet_41.msh" > "$WORK/g2_ent9.msh"
g2_accept "an electrode face in nine physical groups (4.1)" g2_ent9.msh

# (c) 対応しない面・体積の要素型は弾き、点・線分は黙って飛ばす
g2_add22() {	# g2_add22 <出力> <足す要素の行 ("/" 区切り)>
	awk -v add="$2" '/^\$Elements/ { print; getline; n = split(add, a, "/"); print $1 + n
		for (i = 1; i <= n; i++) print a[i]; next } { print }' "$SRC/box_tet.msh" > "$WORK/$1"
}
g2_add22 g2_t14.msh "90001 14 2 1 1 1 2 3 4 5 6 7 8 9 10 11 12 13 14"
g2_reject "14-node pyramids (2.2)" g2_t14.msh "element type 14 is not supported"
g2_add22 g2_t20.msh "90001 20 2 10 1 1 2 3 4 5 6 7 8 9"
g2_reject "incomplete cubic triangles (2.2)" g2_t20.msh "element type 20 is not supported"
g2_add22 g2_low.msh "90001 15 2 5 1 1/90002 1 2 5 1 1 2/90003 8 2 5 1 1 2 3/90004 26 2 5 1 1 2 3 4/90005 62 2 5 1 1 2 3 4 5 6 7/90006 15 0 1"
g2_accept "points and lines are skipped (2.2)" g2_low.msh
awk '/^\$Elements/ { print; getline; print $1 + 1, $2 + 1, $3, $4; print "3 1 14 1"
		print "90001 1 2 3 4 5 6 7 8 9 10 11 12 13 14"; next } { print }' "$SRC/box_tet_41.msh" > "$WORK/g2_t14_41.msh"
g2_reject "14-node pyramids (4.1)" g2_t14_41.msh "element type 14 is not supported"
awk '/^\$Elements/ { print; getline; print $1 + 1, $2 + 1, $3, $4; print "1 1 62 1"
		print "90001 1 2 3 4 5 6 7"; next } { print }' "$SRC/box_tet_41.msh" > "$WORK/g2_low_41.msh"
g2_accept "lines are skipped (4.1)" g2_low_41.msh
awk '/^\$Elements/ { print; getline; print $1 + 1; print "90001 14 1 14 1 2 3 4 5 6 7 8 9 10 11 12 13 14"; next } { print }' \
	"$SRC/box_3.msh" > "$WORK/g2_t14_3.msh"
g2_reject "14-node pyramids (3.0)" g2_t14_3.msh "element type 14 is not supported"
# バイナリ (2.2) : 節点 4 個 (座標 0) と、読み飛ばす 6 次の線分 (型 62)・型 14 のブロックだけの小さなファイル
g2_z8='\000\000\000\000\000\000\000\000'
g2_bin() {	# g2_bin <最初の節点番号 (int32 の 8 進)> : 節点の節まで
	printf '$MeshFormat\n2.2 1 8\n\001\000\000\000\n$EndMeshFormat\n$Nodes\n4\n'
	for i in "$1" '\002\000\000\000' '\003\000\000\000' '\004\000\000\000'; do
		printf "$i$g2_z8$g2_z8$g2_z8"
	done
	printf '\n$EndNodes\n$Elements\n2\n'
}
{ g2_bin '\001\000\000\000'; printf '\076\000\000\000\001\000\000\000\000\000\000\000\001\000\000\000'
	printf "$g2_z8$g2_z8$g2_z8\\000\\000\\000\\000"; printf '\016\000\000\000\001\000\000\000\000\000\000\000'; } > "$WORK/g2_t14_b.msh"
g2_reject "14-node pyramids after a skipped line (binary 2.2)" g2_t14_b.msh "element type 14 is not supported"

# (d) 節点の足りない要素の行
awk '($1 == 257) && ($2 == 4) { print $1, $2, $3, $4, $5, $6, $7, $8; next } { print }' "$SRC/box_tet.msh" > "$WORK/g2_short.msh"
g2_reject "element line without its last node" g2_short.msh "element 257 of type 4 has only 3 of 4 nodes"
g2_add22 g2_short2.msh "90001 4 2"
g2_reject "element line cut after the tag count" g2_short2.msh "the line of element 1 is too short"
g2_add22 g2_ntag.msh "90001 4 -100000 1 1 1 2 3 4"
g2_reject "negative tag count" g2_ntag.msh "the line of element 1 is too short"

# (e) 節点番号・個数の壊れたファイルと途中で切れたファイル (以前はシグナルで落ちるか、理由なしで止まった)
awk '/^\$Nodes/ { print; getline; print; getline; $1 = -100000 } { print }' "$SRC/box_tet.msh" > "$WORK/g2_neg.msh"
g2_reject "negative node number (2.2)" g2_neg.msh "invalid node number -100000"
g2_bin '\300\275\360\377' > "$WORK/g2_neg_b.msh"
g2_reject "negative node number (binary 2.2)" g2_neg_b.msh "invalid node number -1000000"
awk '/^\$Nodes/ { print; getline; print $1, $2, $3, "99999999999"; next } { print }' "$SRC/box_tet_41.msh" > "$WORK/g2_mx.msh"
g2_reject "maxNodeTag = 99999999999 (4.1)" g2_mx.msh "invalid maximum node number 99999999999"
awk '/^\$Nodes/ { print; getline; print $1, "8589934592", $3, $4; next } { print }' "$SRC/box_tet_41.msh" > "$WORK/g2_nn.msh"
g2_reject "numNodes = 2^33 (4.1)" g2_nn.msh "too many nodes (8589934592)"
awk '/^\$Nodes/ { print; getline; print $1 + 1, $2, $3, $4; print "2 1 0 -100000000"; next } { print }' "$SRC/box_tet_41.msh" > "$WORK/g2_cnt.msh"
g2_reject "negative node block count (4.1)" g2_cnt.msh "truncated or malformed in .Nodes"
for g2_f in box_tet:2.2 box_tet_41:4.1 box_3:3.0; do
	awk '{ print } /^\$Nodes/ { f = 1 } f && (++n > 40) { exit }' "$SRC/${g2_f%:*}.msh" > "$WORK/g2_cutn.msh"
	awk '{ print } /^\$Elements/ { f = 1 } f && (++n > 40) { exit }' "$SRC/${g2_f%:*}.msh" > "$WORK/g2_cute.msh"
	g2_r="truncated or malformed in .Nodes"
	[ "$g2_f" = box_3:3.0 ] && g2_r="cannot parse node"
	g2_reject "file cut inside \$Nodes (${g2_f#*:})" g2_cutn.msh "$g2_r"
	g2_reject "file cut inside \$Elements (${g2_f#*:})" g2_cute.msh "truncated or malformed in .Elements"
done
# 最後の節点番号の途中 (567 -> 56) で切れた行と、実際より小さい個数は、要素が違うまま・足りないまま解けてしまう
awk '/^\$Elements/ { f = 1 } f && ($1 == 2560) { printf "%s", substr($0, 1, length($0) - 1); exit } { print }' "$SRC/box_tet.msh" > "$WORK/g2_mid.msh"
g2_reject "file cut inside the last node number (2.2)" g2_mid.msh "truncated or malformed in .Elements"
awk '/^\$Elements/ { print; getline; print $1 - 1; next } { print }' "$SRC/box_tet.msh" > "$WORK/g2_less.msh"
g2_reject "one element more than the count (2.2)" g2_less.msh "EndElements does not follow the last item"
awk '/^\$Elements/ { print; getline; print $1 - 1, $2, $3, $4; next } { print }' "$SRC/box_tet_41.msh" > "$WORK/g2_less41.msh"
g2_reject "one element block more than the count (4.1)" g2_less41.msh "EndElements does not follow the last item"
awk '/^\$ELM/ { print; getline; print $1 - 1; next } { print }' "$SRC/box_1.msh" > "$WORK/g2_less1.msh"
g2_reject "one element more than the count (1.x)" g2_less1.msh "ENDELM does not follow the last item"
awk '{ print } /^\$Nodes/ { f = 1 } f { s = s $0 "\n" } /^\$EndNodes/ { f = 0; print s }' "$SRC/box_tet.msh" > "$WORK/g2_twice.msh"
g2_reject "two node sections" g2_twice.msh "more than one node section"
awk '{ print } /^\$Elements/ { f = 1 } f { s = s $0 "\n" } /^\$EndElements/ { f = 0; print s }' "$SRC/box_tet.msh" > "$WORK/g2_twice.msh"
g2_reject "two element sections" g2_twice.msh "more than one .Elements section"
# 領域の要素が 2 つの物理グループにある格子 (2.2 は要素を 2 回書く) は剛性が 2 重になる (C がちょうど 2 倍だった)
awk '/^\$Elements/ { f = 1; print; getline; next } /^\$EndElements/ { f = 0; print n; for (i = 1; i <= n; i++) print e[i]; print; next }
	f { e[++n] = $0; if ($2 == 4) { $1 = 100000 + n; $4 = 77; s = $0; e[++n] = s } next } { print }' "$SRC/box_tet.msh" > "$WORK/g2_dup.msh"
g2_reject "domain elements in two physical groups (2.2)" g2_dup.msh "listed twice"
# 4.1 の断面 2 次元の格子 : 面 2 を 2 つのグループに入れる
awk '/^\$Entities/ { f = 1 } /^\$EndEntities/ { f = 0 } f && ($1 == 2) && (NF > 8) && ($8 == 1) && ($9 == 1) { $8 = "2 1 7"; $9 = "" } { print }' \
	"$SRC/plate2d_41.msh" > "$WORK/g2_dup41.msh"
g2_reject "2-D domain in two physical groups (4.1)" g2_dup41.msh "listed twice" plate2d_41
# 三角形 2 枚を四角形 1 枚にした断面 2 次元の格子 : 四角形は組み立てないので穴があく
awk '/^\$Elements/ { print; getline; print $1 - 1; f = 1; next } /^\$EndElements/ { f = 0 }
	f && ($2 == 2) && !d { if (!h) { h = $0; a = $(NF - 2); b = $(NF - 1); c = $NF; next }
		$2 = 3; $0 = $0 " " a; d = 1 } { print }' "$SRC/plate2d.msh" > "$WORK/g2_quad.msh"
g2_reject "quadrilaterals in a 2-D mesh" g2_quad.msh "triangles only" plate2d_dc

echo "[fieldout ports] every port and mode is written, however many there are"
# 7 ポート x C L R = 節点 21 本・要素 21 本 (以前は 16 本を越えた分が黙って落ちた)
g2_fo() {	# g2_fo <解析>
	{ echo "OpenFEM 1 0"; echo "title = seven ports"
	  echo "xmesh = 0 16 16e-3"; echo "ymesh = 0 4 4e-3"; echo "zmesh = 0 1 1e-3"
	  echo "material = 2 0.1"; echo "geometry = 2 1 0 16e-3 0 4e-3 0 1e-3"
	  echo "conductor = 0 1 0 16e-3 0 0 0 1e-3"
	  for p in 1 2 3 4 5 6 7; do echo "conductor = $p 1 $((2 * p))e-3 $((2 * p))e-3 4e-3 4e-3 0 1e-3"; done
	  echo "analysis = $1"; echo "tline = Z"; echo "fieldout = 1"; echo "solver = 5000 1000 1e-12"; echo "end"; } > "$WORK/g2_fo.ofe"
	g2_run g2_fo.ofe
	[ "$g2_rc" -eq 0 ] || { echo "  $1 : exit code $g2_rc -> NG" >&2; status=1; }
}
g2_pick() { awk '($1 == "SCALARS") || ($1 == "VECTORS") { f = ($2 == "phi_R_port7") || ($2 == "E_R_port7") } f { print }' "$WORK/ofe_field.vtk"; }
g2_fo "C L R"
g2_ns=$(grep -c '^SCALARS phi_[CLR]_port[1-7] ' "$WORK/ofe_field.vtk" || true)
g2_nv=$(grep -c '^VECTORS E_[CLR]_port[1-7] ' "$WORK/ofe_field.vtk" || true)
if [ "$g2_ns" = 21 ] && [ "$g2_nv" = 21 ]; then g2_r=OK; else g2_r=NG; status=1; fi
echo "  C L R with 7 ports : $g2_ns node arrays, $g2_nv cell vectors (expected 21, 21) -> $g2_r"
g2_pick > "$WORK/g2_f1.txt"
g2_fo R
g2_pick > "$WORK/g2_f2.txt"
if [ -s "$WORK/g2_f1.txt" ] && cmp -s "$WORK/g2_f1.txt" "$WORK/g2_f2.txt"; then g2_r=OK; else g2_r=NG; status=1; fi
echo "  the last port of C L R == the same port of R alone : $g2_r"

echo "[vtk cells] high-order cells : node order == the table made by VTK itself, and VTK's own derivative == E"
# 高次のセルの節点の並びは Gmsh と VTK で違う。並びを誤っても ParaView は黙って歪んだ要素を描くだけで、体積・面積の恒等式
# (頂点だけで測る) も変わらない。vtk_order.txt は VTK 自身に作らせた表 (vtk_read_check.py --order)。まっすぐな要素の格子では
# どの節点も「頂点の値を格子位置で補間した点」に載るはずなので、表と 1 節点ずつ照合する (VTK は要らない)
g4_run() {	# g4_run <元の .ofe> <格子> <名前> : 場を書かせて <名前>.vtk に残す
	sed -e "s/^mesh = .*/mesh = $2.msh/" -e 's/^analysis = .*/&\
fieldout = 1/' -e 's/^solver = .*/solver = 50000 2000 1e-12/' -e 's/^analysis = C L/analysis = C/' "$SRC/$1.ofe" > "$WORK/g4.ofe"
	(cd "$WORK" && "$OFE" -n 2 g4.ofe > /dev/null 2>&1) || { echo "  $2 : the solver failed -> NG"; status=1; }
	mv "$WORK/ofe_field.vtk" "$WORK/g4_$3.vtk"
}
g4_order() {	# g4_order <名前> <期待するセル型 (空白区切り)>
	res=$(tr -d '\r' < "$SRC/vtk_order.txt" | awk -v want="$2" '
		FNR == NR { if ($1 != "#") { for (i = 4; i <= NF; i++) at[$1, $2, i - 4] = $i; ord[$1, $2] = $3 } next }
		NF == 0       { next }
		/^POINTS/     { st = "p"; n = 0; next }
		/^CELLS/      { st = "c"; m = 0; next }
		/^CELL_TYPES/ { st = "t"; k = 0; next }
		/^[A-Z_]+ /   { st = ""; next }
		st == "p" { x[n, 0] = $1; x[n, 1] = $2; x[n, 2] = $3; n++; next }
		st == "c" { nc[m] = $1; for (i = 0; i < $1; i++) c[m, i] = $(i + 2); m++; next }
		st == "t" { t[k++] = $1; seen[$1]++; next }
		END {
			split(want, w, " "); for (i in w) { if (!(w[i] in seen)) miss = miss " " w[i]; delete seen[w[i]] }
			for (i in seen) miss = miss " extra " i
			for (e = 0; e < k; e++) {
				p = ord[t[e], nc[e]]; if (!p) { bad++; continue }
				ty = t[e]
				tri = ((ty == 22) || (ty == 69)); tet = ((ty == 24) || (ty == 71)); hex = ((ty == 25) || (ty == 29) || (ty == 72))
				nv = (tri ? 3 : tet ? 4 : hex ? 8 : 6)
				for (i = 0; i < nc[e]; i++) {
					q = at[ty, nc[e], i]; a = substr(q, 1, 1) / p; b = substr(q, 2, 1) / p; g = substr(q, 3, 1) / p
					if (tri || tet) { N[0] = 1 - a - b - g; N[1] = a; N[2] = b; N[3] = g }
					else if (hex) { N[0] = (1-a)*(1-b)*(1-g); N[1] = a*(1-b)*(1-g); N[2] = a*b*(1-g); N[3] = (1-a)*b*(1-g)
					                N[4] = (1-a)*(1-b)*g; N[5] = a*(1-b)*g; N[6] = a*b*g; N[7] = (1-a)*b*g }
					else { N[0] = (1-a-b)*(1-g); N[1] = a*(1-g); N[2] = b*(1-g); N[3] = (1-a-b)*g; N[4] = a*g; N[5] = b*g }
					for (d = 0; d < 3; d++) {
						s = 0; h = 0
						for (v = 0; v < nv; v++) { s += N[v] * x[c[e, v], d]; z = x[c[e, v], d] - x[c[e, 0], d]; if (z < 0) z = -z; if (z > h) h = z }
						z = s - x[c[e, i], d]; if (z < 0) z = -z
						size = x[c[e, 6 % nv], d]; if (size < 0) size = -size
						if (z > 1e-6 * (h + 1e-3 * size) + 1e-15) off++
					}
					tot++
				}
			}
			printf "%s (%d cells, %d nodes, type %s)", ((k > 0) && (k == m) && !bad && !off && (miss == "")) ? "OK" : ("NG" miss " : " bad + 0 " cells not in the table, " off + 0 " coordinates off"), k, tot, want
		}' - "$WORK/g4_$1.vtk")
	echo "  $1 : every node sits where VTK expects it : $res"
	case "$res" in OK*) ;; *) status=1 ;; esac
}
for g4 in "box_p2 24" "box_p3 71" "box_p4 71" "box_p5 71" "box_p6 71" "box_p7 71" "box_hex2s 25" "box_hex2 29" "box_hex3 72" "box_hex4 72" \
	"box_hex5 72" "box_hex6 72" "box_hex7 72" "box_prism2s 26" "box_prism2 32" "box_prism3 73" "box_prism4 73" "box_prism5 73" "box_prism6 73" \
	"box_prism7 73" "boxmix2 24 32" "boxmix3 71 73"; do
	g4_run box_hex "${g4%% *}" "${g4%% *}"
	g4_order "${g4%% *}" "${g4#* }"
done
for g4 in "plate2d_p2 22" "plate2d_p3 69" "plate2d_p4 69" "plate2d_p5 69" "plate2d_p6 69" "plate2d_p7 69"; do
	g4_run plate2d_ac "${g4%% *}" "${g4%% *}"
	g4_order "${g4%% *}" "${g4#* }"
done
# 本物の VTK に読ませ、VTK の形状関数でセルの中心の勾配を取ってソルバーの E と比べる (曲がった要素。VTK の入った python が
# あるときだけ。CI は HDF5 のジョブに入れてある)
g4_py="${OFE_VTK_PYTHON:-python3}"
if "$g4_py" -c 'import vtk' > /dev/null 2>&1; then
	g4_f=""
	for g4 in coax_p1c coax_p2 coax_p3 coax_p4 coax_p5 coax_p6 coax_hex2 coax_hex3a coax_hex4a coax_hex5a coax_hex6a coax_hex7a coax_prism3a coax_prism4a \
		coax_prism5a coax_prism6a coax_prism7a coaxmix2a coaxmix3a; do
		g4_run coax_hex2 "$g4" "$g4"
		g4_f="$g4_f g4_$g4.vtk"
	done
	(cd "$WORK" && "$g4_py" "$SRC/vtk_read_check.py" $g4_f g4_box_hex2s.vtk g4_box_prism2s.vtk g4_plate2d_p2.vtk g4_plate2d_p3.vtk g4_plate2d_p7.vtk) > "$WORK/g4_py.txt" 2>&1 || status=1
	tr -d '\r' < "$WORK/g4_py.txt" | sed 's/^/  read by VTK : /'
	"$g4_py" "$SRC/vtk_read_check.py" --order | tr -d '\r' | grep -v '^#' > "$WORK/g4_o1.txt" || status=1
	tr -d '\r' < "$SRC/vtk_order.txt" | grep -v '^#' > "$WORK/g4_o2.txt"
	if cmp -s "$WORK/g4_o1.txt" "$WORK/g4_o2.txt"; then echo "  this VTK makes the same table as vtk_order.txt : OK"
	else echo "  this VTK makes a different table from vtk_order.txt : NG" >&2; status=1; fi
else
	echo "  no python with VTK : the files are checked against the table alone (skipped)"
fi

echo "[spice netlist] ofe_circuit.sp solved at its nodes == the matrices of rlc.csv ..."
# 回路の側から見る検査。ngspice が無くても見られるように、出力したネットリスト (R / L / C / K / V / H) を修正節点法で
# 解いて (awk、複素)、端子から見た行列が rlc.csv と一致することを見る。素子の名前や数は見ないので、
# 素子を落とす・符号や向きを誤る・節点をつなぎ違えるのどれでも落ちる。
cat > "$WORK/g3_spice.awk" <<'EOF'
# awk -v w=<omega> -v drive="IN1 IN2" -v ground="OUT1 OUT2" -f g3_spice.awk ofe_circuit.sp
# drive の節点に 1 つずつ 1 A を流し込み (他は開放)、全 drive 節点の電圧 Z を "b a Re Im" で出す
function node(s) { if (s in gnd) return 0; if (!(s in id)) id[s] = ++nn; return id[s] }
function add(i, j, re, im) { if (i && j) { ar[i, j] += re; ai[i, j] += im } }
function adm(p, q, re, im) { add(p, p, re, im); add(q, q, re, im); add(p, q, -re, -im); add(q, p, -re, -im) }
BEGIN { gnd["REF"] = 1; m = split(ground, t, " "); for (i = 1; i <= m; i++) gnd[t[i]] = 1; nd = split(drive, d, " ") }
{ sub(/\r$/, "") }	# Windows の改行
/^[*.]/ || (NF == 0) { next }
{ ne++; el[ne] = $1; ty[ne] = substr($1, 1, 1)
  if (ty[ne] == "K") { a1[ne] = $2; a2[ne] = $3; val[ne] = $4; next }
  p1[ne] = node($2); p2[ne] = node($3); val[ne] = $NF
  if (ty[ne] == "H") a1[ne] = $4
  if (ty[ne] ~ /[LVH]/) br[$1] = ++nb
  if (ty[ne] == "L") lv[$1] = $4 }
END {
  for (i = 1; i <= nd; i++) node(d[i])
  for (e = 1; e <= ne; e++) {
    if (ty[e] == "R") adm(p1[e], p2[e], 1 / val[e], 0)
    else if (ty[e] == "C") adm(p1[e], p2[e], 0, w * val[e])
    else if (ty[e] == "K") {
      x = nn + br[a1[e]]; y = nn + br[a2[e]]; g = w * val[e] * sqrt(lv[a1[e]] * lv[a2[e]])
      add(x, y, 0, -g); add(y, x, 0, -g) }
    else {
      x = nn + br[el[e]]
      add(p1[e], x, 1, 0); add(p2[e], x, -1, 0); add(x, p1[e], 1, 0); add(x, p2[e], -1, 0)
      if (ty[e] == "L") add(x, x, 0, -w * val[e])
      if (ty[e] == "H") add(x, nn + br[a1[e]], -val[e], 0) }
  }
  n = nn + nb
  for (a = 1; a <= nd; a++) ar[id[d[a]], n + a] = 1
  for (k = 1; k <= n; k++) {
    p = 0; big = 0
    for (i = k; i <= n; i++) { v = ar[i, k] ^ 2 + ai[i, k] ^ 2; if (v > big) { big = v; p = i } }
    if (!p) { print "singular"; exit }
    if (p != k) for (j = k; j <= n + nd; j++) {
      v = ar[k, j]; ar[k, j] = ar[p, j]; ar[p, j] = v; v = ai[k, j]; ai[k, j] = ai[p, j]; ai[p, j] = v }
    for (i = 1; i <= n; i++) if (i != k) {
      fr = (ar[i, k] * ar[k, k] + ai[i, k] * ai[k, k]) / big; fi = (ai[i, k] * ar[k, k] - ar[i, k] * ai[k, k]) / big
      if (fr != 0 || fi != 0) for (j = k; j <= n + nd; j++) {
        u = ar[k, j]; v = ai[k, j]; ar[i, j] -= fr * u - fi * v; ai[i, j] -= fr * v + fi * u } }
  }
  for (b = 1; b <= nd; b++) for (a = 1; a <= nd; a++) {
    i = id[d[b]]; u = ar[i, i]; v = ai[i, i]; x = ar[i, n + a]; y = ai[i, n + a]; g = u * u + v * v
    printf "%d %d %.9e %.9e\n", b, a, (x * u + y * v) / g, (y * u - x * v) / g }
}
EOF
g3_run() {	# g3_run <名前> : $WORK/<名前>.ofe を解いて ofe_post まで (ポストの標準出力は g3_post.txt)
	rm -f "$WORK/ofe.out" "$WORK/rlc.csv" "$WORK/ofe_circuit.sp"
	(cd "$WORK" && "$OFE" -n 1 "$1.ofe" > /dev/null 2>&1 && "$OFE_POST" > g3_post.txt 2>&1) || { echo "  $1 : the run failed -> NG" >&2; status=1; }
}
g3_ok() {	# g3_ok <ラベル> <awk の条件が真なら 1> [値]
	if [ "$2" = 1 ]; then echo "  $1 : ${3:-} -> OK"; else echo "  $1 : ${3:-} -> NG"; status=1; fi
}
# 同じネットリストを本物の ngspice でも解く (あるときだけ。CI は HDF5 のジョブに入れてある)。上の awk は端子や節点の名前の意味を
# 知らないので、名前の不具合は ngspice でしか見えない : 基準端子が GND だったときは ngspice が全体の節点 0 とみなし、
# REF を 7 ohm で浮かせた回路だけがずれた (実測 1000 倍以上)。端子を 0 につなぐだけの検査では等価
g3_ngspice=$(command -v ngspice || true)
[ -n "$g3_ngspice" ] || echo "  ngspice is not installed : the netlists are solved by awk alone (skipped)"
g3_ng() {	# g3_ng <ラベル> <f> <drive> <ground> : g3_z.txt (awk の答え) と比べる。REF は節点 com で、com - 0 間に 7 ohm
	[ -n "$g3_ngspice" ] || return 0
	: > "$WORK/g3_ng.txt"
	for g3_a in $3; do
		tr -d '\r' < "$WORK/ofe_circuit.sp" | awk -v f="$2" -v drive="$3" -v ground="$4" -v a="$g3_a" '
			{ print } /^\.SUBCKT/ { for (i = 3; i <= NF; i++) pin[++np] = $i }
			BEGIN { m = split(ground, t, " "); for (i = 1; i <= m; i++) g[t[i]] = 1; g["REF"] = 1 }
			END { x = "X1"; for (i = 1; i <= np; i++) x = x " " ((pin[i] in g) ? "com" : "p_" pin[i]); print x " OFE_CIRCUIT"
			      print "Rcom com 0 7"; print "Idrv com p_" a " DC 0 AC 1"
			      for (i = 1; i <= np; i++) if (!(pin[i] in g)) print "Rleak" i " p_" pin[i] " com 1e15"
			      print ".control"; print "ac lin 1 " f " " f; print "set numdgt=12"
			      nd = split(drive, d, " "); for (i = 1; i <= nd; i++) print "print v(p_" d[i] ",com)"
			      print "quit"; print ".endc"; print ".end" }' > "$WORK/g3_ng.cir"
		(cd "$WORK" && "$g3_ngspice" -b g3_ng.cir 2>&1 || true) | awk -v a="$g3_a" '/^v\(p_/ { sub(/.*= */, ""); sub(/,/, " "); print ++b, substr(a, length(a)), $1, $2 }' >> "$WORK/g3_ng.txt"
	done
	res=$(awk 'NR == FNR { r[$1, $2] = $3; x[$1, $2] = $4; s = $3 * $3 + $4 * $4; if (s > m) m = s; n++; next }
		{ dr = $3 - r[$1, $2]; dx = $4 - x[$1, $2]; e = dr * dr + dx * dx; if (e > em) em = e; k++ }
		END { if (!(m > 0)) { print "NG (no reference)"; exit } e = sqrt(em / m); printf "%s (%d entries, max diff %.1e)", ((n > 0) && (k == n) && (e <= 1e-7)) ? "OK" : "NG", k, e }' "$WORK/g3_z.txt" "$WORK/g3_ng.txt")
	echo "  $1 : ngspice with REF on a floating node == awk : $res"
	case "$res" in NG*) status=1 ;; esac
}
g3_z() {	# g3_z <ラベル> <np> <f> <drive> <ground> <R の名前> <L の名前> <長さ> <許容> : Z = (R + jωL) 長さ
	g3_w=$(awk -v f="$3" 'BEGIN{ printf "%.15e", 2 * 3.14159265358979324 * f }')
	awk -v w="$g3_w" -v drive="$4" -v ground="$5" -f "$WORK/g3_spice.awk" "$WORK/ofe_circuit.sp" > "$WORK/g3_z.txt"
	res=$(awk -F'[ ,]' -v np="$2" -v w="$g3_w" -v rn="$6" -v ln="$7" -v len="$8" -v tol="$9" '
		{ sub(/\r$/, "") }
		NR == FNR { if (NF == 2 && ($1 == rn || $1 == ln)) { q = $1; next }
		            if (q != "" && $1 ~ /^[0-9]+$/) { for (j = 1; j <= np; j++) m[q, $1, j] = $(j + 1) }
		            if (NF == 0) q = ""; next }
		NF == 4 { n++; r = m[rn, $1, $2] * len; x = w * m[ln, $1, $2] * len
		          dr = $3 - r; if (dr < 0) dr = -dr; dx = $4 - x; if (dx < 0) dx = -dx
		          sr = m[rn, $1, $1] * len; sx = w * m[ln, $1, $1] * len
		          if (sr <= 0 || sx <= 0) bad = 1; else { if (dr / sr > e) e = dr / sr; if (dx / sx > e) e = dx / sx } }
		END { printf "%s (%d entries, max err %.1e)", (n == np * np && !bad && e <= tol) ? "OK" : "NG", n, e }' "$WORK/rlc.csv" "$WORK/g3_z.txt")
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
	g3_ng "$1" "$3" "$4" "$5"
}

# (a) 抵抗のある帰路と誘電損を持つ結合線路 (2 ポート、3 段)。Rs の非対角 (帰路の共有) と G の非対角が回路に入ること
sed -e 's/^xmesh.*/xmesh = -4e-3 8 -1.2e-3 24 1.2e-3 8 4e-3/' -e 's/^ymesh.*/ymesh = -0.035e-3 1 0 4 0.4e-3 1 0.435e-3 12 4e-3/' \
	-e 's/^conductor = 0 .*/conductor = 0 1 -4e-3 4e-3 -0.035e-3 0 0 1e-4/' -e 's/^nsection.*/nsection = 3/' \
	"$SRC/coupled_microstrip.ofe" > "$WORK/g3_cm0.ofe"
sed 's/^analysis.*/analysis = C L R\
tand = 2 0.02\
frequency = 1e9\
conductorsigma = 0 5.8e5\
conductorsigma = 1 5.8e7\
conductorsigma = 2 2.9e7/' "$WORK/g3_cm0.ofe" > "$WORK/g3_cm.ofe"
g3_run g3_cm
g3_n=$(tr -d '\r' < "$WORK/ofe_circuit.sp" | awk '/^[*.]/ { next } { for (i = 2; i <= 3; i++) if ((tolower($i) == "gnd") || ($i == "0")) n++ } END { print n + 0 }')
g3_ok "no element of the subcircuit is tied to the global ground (gnd / 0)" "$([ "$g3_n" = 0 ] && echo 1)" "$g3_n"
# 直列 : 出口を接地し 1 kHz (並列分は 1e-4 以下)。R_ii で割った誤差なので、非対角が無ければ 0.5 以上になる
g3_z "2 lossy lines over a resistive ground : series Z == (Rs + jwL) l" 2 1e3 "IN1 IN2" "OUT1 OUT2" Rs L 5e-2 1e-3
# 並列 : 入口を開放し w = 0。(Z G l)_ij = 単位行列
g3_shunt() {	# g3_shunt <ラベル>
	awk -v w=0 -v drive="OUT1 OUT2" -f "$WORK/g3_spice.awk" "$WORK/ofe_circuit.sp" > "$WORK/g3_z.txt"
	res=$(awk -v g11="$(value_ij G 1 1)" -v g12="$(value_ij G 1 2)" -v g22="$(value_ij G 2 2)" '{ z[$1, $2] = $3 }
		END { l = 5e-2; a = (z[1,1] * g11 + z[1,2] * g12) * l - 1; b = (z[1,1] * g12 + z[1,2] * g22) * l
		      c = (z[2,1] * g12 + z[2,2] * g22) * l - 1; e = sqrt(a * a + b * b + c * c)
		      printf "%s (err %.1e, G12 = %.3e)", (NR == 4 && g12 < 0 && e <= 1e-3) ? "OK" : "NG", e, g12 }' "$WORK/g3_z.txt")
	echo "  $1 : shunt Z == inv(G l) : $res"
	case "$res" in NG*) status=1 ;; esac
	g3_ng "$1" 1e-3 "OUT1 OUT2" ""
}
g3_shunt "the same lines"
# C を解かない (線路間の節点名を C の分岐の中で作っていると壊れる)
sed 's/^analysis.*/analysis = R/' "$WORK/g3_cm.ofe" > "$WORK/g3_cmr.ofe"
g3_run g3_cmr
g3_shunt "analysis R alone"
# 理想導体の帰路・無損失なら追加の素子は出ない (従来の出力のまま)
sed 's/^analysis.*/analysis = C L\
conductorsigma = 1 5.8e7\
conductorsigma = 2 5.8e7/' "$WORK/g3_cm0.ofe" > "$WORK/g3_cmi.ofe"
g3_run g3_cmi
g3_n=$(awk '/^(H|VS|RGM|V)/ { x++ } /^R[12]_/ { r++ } /^\*.*warning/ { x++ } END { print x + 0, r + 0 }' "$WORK/ofe_circuit.sp")
g3_ok "ideal ground : no H / VS / RGM elements, 6 series R" "$([ "$g3_n" = "0 6" ] && echo 1)" "$g3_n"

# (b) 断面 2 次元の渦電流 (F) の 2 ポート : R(f) の非対角 (帰路の板の共有と近接効果)
printf 'OpenFEM 1 0\ntitle = three plates\nxmesh = 0 2 1e-3\nymesh = 0 6 0.05e-3 4 0.25e-3 6 0.30e-3 4 0.50e-3 6 0.55e-3\nzmesh = 0 1 1e-4\nconductor = 0 1 0 1e-3 0 0.05e-3 0 1e-4\nconductor = 1 1 0 1e-3 0.25e-3 0.30e-3 0 1e-4\nconductor = 2 1 0 1e-3 0.50e-3 0.55e-3 0 1e-4\nconductorsigma = 0 5.8e6\nconductorsigma = 1 5.8e7\nconductorsigma = 2 5.8e7\nanalysis = F\ntline = Z\nfrequency = 1e6\nlinelength = 0.1\nnsection = 2\nsolver = 200000 5000 1e-12\nend\n' > "$WORK/g3_f2.ofe"
g3_run g3_f2
g3_z "3 plates, analysis F : series Z == (R(f) + jwL(f)) l" 2 1e6 "IN1 IN2" "OUT1 OUT2" Rf Lf 0.1 1e-5

# (c) 3 次元の渦電流 (A) : 1 ポート、端面を 2 つに分けた 2 ポート (棒を共有するので R12 / R11 = 0.87)、交流の発熱
cat > "$WORK/g3_split.awk" <<'EOF'
/^\$Nodes/ { n = 1; print; next }
/^\$EndNodes/ { n = 0 }
/^\$Elements/ { e = 1; print; next }
/^\$EndElements/ { e = 0 }
n && NF == 4 { z[$1] = $4 }
e && NF > 4 && $4 == 11 { s = 0; for (i = 4 + $3; i <= NF; i++) s += z[$i]; s /= (NF - 3 - $3)
	$4 = (s < 0.35e-3) ? 11 : (s > 0.65e-3) ? 12 : 13 }
{ print }
EOF
cp "$SRC/bar_tet_c.msh" "$WORK/g3_b1.msh"
awk -f "$WORK/g3_split.awk" "$SRC/bar_tet_c.msh" > "$WORK/g3_b2.msh"
sed -e 's/bar_hex.msh/g3_b1.msh/' "$SRC/bar_hex.ofe" > "$WORK/g3_a1.ofe"
sed -e 's/bar_hex.msh/g3_b2.msh/' -e 's/^electrode = 11 1/electrode = 11 1\
electrode = 12 2/' "$SRC/bar_hex.ofe" > "$WORK/g3_a2.ofe"
sed -e 's/^analysis.*/analysis = A\
kthermal = 2 400\
convection = 50 20\
thermal = 5/' "$WORK/g3_a1.ofe" > "$WORK/g3_ath.ofe"
g3_run g3_a1
g3_z "3-D eddy current, 1 port : Z(IN1) == R(f) + jwL(f)" 1 1e5 IN1 "" Rf Lf 1 1e-5
g3_ok "3-D eddy current : no warning" "$(grep -qi warning "$WORK/g3_post.txt" || echo 1)"
g3_run g3_a2
g3_z "3-D eddy current, 2 ports : Z == R(f) + jwL(f)" 2 1e5 "IN1 IN2" "" Rf Lf 1 1e-5
g3_run g3_ath
g3_z "3-D eddy current heating : Z(IN1) == R(f) + jwL(f)" 1 1e5 IN1 "" Rf Lf 1 1e-5
# R との併用 : DC の抵抗は R(f) と同じ電流路なので並列に入れない (入れると低周波の抵抗が半分になる)
sed 's/^analysis.*/analysis = R A/' "$WORK/g3_a2.ofe" > "$WORK/g3_ara.ofe"
g3_run g3_ara
g3_z "3-D eddy current + DC resistance, 2 ports : Z == R(f) + jwL(f)" 2 1e5 "IN1 IN2" "" Rf Lf 1 1e-5
# 過渡解析は行列を持たない : 空の回路を黙って書かない
sed 's/^analysis.*/analysis = A\
transient = 1e-5 2/' "$WORK/g3_a1.ofe" > "$WORK/g3_atr.ofe"
g3_run g3_atr
g3_ok "transient (no matrices) : ofe_post warns that the subcircuit is empty" "$(grep -q 'warning.*empty' "$WORK/g3_post.txt" && echo 1)"

# (d) C + L + F の Z0 / eps_eff は ofe.log と同じ (TEM の L。L(f) を使うと空気の線路で eps_eff = 1.17)
sed 's/^analysis.*/analysis = C L F/' "$SRC/plate_line_ac.ofe" > "$WORK/g3_clf.ofe"
g3_run g3_clf
compare "C L F : eps_eff of an air line" "$(scalar_of eps_eff)" 1 1e-6
compare "C L F : Z0 of rlc.csv == ofe.log" "$(scalar_of 'Z0 [ohm]')" "$(awk '$1 == "Z0" { print $3 }' "$WORK/ofe.log")" 1e-6

# ---- 省いた積分・解き直しの高速化 ----
#
# どれも答えには出ない (1 スレッドでビット単位で同じ) ので、働いていることをログの数で見る :
#   (a) 直線探索の最後の試行がそのまま次の x なら、その積分点の状態 (H, M) を使い回す。使い回しの誤り (古い状態を使う等) は、
#       更新の緩和 0.999 (試行した点と次の x が違うので使い回せない) の答えと比べる
#   (b) ΔB = 0 の点 (各刻みの最初の評価の全部の点) は部分刻みの積分を省く
#   (c) 熱連成の直流の電気の段は σ(T) と電流が変わらなければ解き直さない
# J-A の H の刻みの積分は重いので、3 次元は一部の四面体だけを J-A の材料に付け替えた格子で見る
echo "[skipped work] states reused after a line search, no integration for dB = 0, conduction solves only when sigma(T) changes"
g4_run() {	# g4_run <名前> : <名前>.ofe を 1 スレッドで解いて <名前>.log / .csv に
	rm -f "$WORK/ofe_transient.csv"
	(cd "$WORK" && "$OFE" -n 1 "$1.ofe" > /dev/null 2>&1) || { echo "  $1 : the run failed -> NG" >&2; status=1; }
	cp "$WORK/ofe.log" "$WORK/$1.log"
	cp "$WORK/ofe_transient.csv" "$WORK/$1.csv" 2> /dev/null || : > "$WORK/$1.csv"
}
g4_reuse() {	# g4_reuse <ラベル> <名前> <1 : 全部使い回す | 0 : 1 回も使い回さない>
	res=$(awk -v want="$3" '/evaluations after a line search reused its state/ { r = $5 + 0; n = $7 + 0; f++ }
		END { printf "%s (%d of %d)", ((f == 1) && (n > 0) && (want ? (r >= 0.8 * n) : (r == 0))) ? "OK" : "NG", r, n }' "$WORK/$2.log")
	echo "  $1 : $(if [ "$3" = 1 ]; then echo "the line-search state is reused"; else echo "nothing to reuse with relaxation 0.999"; fi) : $res"
	case "$res" in NG*) status=1 ;; esac
}
g4_zero() {	# g4_zero <ラベル> <名前> <刻みの数 x 積分点の数の下限>
	res=$(awk -v lo="$3" '/point evaluations with no change of B needed no integration/ { n = $3; f++ } END { printf "%s (%d points, at least %d)", ((f == 1) && (n >= lo)) ? "OK" : "NG", n, lo }' "$WORK/$2.log")
	echo "  $1 : points with dB = 0 are not integrated : $res"
	case "$res" in NG*) status=1 ;; esac
}
# 3 次元 : 1 次 (eddy3d.c)、2 次 (eddy3d_p2.c)、3 次 (eddy3d_pr.c) の四面体。1 刻みで飽和の膝をまたぐ (H の刻みの積分 + 直線探索)
for g4_c in "1 bar_tet_c 4 50 8" "2 bar_tet2c 11 90 9" "3 bar_ho3c 29 50 7"; do
	set -- $g4_c
	awk -v ty="$3" -v ev="$4" '/^\$Elements/ { f = 1 } /^\$EndElements/ { f = 0 } f && (NF > 5) && ($2 == ty) { if ((++n % ev) == 0) $4 = 2 } { print }' "$SRC/$2.msh" > "$WORK/g4_$1.msh"
	for g4_rx in 1 0.999; do
		grep -v '^#' "$SRC/bar_eddy.ofe" | awk -v m="g4_$1.msh" -v rx="$g4_rx" '/^mesh/ { print "mesh = " m; next } /^(frequency|solver)/ { next }
			/^material/ { print; print; next } /^region/ { print; print "region = 2 3"; next }
			/^analysis/ { if (m != "g4_1.msh") { print "gauge = 1"; print "direct = 1" } print "ja = 3 1.6e6 1100 1.6e-3 400 0.2"; print "nlsolver = 50 1e-8 " rx
				print "solver = 100000 20000 1e-9"; print "transient = 2e-6 1" } { print }' > "$WORK/g4_e$1_$g4_rx.ofe"
		g4_run "g4_e$1_$g4_rx"
	done
	g4_reuse "order-$1 tetrahedra" "g4_e$1_1" 1
	g4_reuse "order-$1 tetrahedra" "g4_e$1_0.999" 0
	compare "order-$1 tetrahedra : W_mag(t_end), reused == integrated again [J]" "$(awk -F, 'END { print $5 }' "$WORK/g4_e$1_1.csv")" "$(awk -F, 'END { print $5 }' "$WORK/g4_e$1_0.999.csv")" 1e-6
	# 使い回した回に傾きの差分を足し忘れると、答えは同じで回数だけが増える
	in_range "order-$1 tetrahedra : number of iterations" "$(awk -F, 'END { print $7 }' "$WORK/g4_e$1_1.csv")" 1 "$5"
	# 刻み 1 の最初の評価は全部の点が ΔB = 0 (その後は H の刻みの積分に切り替わる)
	g4_zero "order-$1 tetrahedra" "g4_e$1_1" "$(awk '/nonlinear : [0-9]+ tetrahedra/ { print (($5 == "x") ? $3 * $6 : $3); exit }' "$WORK/g4_e$1_1.log")"
done
# 1 刻みで反対の飽和まで戻す電圧は J-A の積分が ΔB を追えない : 直線探索の状態を使い回しても「収束と認めない」のまま
sed -e 's/^transient.*/transient = 8e-6 4/;s/^end/waveform = 0 1 2e-6 1 2.0001e-6 -1 1 -1/' "$WORK/g4_e1_1.ofe" > "$WORK/g4_rev.ofe"
echo end >> "$WORK/g4_rev.ofe"
(cd "$WORK" && "$OFE" -n 1 g4_rev.ofe > /dev/null 2>&1) && g4_rc=0 || g4_rc=$?
if [ "$g4_rc" != 0 ] && grep -q "did not converge at step 2 " "$WORK/ofe.log" && grep -q "the J-A model could not follow the B change of this step at" "$WORK/ofe.log"; then
	echo "  a reversal the J-A model cannot follow is still rejected -> OK"
else
	echo "  a reversal the J-A model cannot follow : exit code $g4_rc, not rejected -> NG"; status=1
fi
# 断面 2 次元 : 電流掃引 (未磁化から 1 刻みで 4 A) と過渡解析。掃引は構造格子 / 三角形、スカラー / ベクトルで経路が 4 つある
cp "$SRC/plate2d.msh" "$WORK/"
for g4_rx in 1 0.999; do
	sed -e "s/^currentsweep.*/currentsweep = 4/;s/^nlsolver.*/nlsolver = 40 1e-7 $g4_rx/" "$SRC/plate_line_ja.ofe" > "$WORK/g4_s_$g4_rx.ofe"
	sed -e "s/^current = .*/current = 100/;s/^transient.*/transient = 1e-3 2/;s/^nlsolver.*/nlsolver = 40 1e-7 $g4_rx/" "$SRC/plate_line_ja_eddy.ofe" > "$WORK/g4_t_$g4_rx.ofe"
	g4_run "g4_s_$g4_rx"
	g4_run "g4_t_$g4_rx"
	if [ "$g4_rx" = 1 ]; then g4_w=1; else g4_w=0; fi
	g4_reuse "2-D current sweep" "g4_s_$g4_rx" "$g4_w"
	g4_reuse "2-D transient" "g4_t_$g4_rx" "$g4_w"
done
g4_col() { awk -v c="$2" '/^ +step +I \[A\] +H \[A/ { f = 1; next } /hysteresis work/ { f = 0 } f && ($1 == "1") && (NF == 6) { print $c }' "$WORK/$1.log"; }
awk '/^jasub/ { print "javector = 1" } { print }' "$WORK/g4_s_1.ofe" > "$WORK/g4_sv.ofe"
for g4_c in 0 1; do
	awk -v jv="$g4_c" '/^region = 1 2/ { print; print "ja = 2 1.6e6 1100 1.6e-3 400 0.2"; next }
		/^current/ { print "current = 1.0"; print "currentsweep = 4"; print "jasub = 40"; print "nlsolver = 40 1e-7 1"; if (jv) print "javector = 1"; next } { print }' "$SRC/plate2d_dc.ofe" > "$WORK/g4_tri$g4_c.ofe"
done
for g4_c in "g4_s_1 4 structured, scalar" "g4_sv 4 structured, vector" "g4_tri0 23 triangles, scalar" "g4_tri1 9 triangles, vector"; do
	set -- $g4_c; g4_n=$1; g4_m=$2; shift; shift
	if [ "$g4_n" != g4_s_1 ]; then
		g4_run "$g4_n"
		g4_reuse "2-D current sweep, $*" "$g4_n" 1
	fi
	compare "2-D current sweep, $* : B at 4 kA/m, reused == integrated again [T]" "$(g4_col "$g4_n" 4)" "$(g4_col g4_s_0.999 4)" 1e-5
	# 使い回した回に傾きの差分を足し忘れると、答えは同じで回数だけが増える
	in_range "2-D current sweep, $* : number of iterations" "$(g4_col "$g4_n" 6)" 1 "$g4_m"
done
compare "2-D transient : B_mean(t_end), reused == integrated again [T]" "$(awk -F, 'END { print $5 }' "$WORK/g4_t_1.csv")" "$(awk -F, 'END { print $5 }' "$WORK/g4_t_0.999.csv")" 1e-6
# 細かい刻みの掃引 (スカラーとベクトル、面内で 90 度回した断面) : 省くのは各刻みの最初の評価だけ = ちょうど 3 点 x (4 x 20 セル) x 8 点。
# 最後の刻みは ΔB が小さい (0.5005 -> 0.5 A) が 0 ではないので省かない。1 成分だけが 0 の点 (回した断面) も省かない
g4_only() {	# g4_only <ラベル> <名前> <数>
	res=$(awk -v w="$3" '/point evaluations with no change of B needed no integration/ { n = $3; f++ } END { printf "%s (%d points, expected %d)", ((f == 1) && (n == w)) ? "OK" : "NG", n, w }' "$WORK/$2.log")
	echo "  $1 : only the points with dB = 0 are skipped : $res"
	case "$res" in NG*) status=1 ;; esac
}
sed 's/^currentsweep.*/currentsweep = 1 0.5005 0.5/' "$SRC/plate_line_ja.ofe" > "$WORK/g4_sc.ofe"
awk '/^jasub/ { print "javector = 1" } { print }' "$WORK/g4_sc.ofe" > "$WORK/g4_v.ofe"
awk '/^xmesh/ { sub(/^xmesh/, "ymesh") } /^ymesh = 0 20/ { sub(/^ymesh/, "xmesh") }
	/^(geometry|conductor)/ { print $1, $2, $3, $4, $7, $8, $5, $6, $9, $10; next } { print }' "$WORK/g4_v.ofe" > "$WORK/g4_vr.ofe"
g4_run g4_sc
g4_run g4_v
g4_run g4_vr
g4_only "2-D current sweep, scalar J-A" g4_sc 1920
g4_only "2-D current sweep, vector J-A" g4_v 1920
g4_only "2-D current sweep, vector J-A, rotated by 90 deg" g4_vr 1920
# 3 次元 : 弱い駆動の 2 刻み (7 要素)。異方性の自己検証は軸に沿った経路なので ΔB の 2 成分が厳密に 0
sed -e 's/^transient.*/transient = 2e-6 2/;s/^voltage.*/voltage = 1e-3/' "$WORK/g4_e1_1.ofe" | awk '/^ja =/ { print; print "jaaxis = 3 x 1.6e6 1100 1.6e-3 400 0.2"; next } { print }' > "$WORK/g4_w.ofe"
g4_run g4_w
g4_only "order-1 tetrahedra, anisotropic J-A, 1 mV" g4_w "$(awk '/nonlinear : [0-9]+ tetrahedra/ { print 2 * $3; exit }' "$WORK/g4_w.log")"
in_range "3-D vector J-A along each axis == scalar J-A : max |dH| / max |H|" "$(awk '/J-A model check/ { print $NF; exit }' "$WORK/g4_w.log")" 0 1e-12
# 熱連成 : α = 0 の過渡解析は 1 回だけ解く。α ≠ 0 では σ(T) が変わる回は必ず解く (R が温度で変わる)
g4_solves() {	# g4_solves <ラベル> <名前> <最小> <最大>
	res=$(awk -v lo="$3" -v hi="$4" '/^  conduction solves : / { n = $4; p = $6; f++ } END { printf "%s (%d solves for %d passes)", ((f == 1) && (n >= lo) && (n <= hi) && (p > n)) ? "OK" : "NG", n, p }' "$WORK/$2.log")
	echo "  $1 : $res"
	case "$res" in NG*) status=1 ;; esac
}
cp "$SRC/thermal_transient.ofe" "$WORK/g4_h0.ofe"
# 右半分だけ α ≠ 0 (σ の比較が一部の要素だけでは足りない)
awk '/^material/ { print; print; next } /^(kthermal|heatcap) = 2/ { print; $3 = 3; print; next } /^tempco/ { print; print "tempco = 3 4e-3 20"; next }
	/^geometry/ { print; $5 = "0.005"; $3 = 3; print; next } { print }' "$SRC/thermal_transient.ofe" > "$WORK/g4_h1.ofe"
g4_run g4_h0
g4_run g4_h1
g4_solves "transient heating, alpha = 0 : one conduction solve" g4_h0 1 1
g4_solves "transient heating, alpha = 4e-3 in one half : solved again while sigma(T) changes" g4_h1 400 100000
res=$(awk -F, 'NR == 2 { a = $2 } NR > 2 { if (!($2 > p)) bad++; n++ } { p = $2 } END { printf "%s (%d steps, R x %.4f)", ((n == 200) && (bad == 0) && (p > 1.0001 * a)) ? "OK" : "NG", n, p / a }' "$WORK/g4_h1.csv")
echo "  transient heating, alpha = 4e-3 in one half : R rises at every step : $res"
case "$res" in NG*) status=1 ;; esac

if [ "$status" -ne 0 ]; then
	echo "*** RLC validation FAILED" >&2
else
	echo "RLC validation passed"
fi
exit $status
