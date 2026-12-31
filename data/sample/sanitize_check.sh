#!/bin/sh
# サンプルの入力 (*.ofe) を、サニタイザ付きの ofe / ofe_post で 1 つずつ走らせる
#   sh data/sample/sanitize_check.sh <ofe> <ofe_post> <作業ディレクトリ> [1 件の上限の秒数 (既定 20)]
# 見るのは範囲外アクセス・未定義動作・未初期化の値だけ。答えの検証は rlc_check.sh が行う。上限で止めた件は
# 数えて出す (それまでに検出があれば不合格になる)。ビルド例 :
#   gcc   -O2 -g -fsanitize=address,undefined -fno-sanitize-recover=all
#   clang -O2 -g -fsanitize=memory (OpenMP は切る : libgomp の書き込みを誤検出する)
set -u
OFE=$1; OFE_POST=$2; WORK=$3; LIMIT=${4:-20}
SRC=$(cd "$(dirname "$0")" && pwd)
ASAN_OPTIONS=detect_leaks=0; UBSAN_OPTIONS=print_stacktrace=1
export ASAN_OPTIONS UBSAN_OPTIONS
mkdir -p "$WORK"
cp "$SRC"/*.msh "$WORK/"
cd "$WORK" || exit 1
# サンプルに無い経路 : 直接解法 (実対称・複素対称・行列の 1 辺が 48 列を越えるフロント・種別の混在の詰め物)
mkdir -p direct
for b in parallel_plate box_tet plate2d_ac; do
	sed 's/^analysis = /direct = 1\nanalysis = /' "$SRC/$b.ofe" > "direct/direct_$b.ofe"
done
for m in bar_hex3 bar_mix_tri3; do
	awk -v m="$m" '/^mesh/ { print "mesh = " m ".msh"; next } /^analysis/ { print "gauge = 1"; print "direct = 1" } { print }' \
		"$SRC/bar_eddy.ofe" > "direct/direct_$m.ofe"
done
# マルチグリッドの前処理 (実対称・複素対称・J-A・過渡解析・高次の熱連成)
for b in microstrip coax_p3 plate2d_ac strip_ja_loop lamination_step bar_air bar_hexprism thermal_ac; do
	sed 's/^analysis = /multigrid = 1\nanalysis = /' "$SRC/$b.ofe" > "direct/mg_$b.ofe"
done
# 高次の辺要素のマルチグリッド (写像とブロック。四面体 2 次 / 3 次・六面体・混在、過渡解析)
for m in bar_tet2c bar_ho3 bar_hex3 bar_mix_tri3; do
	sed "s/^mesh = .*/mesh = $m.msh/; s/^analysis = /multigrid = 1\\nanalysis = /" "$SRC/bar_eddy.ofe" > "direct/mg_$m.ofe"
done
awk '/^frequency/ { next } /^mesh/ { print "mesh = bar_hex3.msh"; next } /^analysis/ { print "multigrid = 1"; print "transient = 1e-5 3" } { print }' \
	"$SRC/bar_eddy.ofe" > direct/mg_bar_hex3_tr.ofe
n=0; bad=0; slow=0
for f in "$SRC"/*.ofe direct/*.ofe; do
	b=$(basename "$f")
	cp "$f" "$b"
	timeout "$LIMIT" "$OFE" -n 2 "$b" > san.txt 2>&1
	rc=$?
	if [ "$rc" -eq 0 ]; then "$OFE_POST" "$b" >> san.txt 2>&1; rc=$?; fi
	n=$((n + 1))
	if grep -q -e 'runtime error:' -e 'Sanitizer' san.txt; then
		echo "$b : NG"; grep -A 12 -e 'runtime error:' -e 'Sanitizer' san.txt | head -20; bad=$((bad + 1))
	elif [ "$rc" -eq 124 ]; then echo "$b : no finding within $LIMIT s (stopped)"; slow=$((slow + 1))
	elif [ "$rc" -ne 0 ]; then echo "$b : exit code $rc -> NG"; tail -3 san.txt; bad=$((bad + 1))
	fi
done
echo "$n inputs, $slow stopped at the limit, $bad with a finding"
# 1 件も走っていない・ほとんどが上限で止まったものを合格にしない
[ "$n" -gt 50 ] && [ $((slow * 4)) -lt "$n" ] && [ "$bad" -eq 0 ]
