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
n=0; bad=0; slow=0
for f in "$SRC"/*.ofe; do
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
