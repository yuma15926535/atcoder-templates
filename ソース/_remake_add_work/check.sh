#!/bin/bash
# 使い方: bash /root/work/check.sh <file.cpp>   … 新テンプレート 1 本の検査（全部通れば最後に ALL OK）
set -u
f="$1"; name=$(basename "$f" .cpp); d=/tmp/chk_$name; mkdir -p $d
B='// ======================= ここからテンプレート本体（コピー範囲） ======================='
E='// ======================= ここまでテンプレート本体 ======================='
nb=$(grep -cxF "$B" "$f"); ne=$(grep -cxF "$E" "$f")
[ "$nb" = 1 ] && [ "$ne" = 1 ] || { echo "NG: コピー範囲の目印が 1 組でない (begin=$nb end=$ne)"; exit 1; }
grep -q "random_test" "$f" && grep -q "benchmark" "$f" && grep -q "demo()" "$f" || { echo "NG: random_test / benchmark / demo のどれかがない"; exit 1; }
echo "[1] -std=c++17 -O2 -Wall -Wextra"
g++ -std=c++17 -O2 -Wall -Wextra -o $d/rel "$f" 2> $d/w17.txt || { echo "NG: コンパイル失敗"; head -40 $d/w17.txt; exit 1; }
[ -s $d/w17.txt ] && { echo "NG: 警告あり"; head -30 $d/w17.txt; exit 1; }
echo "[2] 実行 (Release)"
timeout 120 $d/rel > $d/out.txt 2>&1; rc=$?
[ $rc = 0 ] || { echo "NG: 実行失敗 rc=$rc"; tail -20 $d/out.txt; exit 1; }
grep -E "random_test|benchmark" $d/out.txt | head -8
echo "[3] -std=c++20 -O1 -fsanitize=address,undefined -D_GLIBCXX_DEBUG"
g++ -std=c++20 -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -D_GLIBCXX_DEBUG -o $d/dbg "$f" 2> $d/w20.txt || { echo "NG: c++20 デバッグのコンパイル失敗"; head -30 $d/w20.txt; exit 1; }
timeout 300 $d/dbg > $d/out_dbg.txt 2>&1; rc=$?
[ $rc = 0 ] || { echo "NG: サニタイザ実行で失敗 rc=$rc"; grep -v "^\s*$" $d/out_dbg.txt | grep -iE "error|FAILED|runtime|#0|#1|#2|SUMMARY" | head -20; exit 1; }
echo "[4] Main_base.cpp（bits/stdc++・ACL・using namespace std/atcoder・マクロ）に貼って衝突しないか"
awk -v B="$B" -v E="$E" '$0==E{p=0} p{print} $0==B{p=1}' "$f" > $d/body.cpp
awk -v body="$d/body.cpp" '/^void solv\(\)/{while((getline l < body)>0) print l; print ""} {print}' /root/work/ref/Main_base.cpp > $d/main_paste.cpp
for opt in "" "-DLOCAL"; do
  g++ -std=c++20 -O0 -fsyntax-only -I /root/work/acl $opt $d/main_paste.cpp 2> $d/paste.txt || { echo "NG: Main_base に貼るとコンパイルエラー ($opt)"; grep -E "error" $d/paste.txt | head -15; exit 1; }
done
echo "ALL OK: $name"
