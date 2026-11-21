# remake 追加テンプレートの作成仕様（全エージェント共通）

ユーザーは AtCoder（レート 1000 前後・ABC D〜F 中心）で使う C++ テンプレートを集めている。
ここで作るのは `C:\atcoder_template\典型90\ソース\remake\追加テンプレート` に置く新しいテンプレートで、
**既存の追加テンプレートとまったく同じ形式**にそろえる。手本は `/root/work/ref/example_ds_slope_trick.cpp`（必ず最初に全部読む）。

## 1. ファイルの形（手本と同じ順番）

1. 冒頭のコメントブロック（`// =====` で囲む）
   - 1 行目: `//  <日本語の名前>（<何ができるかを一言>）   --- AtCoder 用テンプレート`
   - `依存ライブラリ : 標準ライブラリのみ（C++17 以上）` / `文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定`
   - 何に使うか・典型例（`例: ...`。ABC の問題番号は確信があるものだけ。なければ書かない）
   - **機能一覧**（公開している全部の型・関数・メンバ関数。右端に計算量）
   - 注意（前提・あふれ・制約）、`速さの目安:`（benchmark で実測した値を書く。推測で書かない）
   - ファイル構成（`[テンプレート本体]  ← 提出時はここだけコピーすればよい` / `xxx_test::random_test()` / `xxx_test::benchmark()` / `xxx_demo::demo()`）
2. `#include <...>`（標準ヘッダだけ。`bits/stdc++.h` は使わない。必要なものを個別に）
3. 本体の目印（この 2 行を**一字一句そのまま**、各 1 回だけ）
   ```
   // ======================= ここからテンプレート本体（コピー範囲） =======================
   // ======================= ここまでテンプレート本体 =======================
   ```
4. テスト用 namespace `<略称>_test`: `TEST_SCALE`（デバッグビルドは 1、最適化ビルドは 8 など。手本と同じ #if）、失敗したら `[<ファイル名>] TEST FAILED  line N: 式` を出して `std::exit(1)` するマクロ、`random_test()`、`benchmark()`
5. デモ用 namespace `<略称>_demo`: 手本の `to_s` / `pad` / `banner` / `api` / `note` / `code` / `stmt` / `show` / `SHOW` / `RUN` をそのまま使い、`demo()` で**全部の公開機能**を 1 回以上呼ぶ。
   各 API の前に `api("使い方", "返り値の型", "何を返す・何をする（日本語）", "計算量")`、`SHOW(式, "意味（日本語）")`
6. `setup_console()`（手本と同じ）と `main()`（random_test → benchmark → demo の順に呼ぶ）

## 2. 本体（コピー範囲）のルール ― いちばん大事

- 提出時は本体だけをユーザーの Main_base.cpp に貼る。Main_base.cpp は `#include <bits/stdc++.h>`・`#include <atcoder/all>`・
  `using namespace std;`・`using namespace atcoder;` を含み、次のマクロ・名前を**グローバルに**定義している。本体はこれらと衝突してはいけない:
  - マクロ: `rep rep2 rep3 erep erep2 erep3 rrep rrep2 rrep3 GET_REP nall rall YES NO YN BUFF next_p FIXED debug DBG_RESET DBG_CYAN DBG_COLOR`
    （**変数名・関数名・引数名にも使えない**。例: 変数 `rall`、関数 `debug` は不可）
  - 名前: `ll ull PQ PQ_g sizei chmax chmin sgn popcnt LINF INF in_grid Int128 UInt128 isqrt isqrt_ceil int128_to_string uint128_to_string parse_int128 parse_uint128 parse_fixed read_fixed GraphIO print print_lines is_iter is_iter_v _print_one DI DJ`
  - ACL の名前（`using namespace atcoder;` で見える）: `segtree lazy_segtree dsu fenwick_tree mf_graph mcf_graph scc_graph two_sat convolution convolution_ll floor_sum pow_mod inv_mod crt modint static_modint dynamic_modint modint998244353 modint1000000007 suffix_array lcp_array z_algorithm internal`
  - グローバルに置く公開名は、型は UpperCamelCase、関数は snake_case で、上と被らない具体的な名前にする（例: `KnapsackUnbounded` / `unbounded_knapsack_max`）。
    補助関数・補助型は `<ファイル略称>_internal` namespace に入れる。本体で `using namespace std;` は書かず `std::` を付ける。
  - `#define` は本体で使わない（どうしても必要なら本体の最後で `#undef`）。
- 標準ライブラリだけで完結させる（ACL・他のテンプレートファイルに依存しない。NTT などが要るなら本体の中に自前で持つ）。
- C++17 で通ること（C++20 でも通ること）。GCC 前提。`__int128`・`__builtin_*` は使ってよい。
- 添字は 0 始まり、区間は半開区間 `[l, r)`。閉区間版を作るときは名前の最後に `_closed`。
- 値は基本 `long long`（int と long long の両方で使いたいものはテンプレート引数）。あふれる可能性があるところは `__int128` で計算するか注意書き。
- 「該当なし」は `-1`・`std::nullopt`・`LLONG_MAX` などを決めて機能一覧に書く。
- 再帰は入力サイズに比例する深さになるなら非再帰にする（DFS はスタック配列で）。再帰を残すなら深さの上限を注意に書く。
- 速さ優先（ユーザーの優先順は「速度 → int / long long と変わらない使い勝手 → 正しさ」。ただし間違った答えは不可）。
  vector の使い回し、不要なコピーを避ける、計算量のオーダーを落とさない。
- コメントは日本語（です・ます調にしない。「〜する」「〜を返す」）。本体の中のコメントは要点だけ。

## 3. テスト（必須・手を抜かない）

- `random_test()`: 小さいランダム入力で**愚直解（全探索・定義どおりの計算）と突き合わせる**。境界（空・1 要素・全部同じ値・負の値・最大値付近）も入れる。
  全公開関数をテストする。ケース数を数えて `[<ファイル名>] random_test: OK (N cases)` と出す。
- `benchmark()`: 典型的な最大ケース（N = 2×10^5 など）を時間計測して `[<ファイル名>] benchmark: ... ms` と出す。デバッグビルドでは手本どおり注意を出して規模を小さく。
- デバッグビルド（-O0 + サニタイザ）でも全体が数十秒以内に終わる規模にする（TEST_SCALE で調整）。

## 4. 検査（完成の条件）

作業ディレクトリ: `/mnt/user-data/outputs/remake_add/`（ここに `<ファイル名>.cpp` を書く。BOM は付けなくてよい。後で付ける）。
完成したら必ず次を実行し、最後に `ALL OK` が出るまで直す:

```
bash /root/work/check.sh /mnt/user-data/outputs/remake_add/<ファイル名>.cpp
```

この検査は 2〜5 分かかる。Bash ツールで実行するときは timeout を 600000（ミリ秒）にする（既定の 120 秒だと打ち切られる）。
検査内容: 目印が 1 組 / `-std=c++17 -O2 -Wall -Wextra` で警告 0 / Release 実行が正常終了 / `-std=c++20 -O1` + AddressSanitizer・UBSan・`_GLIBCXX_DEBUG` で正常終了 /
本体を Main_base.cpp（ACL・using namespace・マクロ入り）に貼ってコンパイルが通る（`-DLOCAL` あり・なし）。
デバッグ実行（[3]、_GLIBCXX_DEBUG ありなので TEST_SCALE は 1 になる）が遅いと 300 秒で打ち切られるので、TEST_SCALE == 1 のときの規模を小さくしておく。

## 5. Dynalist 用の項目（各ファイルに 1 つ）

`/mnt/user-data/outputs/remake_add/dynalist/<ファイル名>.txt` に、次の形（インデントは**タブ**、BOM なし、LF）で書く:

```
<ファイル名（拡張子なし）>（<日本語で何ができるかを一言〜二言>）
	説明
		<公開 API を 1 行に 1 グループずつ。例: KnapsackUnbounded ks(W)：ks.add(w, v) ／ ks.max_value() ／ ...（返り値の意味を括弧で）>
		...
	メモ
		<使いどころ・前提・計算量・注意・類題（確信があるものだけ）を 1 行ずつ>
	C:\atcoder_template\典型90\ソース\remake\追加テンプレート\<ファイル名>.cpp
```

既存の例（同じ書き方にする）:
```
01_set_hash（集合・多重集合のハッシュ：先頭からの集合・区間の多重集合が等しいか O(1)・追加と削除ができる集合）
	説明
		value_hash(x)（値ごとの乱数）
		MultisetPrefix mp(a)：mp.get(l, r)（a[l, r) の多重集合のハッシュ。O(1)）／ mp.same(l1, r1, l2, r2)（並べ替えて同じか）／ size()
	メモ
		値ごとに実行ごとの乱数を割り当てて mod 2^61−1 で足す。衝突は 1 回あたり約 2^-61
	C:\atcoder_template\典型90\ソース\string_v2\01_set_hash.cpp
```

## 6. 報告（短く。最大 12 行）

担当したファイルごとに 1〜2 行: `ファイル名: ALL OK / 公開 API の要約 / random_test のケース数 / benchmark の主な数値 / 仕様から変えた点・できなかった点（あれば必ず書く）`。
コードや長い説明は報告に貼らない。
