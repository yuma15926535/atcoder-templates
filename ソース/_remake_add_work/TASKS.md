# ファイルごとの仕様

各節の「中身」は最低限ほしい機能。使いやすさ・速さのために足すのはよい（足したら機能一覧・テスト・デモにも入れる）。
「既存」はユーザーの既存テンプレート（`/root/snap/remake_template/remake/` 以下にある）。API の名前や形の参考に読んでよいが、コピー・依存はしない（本体は単独で完結）。

---------------------------------------------------------------- 優先度 1

## dp_knapsack_extra.cpp  （DP-KNAP-01・DP-KNAP-02・DP-KNAP-03）
既存 knapsackTemplateTest.txt に無い部分だけを、そのまま呼べる関数で持つ。
- 個数無制限（各品物を何個でも）の価値最大: 重さ上限 W 版 `O(NW)`（dp[w] = 重さ w 以下で最大価値。配列を返す版と最大値だけ返す版）、価値上限版（価値 v を作る最小重さ。`O(N·Vsum)`、Vsum は呼ぶ側が上限を渡す）
- 個数制限付き（品物 i は c_i 個まで）の価値最大: 二進分割 `O(NW log c)` と、スライド最大値（モノトニックデック）`O(NW)` の 2 つ。どちらも dp 配列 / 最大値
- 部分和の復元: 「ちょうど S にする選び方」を返す（選ぶ添字の vector。無理なら nullopt）。bitset で `O(NS/64)` 時間・`O(NS/8)` バイト。
  あわせて「品物ごとに候補（a_i か b_i など k 個）から 1 つ選んで合計 S」の復元版（ABC271 D 型）。
- 0-1 ナップサックの「価値最大の選び方の復元」は既存にあるので不要。
- テスト: 小さい N・W で全探索と比較（最大値・復元した選び方が条件を満たすか）。

## greedy_scheduling.cpp  （MISC-GRDY-02・MISC-GRDY-04）
- 締切付き利益最大: 各仕事は 1 単位時間、締切 d_i（時刻 d_i までに終える）、利益 p_i → 最大利益と選んだ仕事。優先度付きキュー `O(N log N)`
- ABC137 D（Summer Vacation）型: 「仕事 i を受けると A_i 日後に B_i 円。今日から M 日以内に報酬を受け取る」→ 最大報酬（関数 1 つで呼べる形）
- Moore-Hodgson: 処理時間 t_i・締切 d_i → 締切に間に合う仕事の最大個数と、その仕事の集合（実行順）`O(N log N)`
- 重み付き完了時刻の和の最小化（Smith 則: t_i / w_i の順）の並び順と値
- Johnson 法: 2 機械フローショップ（a_i を機械 1、b_i を機械 2 で順に処理）の最適な順番と makespan `O(N log N)`
- 交換論法の並び替え補助: `sort_by_exchange(v, better)`（better(x, y) = x を y より先にした方がよいか。比較が推移的であることの注意を書く）
- テスト: 小さい N で全順列・全部分集合と比較。

## opt_convex_allocation.cpp  （OPT-CVX-01）
- 下に凸な f_i（整数 x、l_i ≤ x_i ≤ u_i）で Σx_i = K のもとで Σf_i(x_i) を最小化。f_i は「i と x を受け取って値を返す関数」で渡す。
  限界値 f_i(x+1) − f_i(x) のしきい値 λ を二分探索し、端数を割り当てる `O(N log(u) log(値の幅))`。返り値は最小値と各 x_i。
- 上に凸（凹）関数の和の最大化版（ABC216 E 型: 「楽しさ a_i から 1 ずつ減る、K 回で最大」をそのまま呼べる関数も）。
- K が小さいとき用の貪欲（優先度付きキュー `O((N + K) log N)`）。
- Σx_i ≤ K（ちょうどでなくてよい）版。
- 値は long long（途中の和は __int128 で安全に）。
- テスト: 小さい N・K で全探索と比較。

## tool_hash.cpp  （UTL-HASH-01・UTL-HASH-02）
- 撃墜されにくいハッシュ（splitmix64 ＋ 実行時乱数）を、整数・pair・tuple・array・vector・string（と、それらの入れ子）に使える `struct ... { size_t operator()(...) }` にする。`std::unordered_map<std::pair<int,int>, int, ハッシュ型>` の形でそのまま使える。
- オープンアドレス法（線形探査・backward shift 削除・負荷率 1/2 で 2 倍）のハッシュマップ `HashMap<K, V>`（K は整数型。pair なども上のハッシュで使えるとよい）:
  `operator[]`・`find`（ポインタか nullopt）・`contains`・`count`・`erase`・`size`・`clear`・`reserve`・全要素を回す方法（for で回せるか `for_each(f)`）。HashSet 版も。
- benchmark で std::unordered_map（カスタムハッシュ付き）と速さを比べて書く。
- テスト: std::map と大量のランダム操作で比較。

## graph_range_edges.cpp  （GR-BAS-07）
- 元の頂点 0..N-1 に、セグ木の形の補助頂点（下向き木・上向き木）を足したグラフ。
  `add_edge(u, v, w)`、`add_edge_to_range(u, l, r, w)`（u → [l, r) の全頂点）、`add_edge_from_range(l, r, v, w)`、`add_edge_range_to_range(l1, r1, l2, r2, w)`（補助頂点 1 つ経由）
- 最短距離: `dijkstra(s)`（元の頂点 N 個分の距離。届かないのは LLONG_MAX など決めて書く）、重みが 0/1 だけのときの `bfs01(s)`、重みが全部 1（補助辺は 0）のとき用の 0-1 BFS で十分なら同じ関数でよい。
  始点を複数渡せる版も。
- 経路の復元（元の頂点の列）もあるとよい。
- テスト: 区間の辺を全部普通の辺に展開した愚直 Dijkstra と比較。

## grid_max_rectangle.cpp  （GRD-RECT-01）
- グリッド（`std::vector<std::string>` と「使えるマスの文字」、または bool の 2 次元配列）で、使えるマスだけからなる最大面積の長方形（面積と左上・右下 [r1,r2)×[c1,c2)）`O(HW)`
- 最大の正方形（一辺と位置）`O(HW)`
- 使えるマスだけからなる長方形の個数（全部の部分長方形のうち）`O(HW)`
- 1 次元版（ヒストグラムの最大長方形）も公開してよい。
- テスト: 小さいグリッドの全探索と比較。

## flow_project_selection.cpp  （FLW-MOD-01・FLW-MOD-02）
- 燃やす埋める（2 値変数 x_i ∈ {0, 1} のコスト最小化）を「制約を書くと自動でグラフ化」する `ProjectSelection ps(N)`:
  `add_cost_if(i, val, c)`（x_i = val ならコスト c）、`add_profit_if(i, val, p)`（報酬。内部で定数ずらし）、
  `add_cost_if_pair(i, vi, j, vj, c)`（x_i = vi かつ x_j = vj ならコスト c。最小カットで表せない組合せ（劣モジュラでない）は assert で止め、理由を注意に書く）、
  `add_cost_if_differ` / `add_profit_if_both(i, j, ...)`（両方 1 なら報酬。グラフで表せる場合だけ）、`add_infinite_if_pair`（禁止）など、よく使う形を一通り。
  `solve()` → 最小コスト（long long）と各 x_i の値。最大化問題用に「報酬の最大」を返す関数も。
- 多値（k 値、順序付き）変数版 `MultiProjectSelection`: x_i ∈ {0..k_i-1}、`add_cost(i, v, c)`（x_i = v のコスト）、
  `add_cost_if_ge_lt(i, a, j, b, c)` のような「x_i ≥ a かつ x_j < b ならコスト c」の形（鎖状のグラフで表す）。
- フローは本体内の Dinic（自前）。
- テスト: 小さい N で全探索と比較。

---------------------------------------------------------------- 優先度 2

## tool_random_gen.cpp  （RND-GEN-01）
愚直解との突き合わせ用の生成器 `RandomGen rng(seed)`（seed 省略で時刻）:
整数 `[l, r)`・`_closed`、実数、乱数列（範囲・相異なる値・ソート済み）、順列、部分集合、和が S の k 個の非負整数・正整数への分割、文字列（文字の種類指定）、
区間 [l, r)（空を許すか）・区間の列、木（一様ランダム・パス状・星状・二分木っぽい・深い木）、連結グラフ（木＋辺追加。多重辺・自己ループなし）、一般の無向グラフ、
DAG（ランダムなトポロジカル順）、二部グラフ、重み付きの各版、グリッド（障害物の割合）、点集合（重複なし）。
グラフの出力は辺リスト `std::vector<std::pair<int,int>>`（重み付きは tuple）と、AtCoder の入力形式の文字列にする関数。
- テスト: 生成物が性質（連結・DAG・多重辺なし・範囲）を満たすかを大量に確認。

## search_fractional_programming.cpp  （SRC-BIN-02）
- 平均・比の最大化（Σa / Σb を最大。b > 0）:
  二分探索版 `fractional_max_binary(lo, hi, check, iter)`（check(x) = 「Σ(a − x b) ≥ 0 にできるか」）、
  Dinkelbach 版 `fractional_max_dinkelbach(solve)`（solve(λ) が Σ(a − λb) を最大にする解の (Σa, Σb) を返す）。最小化版も。
- そのまま使える応用: 「N 個から K 個選んで Σa/Σb 最大」（実数）、「DAG 上の s→t パスで Σb/Σc 最大」（ABC324 F 型、頂点数・辺の形は引数）、最小比全域木 `min_ratio_spanning_tree`。
- 実数は double / long double を選べるように。精度・反復回数の注意を書く。
- テスト: 小さい入力の全探索と比較（誤差 1e-9 程度）。

## graph_kruskal_tree.cpp  （TR-MISC-03）
- Kruskal 再構築木 `KruskalTree kt(N, edges)`（edges は (u, v, w)。森でもよい）: 葉 0..N-1、内部頂点に併合時の重み。
- `bottleneck(u, v)`（u と v を結ぶパスの最大辺重みの最小。つながっていなければ nullopt）`O(log N)`
- `ancestor_within(v, w)`（重み w 以下の辺だけで v から行ける頂点集合を表す頂点）`O(log N)`、その集合のサイズ、葉の並び（オイラーツアー順）での区間 [l, r)
  （区間に入る元の頂点の列 `leaf_order()` で、その区間に対して別のデータ構造を使える）
- 内部頂点の重み・子・親・部分木の葉の数を取れる関数
- 最小全域木の重みの和・使った辺
- テスト: 小さいグラフで「重み ≤ w の辺だけの BFS」と比較。

## graph_transitive_closure.cpp  （GR-DAG-02）
- 一般の有向グラフ（閉路あり可）の到達可能性: SCC で縮約して、逆トポロジカル順に bitset（実行時サイズの uint64 配列）で OR する `O(N M / 64)`。
  `reachable(u, v)` `O(1)`、各頂点から到達できる頂点数、到達できる頂点の列挙
- 大きい N（5×10^4 など）でメモリが足りないとき用: オフラインのクエリ (u, v) を 64 個の始点ずつまとめて処理する版 `O((N + M) · Q / 64)`、メモリ O(N)
- DAG の推移簡約（どの辺が不要か / 残す辺のリスト）
- テスト: 各頂点から BFS する愚直解と比較。

## graph_shortest_cycle.cpp  （GR-SP-10）
- 無向・重みなしの最短閉路（girth）`O(NM)`、閉路の頂点列も
- 無向・重み付き（重み ≥ 0）の最小閉路 `O(M (N + M) log N)` 程度（各辺を外して最短路、または各頂点から最短路木で非木辺を見る方法）、頂点列も
- 有向・重み付きの最小閉路 `O(N (N + M) log N)`、頂点列も
- 指定した頂点 s を通る最小閉路（無向・有向）
- 閉路がなければ nullopt / -1
- テスト: 小さいグラフの全閉路列挙と比較。

## dp_count_topological.cpp  （DP-BIT-05）
- DAG のトポロジカル順序（線形拡張）の個数 `O(2^N N)`（N ≤ 20 程度）。mod 版（mod を引数）と、そのままの個数（unsigned long long。あふれる場合の注意）
- 閉路があれば 0
- 辞書順で k 番目のトポロジカル順序（0-indexed）
- 「各頂点 v が i 番目に来る順序の数」（位置ごとの数え上げ）もあるとよい
- テスト: 全順列と比較。

## bit_subset_extra.cpp  （BAS-BIT-01・BAS-BIT-02）
- mask の部分集合を大きい順・小さい順に列挙（関数 f を呼ぶ形と、vector を返す形）、空集合を含むかの指定
- mask を含む上位集合（n ビット以内）の列挙
- n ビットで popcount = k の数を小さい順に列挙（Gosper）、任意の x の「同じ popcount で次に大きい数」 `next_same_popcount(x)`、前の数
- `x xor a` が [L, R) に入る x の集合を、O(log) 個の区間 [l, r)（x の値の区間）で返す `xor_range_to_intervals(a, L, R)`。個数も
- 3^n 列挙（全部の mask と部分集合の組）を f で回す関数
- テスト: 全探索と比較。

## graph_small_cycles.cpp  （GR-CYC-04）
- 無向単純グラフの三角形の列挙（f(a, b, c) を呼ぶ）と個数 `O(M √M)`（次数で向きを付ける）
- 各頂点・各辺が含まれる三角形の数
- 4-サイクル（長さ 4 の閉路）の個数 `O(M √M)`
- テスト: 小さいグラフで全探索と比較。

## ds_rect_add_rect_sum.cpp  （DS-BIT-03・OFF-SWP-01）
- 2 次元 BIT（H×W の密な配列）で 矩形加算・矩形和（4 本の BIT）`O(log H log W)`、1 点の値・1 点加算も
- 静的版（座標が大きい）: 「矩形加算を全部やってから矩形和を聞く」をオフラインで `O((N + Q) log (N + Q))`（座標圧縮＋走査線＋BIT）。座標は long long、和は __int128 か long long（注意を書く）
- テスト: 小さい範囲の 2 次元配列で愚直に比較。

## str_expression_parser.cpp  （STR-MISC-03）
- 四則演算 `+ - * /`・剰余 `%`・べき `^`（右結合）・括弧・単項マイナス/プラス・整数リテラル・（あれば）1 文字の変数 の式を再帰下降で構文解析
- 値の型はテンプレート（long long・double・mod 付きの整数型など）。割り算の意味（整数なら 0 方向に切り捨て）を書く
- 構文木（ノードの配列）を作る関数と、評価する関数、変数に値を入れて何度も評価
- 空白を読み飛ばす。文法エラーは位置を返す（例外は使わず、optional やエラー情報）
- 括弧の深さが深くても落ちないように非再帰（Shunting-yard）でもよい。再帰にするなら深さの上限を書く
- テスト: ランダムな式を作って、別の方法（逆ポーランド記法に変換して評価など）と比較。

## dp_tree_knapsack.cpp  （DP-TREE-03）
木（N 頂点、頂点に重さ w_i ≥ 0（整数）と価値 v_i）で、重さの和 ≤ W の価値最大:
- 根 r を含む連結集合（根から伸びる部分木）`O(NW)`（DFS 順で「取らないなら部分木を飛ばす」）
- 任意の連結集合 `O(NW log N)`（重心分解＋上の DP）
- 独立集合（隣り合う 2 頂点を両方選ばない）。合併で `O(N W^2)`（W ≤ 数百向け、と書く）。w_i がすべて 1 のときは部分木サイズで抑えて `O(N^2)`
- 各 DP は dp 配列（重さ w 以下で最大価値）を返す版も
- テスト: 小さい N で全部分集合と比較。

## dp_merge_cost.cpp  （MISC-GRDY-05・DP-INT-03）
- Huffman（隣り合っていなくてよい併合）: 最小の総併合コスト、k 分木版（足りない分を 0 で埋める）、各要素の深さ（符号長）`O(N log N)`
- 隣り合う 2 つを併合する最小コスト（スライム・石の併合）: Garsia–Wachs。`O(N log N)` が理想だが、よく使われる単純な実装（最悪 O(N^2) だがふつうは速い）でもよい。計算量を正直に書く
- 区間 DP の Knuth 最適化版（O(N^2)）も入れて Garsia–Wachs と照合できるようにするとよい
- テスト: 小さい N で区間 DP（O(N^3)）と比較。

---------------------------------------------------------------- 優先度 3

## math_modint_tables.cpp  （NT-MOD-01）
modint 型をテンプレート引数にとる（ユーザーの ModInt998 / ModInt<MOD>・ACL の modint998244353 のどれでも動くように、使う演算は `+ - * /`、`T(long long)` の構築、`.pow(e)` か自前の累乗、`.val()` 程度に限る。どれを要求するか機能一覧に書く）:
- 1..n の逆元の表（線形 `inv[i] = -(p/i) * inv[p % i]` は素数 mod 前提。mod を型から取る方法を工夫するか、`inv_table<mint>(n, mod)` で mod を渡す）
- 任意の a_1..a_n の逆元を一括で（累積積の方法。0 があれば止める）`O(n + log p)`
- 固定底のべき乗表 `pow_table(b, n)`（b^0..b^n）
- 等比数列の和 `geom_sum(r, n)` = Σ_{i<n} r^i（r = 1 や r − 1 が逆元を持たない場合でも正しい。累乗の倍分で O(log n)）
- 等差×等比 Σ_{i<n} (a + i d) r^i もあるとよい
- 本体の外（テスト・デモ用）に最小の ModInt を自前で定義して使う。
- テスト: 愚直計算と比較。

## math_special_numbers.cpp  （CMB-BIN-01・CMB-SEQ-01）
mod p（素数。p > n を前提と書く）での表と、実数での値:
- Lah 数 L(n, k)（表・1 つの値）、ナラヤナ数 N(n, k)、カタラン数・カタラン数の k 乗の係数 [x^n] C(x)^k = k/(2n+k)·C(2n+k, n)
- log nCr（実数。lgamma で）と、nCr を double で
- 1..n の逆数の表（mod p）
- オイラー数（昇降数）A(n, k) の表 `O(n^2)` と 1 行・1 値、Entringer 数 E(n, k)・ジグザグ数（交代順列の数）`O(n^2)`
- 二項係数の前計算は本体に自前で持つ（fact・inv_fact）。mod は実行時の値でよい。
- テスト: 小さい n で定義どおりの数え上げ（全順列）や漸化式と比較。

## math_fps_counting.cpp  （CMB-SEQ-03・POLY-SPC-01・POLY-SPC-02）
mod 998244353 の NTT と FPS（inv・log・exp）を本体に自前で持つ（他のテンプレートに依存しない）:
- ベルヌーイ数 B_0..B_n `O(n log n)`（FPS の逆元）と `O(n^2)` の簡単版
- べき乗和 Σ_{i<n} i^d（d 固定、n 巨大）`O(d log d)` 程度、Σ_{i<n} r^i i^d（有限和）、Σ_{i≥0} r^i i^d（無限和、r ≠ 1）
- スターリング数 第 1 種・第 2 種の「n 固定で k ごと」の行 `O(n log n)`、「k 固定で n ごと」の列 `O(n log n)`、分割数 p(0..n)
- 部分和の数え上げ: 正の整数 a_1..a_N で、和が s になる部分集合の個数 s = 0..S `O(S log S)`（値ごとの個数 → Σ log(1 + x^a) → exp）、多重集合（何個でも）版
- テスト: 小さいとき O(n^2) DP や定義どおりと比較。

## graph_vertex_cover.cpp  （GR-NPH-01）
- 最小頂点被覆（N ≤ 60 程度。分枝で O(1.38^N) くらい、または最大独立集合の補集合）と、その頂点集合
- サイズ K 以下の頂点被覆があるか（FPT、`O(2^K (N + M))` か `O(1.47^K ...)`）、あればその集合（N, M が大きくても K が小さければ速い）
- 重み付き最大独立集合（N ≤ 40〜60。分枝）と、重み付き最小頂点被覆
- 二部グラフの最小頂点被覆（König、マッチングから構成）`O(M √N)`
- テスト: 小さい N の全探索と比較。

## ds_dual_segtree.cpp  （DS-SEG-04）
- 一般の双対セグメント木 `DualSegTree<F, composition, id>`（作用の合成が非可換でもよい。区間に作用 f を適用 `apply(l, r, f)`、1 点の作用を取る `get(i)`、1 点を設定 `set(i, f)`、全部取り出す `all()`）`O(log N)`
  ラムダで渡せる形（ACL の segtree のようにテンプレート引数に関数）と、よく使う作用（区間代入・区間加算・区間 chmin/chmax・区間アフィン）の出来合いの型
- 作用の合成順（後から来た作用を外側に）を必ず明記
- テスト: 愚直（配列に作用を順に適用）と比較。非可換な作用（アフィン変換）を必ず入れる。

## game_nim_variants.cpp  （GAME-NIM-01）
- Wythoff のゲーム: (a, b) が負け局面か（黄金比を整数で安全に。a, b ≤ 10^18）、負け局面の列挙、勝ち局面から負け局面へ行く手を 1 つ返す
- Staircase Nim（階段の Nim）: 勝敗と勝つ手
- ついでに: 取れる個数が集合 S のときの Grundy 数の表、Moore の Nim_k（1 手で k 山まで取れる）の勝敗、Fibonacci Nim、Lasker's Nim の Grundy 数
- テスト: 小さい局面で Grundy 数の全探索（メモ化）と比較。

## math_burnside.cpp  （CMB-SEQ-05）
- 長さ n・k 色のネックレス（回転で同じものを同一視）の数、ブレスレット（回転と裏返し）の数: mod 版（mod は素数、n で割る逆元）と、そのままの数（__int128 に収まる範囲。それを超える場合の注意）
- 各色の個数を指定したネックレスの数（Σ_{d | gcd} φ(d)·多項係数）
- 一般の Burnside: 置換の列（群の元すべて）を渡すと、k 色の塗り分けを同一視した数（Σ k^{cycles} / |G|）
- n の約数列挙・φ は本体に自前で
- テスト: 小さい n・k で全塗り分けを列挙して正規形で数えたものと比較。

## dp_monge_extra.cpp  （DP-OPT-06・DP-OPT-02）
- SMAWK: totally monotone な H×W 行列（関数 f(i, j) で与える）の各行の最小値の位置 `O(H + W)`
- (min, +) 畳み込み: 凸×凸 `O(N + M)`（傾きのマージ）、凸×任意 `O((N + M) log)`（monotone minima）または SMAWK で `O(N + M)`、任意×任意の愚直 `O(NM)`
- (max, +) 版（凹）
- Monge 行列どうしの (min, +) 積（N×N）`O(N^2)`
- テスト: 愚直と比較（凸列はランダムな増加する差分から作る）。

## tree_prufer.cpp  （TR-MISC-02）
- 木（辺リスト、頂点 0..N-1）⇔ Prüfer 列の相互変換 `O(N)`
- ラベル付き木の数 N^{N-2}（mod）、各頂点の次数を指定した木の数（多項係数）、頂点 1 の次数が k の木の数 C(N−2, k−1)(N−1)^{N−k−1}
- 一様ランダムなラベル付き木の生成
- k 個の成分に分かれた森（指定した k 頂点がそれぞれ別の木の根）の数 k·N^{N−k−1}
- テスト: 小さい N で全部の木を列挙して比較。

## grid_dice.cpp  （GRD-TRN-02）
- サイコロ `Dice`（上・下・北・南・東・西。初期配置は「上 1・南 2・東 3」などを明記し、変えられるように）:
  転がす `roll_north/south/east/west`、上から見て時計回り・反時計回りに回す、状態番号 0..23 `id()`、番号から復元、24 通りの列挙、
  (上の目, 南の目) から向きを決める、目の値を任意の値（6 面の値の配列）にできる
- グリッド上をサイコロを転がして進む BFS の状態（行, 列, id）の例をデモに
- テスト: 回転の合成が群になっていること（4 回で戻る・24 通りがちょうど出る・id の往復）。

## game_minimax.cpp  （GAME-SRCH-01）
- 状態型 State（ハッシュ可能）と、手の列挙・遷移・終局の評価を関数で渡すと、手番の人が最適に動いたときの値を返すメモ化付き negamax（αβ 枝刈り）
  `MinimaxSolver<State, Hash>`: 先手の得点 − 後手の得点（ゼロサム）、先手が最大化・後手が最小化の形（非ゼロサムでない限り）、最善手を返す関数
- 状態が整数（ビット集合など）で表せるとき用の高速版（unordered_map でなく配列）
- 循環がない（DAG）前提を明記。
- テスト: 小さいゲーム（数列の両端から取る、三目並べ など）で、αβ なしの全探索と比較。

## math_mod_linear_min.cpp  （NT-MISC-02）
- min_{0 ≤ i < n} (a i + b) mod m と、その最小を取る最小の i `O(log m)`
- (a x + b) mod m ∈ [L, R) となる最小の x ≥ 0（無ければ -1）`O(log m)`
- max 版も
- a, b, m は long long（m ≤ 10^18 程度。途中は __int128）
- テスト: 愚直（全 i を試す）と比較。

## ds_prefix_max_segtree.cpp  （DS-SEG-17）
- 「見えるビルの数」: 列 h に対して、点更新 `set(i, x)` と、区間 [l, r) を左から見たときの、初期値 h0 より大きい「記録更新（それまでの最大より真に大きい）」の個数・その値の和 `O(log^2 N)`
- 全体のクエリは O(log N)… 程度でよい。値は long long
- テスト: 愚直（区間を左から走査）と比較。

## graph_boruvka.cpp  （GR-MST-03）
- Borůvka の汎用枠: 頂点数 N と、「各成分について、別の成分への最小辺（重み, 相手の頂点）を求める関数」を渡すと MST の重みと辺を返す。1 回あたりの呼び出しで全成分ぶんをまとめて求める形（成分番号の配列を渡す）
- そのまま使える応用: 完全グラフで重み w(i, j) = a_i xor a_j の MST（2 進トライ）`O(N log N log A)`、w(i, j) を関数で与える完全グラフの MST（Prim の O(N^2) 版も比較用に）
- テスト: 小さい N で Kruskal と比較。

## tree_static_top_tree.cpp  （TR-DYN-03）
- Static Top Tree（HL 分解ベース）で木 DP を 1 頂点更新ごとに O(log N) で更新。使う側は Path / Point の 2 種類の型と
  `vertex(v)`・`add_vertex(point, v)`・`add_edge(path)`・`compress(path_top, path_bottom)`・`rake(point, point)` を与える（よく知られた形）
- 根の値を返す `get()`、頂点の情報を更新する `update(v)`
- 例を 2 つ: 部分木の和（全頂点の重み和の自明例）と、最大独立集合の大きさ（重み付き）、または「根からの距離の和」
- 非再帰（N = 5×10^5 で落ちない）
- テスト: 毎回木 DP をやり直す愚直と比較。

## ds_dynamic_kth.cpp  （DS-SEG-15）
- 点更新ありの「区間 [l, r) の k 番目に小さい値」「区間で x 未満の個数・和」:
  すべての (位置, 値) の組（初期値と、更新で入る値）を先読みして作るオフライン構築の Wavelet Matrix ＋ 各段 Fenwick（点の有効・無効を切り替える）`O(log N log V)`、メモリ O((N + Q) log V)
  使い方: 初めに `add_candidate(i, x)` で全部登録 → `build()` → `set(i, x)`（候補にあるものだけ）・`kth(l, r, k)`・`count_less(l, r, x)`・`sum_less`
- テスト: 愚直（配列をソート）と比較。

## ds_slope_trick_extra.cpp  （DP-OPT-05）
既存 ds_slope_trick.cpp（`/root/snap/remake_template/remake/追加テンプレート/ds_slope_trick.cpp`）で足りない部分を持つ拡張版を、単独で使える 1 つの型として:
- 一次関数 c·x の加算（傾き全体が c 変わる。重複度付きの折れ点 (位置, 個数) で持ち、無限遠の傾きも扱う）
- 重み付き |x − a|・max(0, x − a)（重み w 倍）
- 既存の機能（累積 min・平行移動・slide_min・最小値・argmin・eval）
- 傾きの列をそのまま取り出す
- （可能なら）凸共役（ルジャンドル変換）を取る操作。難しければ「できない」と報告
- 使用例: 直線上の最小費用マッチング（各点を左右の穴に入れる）を demo に
- テスト: 整数点で関数値を持つ愚直と比較。

## math_f2_matrix.cpp  （LA-GE-03）
- F2（mod 2）の行列を実行時サイズの uint64 の配列で持つ `F2Matrix`: 積（転置して AND・popcount、または Four Russians）`O(N^3/64)`、累乗、ランク、逆行列、連立方程式（解の 1 つと解空間の基底）、行列式
- ベクトルとの積
- テスト: 素朴な int 行列の計算と比較。

## graph_degree_sequence.cpp  （GR-MISC-01）
- 単純無向グラフの次数列として実現できるか（Erdős–Gallai）`O(N log N)`、実現するグラフの構成（Havel–Hakimi）`O((N + M) log N)`
- 二部グラフ版（左の次数列・右の次数列。Gale–Ryser）判定と構成
- 有向グラフ版（入次数・出次数の列。Fulkerson–Chen–Anstee）判定と構成もあるとよい
- テスト: 小さい N の全グラフ列挙と比較、構成したグラフの次数を確認。

## math_two_squares.cpp  （NT-MISC-08）
- n = x^2 + y^2 の全表現（x, y は整数。符号・順序の扱いを選べる。n ≤ 10^18）: 素因数分解（Miller–Rabin ＋ Pollard rho を本体に）、p ≡ 1 (mod 4) は −1 の平方根から Cornacchia（またはガウス整数の gcd）
- 表現の個数 r2(n)
- 三平方和で表せるか（Legendre: 4^a(8b+7) でない）と、1 つの表現
- 四平方和の 1 つの表現（n ≤ 10^18）
- テスト: 小さい n で全探索と比較。

## math_josephus.cpp  （CMB-PERM-03）
- n 人が輪になって k 人目ごとに除く: 最後に残る人 `O(n)` と `O(k log n)`（k が小さく n が巨大なとき）、m 番目に除かれる人 `O(m)` 程度（および k = 2 の O(log n) 公式）、除かれる順番の列 `O(n log n)`（BIT などで）
- 0-indexed / 1-indexed を明記
- テスト: 愚直シミュレーションと比較。

## str_de_bruijn.cpp  （STR-MISC-04）
- de Bruijn 列 B(k, n)（k 種類の文字、長さ n の全部の列をちょうど 1 回ずつ部分列として含む巡回列、長さ k^n）を FKM（Lyndon 語の連結）で `O(k^n)`。辞書順最小
- 巡回でない版（先頭 n−1 文字を後ろに付ける）、文字の種類を任意の文字列で
- 長さ n 以下の Lyndon 語の列挙（Duval 型の生成）
- テスト: 全部の長さ n の列が 1 回ずつ現れるか確認。

## graph_chinese_postman.cpp  （GR-CYC-05）
- 無向・重み付き連結グラフの中国人郵便配達問題: 全辺を 1 回以上通って戻る最短の長さ。奇数次数の頂点（K 個、K ≤ 20 程度）の最小重み完全マッチングを bit DP `O(N^3 または N M log N + 2^K K)`
- 実際の巡回路（頂点列）も返す（追加した辺を含めたオイラー閉路、非再帰）
- 有向版（入次数と出次数の差を最小費用流で埋める）もあるとよい
- テスト: 小さいグラフで「辺を重ねる回数の全探索」と比較。

## math_tridiagonal.cpp  （LA-GE-05）
- 三重対角連立方程式 Ax = d（a: 下, b: 対角, c: 上）を Thomas 法 `O(N)`: 実数版（double / long double）と mod p 版（ピボットが 0 になったら一般の方法に切り替えるか、失敗を返す。どちらにしたかを明記）
- 巡回三重対角（Sherman–Morrison）
- 上 Hessenberg 行列の連立方程式 `O(N^2)`
- テスト: ガウスの消去法（愚直）と比較。

## flow_min_cost_bflow.cpp  （FLW-MCF-02）
- 最小費用 b-flow: 頂点の供給・需要 b_v、辺の下限・上限・費用（負でもよい、負閉路があってもよい）→ 実行可能か・最小費用・各辺の流量・ポテンシャル（双対の解）
  （負費用辺を先に飽和させる＋超頂点からの最小費用流（primal-dual、Dijkstra＋ポテンシャル））
- 最小費用循環 `min_cost_circulation`
- 費用は long long（和は __int128 か long long の注意）
- テスト: 小さいグラフを LP の全探索（流量の全列挙）または Bellman–Ford の負閉路消去（愚直）と比較。

## ds_persistent_union_find_full.cpp  （DS-UF-05）
- 完全永続 Union-Find（どの版からでも unite して新しい版を作れる）: 永続配列（永続セグ木 or 永続 64 分木）の上で、union by size・経路圧縮なし `O(log^2 N)`
  `unite(ver, a, b)` → 新しい版番号、`same(ver, a, b)`、`find(ver, a)`、`size(ver, a)`、成分数
- テスト: 各版を配列でコピーして持つ愚直と比較（分岐した版を多く作る）。

## ds_persistent_binary_trie.cpp  （DS-TRIE-02）
- 永続 Binary Trie（非負整数、B ビット）: `insert(ver, x)` → 新しい版（削除も）、版 i = 先頭 i 個を入れたもの、
  区間 a[l, r) の要素と x の xor の最大・最小（版 r と版 l の差）、区間で x 未満の個数、k 番目に小さい値、区間の要素の xor 全体ではなく各要素との xor の k 番目
- テスト: 愚直と比較。

## geo_dynamic_hull.cpp  （GEO-HULL-03）
- 点を追加するだけの動的凸包（整数座標 long long、外積は __int128）: `add(p)` 償却 `O(log N)`、点が凸包の内部（境界含む/含まない）か `O(log N)`、凸包の頂点列、面積の 2 倍、点数
- 上側・下側の凸包を std::map で持つ形
- テスト: 毎回静的に凸包を作り直す愚直と比較。

## ds_kd_tree.cpp  （DS-KD-01）
- 2 次元の点（long long 座標、重み付き）の K-D 木（静的に構築 `O(N log N)`）:
  最近傍（二乗距離が最小の点。自分自身を除く指定も）、矩形 [x1, x2) × [y1, y2) 内の点の個数・重みの和・最小値、矩形内の点の列挙、1 点の重みの更新、矩形内の全点への加算（遅延）`O(√N)` 程度
- テスト: 愚直と比較。

## search_kth_sorted.cpp  （SRC-BIN-03）
- 複数のソート済み列をマージした順の k 番目（0-indexed）`O(m log^2)` 程度（値の二分探索）と、値でなく位置を返す版
- 各行・各列がソート済みの H×W 行列（関数 f(i, j) で与えてよい）の k 番目 `O((H + W) log V)`（階段状に数える）
- X + Y（2 つの配列の和）の k 番目と、和が小さい順に上から k 個を列挙（優先度付きキュー）
- テスト: 全部並べてソートする愚直と比較。

## ds_cartesian_tree.cpp  （TR-MISC-01）
- Cartesian Tree を O(N) で構築（最小値版・最大値版、同じ値の扱いを選べる）: 親・左の子・右の子・根、各頂点が最小となる区間 [l, r)（部分木の範囲）
- 各 i が最小になる部分区間の数（i を最小とする区間の数・その和 Σ a_i × 個数）
- テスト: 愚直と比較。

## math_legendre_jacobi.cpp  （NT-EQ-04）
- ルジャンドル記号 (a/p)（p は奇素数）、ヤコビ記号 (a/n)（n は正の奇数）`O(log)`、平方剰余かの判定
- mod p の平方根（Tonelli–Shanks と Cipolla）、両方の解、mod p^k への持ち上げ（Hensel）もあるとよい
- p ≤ 10^18（積は __int128）
- テスト: 愚直（全部の x を試す）と比較。

## geo_circle_extra.cpp  （GEO-CIR-01）
- 実数（long double）の幾何: 点・直線・円の反転（中心 O・半径 R の円による。円→円/直線、直線→円/直線）
- アポロニウスの円（PA : PB = k : 1 となる点の軌跡。k = 1 なら直線）
- 3 つの円すべてに接する円（アポロニウスの問題。最大 8 個を返す）
- 3 点を通る円・2 点を通り半径 r の円も（既存にあっても単独で使えるように）
- テスト: 求めた円が条件（接する・距離比）を満たすかを誤差 1e-6 で確認。

---------------------------------------------------------------- 優先度 4a（既存で代用できるが、手法そのものとして持つ）

## search_golden_section.cpp  （SRC-TER-02）
- 整数の凸関数の最小値（と位置）を Fibonacci 探索で（評価回数 ≈ log_φ(範囲)。f の評価が重いとき用）、整数三分探索（比較のため）
- 実数の黄金分割探索（評価回数を指定）
- 最大化版。平らな部分があるときの注意
- テスト: 愚直と比較し、評価回数も数えて表示。

## ds_line_container.cpp  （DS-CHT-02）
- 任意の順で直線 y = a x + b を追加し、任意の x での最大値（最小値版も）を `O(log N)` で返す LineContainer（std::multiset、KACTL 型。整数、__int128 か floor 除算で厳密に）
- 下側（上側）包絡線を「各直線が最小になる x の区間」の列で出す関数
- テスト: 愚直（全直線を試す）と比較。

## ds_merge_sort_tree.cpp  （DS-SEG-12）
- マージソート木（静的）: 区間 [l, r) で x 未満・以下の個数、x 未満の値の和（各ノードに累積和）、[lo, hi) に入る個数 `O(log^2 N)`、区間の k 番目に小さい値 `O(log^3 N)` かそれ以下
- テスト: 愚直と比較。

## ds_fast_set64.cpp  （DS-BST-04）
- 64 分木の整数集合 [0, N)（N ≤ 10^8 程度）: `insert` / `erase` / `contains` `O(log_64 N)`、`next(x)`（x 以上の最小。無ければ -1 か N。決めて書く）/ `prev(x)`（x 以下の最大）`O(log_64 N)`、`min` / `max`、全要素の列挙、`clear`
- benchmark で std::set と比べる
- テスト: std::set と比較。

## flow_ford_fulkerson.cpp  （FLW-MF-03）
- Ford–Fulkerson（DFS 増加路、反復で）・Edmonds–Karp（BFS）の最大流。辺を足してから続きを流せる（逐次増加）。容量のスケーリング版もあるとよい
- 最小カット（s 側の頂点集合）、各辺の流量
- テスト: 自前の Dinic（テスト側）と比較。

## tree_offline_lca.cpp  （TR-LCA-03）
- Tarjan のオフライン LCA: 木（根 r）と全クエリ (u, v) を渡して答えの配列 `O((N + Q) α(N))`。非再帰
- ついでに 2 点間の距離（辺の本数・重み付き）を同じ枠で
- テスト: 親をたどる愚直と比較。

## ds_linear_rmq.cpp  （DS-SPT-04）
- 前処理 `O(N)`・クエリ `O(1)` の区間最小（最大）: 64 個ずつのブロック＋ブロック間 Sparse Table＋ブロック内はスタックのビットマスク
- 値と位置（最小が複数あるときは最も左）を返す。比較関数をテンプレートで
- benchmark で普通の Sparse Table と比べる
- テスト: 愚直と比較。

## ds_radix_heap.cpp  （DS-HEAP-05）
- Radix Heap（キーは非負整数 unsigned long long、取り出すキーは単調非減少）: push(key, value) / pop / top / size / empty
- これを使った Dijkstra（重み非負）
- benchmark で priority_queue の Dijkstra と比べる
- テスト: priority_queue と比較。

## ds_pairing_heap.cpp  （DS-HEAP-07）
- Pairing Heap（最小。比較関数をテンプレートで）: push O(1)・top O(1)・pop 償却 O(log N)・meld O(1)・decrease_key（ハンドル＝ノード番号）・erase（あれば）
- ノードはプールの配列で管理（new を使わない）
- テスト: std::multiset と比較（meld・decrease_key 込み）。

## ds_splay_tree.cpp  （DS-BST-05）
- 列（暗黙のキー）を扱う Splay 木: insert(pos, x)・erase(pos)・get / set・split / merge・区間反転・区間の集約（モノイド、テンプレート引数）・区間作用（遅延、テンプレート引数）・k 番目
- 非再帰（splay は親ポインタで）
- テスト: vector で愚直に比較。

## ds_wblt.cpp  （DS-BST-06）
- 重み平衡の葉木（WBLT）で列を扱う: merge / split / insert / erase / get / set / 区間反転 / 区間集約 / 区間作用（遅延）
- 永続版（コピーしながら操作。同じ列を自分自身と連結してもバランスが崩れない）も（ノード数の上限・メモリの注意を書く）
- テスト: vector で愚直に比較。

## flow_hlpp.cpp  （FLW-MF-04）
- Highest-Label Push-Relabel（gap relabel・global relabel）の最大流 `O(V^2 √E)`。最小カット、各辺の流量
- benchmark で Dinic（テスト側）と比べる
- テスト: Dinic と比較。

## flow_network_simplex.cpp  （FLW-MCF-03）
- ネットワーク単体法による最小費用 b-flow / 最小費用循環（負費用・負閉路可、下限付き辺）: 実行可能か・最小費用・各辺の流量・ポテンシャル
- テスト: 別の方法（テスト側の Bellman–Ford で負閉路を消す愚直など）と比較。

## flow_cost_scaling.cpp  （FLW-MCF-04）
- コストスケーリング（push-relabel 型）の最小費用流 / 最小費用循環: 容量・費用が大きいとき用。s-t の流量 f を流す版と b-flow 版
- テスト: テスト側の素朴な最小費用流（Bellman–Ford の逐次最短路）と比較。

## graph_johnson.cpp  （GR-SP-05）
- Johnson の全点対最短路（負辺あり）: Bellman–Ford（SPFA でもよい）でポテンシャル、負閉路検出（あれば nullopt / フラグ）、各始点から Dijkstra `O(N M log N)`
- 全部の行列を返す版と、必要な始点だけ計算する版
- テスト: Floyd–Warshall と比較。

## graph_eppstein.cpp  （GR-SP-07）
- Eppstein 法による s → t の K 最短「歩道」（同じ頂点・辺を何度通ってもよい）の長さ `O(M log M + K log K)`（永続 Leftist Heap を本体に持つ）
- 経路の復元はなくてよい（あれば加点）
- テスト: 小さいグラフで「長さが小さい順に全歩道を列挙する愚直（優先度付きキュー）」と比較。

## seq_majority.cpp  （SEQ-MAJ-01）
- Boyer–Moore 投票（過半数要素。無ければ nullopt）`O(N)`・O(1) メモリ
- Misra–Gries: N/k 回より多く現れる要素の候補 → 確認して返す `O(N k)`
- ストリームで 1 個ずつ入れる版
- テスト: 数え上げと比較。

## tool_radix_sort.cpp  （BAS-SORT-01）
- 基数ソート: unsigned 32/64 ビット、符号付き（long long、負を含む）、(key, value) のペア（key で安定）、添字の argsort（key で安定）、double（ビット変換）
- 1 パス 8 ビットか 11 ビット、全部同じ桁のパスは飛ばす
- benchmark で std::sort と比べる
- テスト: std::stable_sort と比較。

## math_karatsuba.cpp  （POLY-CONV-06）
- 任意の環（`+ - *` と 0 があればよい型）の多項式の積を Karatsuba で `O(N^1.58)`（閾値以下は愚直）。long long・__int128・mod 付き整数・double・行列などで動く
- 長さが違う 2 つの積、平方
- テスト: 愚直と比較（long long と mod 付き整数の両方）。

## str_bitap.cpp  （STR-MATCH-05）
- Bitap（Shift-And）: パターン長 M ≤ 64 の高速版と、M が大きいときの多ワード版 `O(N M / 64)`。全出現位置
- 文字クラス（パターンの各位置で許す文字の集合。`[abc]`・`?` を書ける簡単な記法の解釈も）
- k 誤り（編集距離 ≤ k）で一致する終了位置（Wu–Manber）`O(N k M / 64)`、ハミング距離 ≤ k 版
- テスト: 愚直と比較。

## math_newton_multi.cpp  （MISC-NUM-02）
- 多変数のニュートン法（連立非線形方程式 F(x) = 0。ヤコビ行列は関数で渡すか、数値微分）、反復回数・許容誤差を指定、収束しなければ nullopt
- 実係数多項式の全部の実数根（Sturm 列で区間を分けて二分法、または微分の根で区切って二分法）、全部の複素根（Durand–Kerner）
- テスト: 根を代入して残差が小さいか、作った根から多項式を作って戻るか。

## ds_link_cut_tree_lazy.cpp  （TR-DYN-01）
- Link-Cut Tree（非再帰）: link / cut / evert（根の変更）/ connected / lca / パスの集約（モノイド）/ パスへの作用（遅延、テンプレート引数）/ 部分木の和（可換群の値、virtual な部分木の和を持つ）/ 頂点の値の更新
- テスト: 森を配列で持つ愚直と比較。

## ds_euler_tour_tree.cpp  （TR-DYN-02）
- Euler Tour Tree（平衡二分木はトリープかスプレー、非再帰が望ましい）: link / cut / connected / 根の付け替え / 部分木（ある辺を切ったときの片側）の和 / 部分木への加算 / 成分のサイズ・和
- テスト: 森を隣接リストで持ち毎回 DFS する愚直と比較。

## math_dirichlet_prefix.cpp  （NT-PRM-09）
- ⌊N/i⌋ の形の点だけで関数の累積和を持つ型（`QuotientTable`）: 番号付け、ディリクレ積の累積和 `O(N^{3/4})` 程度（または前半を篩う O(N^{2/3})）、ディリクレ逆元
- 汎用の杜教篩: 「g の累積和」と「f * g の累積和」を関数で渡すと、f の累積和を全部の ⌊N/i⌋ で `O(N^{2/3})`（前半は呼ぶ側の配列を使える）
- φ・μ の累積和を例に（N = 10^10 程度、値は long long か mod）
- テスト: 小さい N で愚直と比較。

## math_stern_brocot.cpp  （NT-MISC-06）
- Stern–Brocot 木: 既約分数 p/q までのパス（L/R の連長圧縮）、パスから分数、2 つの分数の LCA、深さ d の祖先、部分木が表す開区間
- 分母が N 以下の既約分数（ファレイ数列）の個数（φ の和）、x 以下の個数、k 番目のファレイ分数 `O(N log)` 程度
- 実数 x の最良近似（分母 ≤ N）
- 値は long long（積は __int128）
- テスト: 小さい N で全列挙と比較。

## math_lattice_path_bounded.cpp  （CMB-SEQ-07）
- 上下に境界がある格子路の数: 単調非減少列 a で A_i ≤ a_i < B_i（A, B は単調非減少）を満たす数え上げ（Library Checker の "Number of Increasing Sequences Between Two Sequences" と同じ問題）
  分割統治＋NTT（mod 998244353）で `O(N log^2 N)`、比較用の `O(N · 値の幅)` DP
- 傾き一定の直線境界（ax + by ≤ c の下側を通る経路の数）は反射法が使える場合の関数（使える条件を明記）
- テスト: DP と比較。

## math_set_power_series_comp.cpp  （POLY-SET-04）
- 集合冪級数（mod 998244353、2^N 要素、N ≤ 20）と 1 変数多項式 f の合成 f(a)（a(∅) = 0 を前提か、一般の場合を扱う）`O(2^N N^2)`（ランク付きゼータ変換、各点で多項式の合成を打ち切り付きで）
- ついでに exp / log / 冪 a^k、subset convolution
- テスト: 小さい N で愚直（subset convolution を繰り返す）と比較。

## geo_convex_line.cpp  （GEO-PG-02）
- 凸多角形（反時計回り、整数座標 long long、外積 __int128）と直線の交点（交わる 2 辺の番号と交点。交わらない・接する場合の区別）`O(log N)`
- 点から凸多角形への 2 本の接線（接点の頂点番号）`O(log N)`
- 方向ベクトル d に対して最も遠い頂点（極値）`O(log N)`
- テスト: 愚直（全辺を見る）と比較。

## geo_rotating_calipers.cpp  （GEO-HULL-02）
- 点集合（整数座標）の凸包を作ってから: 最小面積の外接長方形（実数で面積と 4 頂点）`O(N)`、最小周長の外接長方形、直径（最遠点対）、最小幅
- 各点について最も遠い点（凸包の頂点だけを候補にする。計算量は正直に書く）
- テスト: 小さい点集合で愚直と比較（長方形は全部の辺の向きを試す）。
