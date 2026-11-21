# 続きのやり方（remake 追加テンプレート作成）

依頼（2026-11-18）: `renewal_template\docs\13_missing_check_priority.md` の優先度 1・2・3・4a（93 件、81 ファイル）を実装し、
`C:\atcoder_template\典型90\ソース\remake\追加テンプレート\` に新規ファイルとして置く。既存ファイルは変更しない。
Dynalist は直接更新せず、いつもの `dynalist_items_*.txt` 形式のファイルを出力する。実装は Sonnet / Haiku のサブエージェントに任せてトークンを節約する。

## このフォルダの中身

- `PROGRESS.md` … ファイルごとの状態（済・途中・未着手）
- `SPEC.md` … 全エージェント共通の作成仕様（形式・Main_base と衝突しない名前・テスト・Dynalist の書き方）
- `TASKS.md` … ファイルごとの中身の仕様
- `batches.txt` … エージェントへの割り当て（1 行 = 1 エージェント: バッチ名 モデル ファイル…）
- `check.sh` … 1 ファイルの検査（目印・警告 0・実行・サニタイザ・Main_base に貼ってコンパイル）。ALL OK で合格
- `ref/` … 手本（example_ds_slope_trick.cpp）と Main_base.cpp の控え
- `wip.tgz` … 作りかけ・検査前のファイル（remake_add/ の .cpp と dynalist/*.txt をまとめたもの）

## 新しいセッションで続けるとき

1. このフォルダ（`C:\atcoder_template\典型90\ソース\_remake_add_work`）と `ソース` をつなぎ、中身をクラウドの作業場所にコピーする:
   `/root/work/` に SPEC.md・TASKS.md・check.sh・batches.txt・ref/、`/mnt/user-data/outputs/` に wip.tgz を展開（remake_add/ ができる）。
2. ACL を `git clone --depth 1 https://github.com/atcoder/ac-library.git /root/work/acl`（check.sh の [4] で使う）
3. 既存テンプレートの参考用に `ソース\remake` を `/root/snap/remake_template/remake/` に置く（TASKS.md の参照先）
4. PROGRESS.md で「途中」「未着手」のファイルを、batches.txt のまとまりでエージェントに渡す（プロンプトは「SPEC.md と手本を読み、TASKS.md の担当節を読み、remake_add に書いて check.sh で ALL OK、dynalist に項目、短く報告」）
5. 終わったファイルは check.sh で確認 → 先頭に UTF-8 BOM を付けて `remake\追加テンプレート\` に書き込む → PROGRESS.md を更新
6. 全部終わったら dynalist/*.txt をファイル名順に連結して `ソース\dynalist_items_remake_add.txt` に出力する

## 気づいた直し（最後にまとめて直す）

- dp_knapsack_extra: 「ABC271 D Flip Cards」→ 問題名は「Flip and Adjust」
- ds_dynamic_kth: benchmark で set+kth 各 2×10^5 回が約 3 秒（他の検査と並行時）。O(log N log V) にしては遅いので、空いているときに測り直して必要なら高速化する
- ds_rect_add_rect_sum: オフライン版（矩形 2×10^5・質問 2×10^5）約 1.9 秒。同上
- 全体: 速さの目安は並行実行中の計測で大きめに出ている可能性がある。最後に空いた状態で benchmark を測り直す
- dp_merge_cost: Garsia–Wachs は最悪 O(N^2)（N = 2×10^5 の降順で約 2 秒）。必要なら O(N log N) 版に作り直す
- math_lattice_path_bounded: O(N log^2 N) の分割統治版は未実装（窓の DP＋畳み込み、窓が毎列変わると N, W ≤ 10^4 程度）。作り直す候補
- ds_euler_tour_tree: cut+link・部分木加算・和を各 2×10^5 回で約 2〜3 秒（辺の検索に unordered_map）。高速化の候補
- ds_kd_tree: 大きい矩形のクエリ 10^5 回で約 2〜3 秒
- ds_pairing_heap: 単純な push/pop が priority_queue の約 5 倍遅い（10^6 個で 1.25 秒）。実装の見直し候補
- graph_chinese_postman: 有向版は最小費用流が遅く M ≤ 10^4 程度まで
- flow_network_simplex / flow_cost_scaling: 全頂点に供給がある木・パスのような細長い入力が苦手（N = 3×10^4 で約 10 秒など）
