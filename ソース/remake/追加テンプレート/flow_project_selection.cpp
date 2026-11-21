// =============================================================================
//  燃やす埋める（プロジェクト選択）  ProjectSelection / MultiProjectSelection（2 値・多値の変数のコスト最小化を、制約を書くだけで最小カットに直して解く）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  各変数 x_i ∈ {0, 1} について「x_i = val ならコスト c」「x_i = 1 かつ x_j = 0 ならコスト c」といった項を足していき、
//  全部の合計コストが最小になる x を求める（最大化したいときは報酬を add_profit_* で足して solve_max）。
//  内部では s → i（x_i = 0 のコスト）、i → t（x_i = 1 のコスト）、i → j（x_i = 1 かつ x_j = 0 のコスト）の辺を張って最大流（Dinic）を流す。
//  x_i = 1 ⇔ 最小カットで s 側。2 変数の項が表せる条件は「劣モジュラ」: E(0,0) + E(1,1) ≤ E(0,1) + E(1,0)
//    例: 「プロジェクトを選ぶと報酬、ただし依存先も選ぶ必要がある」（燃やす埋める）、画像の 2 値化（隣と違うとコスト）、
//        「選んだ集合の中で 2 つ同時に選ぶと報酬」（同時に選ぶ報酬は OK、同時に選ぶコストは NG）
//    多値版: x_i ∈ {0..k_i-1} で「|x_i − x_j| に比例するコスト」「x_i − x_j ≤ d の制約」「ラベルごとのコスト」（凸な差のコストだけ表せる）
//
//  機能一覧（コスト・報酬は long long。変数は 0 始まり。val は 0 か 1）                         計算量
//    ProjectSelection ps(n)             変数 n 個（x_0..x_{n-1}）。ps.add_variable() で 1 個足す（番号を返す）
//    ps.add_constant(c)                 コストの定数項を足す                                            O(1)
//    ps.add_cost_if(i, val, c)          x_i = val ならコスト c（c は負でもよい）                           O(1)
//    ps.add_profit_if(i, val, p)        x_i = val なら報酬 p（コスト −p）                                  O(1)
//    ps.add_infinite_if(i, val)         x_i = val を禁止                                               O(1)
//    ps.add_cost_if_pair(i, vi, j, vj, c)  x_i = vi かつ x_j = vj ならコスト c（劣モジュラのときだけ。下の注意）  O(1)
//    ps.add_profit_if_pair(i, vi, j, vj, p)  x_i = vi かつ x_j = vj なら報酬 p（vi = vj のときだけ）            O(1)
//    ps.add_cost_if_differ(i, j, c)     x_i ≠ x_j ならコスト c（c ≥ 0）                                   O(1)
//    ps.add_profit_if_same(i, j, p)     x_i = x_j なら報酬 p（p ≥ 0）                                     O(1)
//    ps.add_profit_if_both(i, j, p)     x_i = x_j = 1 なら報酬 p（p ≥ 0）                                  O(1)
//    ps.add_infinite_if_pair(i, vi, j, vj)  x_i = vi かつ x_j = vj を禁止（vi ≠ vj のときだけ）              O(1)
//    ps.add_implication(i, j)           x_i = 1 ならば x_j = 1（i を選ぶなら j も選ぶ）                      O(1)
//    ps.add_table(i, j, E00, E01, E10, E11)  (x_i, x_j) = (a, b) のコストが Eab の一般形（劣モジュラのときだけ） O(1)
//    ps.solve() / ps.solve_max()        最小コスト / 最大報酬 −（コスト）の最大（実行不可能なら NONE = LLONG_MAX）  Dinic: O(V^2 E)（実際はずっと速い）
//    ps.get(i) / ps.values() / ps.feasible()   直前の solve の x_i（0 / 1）/ 全部 / 実行可能だったか           O(1) / O(N)
//    MultiProjectSelection mp(k)        変数 x_i ∈ {0..k_i-1}（k は vector<int>）。mp(n, k) は全部 k 値
//    mp.add_cost(i, v, c)               x_i = v ならコスト c                                             O(1)
//    mp.add_cost_if_ge(i, a, c) / add_cost_if_lt(i, b, c)   x_i ≥ a ならコスト c / x_i < b ならコスト c      O(1)
//    mp.add_cost_if_ge_lt(i, a, j, b, c)    x_i ≥ a かつ x_j < b ならコスト c（c ≥ 0。同じ変数でもよい）      O(1)
//    mp.add_cost_if_greater(i, j, d, w) w · max(0, x_i − x_j − d) のコスト（w ≥ 0）                       O(k)
//    mp.add_cost_abs_diff(i, j, w)      w · |x_i − x_j| のコスト（w ≥ 0）                                  O(k)
//    mp.add_forbid_if_ge_lt(i, a, j, b) x_i ≥ a かつ x_j < b を禁止（「x_i ≥ a ならば x_j ≥ b」）           O(1)
//    mp.add_forbid_greater(i, j, d)     x_i − x_j ≤ d を強制                                           O(k)
//    mp.restrict(i, lo, hi)             lo ≤ x_i ≤ hi に制限                                           O(1)
//    mp.add_constant(c) / mp.solve() / mp.solve_max() / mp.get(i) / mp.values() / mp.feasible()   ProjectSelection と同じ
//
//  注意:
//    - 2 変数の項が最小カットで表せるのは劣モジュラのときだけ。「両方 1 ならコスト（正）」「両方 0 ならコスト（正）」
//      「x_i = 1, x_j = 0 なら報酬」は表せない（x_j を反転した変数 y_j = 1 − x_j に置き換えて組み直す）。
//      表せない項を足すと assert で止まる。報酬は負のコストなので、同じ式で判定される
//    - コストの絶対値の合計は 10^17 以下（禁止は 10^18 の辺で表すため）。実行不可能な組合せは NONE を返す
//    - x の復元は「最小カットのうち s 側が最小のもの」（コストが同じ解が複数あるときは 1 が少ない方）
//    - 多値版は x_i ≥ a（a = 1..k_i-1）を 2 値変数にして鎖状に並べる（x_i ≥ a+1 ならば x_i ≥ a は無限大の辺）。差のコストは凸関数だけ
//  速さの目安: 乱数コストの 450×450 格子の 2 値化（辺 約 40 万）約 2〜3 秒、N = 2×10^5 の依存つきプロジェクト選択（辺 6×10^5）約 2〜3.5 秒、
//              100×100 の格子・16 値の多値版 約 1.5〜3.5 秒（どれも ACL の mf_graph と同じくらいの最大流の時間。ふつうの問題はもっと軽い）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    ps_test::random_test()  … 全 2^N 通り（多値版は全部の組合せ）の愚直解との突き合わせ
//    ps_test::benchmark()    … 速度計測
//    ps_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <cassert>
#include <chrono>
#include <climits>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace ps_internal {
// 非再帰の Dinic（最大流。辺は前向き星で持つ）
struct Dinic {
    std::vector<int> head, nxt, to, level, it, que, path;
    std::vector<long long> cap;
    explicit Dinic(int n = 0) : head(n, -1), level(n), it(n) { que.reserve(n); }
    void add_edge(int u, int v, long long c) {
        to.push_back(v), cap.push_back(c), nxt.push_back(head[u]), head[u] = (int)to.size() - 1;
        to.push_back(u), cap.push_back(0), nxt.push_back(head[v]), head[v] = (int)to.size() - 1;
    }
    bool bfs(int s, int t) {
        std::fill(level.begin(), level.end(), -1);
        que.clear(), que.push_back(s), level[s] = 0;
        for (size_t qi = 0; qi < que.size(); ++qi) {
            const int v = que[qi];
            for (int e = head[v]; e != -1; e = nxt[e]) {
                if (cap[e] > 0 && level[to[e]] < 0) {
                    level[to[e]] = level[v] + 1;
                    if (to[e] == t) return true;
                    que.push_back(to[e]);
                }
            }
        }
        return false;
    }
    long long flow(int s, int t, long long limit) {  // 最大で limit まで流す
        long long total = 0;
        while (total < limit && bfs(s, t)) {
            it = head;
            path.clear();
            int v = s;
            while (true) {
                if (v == t) {  // 見つけた道に流して、最初に飽和した辺の手前まで戻る
                    long long f = limit - total;
                    for (int e : path) f = std::min(f, cap[e]);
                    size_t first = path.size();
                    for (size_t i = 0; i < path.size(); ++i) {
                        cap[path[i]] -= f, cap[path[i] ^ 1] += f;
                        if (cap[path[i]] == 0 && first == path.size()) first = i;
                    }
                    total += f;
                    if (total >= limit) return total;
                    path.resize(first);
                    v = first == 0 ? s : to[path[first - 1]];
                    continue;
                }
                int& e = it[v];
                while (e != -1 && !(cap[e] > 0 && level[to[e]] == level[v] + 1)) e = nxt[e];
                if (e != -1) {
                    path.push_back(e), v = to[e];
                } else {
                    if (path.empty()) break;
                    level[v] = -1;  // 行き止まり
                    v = to[path.back() ^ 1], path.pop_back();
                }
            }
        }
        return total;
    }
};
}  // namespace ps_internal

struct ProjectSelection {
    static constexpr long long NONE = LLONG_MAX;              // 実行不可能のときの solve の返り値
    static constexpr long long INF_COST = 1000000000000000000LL;  // 禁止を表す辺の容量
    explicit ProjectSelection(int n = 0) : n_(n), u0_(n, 0), u1_(n, 0) {}
    int size() const { return n_; }
    int add_variable() {
        u0_.push_back(0), u1_.push_back(0);
        return n_++;
    }
    void add_constant(long long c) { const_ += c; }
    void add_cost_if(int i, int val, long long c) {  // x_i = val ならコスト c
        assert(0 <= i && i < n_ && (val == 0 || val == 1));
        (val ? u1_ : u0_)[i] += c;
    }
    void add_profit_if(int i, int val, long long p) { add_cost_if(i, val, -p); }
    void add_infinite_if(int i, int val) {  // x_i = val を禁止
        assert(0 <= i && i < n_ && (val == 0 || val == 1));
        if (val) edges_.push_back({i, SNK, INF_COST});  // i → t（x_i = 1 は s 側なので切れる）
        else edges_.push_back({SRC, i, INF_COST});      // s → i
    }
    // (x_i, x_j) = (a, b) のコストが Eab。E01 + E10 − E00 − E11 ≥ 0（劣モジュラ）でないと表せない
    void add_table(int i, int j, long long E00, long long E01, long long E10, long long E11) {
        assert(0 <= i && i < n_ && 0 <= j && j < n_ && i != j);
        const long long coef = E01 + E10 - E00 - E11;
        assert(coef >= 0 && "最小カットで表せない（劣モジュラでない）項: E00 + E11 <= E01 + E10 が必要");
        // E(a, b) = E00 + (E10 − E00) a + (E11 − E10) b + coef · (1 − a) b
        const_ += E00, u1_[i] += E10 - E00, u1_[j] += E11 - E10;
        if (coef > 0) edges_.push_back({j, i, coef});  // x_j = 1（s 側）かつ x_i = 0（t 側）で切れる
    }
    void add_cost_if_pair(int i, int vi, int j, int vj, long long c) {
        assert((vi == 0 || vi == 1) && (vj == 0 || vj == 1));
        long long E[2][2] = {{0, 0}, {0, 0}};
        E[vi][vj] = c;
        add_table(i, j, E[0][0], E[0][1], E[1][0], E[1][1]);
    }
    void add_profit_if_pair(int i, int vi, int j, int vj, long long p) { add_cost_if_pair(i, vi, j, vj, -p); }
    void add_cost_if_differ(int i, int j, long long c) { add_table(i, j, 0, c, c, 0); }
    void add_profit_if_same(int i, int j, long long p) { add_table(i, j, -p, 0, 0, -p); }
    void add_profit_if_both(int i, int j, long long p) { add_profit_if_pair(i, 1, j, 1, p); }
    void add_infinite_if_pair(int i, int vi, int j, int vj) {
        assert(0 <= i && i < n_ && 0 <= j && j < n_ && i != j && (vi == 0 || vi == 1) && (vj == 0 || vj == 1));
        assert(vi != vj && "最小カットで表せない禁止: (0, 0) や (1, 1) の禁止は劣モジュラでない");
        if (vi == 1) edges_.push_back({i, j, INF_COST});  // x_i = 1, x_j = 0 を禁止
        else edges_.push_back({j, i, INF_COST});          // x_i = 0, x_j = 1 を禁止
    }
    void add_implication(int i, int j) { add_infinite_if_pair(i, 1, j, 0); }  // x_i = 1 ならば x_j = 1

    long long solve() {  // 最小コスト。実行不可能なら NONE（このとき feasible() = false）
        const int s = n_, t = n_ + 1;
        ps_internal::Dinic g(n_ + 2);
        long long base = const_;
        for (int i = 0; i < n_; ++i) {
            const long long m = std::min(u0_[i], u1_[i]);
            base += m;
            if (u0_[i] > m) g.add_edge(s, i, u0_[i] - m);  // x_i = 0（t 側）で切れる
            if (u1_[i] > m) g.add_edge(i, t, u1_[i] - m);  // x_i = 1（s 側）で切れる
        }
        for (const auto& e : edges_) g.add_edge(e.u == SRC ? s : e.u, e.v == SNK ? t : e.v, e.c);
        const long long f = g.flow(s, t, INF_COST);
        x_.assign(n_, 0);
        if (f >= INF_COST) return feasible_ = false, NONE;
        g.bfs(s, t);  // 残余グラフで s から行ける側が x = 1
        for (int i = 0; i < n_; ++i) x_[i] = g.level[i] >= 0;
        feasible_ = true;
        return base + f;
    }
    long long solve_max() {  // 報酬を最大化（−（最小コスト））。実行不可能なら NONE
        const long long r = solve();
        return r == NONE ? NONE : -r;
    }
    int get(int i) const { return x_[i]; }
    const std::vector<int>& values() const { return x_; }
    bool feasible() const { return feasible_; }

   private:
    static constexpr int SRC = -1, SNK = -2;
    struct RawEdge { int u, v; long long c; };
    int n_;
    long long const_ = 0;
    std::vector<long long> u0_, u1_;  // x_i = 0 / 1 のときのコスト
    std::vector<RawEdge> edges_;
    std::vector<int> x_;
    bool feasible_ = false;
};

// 多値変数 x_i ∈ {0..k_i-1}。y_{i,a} = [x_i ≥ a]（a = 1..k_i-1）を 2 値変数にして、y_{i,a+1} = 1 ならば y_{i,a} = 1 とする
struct MultiProjectSelection {
    static constexpr long long NONE = ProjectSelection::NONE;
    explicit MultiProjectSelection(const std::vector<int>& k) : k_(k), base_(k.size() + 1, 0) {
        for (size_t i = 0; i < k.size(); ++i) assert(k[i] >= 1), base_[i + 1] = base_[i] + k[i] - 1;
        ps_ = ProjectSelection(base_.back());
        for (size_t i = 0; i < k.size(); ++i)
            for (int a = 1; a + 1 < k[i]; ++a) ps_.add_implication(node((int)i, a + 1), node((int)i, a));
    }
    MultiProjectSelection(int n, int k) : MultiProjectSelection(std::vector<int>(n, k)) {}
    void add_constant(long long c) { ps_.add_constant(c); }
    void add_cost(int i, int v, long long c) {  // x_i = v ならコスト c（[x = v] = y_v − y_{v+1}）
        assert(0 <= i && i < (int)k_.size() && 0 <= v && v < k_[i]);
        if (v == 0) ps_.add_constant(c);
        else ps_.add_cost_if(node(i, v), 1, c);
        if (v + 1 < k_[i]) ps_.add_cost_if(node(i, v + 1), 1, -c);
    }
    void add_cost_if_ge(int i, int a, long long c) {  // x_i ≥ a ならコスト c（c は負でもよい）
        const int A = st_ge(i, a);
        if (A == 1) ps_.add_constant(c);
        else if (A == 2) ps_.add_cost_if(node(i, a), 1, c);
    }
    void add_cost_if_lt(int i, int b, long long c) {  // x_i < b ならコスト c
        const int B = st_ge(i, b);
        if (B == 0) ps_.add_constant(c);
        else if (B == 2) ps_.add_cost_if(node(i, b), 0, c);
    }
    void add_cost_if_ge_lt(int i, int a, int j, int b, long long c) {  // x_i ≥ a かつ x_j < b ならコスト c（c ≥ 0）
        check_var(i), check_var(j);
        const int A = st_ge(i, a), B = st_ge(j, b);  // コストは「A が真 かつ B が偽」のとき
        if (A == 0 || B == 1) return;
        if (A == 1 && B == 0) ps_.add_constant(c);
        else if (A == 1) ps_.add_cost_if(node(j, b), 0, c);
        else if (B == 0) ps_.add_cost_if(node(i, a), 1, c);
        else if (i == j) {
            if (a < b) ps_.add_cost_if(node(i, a), 1, c), ps_.add_cost_if(node(i, b), 1, -c);  // y_a (1 − y_b) = y_a − y_b
        } else {
            ps_.add_cost_if_pair(node(i, a), 1, node(j, b), 0, c);
        }
    }
    void add_forbid_if_ge_lt(int i, int a, int j, int b) {  // x_i ≥ a かつ x_j < b を禁止
        check_var(i), check_var(j);
        const int A = st_ge(i, a), B = st_ge(j, b);
        if (A == 0 || B == 1) return;
        if (A == 1 && B == 0) bad_ = true;
        else if (A == 1) ps_.add_infinite_if(node(j, b), 0);
        else if (B == 0) ps_.add_infinite_if(node(i, a), 1);
        else if (i == j) {
            assert(a >= b && "同じ変数の途中の区間 [a, b) の禁止は表せない（凸でない）");
        } else {
            ps_.add_infinite_if_pair(node(i, a), 1, node(j, b), 0);
        }
    }
    // w · max(0, x_i − x_j − d) = Σ_a w · [x_i ≥ a + d かつ x_j < a]
    void add_cost_if_greater(int i, int j, int d, long long w) {
        assert(w >= 0);
        each_greater(i, j, d, false, w);
    }
    void add_cost_abs_diff(int i, int j, long long w) { add_cost_if_greater(i, j, 0, w), add_cost_if_greater(j, i, 0, w); }
    void add_forbid_greater(int i, int j, int d) { each_greater(i, j, d, true, 0); }  // x_i − x_j ≤ d を強制
    void restrict(int i, int lo, int hi) {  // lo ≤ x_i ≤ hi
        check_var(i);
        const int A = st_ge(i, lo);  // x_i ≥ lo が必要
        if (A == 0) bad_ = true;
        else if (A == 2) ps_.add_infinite_if(node(i, lo), 0);
        const int B = st_ge(i, hi + 1);  // x_i ≥ hi + 1 は禁止
        if (B == 1) bad_ = true;
        else if (B == 2) ps_.add_infinite_if(node(i, hi + 1), 1);
    }
    long long solve() {  // 最小コスト。実行不可能なら NONE
        if (bad_) return feasible_ = false, NONE;
        const long long r = ps_.solve();
        feasible_ = ps_.feasible();
        x_.assign(k_.size(), 0);
        if (feasible_)
            for (size_t i = 0; i < k_.size(); ++i)
                for (int a = 1; a < k_[i]; ++a) x_[i] += ps_.get(node((int)i, a));
        return r;
    }
    long long solve_max() {
        const long long r = solve();
        return r == NONE ? NONE : -r;
    }
    int get(int i) const { return x_[i]; }
    const std::vector<int>& values() const { return x_; }
    bool feasible() const { return feasible_; }

   private:
    std::vector<int> k_, base_;
    ProjectSelection ps_;
    std::vector<int> x_;
    bool bad_ = false, feasible_ = false;
    void check_var(int i) const { assert(0 <= i && i < (int)k_.size()); (void)i; }
    int node(int i, int a) const { return base_[i] + a - 1; }  // y_{i,a}（1 ≤ a ≤ k_i − 1）
    int st_ge(int i, int a) const { return a <= 0 ? 1 : (a >= k_[i] ? 0 : 2); }  // [x_i ≥ a]: 1 = 常に真 / 0 = 常に偽 / 2 = 変数
    void each_greater(int i, int j, int d, bool forbid, long long w) {
        check_var(i), check_var(j);
        const long long hi = (long long)k_[i] - 1 - d;
        for (long long a = 1; a <= hi; ++a) {
            if (a >= k_[j] && a + d <= 0) {  // [x_i ≥ a + d] も [x_j < a] も常に真の範囲はまとめて数える
                const long long e = std::min<long long>(-(long long)d, hi);
                if (forbid) bad_ = true;
                else ps_.add_constant(w * (e - a + 1));
                a = e;
                continue;
            }
            if (forbid) add_forbid_if_ge_lt(i, (int)(a + d), j, (int)a);
            else add_cost_if_ge_lt(i, (int)(a + d), j, (int)a, w);
        }
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace ps_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define PS_CHECK(...)                                                                                           \
    do {                                                                                                        \
        if (!(__VA_ARGS__)) {                                                                                   \
            std::cerr << "[flow_project_selection] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";   \
            std::exit(1);                                                                                       \
        }                                                                                                       \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
using Term = std::function<ll(const std::vector<int>&)>;  // 愚直解: 割り当て x に対するコスト（禁止は LLONG_MAX）

// 全部の割り当て（x_i ∈ [0, k_i)）を試して最小コストを返す。実行不可能なら nullopt
static std::optional<ll> brute(const std::vector<int>& k, const std::vector<Term>& terms, ll cst, std::vector<int>* arg = nullptr) {
    const int n = (int)k.size();
    std::vector<int> x(n, 0);
    std::optional<ll> best;
    while (true) {
        ll s = cst;
        bool ok = true;
        for (const auto& t : terms) {
            const ll v = t(x);
            if (v == LLONG_MAX) {
                ok = false;
                break;
            }
            s += v;
        }
        if (ok && (!best || s < *best)) best = s, (arg ? (void)(*arg = x) : (void)0);
        int p = 0;
        while (p < n && ++x[p] == k[p]) x[p++] = 0;
        if (p == n) break;
    }
    return best;
}

static void test_binary(std::mt19937_64& rng, ll& cases) {
    const int n = (int)rnd(rng, 0, 8);
    ProjectSelection ps(n);
    std::vector<Term> terms;
    ll cst = 0;
    const int nt = (int)rnd(rng, 0, 14);
    for (int t = 0; t < nt; ++t) {
        const int kind = (int)rnd(rng, 0, 12);
        if (n == 0) break;
        const int i = (int)rnd(rng, 0, n - 1);
        int j = (int)rnd(rng, 0, n - 1);
        if (n >= 2) while (j == i) j = (int)rnd(rng, 0, n - 1);
        const int vi = (int)rnd(rng, 0, 1), vj = (int)rnd(rng, 0, 1), val = (int)rnd(rng, 0, 1);
        const ll c = rnd(rng, -9, 9), p = rnd(rng, 0, 9);
        if (kind == 0) {
            ps.add_cost_if(i, val, c);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == val ? c : 0; });
        } else if (kind == 1) {
            ps.add_profit_if(i, val, c);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == val ? -c : 0; });
        } else if (kind == 2 && rnd(rng, 0, 5) == 0) {
            ps.add_infinite_if(i, val);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == val ? LLONG_MAX : 0; });
        } else if (kind == 3) {
            const ll cc = rnd(rng, -4, 4);
            ps.add_constant(cc), cst += cc;
        } else if (n >= 2) {
            if (kind == 4) {  // 劣モジュラになる c を選ぶ
                const ll cc = vi == vj ? -p : p;
                ps.add_cost_if_pair(i, vi, j, vj, cc);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == vi && x[j] == vj ? cc : 0; });
            } else if (kind == 5) {
                ps.add_profit_if_pair(i, vi, j, vi, p);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == vi && x[j] == vi ? -p : 0; });
            } else if (kind == 6) {
                ps.add_cost_if_differ(i, j, p);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] != x[j] ? p : 0; });
            } else if (kind == 7) {
                ps.add_profit_if_same(i, j, p);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == x[j] ? -p : 0; });
            } else if (kind == 8) {
                ps.add_profit_if_both(i, j, p);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == 1 && x[j] == 1 ? -p : 0; });
            } else if (kind == 9 && rnd(rng, 0, 3) == 0) {
                ps.add_infinite_if_pair(i, vi, j, 1 - vi);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == vi && x[j] == 1 - vi ? LLONG_MAX : 0; });
            } else if (kind == 10 && rnd(rng, 0, 3) == 0) {
                ps.add_implication(i, j);
                terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == 1 && x[j] == 0 ? LLONG_MAX : 0; });
            } else {  // 一般の表（劣モジュラになるまで引き直す）
                ll E[4];
                do {
                    for (auto& e : E) e = rnd(rng, -6, 6);
                } while (E[1] + E[2] - E[0] - E[3] < 0);
                ps.add_table(i, j, E[0], E[1], E[2], E[3]);
                terms.push_back([=](const std::vector<int>& x) -> ll { return E[x[i] * 2 + x[j]]; });
            }
        }
    }
    const std::vector<int> k(n, 2);
    std::vector<int> arg;
    const auto best = brute(k, terms, cst, &arg);
    const ll r = ps.solve();
    if (!best) {
        PS_CHECK(r == ProjectSelection::NONE && !ps.feasible());
        PS_CHECK(ps.solve_max() == ProjectSelection::NONE);
    } else {
        PS_CHECK(r == *best && ps.feasible());
        // 返ってきた x のコストも最小値と同じ
        ll s = cst;
        for (const auto& t : terms) {
            const ll v = t(ps.values());
            PS_CHECK(v != LLONG_MAX);
            s += v;
        }
        PS_CHECK(s == *best);
        for (int i = 0; i < n; ++i) PS_CHECK(ps.get(i) == ps.values()[i]);
        PS_CHECK(ps.solve_max() == -*best);
        PS_CHECK(ps.solve() == *best);  // 2 回目も同じ
    }
    cases += 4;
}

static void test_multi(std::mt19937_64& rng, ll& cases) {
    const int n = (int)rnd(rng, 1, 4);
    std::vector<int> k(n);
    for (auto& v : k) v = (int)rnd(rng, 1, 4);
    MultiProjectSelection mp(k);
    std::vector<Term> terms;
    ll cst = 0;
    const int nt = (int)rnd(rng, 0, 12);
    for (int t = 0; t < nt; ++t) {
        const int kind = (int)rnd(rng, 0, 11);
        const int i = (int)rnd(rng, 0, n - 1), j = (int)rnd(rng, 0, n - 1);
        const int a = (int)rnd(rng, -1, k[i] + 1), b = (int)rnd(rng, -1, k[j] + 1);
        const int v = (int)rnd(rng, 0, k[i] - 1), d = (int)rnd(rng, -3, 3);
        const ll c = rnd(rng, -9, 9), w = rnd(rng, 0, 9);
        if (kind == 0) {
            mp.add_cost(i, v, c);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] == v ? c : 0; });
        } else if (kind == 1) {
            mp.add_cost_if_ge(i, a, c);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] >= a ? c : 0; });
        } else if (kind == 2) {
            mp.add_cost_if_lt(i, a, c);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] < a ? c : 0; });
        } else if (kind == 3 || kind == 4) {
            mp.add_cost_if_ge_lt(i, a, j, b, w);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] >= a && x[j] < b ? w : 0; });
        } else if (kind == 5) {
            mp.add_cost_if_greater(i, j, d, w);
            terms.push_back([=](const std::vector<int>& x) -> ll { return w * std::max(0, x[i] - x[j] - d); });
        } else if (kind == 6) {
            mp.add_cost_abs_diff(i, j, w);
            terms.push_back([=](const std::vector<int>& x) -> ll { return w * std::abs(x[i] - x[j]); });
        } else if (kind == 7 && rnd(rng, 0, 2) == 0) {
            if (i == j && a < b) continue;  // 同じ変数の途中の区間の禁止は表せない
            mp.add_forbid_if_ge_lt(i, a, j, b);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] >= a && x[j] < b ? LLONG_MAX : 0; });
        } else if (kind == 8 && rnd(rng, 0, 2) == 0) {
            if (i == j) continue;
            mp.add_forbid_greater(i, j, d);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] - x[j] > d ? LLONG_MAX : 0; });
        } else if (kind == 9 && rnd(rng, 0, 2) == 0) {
            const int lo = (int)rnd(rng, -1, k[i]), hi = (int)rnd(rng, -1, k[i]);
            mp.restrict(i, lo, hi);
            terms.push_back([=](const std::vector<int>& x) -> ll { return x[i] < lo || x[i] > hi ? LLONG_MAX : 0; });
        } else if (kind == 10) {
            mp.add_constant(c), cst += c;
        }
    }
    std::vector<int> arg;
    const auto best = brute(k, terms, cst, &arg);
    const ll r = mp.solve();
    if (!best) {
        PS_CHECK(r == MultiProjectSelection::NONE && !mp.feasible());
        PS_CHECK(mp.solve_max() == MultiProjectSelection::NONE);
    } else {
        PS_CHECK(r == *best && mp.feasible());
        ll s = cst;
        for (const auto& t : terms) {
            const ll v = t(mp.values());
            PS_CHECK(v != LLONG_MAX);
            s += v;
        }
        PS_CHECK(s == *best);
        for (int i = 0; i < n; ++i) PS_CHECK(0 <= mp.get(i) && mp.get(i) < k[i]);
        PS_CHECK(mp.solve_max() == -*best);
    }
    cases += 4;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll cases = 0;
    for (int it = 0; it < 600 * TEST_SCALE; ++it) test_binary(rng, cases);
    for (int it = 0; it < 600 * TEST_SCALE; ++it) test_multi(rng, cases);
    {  // 境界: 変数 0 個・足したあとの add_variable
        ProjectSelection ps0;
        PS_CHECK(ps0.size() == 0 && ps0.solve() == 0 && ps0.feasible());
        ps0.add_constant(5);
        PS_CHECK(ps0.solve() == 5);
        const int a = ps0.add_variable(), b = ps0.add_variable();
        ps0.add_profit_if(a, 1, 7), ps0.add_profit_if(b, 1, 3), ps0.add_implication(a, b);
        PS_CHECK(ps0.solve_max() == 10 - 5 && ps0.get(a) == 1 && ps0.get(b) == 1);
        cases += 4;
    }
    {  // 1 値だけの多値変数・大きな d
        MultiProjectSelection mp(3, 1);
        mp.add_cost(1, 0, 4), mp.add_cost_if_greater(0, 2, -1000000000, 2), mp.add_cost_abs_diff(0, 1, 5);
        PS_CHECK(mp.solve() == 4 + 2 * 1000000000LL && mp.get(0) == 0);
        MultiProjectSelection mq(2, 3);
        mq.add_forbid_greater(0, 1, -1000000000);
        PS_CHECK(mq.solve() == MultiProjectSelection::NONE);
        cases += 2;
    }
    std::cout << "[flow_project_selection] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[flow_project_selection] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {  // 2 値: H × W の格子で、各マスの 0 / 1 のコストと、隣と違うときのコスト
        const int H = TEST_SCALE == 1 ? 60 : 450, W = H;
        const auto t0 = std::chrono::steady_clock::now();
        ProjectSelection ps(H * W);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                ps.add_cost_if(y * W + x, 0, rnd(rng, 0, 100)), ps.add_cost_if(y * W + x, 1, rnd(rng, 0, 100));
                if (x + 1 < W) ps.add_cost_if_differ(y * W + x, y * W + x + 1, rnd(rng, 0, 60));
                if (y + 1 < H) ps.add_cost_if_differ(y * W + x, (y + 1) * W + x, rnd(rng, 0, 60));
            }
        const ll r = ps.solve();
        std::cout << "[flow_project_selection] benchmark: 2 値 " << H << "x" << W << " の格子（N = " << H * W << "、辺 " << 2 * H * W << "）  "
                  << elapsed_ms(t0) << " ms  (check " << r % 1000 << ")\n";
    }
    {  // 燃やす埋める: N 個のプロジェクトと依存関係（報酬が正のものと負のものが混ざる）
        const int N = TEST_SCALE == 1 ? 3000 : 200000;
        const auto t0 = std::chrono::steady_clock::now();
        ProjectSelection ps(N);
        for (int i = 0; i < N; ++i) {
            ps.add_profit_if(i, 1, rnd(rng, -1000, 1000));
            for (int e = 0; e < 3; ++e) {
                const int j = (int)rnd(rng, 0, N - 1);
                if (j != i) ps.add_implication(i, j);
            }
        }
        const ll r = ps.solve_max();
        std::cout << "[flow_project_selection] benchmark: 依存つきプロジェクト選択 N = " << N << "（辺 3N）  " << elapsed_ms(t0) << " ms  (check " << r % 1000 << ")\n";
    }
    {  // 多値: H × W の格子で k 値のラベル、隣との差 |x_i − x_j| に比例するコスト
        const int H = TEST_SCALE == 1 ? 20 : 100, W = H, K = TEST_SCALE == 1 ? 6 : 16;
        const auto t0 = std::chrono::steady_clock::now();
        MultiProjectSelection mp(H * W, K);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                const int v = (int)rnd(rng, 0, K - 1);
                for (int a = 0; a < K; ++a) mp.add_cost(y * W + x, a, std::abs(a - v) * 3);
                if (x + 1 < W) mp.add_cost_abs_diff(y * W + x, y * W + x + 1, rnd(rng, 1, 5));
                if (y + 1 < H) mp.add_cost_abs_diff(y * W + x, (y + 1) * W + x, rnd(rng, 1, 5));
            }
        const ll r = mp.solve();
        std::cout << "[flow_project_selection] benchmark: 多値 " << H << "x" << W << " の格子・" << K << " 値・|差| のコスト  " << elapsed_ms(t0) << " ms  (check " << r % 1000 << ")\n";
    }
}

}  // namespace ps_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace ps_demo {

[[maybe_unused]] static std::string to_s(bool b) { return b ? "true" : "false"; }
[[maybe_unused]] static std::string to_s(const std::string& s) { return "\"" + s + "\""; }
[[maybe_unused]] static std::string to_s(const char* s) { return to_s(std::string(s)); }
[[maybe_unused]] static std::string to_s(char c) { return std::string("'") + c + "'"; }
[[maybe_unused]] static std::string to_s(double v) {
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
template <class T>
static std::string to_s(const T& v);
template <class A, class B>
static std::string to_s(const std::pair<A, B>& p);
template <class T>
static std::string to_s(const std::vector<T>& v);
template <class T>
static std::string to_s(const std::optional<T>& v);
template <class T>
static std::string to_s(const T& v) {  // << で出せるもの（整数など）
    std::ostringstream os;
    os << v;
    return os.str();
}
template <class A, class B>
static std::string to_s(const std::pair<A, B>& p) {
    return "(" + to_s(p.first) + ", " + to_s(p.second) + ")";
}
template <class T>
static std::string to_s(const std::vector<T>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + to_s(v[i]);
    return s + "]";
}
template <class T>
static std::string to_s(const std::optional<T>& v) {
    return v ? to_s(*v) : std::string("nullopt");
}
[[maybe_unused]] static std::string pad(const std::string& s, size_t w) {
    size_t cols = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const unsigned char c = (unsigned char)s[i];
        if ((c & 0xC0) == 0x80) continue;
        cols += (c >= 0xE0 ? 2 : 1);
    }
    return cols >= w ? s : s + std::string(w - cols, ' ');
}
[[maybe_unused]] static void banner(const std::string& s) {
    std::cout << "\n=====================================================================\n"
              << "  " << s << "\n"
              << "=====================================================================\n";
}
[[maybe_unused]] static void api(const std::string& usage, const std::string& ret, const std::string& what, const std::string& cost) {
    std::cout << "\n--------------------------------------------------------------------\n"
              << "■ " << usage << "\n"
              << "    返り値 : " << ret << "\n"
              << "    内容   : " << what << "\n"
              << "    計算量 : " << cost << "\n";
}
[[maybe_unused]] static void note(const std::string& s) { std::cout << "    " << s << "\n"; }
[[maybe_unused]] static void code(const std::string& s) { std::cout << "  " << s << "\n"; }
[[maybe_unused]] static void stmt(const std::string& s) { code(s + ";"); }
template <class V>
[[maybe_unused]] static void show(const char* expr, const V& v, const std::string& comment) {
    std::string line = "  " + pad(expr, 38) + " -> " + to_s(v);
    if (!comment.empty()) line = pad(line, 66) + "  // " + comment;
    std::cout << line << "\n";
}
#define SHOW(expr, comment) ps_demo::show(#expr, (expr), comment)
#define RUN(...)                \
    ps_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("燃やす埋める（flow_project_selection） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  ProjectSelection ps(n): add_variable / add_constant / add_cost_if / add_profit_if / add_infinite_if\n"
              << "                          add_cost_if_pair / add_profit_if_pair / add_cost_if_differ / add_profit_if_same / add_profit_if_both\n"
              << "                          add_infinite_if_pair / add_implication / add_table / solve / solve_max / get / values / feasible / size\n"
              << "  MultiProjectSelection mp(k): add_cost / add_cost_if_ge / add_cost_if_lt / add_cost_if_ge_lt / add_cost_if_greater / add_cost_abs_diff\n"
              << "                          add_forbid_if_ge_lt / add_forbid_greater / restrict / add_constant / solve / solve_max / get / values / feasible\n";

    api("【1】 add_profit_if / add_implication / solve_max()：プロジェクト選択（燃やす埋める）", "void / long long",
        "プロジェクト i を選ぶと報酬（x_i = 1）。i を選ぶなら j も選ぶ必要がある。報酬の最大を返す", "Dinic");
    RUN(ProjectSelection ps(4));
    RUN(ps.add_profit_if(0, 1, 10); ps.add_profit_if(1, 1, -4); ps.add_profit_if(2, 1, 6); ps.add_profit_if(3, 1, -3));
    RUN(ps.add_implication(0, 1); ps.add_implication(2, 1); ps.add_implication(2, 3));
    SHOW(ps.solve_max(), "0 と 1 を選ぶ（10 − 4）か、全部選ぶ（10 − 4 + 6 − 3 = 9）→ 9");
    SHOW(ps.values(), "選んだプロジェクト（1 = 選ぶ）");
    SHOW(ps.feasible(), "実行可能か");

    api("【2】 add_cost_if / add_constant / solve() / get(i) / size()", "void / long long / int", "x_i = val のコストと定数項。最小コストと各変数の値", "Dinic");
    RUN(ProjectSelection q(2));
    RUN(q.add_cost_if(0, 1, 5); q.add_cost_if(0, 0, 2); q.add_cost_if(1, 1, -3); q.add_constant(100));
    SHOW(q.solve(), "x_0 = 0（2）、x_1 = 1（−3）、定数 100");
    SHOW(q.get(0), "");
    SHOW(q.get(1), "");
    SHOW(q.size(), "変数の個数");
    RUN(int c = q.add_variable());
    RUN(q.add_cost_if(c, 1, -1));
    SHOW(q.solve(), "変数を足してからも解ける");

    api("【3】 add_cost_if_differ / add_profit_if_same / add_cost_if_pair：2 値化", "void", "隣と違うとコスト（c ≥ 0）/ 同じなら報酬（p ≥ 0）/ 2 変数の組にコスト（劣モジュラのとき）", "O(1)");
    RUN(ProjectSelection r(3));
    RUN(r.add_cost_if(0, 0, 9); r.add_cost_if(2, 1, 9));
    RUN(r.add_cost_if_differ(0, 1, 2); r.add_cost_if_differ(1, 2, 3));
    SHOW(r.solve(), "x_0 = 1、x_2 = 0 が望ましいが、境目に 2 か 3 のコスト");
    SHOW(r.values(), "");
    RUN(ProjectSelection r2(2));
    RUN(r2.add_profit_if_same(0, 1, 5); r2.add_cost_if(0, 1, 1); r2.add_cost_if(1, 0, 2));
    SHOW(r2.solve(), "同じ値なら報酬 5 − 1（両方 0 なら 2、両方 1 なら 1 のコスト）");
    RUN(ProjectSelection r3(2));
    RUN(r3.add_cost_if_pair(0, 1, 1, 0, 4); r3.add_cost_if(0, 0, 1); r3.add_cost_if(1, 1, 1));
    SHOW(r3.solve(), "x_0 = 1 かつ x_1 = 0 なら 4。他に 1 ずつのコスト");

    api("【4】 add_profit_if_both / add_profit_if_pair：同時に選ぶと報酬", "void", "x_i = x_j = 1 なら報酬 p（p ≥ 0）/ (vi, vj) の組が一致なら報酬", "O(1)");
    RUN(ProjectSelection u(2));
    RUN(u.add_cost_if(0, 1, 3); u.add_cost_if(1, 1, 4); u.add_profit_if_both(0, 1, 10));
    SHOW(u.solve_max(), "両方選ぶと 10 − 3 − 4 = 3（片方だけなら損）");
    RUN(ProjectSelection u2(2));
    RUN(u2.add_profit_if_pair(0, 0, 1, 0, 6); u2.add_cost_if(0, 1, 0); u2.add_profit_if(0, 1, 2));
    SHOW(u2.solve_max(), "x_0 = x_1 = 0 なら報酬 6、x_0 = 1 なら報酬 2 → 6");

    api("【5】 add_infinite_if / add_infinite_if_pair：禁止", "void / long long", "x_i = val や (x_i, x_j) = (vi, vj) の禁止（vi ≠ vj）。どうしても矛盾するなら NONE", "O(1)");
    RUN(ProjectSelection v(2));
    RUN(v.add_infinite_if_pair(0, 1, 1, 0); v.add_infinite_if(1, 1));
    SHOW(v.solve(), "x_0 = 1 かつ x_1 = 0 は禁止、x_1 = 1 も禁止 → x_0 = 0, x_1 = 0");
    RUN(v.add_infinite_if(0, 0));
    SHOW(v.solve() == ProjectSelection::NONE, "x_0 = 0 も禁止すると実行不可能");
    SHOW(v.feasible(), "");

    api("【6】 add_table(i, j, E00, E01, E10, E11)", "void", "(x_i, x_j) = (a, b) のコストを表で渡す（E00 + E11 ≤ E01 + E10 のとき）", "O(1)");
    RUN(ProjectSelection w(2));
    RUN(w.add_table(0, 1, 0, 5, 3, 1));
    SHOW(w.solve(), "(0,0) → 0");
    RUN(w.add_cost_if(0, 0, 4); w.add_cost_if(1, 0, 4));
    SHOW(w.solve(), "x = (1, 1) が 1 + 0 + 0 = 1 で最小");
    note("表せない例: E00 = E11 = 5, E01 = E10 = 0 は assert で止まる（両方同じだとコスト → 片方を反転した変数にする）");

    api("【7】 MultiProjectSelection：多値変数のコスト・差のコスト・制約", "void / long long", "x_i ∈ {0..k_i-1}。ラベルごとのコスト、|x_i − x_j| に比例するコスト、x_i − x_j ≤ d などの制約", "Dinic");
    RUN(MultiProjectSelection mp(std::vector<int>{4, 4, 4}));
    RUN(mp.add_cost(0, 3, -10); mp.add_cost(2, 0, -10));
    RUN(mp.add_cost_abs_diff(0, 1, 2); mp.add_cost_abs_diff(1, 2, 2));
    SHOW(mp.solve(), "x_0 = 3 と x_2 = 0 がうれしいが、間の x_1 との差が 3 ずつ（コスト 2 ずつ）");
    SHOW(mp.values(), "");
    SHOW(mp.get(1), "");
    RUN(mp.restrict(1, 1, 2); mp.add_forbid_greater(0, 2, 1));
    SHOW(mp.solve(), "1 ≤ x_1 ≤ 2、x_0 − x_2 ≤ 1 の制約つき");
    SHOW(mp.values(), "");

    api("【8】 add_cost_if_ge / add_cost_if_lt / add_cost_if_ge_lt / add_cost_if_greater / add_forbid_if_ge_lt / add_constant", "void",
        "x_i ≥ a ならコスト / x_i < b ならコスト / x_i ≥ a かつ x_j < b ならコスト / w·max(0, x_i − x_j − d) / 禁止", "O(1)（greater は O(k)）");
    RUN(MultiProjectSelection m2(2, 5));
    RUN(m2.add_cost_if_ge(0, 3, 4); m2.add_cost_if_lt(1, 2, 4); m2.add_cost_if_ge_lt(0, 1, 1, 4, 1));
    SHOW(m2.solve(), "x_0 ≥ 1 かつ x_1 < 4 のコスト 1 を避ける");
    SHOW(m2.values(), "");
    RUN(m2.add_cost_if_greater(0, 1, 0, 10); m2.add_forbid_if_ge_lt(0, 2, 1, 3); m2.add_constant(1000));
    SHOW(m2.solve_max(), "報酬の最大 = −（最小コスト）");
    SHOW(m2.values(), "x_0 ≥ 2 なら x_1 ≥ 3 が必要、x_0 > x_1 は高コスト");
    SHOW(m2.feasible(), "");
}

}  // namespace ps_demo

// =============================================================================
//  Windows のコンソールで日本語が文字化けしないようにする（Windows 以外では何もしない）
// =============================================================================
#ifdef _WIN32
extern "C" __declspec(dllimport) int __stdcall SetConsoleOutputCP(unsigned int);
#endif
static void setup_console() {
#ifdef _WIN32
    const char* probe = "あ";  // UTF-8 なら 0xE3 0x81 0x82、CP932 なら 0x82 0xA0
    SetConsoleOutputCP((unsigned char)probe[0] == 0xE3 ? 65001u : 932u);
#endif
}

int main() {
    setup_console();
    ps_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    ps_test::benchmark();    // 速度計測
    ps_demo::demo();         // 使い方デモ
    return 0;
}
