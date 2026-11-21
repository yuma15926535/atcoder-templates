// =============================================================================
//  Ford–Fulkerson 法の最大流（DFS 増加路・Edmonds–Karp（BFS）・容量スケーリング。辺を足したあと続きを流せる）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  s から t への最大流を、残余グラフの増加路を 1 本ずつ見つけて流す方法で求める。コードが短く、小さい流量・小さいグラフで十分速い。
//  辺を足したあとにもう一度 flow を呼ぶと、いまの流れを残したまま続きを流せる（逐次増加。「辺を 1 本ずつ足しながら最大流を答える」問題に向く）。
//  流した量の上限 limit を指定できる（「F だけ流したい」）。最小カット・辺ごとの流量も取れる
//    例: 二部マッチング（流量が小さい）、「辺を足していくと最大流がどう増えるか」を毎回答える問題
//
//  機能一覧（容量・流量は long long。頂点は 0 始まり。CAP_INF = 4×10^18 が「無限」）                      計算量（F = 流量）
//    FordFulkerson g(n)                     頂点 n 個
//    g.add_vertex() -> int                  頂点を 1 つ足す（番号を返す）                                    O(1)
//    g.add_edge(u, v, cap) -> int           u → v の辺（容量 cap）。辺番号を返す。流したあとに足してもよい          O(1)
//    g.flow_dfs(s, t, limit = CAP_INF)      DFS で増加路を探して流す。流した量を返す                           O(F (N + M))
//    g.flow_bfs(s, t, limit = CAP_INF)      Edmonds–Karp（BFS で最短の増加路）                               O(N M^2)（容量によらない）
//    g.flow_scaling(s, t, limit = CAP_INF)  容量スケーリング（容量の大きい道から流す）                           O(M^2 log U)（U = 最大容量）
//    g.flow(s, t, limit = CAP_INF)          flow_scaling と同じ（容量が大きくても安全な既定）
//    g.min_cut(s) -> vector<char>           残余グラフで s から行ける頂点が 1（最小カットの s 側）               O(N + M)
//    g.cut_edges(s) -> vector<int>          最小カットをまたぐ辺（s 側 → 反対側）の辺番号                        O(N + M)
//    g.get_edge(id) / g.edges()             {from, to, cap, flow}（辺ごとの容量と流量）                         O(1) / O(M)
//    g.flow_of(id)                          辺 id の流量                                                    O(1)
//    g.reset_flow()                         流量を全部 0 に戻す（辺は残す）                                   O(M)
//    g.size() / g.edge_count()              頂点数 / 辺の数
//
//  注意:
//    - 各 flow_* は「今回流した量」を返す（足し合わせた合計ではない）。同じ s, t で続けて呼ぶこと。s == t は 0 を返す
//    - 辺を足したあとに flow を呼ぶと、前の流れを残したまま増加路を探し直す。limit を指定して止めた続きも同じ
//    - flow_dfs は流量が大きい（容量が大きい）と遅い。迷ったら flow（スケーリング）か flow_bfs を使う
//    - 流量の合計が 4×10^18 を超える（無限の道がある）ようなものは扱わない。CAP_INF は「実際には使い切らない大きな容量」の意味
//    - 流れが一意でないとき、どの最大流が出るかは決まっていない。最小カットの s 側は残余グラフで s から行ける頂点（最小の s 側）
//  速さの目安: 乱数グラフ N = 2×10^4, M = 10^5（容量 1〜100）で flow_scaling 約 0.02 秒（DFS 約 0.24 秒・BFS 約 0.08 秒。Dinic 約 0.03 秒）、
//              容量 1〜10^9 で flow_scaling 約 0.2 秒（BFS 約 0.14 秒）、二部マッチング 左右 10^4・辺 5×10^4 で flow_scaling 約 0.5 秒（Dinic は約 0.03 秒）。
//              大きい問題や辺が多い問題は Dinic 系（ACL の mf_graph）の方が速い。これは「辺を足しながら続きを流す」「コードが短い」ときに使う
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    ff_test::random_test()  … 自前の Dinic との突き合わせ（流量・最小カット・辺ごとの流量・limit・逐次増加）
//    ff_test::benchmark()    … 速度計測（Dinic と比較）
//    ff_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct FordFulkerson {
    static constexpr long long CAP_INF = 4000000000000000000LL;
    struct Edge {
        int from, to;
        long long cap, flow;
    };
    explicit FordFulkerson(int n = 0) : n_(n), head_(n, -1), mark_(n, 0), it_(n, -1) {}
    int size() const { return n_; }
    int edge_count() const { return (int)to_.size() / 2; }
    int add_vertex() {
        head_.push_back(-1), mark_.push_back(0), it_.push_back(-1);
        return n_++;
    }
    int add_edge(int from, int to, long long cap) {
        const int id = edge_count();
        to_.push_back(to), res_.push_back(cap), nxt_.push_back(head_[from]), head_[from] = 2 * id;
        to_.push_back(from), res_.push_back(0), nxt_.push_back(head_[to]), head_[to] = 2 * id + 1;
        return id;
    }
    // DFS で増加路を 1 本ずつ流す
    long long flow_dfs(int s, int t, long long limit = CAP_INF) {
        long long total = 0;
        if (s == t) return 0;
        while (total < limit) {
            const long long f = augment(s, t, 1, limit - total);
            if (f == 0) break;
            total += f;
        }
        return total;
    }
    // Edmonds–Karp（BFS で辺の数が最短の増加路）
    long long flow_bfs(int s, int t, long long limit = CAP_INF) {
        long long total = 0;
        if (s == t) return 0;
        std::vector<int> prev(n_), que;
        que.reserve(n_);
        while (total < limit) {
            std::fill(prev.begin(), prev.end(), -2);
            prev[s] = -1, que.clear(), que.push_back(s);
            for (size_t qi = 0; qi < que.size() && prev[t] == -2; ++qi) {
                const int v = que[qi];
                for (int e = head_[v]; e != -1; e = nxt_[e])
                    if (res_[e] > 0 && prev[to_[e]] == -2) prev[to_[e]] = e, que.push_back(to_[e]);
            }
            if (prev[t] == -2) break;
            long long f = limit - total;
            for (int v = t; v != s; v = to_[prev[v] ^ 1]) f = std::min(f, res_[prev[v]]);
            for (int v = t; v != s; v = to_[prev[v] ^ 1]) res_[prev[v]] -= f, res_[prev[v] ^ 1] += f;
            total += f;
        }
        return total;
    }
    // 容量スケーリング: 残余容量が delta 以上の辺だけで増加路を探し、なくなったら delta を半分にする
    long long flow_scaling(int s, int t, long long limit = CAP_INF) {
        long long total = 0;
        if (s == t || limit <= 0) return 0;
        long long mx = 1;
        for (long long r : res_) mx = std::max(mx, r);
        long long delta = 1;
        while (delta * 2 <= std::min(mx, limit)) delta *= 2;
        for (; delta >= 1 && total < limit; delta >>= 1) {
            while (total < limit) {
                const long long f = augment(s, t, delta, limit - total);
                if (f == 0) break;
                total += f;
            }
        }
        return total;
    }
    long long flow(int s, int t, long long limit = CAP_INF) { return flow_scaling(s, t, limit); }
    std::vector<char> min_cut(int s) const {
        std::vector<char> seen(n_, 0);
        std::vector<int> st = {s};
        seen[s] = 1;
        while (!st.empty()) {
            const int v = st.back();
            st.pop_back();
            for (int e = head_[v]; e != -1; e = nxt_[e])
                if (res_[e] > 0 && !seen[to_[e]]) seen[to_[e]] = 1, st.push_back(to_[e]);
        }
        return seen;
    }
    std::vector<int> cut_edges(int s) const {
        const std::vector<char> side = min_cut(s);
        std::vector<int> ids;
        for (int i = 0; i < edge_count(); ++i)
            if (side[to_[2 * i + 1]] && !side[to_[2 * i]]) ids.push_back(i);
        return ids;
    }
    Edge get_edge(int i) const { return {to_[2 * i + 1], to_[2 * i], res_[2 * i] + res_[2 * i + 1], res_[2 * i + 1]}; }
    std::vector<Edge> edges() const {
        std::vector<Edge> r;
        r.reserve(edge_count());
        for (int i = 0; i < edge_count(); ++i) r.push_back(get_edge(i));
        return r;
    }
    long long flow_of(int i) const { return res_[2 * i + 1]; }
    void reset_flow() {
        for (int i = 0; i < edge_count(); ++i) res_[2 * i] += res_[2 * i + 1], res_[2 * i + 1] = 0;
    }

   private:
    int n_;
    std::vector<int> head_, nxt_, to_, mark_, it_, path_;
    std::vector<long long> res_;  // 残余容量（辺 i は 2i が前向き、2i + 1 が逆向き。逆向きの残余 = 流量）
    int stamp_ = 0;
    // 残余容量 delta 以上の辺だけで s → t の道を DFS（非再帰）で 1 本探して流す。流した量（なければ 0）を返す
    long long augment(int s, int t, long long delta, long long limit) {
        ++stamp_;
        path_.clear();
        int v = s;
        mark_[s] = stamp_, it_[s] = head_[s];
        while (v != t) {
            int& e = it_[v];
            while (e != -1 && !(res_[e] >= delta && mark_[to_[e]] != stamp_)) e = nxt_[e];
            if (e != -1) {
                path_.push_back(e);
                v = to_[e];
                mark_[v] = stamp_, it_[v] = head_[v];
            } else {
                if (path_.empty()) return 0;
                v = to_[path_.back() ^ 1];
                path_.pop_back();
            }
        }
        long long f = limit;
        for (int e : path_) f = std::min(f, res_[e]);
        for (int e : path_) res_[e] -= f, res_[e ^ 1] += f;
        return f;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace ff_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define FF_CHECK(...)                                                                                          \
    do {                                                                                                       \
        if (!(__VA_ARGS__)) {                                                                                  \
            std::cerr << "[flow_ford_fulkerson] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";     \
            std::exit(1);                                                                                      \
        }                                                                                                      \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;

// 比較用の Dinic（テスト側の別実装。再帰版）
struct Dinic {
    struct E {
        int to;
        ll cap;
    };
    std::vector<E> es;
    std::vector<std::vector<int>> g;
    std::vector<int> level, it;
    explicit Dinic(int n) : g(n), level(n), it(n) {}
    void add(int u, int v, ll c) {
        g[u].push_back((int)es.size()), es.push_back({v, c});
        g[v].push_back((int)es.size()), es.push_back({u, 0});
    }
    bool bfs(int s, int t) {
        std::fill(level.begin(), level.end(), -1);
        std::vector<int> q = {s};
        level[s] = 0;
        for (size_t i = 0; i < q.size(); ++i)
            for (int id : g[q[i]])
                if (es[id].cap > 0 && level[es[id].to] < 0) level[es[id].to] = level[q[i]] + 1, q.push_back(es[id].to);
        return level[t] >= 0;
    }
    ll dfs(int v, int t, ll f) {
        if (v == t) return f;
        for (int& i = it[v]; i < (int)g[v].size(); ++i) {
            const int id = g[v][i];
            if (es[id].cap > 0 && level[es[id].to] == level[v] + 1) {
                const ll d = dfs(es[id].to, t, std::min(f, es[id].cap));
                if (d > 0) {
                    es[id].cap -= d, es[id ^ 1].cap += d;
                    return d;
                }
            }
        }
        return 0;
    }
    ll run(int s, int t) {
        ll total = 0;
        if (s == t) return 0;
        while (bfs(s, t)) {
            std::fill(it.begin(), it.end(), 0);
            while (ll f = dfs(s, t, (ll)4e18)) total += f;
        }
        return total;
    }
};

struct Ed {
    int u, v;
    ll cap;
};

static ll dinic_value(int n, const std::vector<Ed>& E, int s, int t) {
    Dinic d(n);
    for (const auto& e : E) d.add(e.u, e.v, e.cap);
    return d.run(s, t);
}

// 流れの検査: 容量の範囲・s と t 以外で保存・s から出る正味の量が total
static void verify_flow(const FordFulkerson& g, const std::vector<Ed>& E, int s, int t, ll total) {
    std::vector<ll> bal(g.size(), 0);
    FF_CHECK(g.edge_count() == (int)E.size());
    for (size_t i = 0; i < E.size(); ++i) {
        const auto e = g.get_edge((int)i);
        FF_CHECK(e.from == E[i].u && e.to == E[i].v && e.cap == E[i].cap);
        FF_CHECK(0 <= e.flow && e.flow <= e.cap && g.flow_of((int)i) == e.flow);
        bal[e.from] += e.flow, bal[e.to] -= e.flow;
    }
    for (int v = 0; v < g.size(); ++v)
        if (v != s && v != t) FF_CHECK(bal[v] == 0);
    FF_CHECK(bal[s] == total && bal[t] == -total);
    FF_CHECK(g.edges().size() == E.size());
}

// 最大流に達しているときの最小カットの検査
static void verify_cut(const FordFulkerson& g, const std::vector<Ed>& E, int s, int t, ll total) {
    const auto side = g.min_cut(s);
    FF_CHECK(side[s] == 1 && side[t] == 0);
    ll cut = 0;
    std::vector<int> ids;
    for (size_t i = 0; i < E.size(); ++i) {
        if (side[E[i].u] && !side[E[i].v]) {
            cut += E[i].cap, ids.push_back((int)i);
            FF_CHECK(g.flow_of((int)i) == E[i].cap);
        }
        if (!side[E[i].u] && side[E[i].v]) FF_CHECK(g.flow_of((int)i) == 0);
    }
    FF_CHECK(cut == total);
    FF_CHECK(g.cut_edges(s) == ids);
}

static ll run_mode(FordFulkerson& g, int mode, int s, int t, ll limit) {
    if (mode == 0) return g.flow_dfs(s, t, limit);
    if (mode == 1) return g.flow_bfs(s, t, limit);
    if (mode == 2) return g.flow_scaling(s, t, limit);
    return g.flow(s, t, limit);
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    ll cases = 0;
    // (1) 小さいグラフ: 4 つの方法 × Dinic との比較・流れの検査・最小カットの検査
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 8), m = (int)rnd(rng, 0, 20);
        const bool big = rnd(rng, 0, 5) == 0;
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), big ? rnd(rng, 0, 1000000000000LL) : rnd(rng, 0, 10)});
        const int s = (int)rnd(rng, 0, n - 1);
        int t = (int)rnd(rng, 0, n - 1);
        if (t == s) t = (s + 1) % n;
        const ll want = dinic_value(n, E, s, t);
        for (int mode = 0; mode < 4; ++mode) {
            if (big && mode == 0) continue;
            FordFulkerson g(n);
            for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
            const ll f = run_mode(g, mode, s, t, FordFulkerson::CAP_INF);
            FF_CHECK(f == want);
            verify_flow(g, E, s, t, f);
            verify_cut(g, E, s, t, f);
            FF_CHECK(run_mode(g, mode, s, t, FordFulkerson::CAP_INF) == 0);  // もう流せない
            cases += 4;
        }
    }
    // (2) limit: 途中で止めて、続きを流す
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 8), m = (int)rnd(rng, 0, 20);
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, 10)});
        const int s = 0, t = n - 1;
        const ll want = dinic_value(n, E, s, t);
        const ll L = rnd(rng, 0, want + 3);
        const int mode = (int)rnd(rng, 0, 3), mode2 = (int)rnd(rng, 0, 3);
        FordFulkerson g(n);
        for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
        const ll f1 = run_mode(g, mode, s, t, L);
        FF_CHECK(f1 == std::min(L, want));
        verify_flow(g, E, s, t, f1);
        const ll f2 = run_mode(g, mode2, s, t, FordFulkerson::CAP_INF);
        FF_CHECK(f1 + f2 == want);
        verify_flow(g, E, s, t, want);
        verify_cut(g, E, s, t, want);
        cases += 5;
    }
    // (3) 逐次増加: 辺（と頂点）を足しながら、毎回その時点の最大流（Dinic）と合うか
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        int n = (int)rnd(rng, 2, 6);
        const int s = 0, t = 1;
        FordFulkerson g(n);
        std::vector<Ed> E;
        ll total = 0;
        const int rounds = (int)rnd(rng, 1, 6);
        for (int r = 0; r < rounds; ++r) {
            if (rnd(rng, 0, 3) == 0) g.add_vertex(), ++n;
            const int add = (int)rnd(rng, 0, 5);
            for (int k = 0; k < add; ++k) {
                const Ed e = {(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, 8)};
                E.push_back(e);
                FF_CHECK(g.add_edge(e.u, e.v, e.cap) == (int)E.size() - 1);
            }
            total += run_mode(g, (int)rnd(rng, 0, 3), s, t, FordFulkerson::CAP_INF);
            FF_CHECK(total == dinic_value(n, E, s, t));
            verify_flow(g, E, s, t, total);
            verify_cut(g, E, s, t, total);
            FF_CHECK(g.size() == n);
            cases += 4;
        }
    }
    // (4) 少し大きいグラフ・容量が大きい: bfs / scaling / flow と Dinic。reset_flow のあとにもう一度
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 10, 40), m = (int)rnd(rng, 20, 200);
        const bool small = rnd(rng, 0, 1) == 0;
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), small ? rnd(rng, 0, 30) : rnd(rng, 0, 1000000000000LL)});
        const int s = (int)rnd(rng, 0, n - 1), t = (s + 1 + (int)rnd(rng, 0, n - 2)) % n;
        const ll want = dinic_value(n, E, s, t);
        FordFulkerson g(n);
        for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
        for (int mode = small ? 0 : 1; mode < 4; ++mode) {
            const ll f = run_mode(g, mode, s, t, FordFulkerson::CAP_INF);
            FF_CHECK(f == want);
            verify_flow(g, E, s, t, f);
            verify_cut(g, E, s, t, f);
            g.reset_flow();
            for (int i = 0; i < g.edge_count(); ++i) FF_CHECK(g.flow_of(i) == 0);
            cases += 4;
        }
    }
    {  // 境界: 辺なし・s == t・容量 0・CAP_INF の辺・自己ループ・並列辺
        FordFulkerson a(2);
        FF_CHECK(a.flow(0, 1) == 0 && a.flow_dfs(0, 1) == 0 && a.flow_bfs(0, 1) == 0);
        FF_CHECK(a.min_cut(0)[0] == 1 && a.min_cut(0)[1] == 0 && a.cut_edges(0).empty());
        FordFulkerson b(3);
        b.add_edge(0, 1, 5), b.add_edge(1, 2, 5);
        FF_CHECK(b.flow(1, 1) == 0 && b.flow(0, 0, 3) == 0);
        FF_CHECK(b.flow(0, 2, 0) == 0 && b.flow(0, 2) == 5);
        FordFulkerson c(2);
        c.add_edge(0, 1, FordFulkerson::CAP_INF);
        FF_CHECK(c.flow(0, 1) == FordFulkerson::CAP_INF);
        FordFulkerson d(3);
        d.add_edge(0, 1, FordFulkerson::CAP_INF), d.add_edge(1, 2, 7), d.add_edge(1, 1, 100), d.add_edge(0, 2, 3), d.add_edge(0, 2, 4);
        FF_CHECK(d.flow(0, 2) == 14);
        FordFulkerson e(2);  // 逆向きの辺だけ
        e.add_edge(1, 0, 9);
        FF_CHECK(e.flow(0, 1) == 0 && e.flow(1, 0) == 9);
        cases += 14;
    }
    std::cout << "[flow_ford_fulkerson] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[flow_ford_fulkerson] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    auto run_case = [&](const char* title, int n, const std::vector<Ed>& E, int s, int t, bool with_dfs) {
        long long t_dfs = -1, t_bfs, t_sc, t_di;
        ll v_dfs = -1, v_bfs, v_sc, v_di;
        if (with_dfs) {
            const auto t0 = std::chrono::steady_clock::now();
            FordFulkerson g(n);
            for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
            v_dfs = g.flow_dfs(s, t), t_dfs = elapsed_ms(t0);
        }
        {
            const auto t0 = std::chrono::steady_clock::now();
            FordFulkerson g(n);
            for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
            v_bfs = g.flow_bfs(s, t), t_bfs = elapsed_ms(t0);
        }
        {
            const auto t0 = std::chrono::steady_clock::now();
            FordFulkerson g(n);
            for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
            v_sc = g.flow_scaling(s, t), t_sc = elapsed_ms(t0);
        }
        {
            const auto t0 = std::chrono::steady_clock::now();
            v_di = dinic_value(n, E, s, t), t_di = elapsed_ms(t0);
        }
        FF_CHECK(v_bfs == v_di && v_sc == v_di && (!with_dfs || v_dfs == v_di));
        std::cout << "[flow_ford_fulkerson] benchmark: " << title << "  dfs " << (with_dfs ? std::to_string(t_dfs) + " ms" : std::string("(省略)")) << " / bfs " << t_bfs
                  << " ms / scaling " << t_sc << " ms / Dinic（テスト側） " << t_di << " ms  (流量 " << v_di % 1000000007 << ")\n";
    };
    {  // 乱数グラフ・容量小
        const int n = TEST_SCALE == 1 ? 300 : 20000, m = 5 * n;
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 1, 100)});
        run_case(("乱数グラフ N = " + std::to_string(n) + ", M = " + std::to_string(m) + "（容量 1〜100）").c_str(), n, E, 0, n - 1, true);
    }
    {  // 乱数グラフ・容量大
        const int n = TEST_SCALE == 1 ? 300 : 20000, m = 5 * n;
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 1, 1000000000)});
        run_case(("乱数グラフ N = " + std::to_string(n) + ", M = " + std::to_string(m) + "（容量 1〜10^9）").c_str(), n, E, 0, n - 1, false);
    }
    {  // 二部マッチング（容量 1）
        const int K = TEST_SCALE == 1 ? 150 : 10000, d = 5;
        const int n = 2 * K + 2, s = 2 * K, t = 2 * K + 1;
        std::vector<Ed> E;
        for (int i = 0; i < K; ++i) {
            E.push_back({s, i, 1}), E.push_back({K + i, t, 1});
            for (int j = 0; j < d; ++j) E.push_back({i, K + (int)rnd(rng, 0, K - 1), 1});
        }
        run_case(("二部マッチング 左右 " + std::to_string(K) + " 頂点・辺 " + std::to_string(K * d)).c_str(), n, E, s, t, true);
    }
}

}  // namespace ff_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace ff_demo {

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
#define SHOW(expr, comment) ff_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    ff_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("Ford–Fulkerson 法の最大流（flow_ford_fulkerson） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  FordFulkerson g(n): add_vertex / add_edge(u, v, cap) / flow_dfs / flow_bfs / flow_scaling / flow(s, t, limit)\n"
              << "                      min_cut(s) / cut_edges(s) / get_edge(id) / edges() / flow_of(id) / reset_flow() / size() / edge_count()\n";

    api("【1】 add_edge(u, v, cap) / flow(s, t)", "int / long long", "辺を足す（辺番号を返す）/ s から t への最大流を流して、流した量を返す", "O(M^2 log U)");
    RUN(FordFulkerson g(4));
    RUN(int e0 = g.add_edge(0, 1, 3); int e1 = g.add_edge(0, 2, 2); int e2 = g.add_edge(1, 2, 1); int e3 = g.add_edge(1, 3, 2); int e4 = g.add_edge(2, 3, 3));
    SHOW(g.flow(0, 3), "最大流");
    SHOW(g.flow_of(e0), "辺 0 → 1 の流量");
    SHOW(std::vector<long long>({g.flow_of(e1), g.flow_of(e2), g.flow_of(e3), g.flow_of(e4)}), "e1, e2, e3, e4 の流量");
    SHOW(g.size(), "頂点数");
    SHOW(g.edge_count(), "辺の数");

    api("【2】 flow_dfs / flow_bfs / flow_scaling(s, t, limit)", "long long", "増加路の探し方を選ぶ（DFS / BFS（Edmonds–Karp）/ 容量スケーリング）。limit まで流す", "O(F (N + M)) / O(N M^2) / O(M^2 log U)");
    RUN(FordFulkerson h(4));
    RUN(h.add_edge(0, 1, 100); h.add_edge(0, 2, 100); h.add_edge(1, 2, 1); h.add_edge(1, 3, 100); h.add_edge(2, 3, 100));
    SHOW(h.flow_dfs(0, 3, 50), "limit = 50 で止める。流した量");
    SHOW(h.flow_bfs(0, 3, 70), "続きを 70 まで流す");
    SHOW(h.flow_scaling(0, 3), "limit なし: 残りを全部流す");
    SHOW(h.flow_scaling(0, 3), "もう流せない");

    api("【3】 min_cut(s) / cut_edges(s)", "vector<char> / vector<int>", "最大流を流したあと、残余グラフで s から行ける頂点（最小カットの s 側）/ カットをまたぐ辺の番号", "O(N + M)");
    SHOW(g.min_cut(0), "頂点ごとの s 側（1）か反対側（0）か");
    SHOW(g.cut_edges(0), "カットをまたぐ辺（容量の合計 = 最大流）");

    api("【4】 get_edge(id) / edges() / flow_of(id)", "Edge / vector<Edge> / long long", "{from, to, cap, flow}。辺ごとの容量と流量", "O(1) / O(M) / O(1)");
    {
        const auto e = g.get_edge(e3);
        note("g.get_edge(e3) -> from = " + to_s(e.from) + ", to = " + to_s(e.to) + ", cap = " + to_s(e.cap) + ", flow = " + to_s(e.flow));
        long long sum = 0;
        for (const auto& x : g.edges()) sum += x.flow;
        note("g.edges() の流量の合計 = " + to_s(sum));
    }

    api("【5】 逐次増加：辺を足しながら続きを流す", "long long", "もう一度 flow を呼ぶと、前の流れを残したまま続きを流す。返り値は「今回増えた量」", "—");
    RUN(FordFulkerson inc(4));
    RUN(inc.add_edge(0, 1, 1); inc.add_edge(1, 3, 1));
    SHOW(inc.flow(0, 3), "最初の最大流");
    RUN(inc.add_edge(0, 2, 5); inc.add_edge(2, 3, 2));
    SHOW(inc.flow(0, 3), "辺を足したあとに増えた量");
    RUN(int bridge = inc.add_edge(1, 2, 4); inc.add_edge(3, 3, 9));
    SHOW(inc.flow(0, 3), "これ以上は増えない");
    (void)bridge;

    api("【6】 add_vertex() / reset_flow()", "int / void", "頂点を足す（番号を返す）/ 流量を全部 0 に戻して流し直せるようにする", "O(1) / O(M)");
    RUN(int nv = inc.add_vertex());
    RUN(inc.add_edge(3, nv, 10));
    SHOW(inc.flow(0, nv), "新しい頂点まで流す。もう頂点 3 まで流れているので続きの分だけ");
    RUN(inc.reset_flow());
    SHOW(inc.flow(0, nv), "リセットしたので、最初から流して合計");
    SHOW(inc.min_cut(0), "最小カットの s 側");
}

}  // namespace ff_demo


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
    ff_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    ff_test::benchmark();    // 速度計測
    ff_demo::demo();         // 使い方デモ
    return 0;
}
