// =============================================================================
//  Eppstein 法（s → t の K 番目までの最短歩道の長さ・歩道の復元）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  歩道（同じ頂点・辺を何度通ってもよい）の長さを短い順に K 個。t からの逆向きダイクストラで各頂点の最短木を作り、
//  木に入らない辺（サイドトラック）だけを「ずれ」として持つ。頂点ごとに「そこから木をたどった先のサイドトラック全部」を
//  永続 Leftist Heap で持ち、これを小さい順に取り出す。K が大きくても O(M log M + K log K)
//  （graph_k_shortest の k_shortest_walks は O(K M log(K M))。K が 10^5 以上ならこちら）
//    例: 「K 番目に短い経路の長さ（同じ頂点を通ってもよい）」、「上位 K 本の経路の長さの和」
//
//  機能一覧（頂点は 0 始まり。重みは long long で 0 以上。有向グラフ。無向なら両向きに入れる）          計算量
//    EppsteinWalks ep(n)               n 頂点・辺なし
//    ep.add_edge(u, v, w)              有向辺 u → v（重み w ≥ 0）。辺番号は追加した順に 0, 1, 2, …     O(1)
//    ep.k_shortest(s, t, K)            s → t の歩道の長さを短い順に K 個まで（足りなければ短くなる。
//                                      t に着けないなら空）。s == t のときは長さ 0 の空の歩道が 1 個目   O(M log M + K log K)
//    ep.walk_edges(i)                  直前の k_shortest で i 番目（0 始まり）の歩道の辺番号の列       O(歩道の長さ)
//    ep.walk(i)                        同じ歩道の頂点の列（s から t まで）
//    eppstein_k_walks(g, s, t, K)      g は vector<vector<pair<int, long long>>>（g[u] に {v, w}）で、長さの vector を返す
//
//  注意: 辺の並びが違えば同じ長さでも別の歩道として数える（多重辺も別。重み 0 の閉路があると同じ長さが何個も出る）。
//        長さの合計があふれないこと（K 個目まで 4×10^18 未満）。walk_edges は長さに比例する時間なので、
//        全部は復元しないこと（K × 歩道の長さ になる）
//  速さの目安: N = 10^5、M = 4×10^5、K = 2×10^5 で k_shortest 約 0.3 秒（walk_edges は 100 回で 0.01 秒未満）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    eppstein_test::random_test()  … 優先度付きキューで歩道を全部並べる愚直解との突き合わせ（長さ・復元した歩道の検証）
//    eppstein_test::benchmark()    … 速度計測
//    eppstein_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct EppsteinWalks {
    static constexpr long long INF = 4000000000000000000LL;
    explicit EppsteinWalks(int n = 0) : n_(n) {}
    int size() const { return n_; }
    void add_edge(int u, int v, long long w) { eu_.push_back(u), ev_.push_back(v), ew_.push_back(w); }
    // s → t の歩道の長さを短い順に K 個まで
    std::vector<long long> k_shortest(int s, int t, int K) {
        s_ = s, t_ = t;
        res_state_.clear();
        std::vector<long long> res;
        if (K <= 0) return res;
        const int m = (int)eu_.size();
        // 逆向きダイクストラ（t からの距離 d、最短木の辺 tree_）
        std::vector<int> ist(n_ + 1, 0), ost(n_ + 1, 0), ie(m), oe(m);
        for (int i = 0; i < m; ++i) ++ist[ev_[i] + 1], ++ost[eu_[i] + 1];
        for (int i = 0; i < n_; ++i) ist[i + 1] += ist[i], ost[i + 1] += ost[i];
        {
            std::vector<int> pi(ist.begin(), ist.end() - 1), po(ost.begin(), ost.end() - 1);
            for (int i = 0; i < m; ++i) ie[pi[ev_[i]]++] = i, oe[po[eu_[i]]++] = i;
        }
        std::vector<long long> d(n_, INF);
        tree_.assign(n_, -1);
        std::vector<int> order;
        order.reserve(n_);
        {
            using P = std::pair<long long, int>;
            std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
            std::vector<char> done(n_, 0);
            d[t] = 0;
            pq.push({0, t});
            while (!pq.empty()) {
                const int v = pq.top().second;
                pq.pop();
                if (done[v]) continue;
                done[v] = 1;
                order.push_back(v);
                for (int k = ist[v]; k < ist[v + 1]; ++k) {
                    const int e = ie[k], u = eu_[e];
                    const long long nd = d[v] + ew_[e];
                    if (nd < d[u]) d[u] = nd, tree_[u] = e, pq.push({nd, u});
                }
            }
        }
        if (d[s] >= INF) return res;
        // 永続 Leftist Heap（0 が空）。ノード = サイドトラック 1 本（key = ずれ）
        key_.assign(1, 0), eid_.assign(1, -1), lc_.assign(1, 0), rc_.assign(1, 0), rk_.assign(1, 0);
        std::vector<int> H(n_, 0);
        for (const int v : order) {
            int own = 0;
            for (int k = ost[v]; k < ost[v + 1]; ++k) {
                const int e = oe[k], u = ev_[e];
                if (e == tree_[v] || d[u] >= INF) continue;
                own = merge(own, new_node(ew_[e] + d[u] - d[v], e), false);
            }
            const int par = tree_[v] >= 0 ? H[ev_[tree_[v]]] : 0;
            H[v] = merge(par, own, true);
        }
        // 小さい順に取り出す
        res.push_back(d[s]);
        res_state_.push_back(-1);
        using Q = std::pair<long long, int>;
        std::priority_queue<Q, std::vector<Q>, std::greater<Q>> pq;
        st_node_.clear(), st_prev_.clear();
        if (H[s]) {
            st_node_.push_back(H[s]), st_prev_.push_back(-1);
            pq.push({d[s] + key_[H[s]], 0});
        }
        while ((int)res.size() < K && !pq.empty()) {
            const auto [c, st] = pq.top();
            pq.pop();
            res.push_back(c);
            res_state_.push_back(st);
            const int x = st_node_[st];
            for (const int ch : {lc_[x], rc_[x]}) {
                if (!ch) continue;
                st_node_.push_back(ch), st_prev_.push_back(st_prev_[st]);
                pq.push({c - key_[x] + key_[ch], (int)st_node_.size() - 1});
            }
            const int h = H[ev_[eid_[x]]];
            if (h) {
                st_node_.push_back(h), st_prev_.push_back(st);
                pq.push({c + key_[h], (int)st_node_.size() - 1});
            }
        }
        return res;
    }
    // 直前の k_shortest の i 番目の歩道の辺番号の列
    std::vector<int> walk_edges(int i) const {
        std::vector<int> side, out;
        for (int st = res_state_[i]; st >= 0; st = st_prev_[st]) side.push_back(eid_[st_node_[st]]);
        std::reverse(side.begin(), side.end());
        int cur = s_;
        for (const int e : side) {
            while (cur != eu_[e]) out.push_back(tree_[cur]), cur = ev_[tree_[cur]];
            out.push_back(e), cur = ev_[e];
        }
        while (cur != t_) out.push_back(tree_[cur]), cur = ev_[tree_[cur]];
        return out;
    }
    // 同じ歩道の頂点の列（s から t まで）
    std::vector<int> walk(int i) const {
        std::vector<int> vs{s_};
        for (const int e : walk_edges(i)) vs.push_back(ev_[e]);
        return vs;
    }

   private:
    int n_, s_ = 0, t_ = 0;
    std::vector<int> eu_, ev_;
    std::vector<long long> ew_;
    std::vector<int> tree_;                                      // 頂点 v の最短木の辺（t へ向かう 1 本。t は -1）
    std::vector<long long> key_;                                 // ヒープのノード
    std::vector<int> eid_, lc_, rc_, rk_;
    std::vector<int> st_node_, st_prev_, res_state_;             // 取り出しの状態（ノード、1 つ前のサイドトラックの状態）
    int new_node(long long k, int e) {
        key_.push_back(k), eid_.push_back(e), lc_.push_back(0), rc_.push_back(0), rk_.push_back(1);
        return (int)key_.size() - 1;
    }
    int merge(int a, int b, bool persistent) {  // persistent = false のときは a, b とも新しいノードだけ（書き換えてよい）
        if (!a) return b;
        if (!b) return a;
        if (key_[a] > key_[b]) std::swap(a, b);
        int x = a;
        if (persistent) {
            key_.push_back(key_[a]), eid_.push_back(eid_[a]), lc_.push_back(lc_[a]), rc_.push_back(rc_[a]), rk_.push_back(rk_[a]);
            x = (int)key_.size() - 1;
        }
        const int r = merge(rc_[x], b, persistent);
        rc_[x] = r;
        if (rk_[lc_[x]] < rk_[rc_[x]]) std::swap(lc_[x], rc_[x]);
        rk_[x] = rk_[rc_[x]] + 1;
        return x;
    }
};
inline std::vector<long long> eppstein_k_walks(const std::vector<std::vector<std::pair<int, long long>>>& g, int s, int t, int K) {
    EppsteinWalks ep((int)g.size());
    for (int u = 0; u < (int)g.size(); ++u)
        for (const auto& [v, w] : g[u]) ep.add_edge(u, v, w);
    return ep.k_shortest(s, t, K);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace eppstein_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define EP_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[graph_eppstein] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
struct E {
    int u, v;
    ll w;
};

// 愚直解: 優先度付きキューで歩道を長さの小さい順に 1 本ずつ取り出す（t に着けない頂点へは進まない）
static std::vector<ll> brute(int n, const std::vector<E>& es, int s, int t, int K) {
    std::vector<std::vector<char>> reach(n, std::vector<char>(n, 0));  // reach[a][b]: a から b へ行ける
    for (int i = 0; i < n; ++i) reach[i][i] = 1;
    for (const auto& e : es) reach[e.u][e.v] = 1;
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (reach[i][k] && reach[k][j]) reach[i][j] = 1;
    std::vector<ll> res;
    if (!reach[s][t]) return res;
    using P = std::pair<ll, int>;
    std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
    pq.push({0, s});
    while (!pq.empty() && (int)res.size() < K) {
        const auto [c, v] = pq.top();
        pq.pop();
        if (v == t) res.push_back(c);
        for (const auto& e : es)
            if (e.u == v && reach[e.v][t]) pq.push({c + e.w, e.v});
    }
    return res;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    const int iters = TEST_SCALE == 1 ? 120 : 12000;  // デバッグビルド（サニタイザ・_GLIBCXX_DEBUG）では愚直解が遅いので少なめ
    for (int it = 0; it < iters; ++it) {
        const int n = (int)rnd(rng, 1, 7);
        const int m = (int)rnd(rng, 0, 14);
        const int wmax = (int)rnd(rng, 1, 5);
        std::vector<E> es;
        for (int i = 0; i < m; ++i) {
            const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
            ll w = rnd(rng, 0, wmax);
            if (w == 0 && u >= v) w = rnd(rng, 1, wmax);  // 重み 0 は u < v の辺だけ（重み 0 の閉路を作らない。愚直解が終わらなくなる）
            es.push_back({u, v, w});
        }
        EppsteinWalks ep(n);
        std::vector<std::vector<std::pair<int, ll>>> g(n);
        for (const auto& e : es) ep.add_edge(e.u, e.v, e.w), g[e.u].push_back({e.v, e.w});
        for (int q = 0; q < 3; ++q) {
            const int s = (int)rnd(rng, 0, n - 1), t = (q == 0 ? s : (int)rnd(rng, 0, n - 1));
            const int K = (int)rnd(rng, 0, 40);
            const auto expect = brute(n, es, s, t, K);
            const auto got = ep.k_shortest(s, t, K);
            EP_CHECK(got == expect);
            EP_CHECK(eppstein_k_walks(g, s, t, K) == expect);
            std::set<std::vector<int>> seen;
            for (int i = 0; i < (int)got.size(); ++i) {
                const auto we = ep.walk_edges(i);
                ll sum = 0;
                int cur = s;
                for (const int e : we) {
                    EP_CHECK(e >= 0 && e < m && es[e].u == cur);
                    sum += es[e].w, cur = es[e].v;
                }
                EP_CHECK(cur == t && sum == got[i]);
                EP_CHECK(seen.insert(we).second);  // 全部違う歩道
                const auto vs = ep.walk(i);
                EP_CHECK(vs.size() == we.size() + 1 && vs.front() == s && vs.back() == t);
                for (size_t j = 0; j < we.size(); ++j) EP_CHECK(vs[j + 1] == es[we[j]].v);
            }
            cases += 2 + (long long)got.size() * 3;
        }
    }
    std::cout << "[graph_eppstein] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_eppstein] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 500 : 100000, M = 3 * N, K = TEST_SCALE == 1 ? 500 : 200000;
    EppsteinWalks ep(N);
    for (int i = 0; i < M; ++i) ep.add_edge((int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1), rnd(rng, 1, 1000000000));
    for (int i = 0; i + 1 < N; ++i) ep.add_edge(i, i + 1, rnd(rng, 1, 1000));  // 0 → N−1 に必ず着ける
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = ep.k_shortest(0, N - 1, K);
    const long long ms = elapsed_ms(t0);
    const auto t1 = std::chrono::steady_clock::now();
    size_t len = 0;
    for (int i = 0; i < 100 && i < (int)r.size(); ++i) len += ep.walk_edges((int)r.size() - 1 - i).size();
    std::cout << "[graph_eppstein] benchmark: k_shortest N = " << N << ", M = " << M + N - 1 << ", K = " << K << "  " << ms << " ms  (得た個数 " << r.size()
              << ", 最後 " << (r.empty() ? 0 : r.back() % 1000) << ")  / walk_edges を 100 回 " << elapsed_ms(t1) << " ms (長さ計 " << len << ")\n";
}

}  // namespace eppstein_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace eppstein_demo {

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
#define SHOW(expr, comment) eppstein_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    eppstein_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Eppstein 法（graph_eppstein） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  EppsteinWalks ep(n): add_edge / k_shortest / walk_edges / walk / size\n"
              << "  eppstein_k_walks(g, s, t, K)\n";

    api("【1】 add_edge(u, v, w) / k_shortest(s, t, K)", "void / vector<long long>",
        "有向辺（重み 0 以上）を足す / s → t の歩道の長さを短い順に K 個まで", "O(1) / O(M log M + K log K)");
    RUN(EppsteinWalks ep(4));
    RUN(ep.add_edge(0, 1, 1); ep.add_edge(1, 3, 1); ep.add_edge(0, 2, 2); ep.add_edge(2, 3, 2); ep.add_edge(1, 2, 1); ep.add_edge(3, 0, 1));
    SHOW(ep.k_shortest(0, 3, 5), "0→1→3 = 2、0→1→2→3 = 4、0→2→3 = 4、0→1→3→0→1→3 = 5 …");
    SHOW(ep.k_shortest(0, 3, 1), "K = 1 なら最短路の長さだけ");
    SHOW(ep.k_shortest(3, 3, 3), "s == t なら長さ 0 の空の歩道が 1 個目");

    api("【2】 walk_edges(i) / walk(i)", "vector<int>", "直前の k_shortest の i 番目（0 始まり）の歩道の辺番号の列 / 頂点の列", "O(歩道の長さ)");
    RUN(auto ls = ep.k_shortest(0, 3, 4));
    SHOW(ls, "長さ");
    SHOW(ep.walk(3), "3 番目（長さ 5）の頂点の列");
    SHOW(ep.walk_edges(3), "辺番号の列（add_edge した順）");

    api("【3】 eppstein_k_walks(g, s, t, K)", "vector<long long>", "隣接リスト g[u] = {(v, w), …} から直接", "O(M log M + K log K)");
    {
        const std::vector<std::vector<std::pair<int, long long>>> g = {{{1, 3}, {2, 1}}, {{2, 1}}, {{1, 1}}};
        note("g: 0→1(3), 0→2(1), 1→2(1), 2→1(1)");
        note("eppstein_k_walks(g, 0, 2, 5) -> " + to_s(eppstein_k_walks(g, 0, 2, 5)) + "    // 0→2 = 1、0→2→1→2 = 3、0→1→2 = 4 …");
    }
}

}  // namespace eppstein_demo

// =============================================================================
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
    eppstein_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    eppstein_test::benchmark();    // 速度計測
    eppstein_demo::demo();         // 使い方デモ
    return 0;
}
