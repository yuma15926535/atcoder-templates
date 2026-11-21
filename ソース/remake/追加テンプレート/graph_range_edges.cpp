// =============================================================================
//  区間に辺を張るグラフ（セグ木状の補助頂点で「頂点 → 区間」「区間 → 頂点」「区間 → 区間」の辺を O(log N) 本で表す）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点 0..N-1 のほかに、セグ木の形をした補助頂点（下向きの木・上向きの木）を足したグラフを持つ。
//  「u から [l, r) の全頂点へ重み w の辺」を普通に張ると O(N) 本になるが、補助頂点を経由させると O(log N) 本で済み、
//  最短距離は元の辺を全部張った場合と同じになる（木の中の辺は重み 0 で、メモリにも持たず計算で出す）
//    例: 「頂点 i から i+1..i+a_i のどこへでも 1 回で移動できる」最短回数、区間の頂点から 1 つの頂点へ集まる辺、
//        「区間 A のどの頂点からも区間 B のどの頂点へも重み w」（補助頂点 1 つ経由）、ABC 系の「区間に辺を張る最短路」全般
//
//  機能一覧（頂点は 0 始まり、区間は半開区間 [l, r)、重みは long long ≥ 0、辺はすべて有向）          計算量
//    RangeGraph g(N)                         元の頂点 N 個のグラフ
//    g.add_edge(u, v, w)                     u → v（重み w）                                          O(1)
//    g.add_edge_to_range(u, l, r, w)         u → [l, r) の全頂点                                      O(log N)
//    g.add_edge_from_range(l, r, v, w)       [l, r) の全頂点 → v                                      O(log N)
//    g.add_edge_range_to_range(l1, r1, l2, r2, w)   [l1, r1) の全頂点 → [l2, r2) の全頂点（補助頂点 1 つ経由） O(log N)
//    g.dijkstra(s)                           s からの最短距離（元の頂点 N 個分の vector。届かないのは UNREACHABLE）   O((N + M) log N)
//    g.dijkstra(sources)                     始点を複数渡す（vector<int>。全部距離 0）                    同上
//    g.bfs01(s) / g.bfs01(sources)           重みが 0 か 1 だけのとき用（0-1 BFS）                       O(N + M)
//    g.restore_path(t)                       直前の dijkstra / bfs01 での t への最短経路（元の頂点の列。始点 … t）。届かなければ空   O(経路の長さ)
//    g.size()                                元の頂点数 N                                              O(1)
//    RangeGraph::UNREACHABLE                 届かないときの距離（LLONG_MAX）
//
//  注意: M は区間の辺を張った本数 × log N 程度。距離の合計が long long に収まること（UNREACHABLE = LLONG_MAX と区別するため
//        最大でも 9×10^18 未満）。無向にしたいときは向きを変えてもう 1 回張る。bfs01 は重みが 0 か 1 以外だと正しくない。
//        区間が空（l ≥ r）の辺は何もしない。区間が [0, N) からはみ出す呼び出しは未定義。
//        dijkstra / bfs01 は辺を追加したあとでも呼び直せる（呼ぶたびに辺の配列を作り直す）。
//        restore_path の列は「連続する 2 頂点の間に（区間を展開した）辺がある」ものになる（補助頂点は含まない）。
//  速さの目安: N = 2×10^5、区間の辺（3 種類混ぜる）と普通の辺を各 2×10^5 本で dijkstra 約 0.25 秒、重み 0/1 の bfs01 約 0.15 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    rangegraph_test::random_test()   … 区間の辺を全部展開した愚直な最短路との突き合わせ
//    rangegraph_test::benchmark()     … 速度計測
//    rangegraph_demo::demo()          … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdlib>
#include <deque>
#include <iomanip>
#include <iostream>
#include <optional>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct RangeGraph {
    static constexpr long long UNREACHABLE = LLONG_MAX;

    explicit RangeGraph(int n) : n_(n) {
        sz_ = 2;
        while (sz_ < n_) sz_ <<= 1;
        tree_ = n_ + 2 * (sz_ - 1);
        total_ = tree_;
    }
    int size() const { return n_; }

    void add_edge(int u, int v, long long w) { raw(u, v, w); }
    void add_edge_to_range(int u, int l, int r, long long w) {
        decompose(l, r, [&](int i) { raw(u, down(i), w); });
    }
    void add_edge_from_range(int l, int r, int v, long long w) {
        decompose(l, r, [&](int i) { raw(up(i), v, w); });
    }
    void add_edge_range_to_range(int l1, int r1, int l2, int r2, long long w) {
        if (l1 >= r1 || l2 >= r2) return;
        const int aux = total_++;  // 補助頂点 1 つ：from 側の重み w ＋ to 側の重み 0
        decompose(l1, r1, [&](int i) { raw(up(i), aux, w); });
        decompose(l2, r2, [&](int i) { raw(aux, down(i), 0); });
    }

    std::vector<long long> dijkstra(int s) { return dijkstra(std::vector<int>{s}); }
    std::vector<long long> dijkstra(const std::vector<int>& sources) {
        build();
        dist_.assign(total_, UNREACHABLE);
        prev_.assign(total_, -1);
        using P = std::pair<long long, int>;
        std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
        for (int s : sources)
            if (dist_[s] != 0) dist_[s] = 0, pq.push({0, s});
        while (!pq.empty()) {
            const auto [d, u] = pq.top();
            pq.pop();
            if (d > dist_[u]) continue;
            edges_of(u, [&](int v, long long w) {
                const long long nd = d + w;
                if (nd < dist_[v]) dist_[v] = nd, prev_[v] = u, pq.push({nd, v});
            });
        }
        return std::vector<long long>(dist_.begin(), dist_.begin() + n_);
    }
    std::vector<long long> bfs01(int s) { return bfs01(std::vector<int>{s}); }
    std::vector<long long> bfs01(const std::vector<int>& sources) {
        build();
        dist_.assign(total_, UNREACHABLE);
        prev_.assign(total_, -1);
        std::deque<std::pair<long long, int>> dq;
        for (int s : sources)
            if (dist_[s] != 0) dist_[s] = 0, dq.push_back({0, s});
        while (!dq.empty()) {
            const auto [d, u] = dq.front();
            dq.pop_front();
            if (d > dist_[u]) continue;
            edges_of(u, [&](int v, long long w) {
                const long long nd = d + w;
                if (nd < dist_[v]) {
                    dist_[v] = nd, prev_[v] = u;
                    if (w == 0) dq.push_front({nd, v});
                    else dq.push_back({nd, v});
                }
            });
        }
        return std::vector<long long>(dist_.begin(), dist_.begin() + n_);
    }
    // 直前の dijkstra / bfs01 の最短経路（元の頂点だけの列。始点 … t）。届かなければ空
    std::vector<int> restore_path(int t) const {
        std::vector<int> path;
        if (dist_.empty() || t < 0 || t >= n_ || dist_[t] == UNREACHABLE) return path;
        for (int v = t; v != -1; v = prev_[v])
            if (v < n_) path.push_back(v);
        std::reverse(path.begin(), path.end());
        return path;
    }

   private:
    int n_, sz_, tree_, total_;
    std::vector<int> eu_, ev_;
    std::vector<long long> ew_;
    std::vector<int> start_, to_;  // 辺（始点ごとにまとめた形）
    std::vector<long long> wt_;
    std::size_t built_m_ = (std::size_t)-1;
    int built_total_ = -1;
    std::vector<long long> dist_;
    std::vector<int> prev_;

    // 頂点番号：元の頂点 [0, N) / 下向きの木の内部頂点 i(1..sz-1) → N + i − 1 / 上向きの木の内部頂点 i → N + sz − 1 + i − 1 / その先が補助頂点
    int down(int i) const { return i >= sz_ ? i - sz_ : n_ + i - 1; }
    int up(int i) const { return i >= sz_ ? i - sz_ : n_ + sz_ - 1 + i - 1; }
    void raw(int u, int v, long long w) { eu_.push_back(u), ev_.push_back(v), ew_.push_back(w); }
    template <class F>
    void decompose(int l, int r, F f) const {
        if (l >= r) return;
        for (l += sz_, r += sz_; l < r; l >>= 1, r >>= 1) {
            if (l & 1) f(l++);
            if (r & 1) f(--r);
        }
    }
    void build() {
        if (built_m_ == eu_.size() && built_total_ == total_) return;
        start_.assign(total_ + 1, 0);
        for (int u : eu_) ++start_[u + 1];
        for (int i = 0; i < total_; ++i) start_[i + 1] += start_[i];
        to_.resize(eu_.size()), wt_.resize(eu_.size());
        std::vector<int> pos(start_.begin(), start_.end() - 1);
        for (std::size_t e = 0; e < eu_.size(); ++e) {
            const int p = pos[eu_[e]]++;
            to_[p] = ev_[e], wt_[p] = ew_[e];
        }
        built_m_ = eu_.size(), built_total_ = total_;
    }
    // u から出る辺（木の中の辺は計算で出す）を f(行き先, 重み) に渡す
    template <class F>
    void edges_of(int u, F&& f) const {
        if (u < n_) {
            f(up((sz_ + u) >> 1), 0);  // 葉 → 親（上向きの木）
        } else if (u < n_ + sz_ - 1) {
            const int i = u - n_ + 1;  // 下向きの木：親 → 子
            for (int c = 2 * i; c <= 2 * i + 1; ++c) {
                if (c >= sz_) {
                    if (c - sz_ < n_) f(c - sz_, 0);
                } else {
                    f(n_ + c - 1, 0);
                }
            }
        } else if (u < tree_) {
            const int i = u - (n_ + sz_ - 1) + 1;  // 上向きの木：子 → 親
            if (i > 1) f(up(i >> 1), 0);
        }
        for (int e = start_[u]; e < start_[u + 1]; ++e) f(to_[e], wt_[e]);
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace rangegraph_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define RG_CHECK(...)                                                                          \
    do {                                                                                       \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[graph_range_edges] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                      \
        }                                                                                      \
    } while (0)

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
static const ll NONE = LLONG_MAX;

// 区間の辺を全部普通の辺に展開した愚直なグラフ（隣接行列に最小の重みだけ持つ）
struct Naive {
    int n;
    std::vector<std::vector<ll>> m;
    explicit Naive(int n_) : n(n_), m(n_, std::vector<ll>(n_, NONE)) {}
    void add(int u, int v, ll w) { m[u][v] = std::min(m[u][v], w); }
    std::vector<ll> dijkstra(const std::vector<int>& src) const {
        std::vector<ll> d(n, NONE);
        std::vector<char> done(n, 0);
        for (int s : src) d[s] = 0;
        for (int it = 0; it < n; ++it) {
            int u = -1;
            for (int i = 0; i < n; ++i)
                if (!done[i] && d[i] != NONE && (u < 0 || d[i] < d[u])) u = i;
            if (u < 0) break;
            done[u] = 1;
            for (int v = 0; v < n; ++v)
                if (m[u][v] != NONE && d[u] + m[u][v] < d[v]) d[v] = d[u] + m[u][v];
        }
        return d;
    }
};

static void check_path(RangeGraph& g, const Naive& nv, const std::vector<int>& src, const std::vector<ll>& dist, long long& cases) {
    for (int t = 0; t < nv.n; ++t) {
        const std::vector<int> p = g.restore_path(t);
        if (dist[t] == NONE) {
            RG_CHECK(p.empty());
        } else {
            RG_CHECK(!p.empty() && p.back() == t);
            RG_CHECK(std::find(src.begin(), src.end(), p[0]) != src.end());
            ll sum = 0;
            std::vector<int> seen(nv.n, 0);
            for (std::size_t i = 0; i < p.size(); ++i) {
                RG_CHECK(!seen[p[i]]);
                seen[p[i]] = 1;
                if (i) {
                    RG_CHECK(nv.m[p[i - 1]][p[i]] != NONE);
                    sum += nv.m[p[i - 1]][p[i]];
                }
            }
            RG_CHECK(sum == dist[t]);
        }
        ++cases;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    for (int it = 0; it < (TEST_SCALE == 1 ? 250 : 4800); ++it) {
        const int n = (int)rnd(rng, 1, it % 5 == 0 ? 40 : 12);
        const bool zero_one = it % 3 == 0;
        const ll maxw = zero_one ? 1 : (it % 2 ? 10 : 1000000000000LL);
        RangeGraph g(n);
        Naive nv(n);
        RG_CHECK(g.size() == n);
        // 3 回に分けて辺を足し、そのつど最短路を比べる（辺を足したあとの呼び直しも確かめる）
        for (int phase = 0; phase < 3; ++phase) {
            const int ops = (int)rnd(rng, 0, 15);
            for (int t = 0; t < ops; ++t) {
                const int k = (int)rnd(rng, 0, 3);
                const ll w = rnd(rng, 0, maxw);
                auto rr = [&](int& l, int& r) {
                    l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
                    if (l > r) std::swap(l, r);  // 空の区間（l == r）も出る
                };
                int l1, r1, l2, r2;
                const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
                if (k == 0) {
                    g.add_edge(u, v, w);
                    nv.add(u, v, w);
                } else if (k == 1) {
                    rr(l1, r1);
                    g.add_edge_to_range(u, l1, r1, w);
                    for (int x = l1; x < r1; ++x) nv.add(u, x, w);
                } else if (k == 2) {
                    rr(l1, r1);
                    g.add_edge_from_range(l1, r1, v, w);
                    for (int x = l1; x < r1; ++x) nv.add(x, v, w);
                } else {
                    rr(l1, r1), rr(l2, r2);
                    g.add_edge_range_to_range(l1, r1, l2, r2, w);
                    for (int x = l1; x < r1; ++x)
                        for (int y = l2; y < r2; ++y) nv.add(x, y, w);
                }
            }
            // 始点 1 つ（全部の頂点）
            for (int s = 0; s < n; ++s) {
                const std::vector<ll> expect = nv.dijkstra({s});
                const std::vector<ll> got = g.dijkstra(s);
                RG_CHECK((int)got.size() == n);
                RG_CHECK(got == expect);
                check_path(g, nv, {s}, got, cases);
                if (zero_one) {
                    const std::vector<ll> b = g.bfs01(s);
                    RG_CHECK(b == expect);
                    check_path(g, nv, {s}, b, cases);
                }
                ++cases;
            }
            // 始点が複数（重複・全部・空も）
            for (int q = 0; q < 3; ++q) {
                std::vector<int> src((std::size_t)rnd(rng, 0, n + 1));
                for (auto& s : src) s = (int)rnd(rng, 0, n - 1);
                const std::vector<ll> expect = nv.dijkstra(src);
                const std::vector<ll> got = g.dijkstra(src);
                RG_CHECK(got == expect);
                if (!src.empty()) check_path(g, nv, src, got, cases);
                if (zero_one) RG_CHECK(g.bfs01(src) == expect);
                ++cases;
            }
        }
    }
    // 境界：N = 1、区間が全体、辺なし
    {
        RangeGraph g(1);
        RG_CHECK(g.dijkstra(0) == std::vector<ll>({0}));
        g.add_edge_to_range(0, 0, 1, 5);
        g.add_edge_range_to_range(0, 1, 0, 1, 3);
        RG_CHECK(g.dijkstra(0) == std::vector<ll>({0}));
        RG_CHECK(g.restore_path(0) == std::vector<int>({0}));
        RangeGraph h(5);
        RG_CHECK(h.dijkstra(2) == std::vector<ll>({RangeGraph::UNREACHABLE, RangeGraph::UNREACHABLE, 0, RangeGraph::UNREACHABLE, RangeGraph::UNREACHABLE}));
        RG_CHECK(h.restore_path(0).empty() && h.restore_path(2) == std::vector<int>({2}));
        h.add_edge_to_range(2, 0, 5, 7);
        RG_CHECK(h.dijkstra(2) == std::vector<ll>({7, 7, 0, 7, 7}));
        cases += 8;
    }
    // 大きめの N（2 のべきぴったり・その前後）で、全点間の距離を愚直解と比べる
    for (int n : {16, 17, 31, 32, 33, 64}) {
        RangeGraph g(n);
        Naive nv(n);
        for (int t = 0; t < 60; ++t) {
            int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n), l2 = (int)rnd(rng, 0, n), r2 = (int)rnd(rng, 0, n);
            if (l > r) std::swap(l, r);
            if (l2 > r2) std::swap(l2, r2);
            const ll w = rnd(rng, 0, 20);
            if (t % 2) {
                g.add_edge_range_to_range(l, r, l2, r2, w);
                for (int x = l; x < r; ++x)
                    for (int y = l2; y < r2; ++y) nv.add(x, y, w);
            } else {
                const int u = (int)rnd(rng, 0, n - 1);
                g.add_edge_to_range(u, l, r, w);
                for (int x = l; x < r; ++x) nv.add(u, x, w);
                g.add_edge_from_range(l2, r2, u, w);
                for (int x = l2; x < r2; ++x) nv.add(x, u, w);
            }
        }
        for (int s = 0; s < n; ++s) {
            RG_CHECK(g.dijkstra(s) == nv.dijkstra({s}));
            ++cases;
        }
    }
    std::cout << "[graph_range_edges] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_range_edges] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 2000 : 200000;
    const int Q = N;
    ll chk = 0;
    for (int mode = 0; mode < 2; ++mode) {  // 0: 重み 1〜10^9（dijkstra）  1: 重み 0/1（bfs01）
        RangeGraph g(N);
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < Q; ++i) {
            int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N), l2 = (int)rnd(rng, 0, N), r2 = (int)rnd(rng, 0, N);
            if (l > r) std::swap(l, r);
            if (l2 > r2) std::swap(l2, r2);
            // 区間が長すぎると全点が一瞬で届いてしまうので、いくつかは短くする
            if (i % 2) r = std::min(N, l + (int)rnd(rng, 1, 1000)), r2 = std::min(N, l2 + (int)rnd(rng, 1, 1000));
            const ll w = mode == 0 ? rnd(rng, 1, 1000000000) : rnd(rng, 0, 1);
            const int u = (int)rnd(rng, 0, N - 1);
            if (i % 3 == 0) g.add_edge_to_range(u, l, r, w);
            else if (i % 3 == 1) g.add_edge_from_range(l, r, u, w);
            else g.add_edge_range_to_range(l, r, l2, r2, w);
            g.add_edge(u, (int)rnd(rng, 0, N - 1), w);
        }
        const ll t_add = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const std::vector<ll> d = mode == 0 ? g.dijkstra(0) : g.bfs01(0);
        const ll t_run = elapsed_ms(t1);
        int reach = 0;
        for (ll x : d) reach += x != RangeGraph::UNREACHABLE, chk += x != RangeGraph::UNREACHABLE ? x % 1000 : 0;
        std::cout << "[graph_range_edges] benchmark: N=" << N << " 区間の辺 " << Q << " 本 + 普通の辺 " << Q << " 本  追加 " << t_add << " ms / "
                  << (mode == 0 ? "dijkstra " : "bfs01 ") << t_run << " ms  (届いた頂点 " << reach << ", check " << chk % 1000 << ")\n";
    }
}

}  // namespace rangegraph_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace rangegraph_demo {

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
#define SHOW(expr, comment) rangegraph_demo::show(#expr, (expr), comment)
#define RUN(...)                        \
    rangegraph_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("区間に辺を張るグラフ（graph_range_edges） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  RangeGraph g(N): add_edge / add_edge_to_range / add_edge_from_range / add_edge_range_to_range\n"
              << "                   dijkstra(s または sources) / bfs01(s または sources) / restore_path(t) / size()\n"
              << "  RangeGraph::UNREACHABLE（届かないときの距離 = LLONG_MAX）\n";

    api("【1】 RangeGraph g(N); add_edge(u, v, w); dijkstra(s)", "void / vector<long long>", "普通の辺を張る / s からの最短距離（元の頂点 N 個分）", "O(1) / O((N + M) log N)");
    RUN(RangeGraph g(6));
    RUN(g.add_edge(0, 1, 4));
    SHOW(g.dijkstra(0), "0 → 1 だけ。届かない頂点は UNREACHABLE (= LLONG_MAX)");
    SHOW(RangeGraph::UNREACHABLE, "");

    api("【2】 add_edge_to_range(u, l, r, w)", "void", "u → [l, r) の全頂点へ重み w の辺（補助頂点で O(log N) 本）", "O(log N)");
    RUN(RangeGraph a(8));
    RUN(a.add_edge_to_range(0, 2, 6, 3));
    SHOW(a.dijkstra(0), "0 から 2〜5 へ 3");

    api("【3】 add_edge_from_range(l, r, v, w)", "void", "[l, r) の全頂点 → v へ重み w の辺", "O(log N)");
    RUN(RangeGraph b(8));
    RUN(b.add_edge_from_range(2, 6, 7, 5));
    SHOW(b.dijkstra(4), "4 から 7 へ 5");
    SHOW(b.dijkstra(0), "0 は区間の外なので何も届かない");

    api("【4】 add_edge_range_to_range(l1, r1, l2, r2, w)", "void", "[l1, r1) の全頂点 → [l2, r2) の全頂点へ重み w（補助頂点 1 つ経由）", "O(log N)");
    RUN(RangeGraph c(8));
    RUN(c.add_edge_range_to_range(0, 3, 5, 8, 2));
    SHOW(c.dijkstra(1), "区間 [0,3) のどこからでも [5,8) のどこへでも 2");

    api("【5】 dijkstra(sources) / bfs01(s) / bfs01(sources)", "vector<long long>", "始点を複数渡す（全部距離 0）/ 重みが 0 か 1 だけのとき用の 0-1 BFS", "O((N + M) log N) / O(N + M)");
    RUN(RangeGraph d(10));
    RUN(d.add_edge_to_range(0, 1, 10, 1));   // 0 から他の全頂点へ 1
    RUN(d.add_edge_to_range(5, 0, 5, 0));    // 5 から [0, 5) へ 0（重み 0 もよい）
    SHOW(d.bfs01(0), "重み 0/1 だけなので bfs01 が使える");
    SHOW(d.dijkstra(std::vector<int>{0, 9}), "始点が 0 と 9");
    SHOW(d.bfs01(std::vector<int>{5}), "");

    api("【6】 restore_path(t)", "vector<int>", "直前の dijkstra / bfs01 での t への最短経路（元の頂点の列。始点 … t）。届かなければ空", "O(経路の長さ)");
    RUN(RangeGraph e(10));
    RUN(e.add_edge_to_range(0, 1, 4, 1));          // 0 → 1..3
    RUN(e.add_edge_range_to_range(1, 4, 6, 9, 1));  // 1..3 → 6..8
    RUN(e.add_edge_from_range(6, 9, 9, 1));         // 6..8 → 9
    RUN(auto de = e.dijkstra(0));
    SHOW(de, "");
    SHOW(e.restore_path(9), "0 → (1〜3 のどれか) → (6〜8 のどれか) → 9（補助頂点は出てこない）");
    SHOW(e.restore_path(5), "届かないので空");
    SHOW(e.size(), "元の頂点数");

    api("【7】 典型：頂点 i から i+1..i+a_i へ 1 回で行ける最短回数", "—", "各 i で add_edge_to_range(i, i + 1, i + a_i + 1, 1) を張って bfs01(0)", "O(N log N)");
    {
        const std::vector<int> a = {3, 1, 2, 1, 1, 0};
        RangeGraph h((int)a.size());
        for (int i = 0; i < (int)a.size(); ++i) h.add_edge_to_range(i, i + 1, std::min((int)a.size(), i + a[i] + 1), 1);
        note("a = " + to_s(a) + " → 0 から各頂点までの最少回数 " + to_s(h.bfs01(0)));
    }
}

}  // namespace rangegraph_demo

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
    rangegraph_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    rangegraph_test::benchmark();    // 速度計測
    rangegraph_demo::demo();         // 使い方デモ
    return 0;
}
