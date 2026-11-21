// =============================================================================
//  Kruskal 再構築木（辺を重みの小さい順に併合し、併合のたびに新しい頂点を作る：重み ≤ w の連結成分・パスの最大辺の最小を O(log N) で）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  辺を重みの小さい順に見て、2 つの成分を併合するたびに「新しい内部頂点（重み = その辺の重み）」を作り、2 つの成分の根を子にする。
//  葉が元の頂点 0..N−1、内部頂点が N, N+1, ...（併合した順）。森でもよい（根が複数）。親の重みは子の重み以上になる。
//    ・「重み w 以下の辺だけで v から行ける頂点の集合」= v から重み ≤ w の間だけ上に登った頂点 a の部分木の葉
//    ・「u から v へのパスの最大辺の最小」= u と v の最小共通祖先の重み
//    ・葉をオイラーツアー順に並べると、どの内部頂点の部分木も葉の区間 [l, r) になる → その区間に別のデータ構造（セグメント木など）を使える
//    例: 「辺の重み ≤ w だけで行ける頂点の中の最大値・k 番目」を区間に直して解く（ABC は確信のある問題番号なし）
//
//  機能一覧（頂点番号は 0 始まり。edges は (u, v, w)。v は葉なら 0..N−1、内部頂点なら N..）                         計算量
//    KruskalTree kt(N, edges)              構築（自己ループ・多重辺・負の重みも可。範囲外は例外）                        O(M log M + N log N)
//    kt.n() / kt.size() / kt.num_roots()   葉の数 N / 頂点の総数（N + 併合した回数）/ 根の数（連結成分の数）                O(1)
//    kt.bottleneck(u, v) -> optional<ll>   u と v を結ぶパスの最大辺重みの最小。つながっていなければ nullopt。u == v は KruskalTree::NONE_W（= LLONG_MIN）  O(1)
//    kt.lca(u, v) -> int                   葉 u, v の最小共通祖先（つながっていなければ −1、u == v なら u。スパーステーブル）  O(1)
//    kt.connected(u, v) -> bool            つながっているか                                                            O(1)
//    kt.ancestor_within(v, w) -> int       v から重み ≤ w の頂点だけを通って登れる一番上の頂点（登れなければ v 自身）      O(log N)
//    kt.component_size(v, w) -> int        重み ≤ w の辺だけで葉 v から行ける頂点の数                                    O(log N)
//    kt.component_range(v, w) -> pair      その頂点集合を葉の並びで見た区間 [l, r)                                      O(log N)
//    kt.leaf_order() -> const vector<int>& 葉（元の頂点）のオイラーツアー順。区間 [l, r) の元の頂点は leaf_order()[l..r)    O(1)
//    kt.leaf_pos(v) -> int                 葉 v が leaf_order() の何番目か                                              O(1)
//    kt.range(x) -> pair<int,int>          頂点 x の部分木の葉の区間 [l, r)                                              O(1)
//    kt.leaf_count(x) -> int               頂点 x の部分木の葉の数                                                      O(1)
//    kt.weight(x) -> ll                    内部頂点 x の重み（葉は NONE_W）                                             O(1)
//    kt.parent(x) -> int                   親（根は −1）                                                              O(1)
//    kt.children(x) -> pair<int,int>       2 つの子（葉は {−1, −1}）                                                   O(1)
//    kt.is_leaf(x) -> bool / kt.root(x) -> int   葉か / x が属する木の根                                               O(1)
//    kt.mst_weight() -> ll                 最小全域木（森なら最小全域森）の重みの和                                      O(1)
//    kt.used_edges() -> const vector<int>& 使った辺の添字（併合した順。内部頂点 N + j は used_edges()[j] の辺）            O(1)
//
//  注意: 頂点の総数は 2N − 1 以下。lca・bottleneck の u, v は葉（0..N−1）を渡す。ancestor_within の v は葉を渡す。
//        前処理のメモリは (2N) × log(木の深さ) + N × log N 個の int（N = 2×10^5 のパス状で約 45MB、浅ければ約 20MB）。再帰は使わない。w は long long
//  速さの目安: N = 2×10^5・M = 4×10^5 で 構築 約 0.4 秒、component_size を 2×10^5 回 約 0.35 秒、bottleneck を 2×10^5 回 約 0.04 秒（benchmark の出力を参照）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    kt_test::random_test()  … 「重み ≤ w の辺だけの BFS」「Floyd–Warshall 型の minimax」「Prim 法」との突き合わせ
//    kt_test::benchmark()    … 速度計測
//    kt_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct KruskalTree {
    using Edge = std::tuple<int, int, long long>;
    static constexpr long long NONE_W = std::numeric_limits<long long>::min();  // 葉の重み・u == v の bottleneck

    KruskalTree(int n, const std::vector<Edge>& edges) : n_(n) {
        if (n < 0) throw std::invalid_argument("KruskalTree: n must be non-negative");
        const int m = (int)edges.size();
        for (const Edge& e : edges)
            if (std::get<0>(e) < 0 || std::get<0>(e) >= n || std::get<1>(e) < 0 || std::get<1>(e) >= n) throw std::invalid_argument("KruskalTree: vertex out of range");
        std::vector<int> idx((size_t)m);
        std::iota(idx.begin(), idx.end(), 0);
        std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) { return std::get<2>(edges[(size_t)a]) < std::get<2>(edges[(size_t)b]); });
        par_.assign((size_t)n, -1);
        ch_.assign((size_t)n, {-1, -1});
        w_.assign((size_t)n, NONE_W);
        par_.reserve((size_t)std::max(2 * n - 1, 0)), ch_.reserve((size_t)std::max(2 * n - 1, 0)), w_.reserve((size_t)std::max(2 * n - 1, 0));
        std::vector<int> dsu((size_t)n), sz((size_t)n, 1), top((size_t)n);
        std::iota(dsu.begin(), dsu.end(), 0);
        std::iota(top.begin(), top.end(), 0);
        auto find = [&](int x) {
            while (dsu[(size_t)x] != x) dsu[(size_t)x] = dsu[(size_t)dsu[(size_t)x]], x = dsu[(size_t)x];
            return x;
        };
        for (int i : idx) {
            int a = find(std::get<0>(edges[(size_t)i])), b = find(std::get<1>(edges[(size_t)i]));
            if (a == b) continue;
            const int x = (int)par_.size(), ta = top[(size_t)a], tb = top[(size_t)b];
            par_.push_back(-1), ch_.push_back({ta, tb}), w_.push_back(std::get<2>(edges[(size_t)i]));
            par_[(size_t)ta] = par_[(size_t)tb] = x;
            used_.push_back(i);
            mst_ += std::get<2>(edges[(size_t)i]);
            if (sz[(size_t)a] < sz[(size_t)b]) std::swap(a, b);
            dsu[(size_t)b] = a, sz[(size_t)a] += sz[(size_t)b], top[(size_t)a] = x;
        }
        S_ = (int)par_.size();
        cnt_.assign((size_t)S_, 1);
        for (int x = n; x < S_; ++x) cnt_[(size_t)x] = cnt_[(size_t)ch_[(size_t)x].first] + cnt_[(size_t)ch_[(size_t)x].second];
        lo_.assign((size_t)S_, 0), root_.assign((size_t)S_, 0);
        std::vector<int> depth((size_t)S_, 0);
        int max_depth = 0, offset = 0;
        for (int x = S_ - 1; x >= 0; --x) {  // 親の方が番号が大きいので、大きい方から決める
            const int p = par_[(size_t)x];
            if (p < 0) {
                lo_[(size_t)x] = offset, offset += cnt_[(size_t)x], root_[(size_t)x] = x, ++roots_;
            } else {
                lo_[(size_t)x] = ch_[(size_t)p].first == x ? lo_[(size_t)p] : lo_[(size_t)p] + cnt_[(size_t)ch_[(size_t)p].first];
                root_[(size_t)x] = root_[(size_t)p];
                depth[(size_t)x] = depth[(size_t)p] + 1, max_depth = std::max(max_depth, depth[(size_t)x]);
            }
        }
        order_.assign((size_t)n, 0);
        for (int v = 0; v < n; ++v) order_[(size_t)lo_[(size_t)v]] = v;
        // 葉の並びで隣り合う葉 k, k+1 の最小共通祖先（= 右の子の先頭の葉の直前で分かれる内部頂点）。木が違うなら INT_MAX。
        // 内部頂点は上ほど番号が大きいので、区間の最大値が 2 つの葉の最小共通祖先になる
        const int B = std::max(n - 1, 0);
        std::vector<int> adj((size_t)B, std::numeric_limits<int>::max());
        for (int x = n; x < S_; ++x) adj[(size_t)lo_[(size_t)ch_[(size_t)x].second] - 1] = x;
        K_ = 1;
        while ((1 << K_) <= B) ++K_;
        sp_.assign((size_t)K_ * (size_t)std::max(B, 1), 0);
        B_ = std::max(B, 1);
        for (int i = 0; i < B; ++i) sp_[(size_t)i] = adj[(size_t)i];
        for (int k = 1; k < K_; ++k)
            for (int i = 0; i + (1 << k) <= B; ++i) sp_[(size_t)k * B_ + i] = std::max(sp_[(size_t)(k - 1) * B_ + i], sp_[(size_t)(k - 1) * B_ + i + (1 << (k - 1))]);
        LOG_ = 1;  // 木の深さ以上を登れるだけの段数（深さが浅いほど速い）
        while ((1 << LOG_) <= max_depth) ++LOG_;
        up_.assign((size_t)LOG_ * (size_t)S_, 0);
        for (int x = S_ - 1; x >= 0; --x) {  // 祖先（番号が大きい）から先に決める。x ごとに LOG_ 個を連続で持つ
            up_[(size_t)x * LOG_] = par_[(size_t)x] < 0 ? x : par_[(size_t)x];
            for (int k = 1; k < LOG_; ++k) up_[(size_t)x * LOG_ + k] = up_[(size_t)up_[(size_t)x * LOG_ + k - 1] * LOG_ + k - 1];
        }
    }
    int n() const { return n_; }
    int size() const { return S_; }
    int num_roots() const { return roots_; }
    bool is_leaf(int x) const { return x < n_; }
    int parent(int x) const { return par_[(size_t)x]; }
    std::pair<int, int> children(int x) const { return ch_[(size_t)x]; }
    long long weight(int x) const { return w_[(size_t)x]; }
    int leaf_count(int x) const { return cnt_[(size_t)x]; }
    int root(int x) const { return root_[(size_t)x]; }
    std::pair<int, int> range(int x) const { return {lo_[(size_t)x], lo_[(size_t)x] + cnt_[(size_t)x]}; }
    const std::vector<int>& leaf_order() const { return order_; }
    int leaf_pos(int v) const { return lo_[(size_t)v]; }
    bool connected(int u, int v) const { return root_[(size_t)u] == root_[(size_t)v]; }
    long long mst_weight() const { return mst_; }
    const std::vector<int>& used_edges() const { return used_; }

    int ancestor_within(int v, long long w) const {
        for (int k = LOG_ - 1; k >= 0; --k) {
            const int a = up_[(size_t)v * LOG_ + k];
            if (w_[(size_t)a] <= w) v = a;
        }
        return v;
    }
    int component_size(int v, long long w) const { return cnt_[(size_t)ancestor_within(v, w)]; }
    std::pair<int, int> component_range(int v, long long w) const { return range(ancestor_within(v, w)); }
    int lca(int u, int v) const {  // 葉の並びで u, v の間に隣り合う葉の最小共通祖先の最大（番号が最大）が答え
        if (u == v) return u;
        int a = lo_[(size_t)u], b = lo_[(size_t)v];
        if (a > b) std::swap(a, b);
        const int k = 31 - __builtin_clz((unsigned)(b - a));
        const int r = std::max(sp_[(size_t)k * B_ + a], sp_[(size_t)k * B_ + b - (1 << k)]);
        return r == std::numeric_limits<int>::max() ? -1 : r;
    }
    std::optional<long long> bottleneck(int u, int v) const {
        if (u == v) return NONE_W;
        const int l = lca(u, v);
        if (l < 0) return std::nullopt;
        return w_[(size_t)l];
    }

   private:
    int n_ = 0, S_ = 0, LOG_ = 1, roots_ = 0, K_ = 1, B_ = 1;
    long long mst_ = 0;
    std::vector<int> par_, cnt_, lo_, root_, order_, used_, up_, sp_;  // up_[x * LOG_ + k] = x の 2^k 番目の祖先（根は自分自身）、sp_ = 隣り合う葉の最小共通祖先の区間最大（スパーステーブル）
    std::vector<std::pair<int, int>> ch_;
    std::vector<long long> w_;
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace kt_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define KT_CHECK(...)                                                                                  \
    do {                                                                                               \
        if (!(__VA_ARGS__)) {                                                                          \
            std::cerr << "[graph_kruskal_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                              \
        }                                                                                              \
    } while (0)

using ll = long long;
using Edges = std::vector<KruskalTree::Edge>;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}
static long long g_cases = 0;

template <class F>
static bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

// ---- 愚直解 ----
// 重み ≤ w の辺だけの BFS で v から行ける頂点
static std::vector<char> bfs_within(int n, const Edges& e, int v, ll w) {
    std::vector<std::vector<int>> g((size_t)n);
    for (const auto& x : e)
        if (std::get<2>(x) <= w) g[(size_t)std::get<0>(x)].push_back(std::get<1>(x)), g[(size_t)std::get<1>(x)].push_back(std::get<0>(x));
    std::vector<char> seen((size_t)n, 0);
    std::queue<int> q;
    q.push(v), seen[(size_t)v] = 1;
    while (!q.empty()) {
        const int x = q.front();
        q.pop();
        for (int to : g[(size_t)x])
            if (!seen[(size_t)to]) seen[(size_t)to] = 1, q.push(to);
    }
    return seen;
}
// Floyd–Warshall 型の minimax（パスの最大辺の最小）。INF = 到達不能
static std::vector<std::vector<ll>> minimax(int n, const Edges& e, ll INF) {
    std::vector<std::vector<ll>> d((size_t)n, std::vector<ll>((size_t)n, INF));
    for (int i = 0; i < n; ++i) d[(size_t)i][(size_t)i] = KruskalTree::NONE_W;
    for (const auto& x : e) {
        const int u = std::get<0>(x), v = std::get<1>(x);
        if (u == v) continue;
        d[(size_t)u][(size_t)v] = d[(size_t)v][(size_t)u] = std::min(d[(size_t)u][(size_t)v], std::get<2>(x));
    }
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (d[(size_t)i][(size_t)k] != INF && d[(size_t)k][(size_t)j] != INF) d[(size_t)i][(size_t)j] = std::min(d[(size_t)i][(size_t)j], std::max(d[(size_t)i][(size_t)k], d[(size_t)k][(size_t)j]));
    return d;
}
// Prim 法で最小全域森の重みと成分の数
static std::pair<ll, int> prim_forest(int n, const Edges& e) {
    const ll INF = std::numeric_limits<ll>::max();
    std::vector<std::vector<ll>> w((size_t)n, std::vector<ll>((size_t)n, INF));
    for (const auto& x : e) {
        const int u = std::get<0>(x), v = std::get<1>(x);
        if (u != v) w[(size_t)u][(size_t)v] = w[(size_t)v][(size_t)u] = std::min(w[(size_t)u][(size_t)v], std::get<2>(x));
    }
    std::vector<char> done((size_t)n, 0);
    ll total = 0;
    int comps = 0;
    for (int s = 0; s < n; ++s) {
        if (done[(size_t)s]) continue;
        ++comps;
        std::vector<ll> dist((size_t)n, INF);
        std::vector<char> in((size_t)n, 0);
        dist[(size_t)s] = 0;
        while (true) {
            int b = -1;
            for (int v = 0; v < n; ++v)
                if (!in[(size_t)v] && dist[(size_t)v] != INF && (b < 0 || dist[(size_t)v] < dist[(size_t)b])) b = v;
            if (b < 0) break;
            in[(size_t)b] = done[(size_t)b] = 1;
            total += dist[(size_t)b];
            for (int v = 0; v < n; ++v)
                if (!in[(size_t)v] && w[(size_t)b][(size_t)v] != INF && w[(size_t)b][(size_t)v] < dist[(size_t)v]) dist[(size_t)v] = w[(size_t)b][(size_t)v];
        }
    }
    return {total, comps};
}

static void check_structure(const KruskalTree& kt, int n, const Edges& e) {
    const int S = kt.size();
    const auto pf = prim_forest(n, e);
    KT_CHECK(kt.n() == n && S == n + (n - pf.second) && kt.num_roots() == pf.second);
    KT_CHECK(kt.mst_weight() == pf.first);
    KT_CHECK((int)kt.used_edges().size() == n - pf.second);
    {  // 使った辺は森で、重みの和が mst_weight、つながり方は元と同じ
        std::vector<int> p((size_t)n);
        std::iota(p.begin(), p.end(), 0);
        auto find = [&](int x) {
            while (p[(size_t)x] != x) x = p[(size_t)x];
            return x;
        };
        ll s = 0;
        std::set<int> seen;
        for (int id : kt.used_edges()) {
            KT_CHECK(0 <= id && id < (int)e.size() && seen.insert(id).second);
            const int a = find(std::get<0>(e[(size_t)id])), b = find(std::get<1>(e[(size_t)id]));
            KT_CHECK(a != b);
            p[(size_t)a] = b, s += std::get<2>(e[(size_t)id]);
        }
        KT_CHECK(s == kt.mst_weight());
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < n; ++v) KT_CHECK(kt.connected(u, v) == (find(u) == find(v)));
    }
    // 葉の並びは順列、部分木は連続区間、重みは上に行くほど大きい
    std::vector<int> ord = kt.leaf_order();
    KT_CHECK((int)ord.size() == n);
    std::vector<int> sorted = ord;
    std::sort(sorted.begin(), sorted.end());
    for (int i = 0; i < n; ++i) KT_CHECK(sorted[(size_t)i] == i && kt.leaf_pos(ord[(size_t)i]) == i);
    for (int x = 0; x < S; ++x) {
        const auto [l, r] = kt.range(x);
        KT_CHECK(0 <= l && l < r && r <= n && r - l == kt.leaf_count(x));
        if (kt.is_leaf(x)) {
            KT_CHECK(x < n && kt.children(x) == std::make_pair(-1, -1) && kt.weight(x) == KruskalTree::NONE_W && kt.leaf_count(x) == 1 && ord[(size_t)l] == x);
        } else {
            const auto [a, b] = kt.children(x);
            KT_CHECK(0 <= a && a < x && 0 <= b && b < x && a != b && kt.parent(a) == x && kt.parent(b) == x);
            KT_CHECK(kt.range(a).first == l && kt.range(a).second == kt.range(b).first && kt.range(b).second == r);
            KT_CHECK(kt.leaf_count(x) == kt.leaf_count(a) + kt.leaf_count(b));
            KT_CHECK(kt.weight(a) <= kt.weight(x) && kt.weight(b) <= kt.weight(x));
            KT_CHECK(std::get<2>(e[(size_t)kt.used_edges()[(size_t)(x - n)]]) == kt.weight(x));
        }
        const int p = kt.parent(x);
        KT_CHECK(p == -1 || kt.root(x) == kt.root(p));
        KT_CHECK(p != -1 || kt.root(x) == x);
    }
    ++g_cases;
}

static void random_test() {
    const int S = TEST_SCALE;
    std::mt19937_64 rng(20261118);

    // ---- 小さいグラフ: 全頂点 × 全しきい値 ----
    for (int it = 0; it < 400 * S; ++it) {
        const int n = (int)rnd(rng, 1, 12);
        const int m = (int)rnd(rng, 0, 25);
        const ll wl = it % 4 == 0 ? 3 : -5, wh = it % 4 == 0 ? 3 : 10;  // 全部同じ重みの境界も
        Edges e;
        for (int i = 0; i < m; ++i) e.emplace_back((int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, wl, wh));  // 自己ループ・多重辺も入る
        const KruskalTree kt(n, e);
        check_structure(kt, n, e);
        for (int v = 0; v < n; ++v) {
            for (ll w : {std::numeric_limits<ll>::min(), -6LL, -5LL, -1LL, 0LL, 3LL, 4LL, 7LL, 10LL, 11LL, std::numeric_limits<ll>::max()}) {
                const std::vector<char> bf = bfs_within(n, e, v, w);
                const int a = kt.ancestor_within(v, w);
                const auto [l, r] = kt.component_range(v, w);
                KT_CHECK(l == kt.range(a).first && r == kt.range(a).second);
                std::vector<char> got((size_t)n, 0);
                for (int i = l; i < r; ++i) got[(size_t)kt.leaf_order()[(size_t)i]] = 1;
                KT_CHECK(got == bf);
                KT_CHECK(kt.component_size(v, w) == (int)std::count(bf.begin(), bf.end(), 1));
                KT_CHECK(a == v || kt.weight(a) <= w);  // 登った先の重みは ≤ w
                KT_CHECK(kt.parent(a) == -1 || kt.weight(kt.parent(a)) > w);  // もう 1 つ上は > w（登り切っている）
                ++g_cases;
            }
        }
        const ll INF = std::numeric_limits<ll>::max();
        const auto d = minimax(n, e, INF);
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < n; ++v) {
                const auto b = kt.bottleneck(u, v);
                if (d[(size_t)u][(size_t)v] == INF) {
                    KT_CHECK(!b.has_value() && kt.lca(u, v) == -1 && !kt.connected(u, v));
                } else {
                    KT_CHECK(b.has_value() && *b == d[(size_t)u][(size_t)v]);
                    const int l = kt.lca(u, v);
                    KT_CHECK(l >= 0 && (u == v ? l == u : kt.weight(l) == *b));
                    if (u != v) {  // l は u, v を含む最小の頂点
                        KT_CHECK(kt.range(l).first <= kt.leaf_pos(u) && kt.leaf_pos(u) < kt.range(l).second && kt.range(l).first <= kt.leaf_pos(v) && kt.leaf_pos(v) < kt.range(l).second);
                        const auto [c0, c1] = kt.children(l);
                        const bool in0 = kt.range(c0).first <= kt.leaf_pos(u) && kt.leaf_pos(u) < kt.range(c0).second;
                        const bool in1 = kt.range(c1).first <= kt.leaf_pos(v) && kt.leaf_pos(v) < kt.range(c1).second;
                        const bool in0v = kt.range(c0).first <= kt.leaf_pos(v) && kt.leaf_pos(v) < kt.range(c0).second;
                        const bool in1u = kt.range(c1).first <= kt.leaf_pos(u) && kt.leaf_pos(u) < kt.range(c1).second;
                        KT_CHECK((in0 && in1) || (in1u && in0v));
                    }
                }
                ++g_cases;
            }
    }
    // ---- 空・1 頂点・辺なし・例外 ----
    {
        const KruskalTree k0(0, {});
        KT_CHECK(k0.n() == 0 && k0.size() == 0 && k0.num_roots() == 0 && k0.mst_weight() == 0 && k0.leaf_order().empty());
        const KruskalTree k1(1, {{0, 0, 5}});
        KT_CHECK(k1.size() == 1 && k1.num_roots() == 1 && k1.ancestor_within(0, 100) == 0 && k1.component_size(0, 100) == 1 && k1.bottleneck(0, 0) == KruskalTree::NONE_W);
        const KruskalTree k5(5, {});
        KT_CHECK(k5.size() == 5 && k5.num_roots() == 5 && !k5.bottleneck(0, 4).has_value() && k5.component_range(3, 100) == std::make_pair(k5.leaf_pos(3), k5.leaf_pos(3) + 1));
        KT_CHECK(throws([&] { KruskalTree(2, {{0, 2, 1}}); }) && throws([&] { KruskalTree(2, {{-1, 1, 1}}); }) && throws([&] { KruskalTree(-1, {}); }));
        const KruskalTree kn(3, {{0, 1, -7}, {1, 2, -7}, {0, 2, -7}});  // 全部同じ負の重み
        KT_CHECK(kn.size() == 5 && kn.mst_weight() == -14 && kn.bottleneck(0, 2) == -7 && kn.component_size(0, -8) == 1 && kn.component_size(0, -7) == 3);
        const KruskalTree kx(2, {{0, 1, std::numeric_limits<ll>::max()}});  // 最大の重み
        KT_CHECK(kx.component_size(0, std::numeric_limits<ll>::max() - 1) == 1 && kx.component_size(0, std::numeric_limits<ll>::max()) == 2 && kx.bottleneck(0, 1) == std::numeric_limits<ll>::max());
        g_cases += 6;
    }
    // ---- 中くらい: BFS・minimax（Dijkstra 型）との突き合わせ ----
    for (int it = 0; it < 6 * S; ++it) {
        const int n = (int)rnd(rng, 50, 300);
        const int m = (int)rnd(rng, n / 2, 3 * n);
        Edges e;
        for (int i = 0; i < m; ++i) e.emplace_back((int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, 1000000000));
        const KruskalTree kt(n, e);
        check_structure(kt, n, e);
        for (int q = 0; q < 20; ++q) {
            const int v = (int)rnd(rng, 0, n - 1);
            const ll w = rnd(rng, 0, 1000000000);
            const std::vector<char> bf = bfs_within(n, e, v, w);
            const auto [l, r] = kt.component_range(v, w);
            std::vector<char> got((size_t)n, 0);
            for (int i = l; i < r; ++i) got[(size_t)kt.leaf_order()[(size_t)i]] = 1;
            KT_CHECK(got == bf);
            // v からの minimax（Dijkstra 型）
            const ll INF = std::numeric_limits<ll>::max();
            std::vector<ll> dist((size_t)n, INF);
            std::vector<std::vector<std::pair<int, ll>>> g((size_t)n);
            for (const auto& x : e) g[(size_t)std::get<0>(x)].push_back({std::get<1>(x), std::get<2>(x)}), g[(size_t)std::get<1>(x)].push_back({std::get<0>(x), std::get<2>(x)});
            std::priority_queue<std::pair<ll, int>, std::vector<std::pair<ll, int>>, std::greater<>> pq;
            dist[(size_t)v] = KruskalTree::NONE_W, pq.push({KruskalTree::NONE_W, v});
            while (!pq.empty()) {
                const auto [dd, x] = pq.top();
                pq.pop();
                if (dd != dist[(size_t)x]) continue;
                for (auto [to, c] : g[(size_t)x])
                    if (std::max(dd, c) < dist[(size_t)to]) dist[(size_t)to] = std::max(dd, c), pq.push({dist[(size_t)to], to});
            }
            for (int u = 0; u < n; u += 7) {
                const auto b = kt.bottleneck(v, u);
                KT_CHECK(dist[(size_t)u] == INF ? !b.has_value() : (b.has_value() && *b == dist[(size_t)u]));
            }
            ++g_cases;
        }
    }
    // ---- 深い木（パス）: 再帰を使っていないこと・閉じた式との比較 ----
    {
        const int n = TEST_SCALE == 1 ? 20000 : 200000;
        Edges e;
        for (int i = 0; i + 1 < n; ++i) e.emplace_back(i, i + 1, i);  // 辺 i = (i, i+1) の重み i
        std::shuffle(e.begin(), e.end(), rng);
        const KruskalTree kt(n, e);
        KT_CHECK(kt.size() == 2 * n - 1 && kt.num_roots() == 1);
        for (int q = 0; q < 2000; ++q) {
            const int v = (int)rnd(rng, 0, n - 1);
            const ll w = rnd(rng, -3, n);
            const int expect = v <= w + 1 ? (int)std::min<ll>(w + 2, n) : 1;  // 重み ≤ w の辺は 0..w+1 をつなぐ
            KT_CHECK(kt.component_size(v, w) == expect);
            const int u = (int)rnd(rng, 0, n - 1);
            KT_CHECK(kt.bottleneck(u, v) == (u == v ? KruskalTree::NONE_W : (ll)std::max(u, v) - 1));
            ++g_cases;
        }
    }
    std::cout << "[graph_kruskal_tree] random_test: OK (" << g_cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_kruskal_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    Edges e;
    for (int i = 0; i < 2 * N; ++i) e.emplace_back((int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1), rnd(rng, 1, 1000000000));
    auto t0 = std::chrono::steady_clock::now();
    const KruskalTree kt(N, e);
    const long long t_build = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    ll sink = 0;
    for (int i = 0; i < N; ++i) sink += kt.component_size((int)rnd(rng, 0, N - 1), rnd(rng, 1, 1000000000));
    const long long t_anc = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < N; ++i) {
        const auto b = kt.bottleneck((int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1));
        sink += b ? *b % 1000 : 0;
    }
    const long long t_bn = elapsed_ms(t0);
    std::cout << "[graph_kruskal_tree] benchmark: N = " << N << ", M = " << 2 * N << " : 構築 " << t_build << " ms, component_size " << N << " 回 " << t_anc << " ms, bottleneck " << N << " 回 " << t_bn << " ms  (check " << sink % 1000 << ")\n";
}

}  // namespace kt_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace kt_demo {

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
#define SHOW(expr, comment) kt_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    kt_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Kruskal 再構築木（graph_kruskal_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  KruskalTree kt(N, edges): n / size / num_roots / bottleneck / lca / connected / ancestor_within / component_size / component_range\n"
              << "                            leaf_order / leaf_pos / range / leaf_count / weight / parent / children / is_leaf / root / mst_weight / used_edges\n";

    note("頂点 0..5（頂点 5 は孤立）。辺 (0,1,w=4) (1,2,w=2) (0,2,w=7) (2,3,w=5) (3,4,w=1)");
    RUN(const std::vector<std::tuple<int, int, long long>> es = {{0, 1, 4}, {1, 2, 2}, {0, 2, 7}, {2, 3, 5}, {3, 4, 1}});
    RUN(KruskalTree kt(6, es));
    note("併合した順に内部頂点 6, 7, 8, 9 ができる（重み 1, 2, 4, 5。辺 (0,2,7) は閉路になるので使わない）");

    api("【1】 kt.n() / size() / num_roots() / mst_weight() / used_edges()", "int / int / int / long long / vector<int>", "葉の数・頂点の総数・根の数（連結成分の数）・最小全域森の重みの和・使った辺の添字", "O(1)");
    SHOW(kt.n(), "葉 0..5");
    SHOW(kt.size(), "6 + 併合 4 回");
    SHOW(kt.num_roots(), "{0,1,2,3,4} と {5}");
    SHOW(kt.mst_weight(), "1 + 2 + 4 + 5");
    SHOW(kt.used_edges(), "併合した順の辺の添字。内部頂点 6 + j が used_edges()[j]");

    api("【2】 kt.bottleneck(u, v) / lca(u, v) / connected(u, v)", "optional<long long> / int / bool", "u → v のパスの最大辺の最小（つながっていなければ nullopt）/ 最小共通祖先 / つながっているか", "O(log N) / O(log N) / O(1)");
    SHOW(kt.bottleneck(0, 4), "0-1(4), 1-2(2), 2-3(5), 3-4(1) → 最大 5");
    SHOW(kt.bottleneck(0, 2), "直接の辺は 7 だが 0-1-2 の最大 4 の方が小さい");
    SHOW(kt.bottleneck(0, 5), "頂点 5 は孤立 → nullopt");
    SHOW(kt.bottleneck(3, 3), "u == v は LLONG_MIN");
    SHOW(kt.lca(0, 4), "頂点 9（重み 5）");
    SHOW(kt.connected(0, 5), "");

    api("【3】 kt.ancestor_within(v, w) / component_size(v, w) / component_range(v, w)", "int / int / pair<int,int>", "重み ≤ w の辺だけで v から行ける集合を表す頂点 / その大きさ / 葉の並びの区間 [l, r)", "O(log N)");
    SHOW(kt.ancestor_within(0, 3), "w = 3 では辺 (3,4) と (1,2) だけ → 0 は動けない");
    SHOW(kt.ancestor_within(0, 4), "w = 4: {0,1,2} の頂点 8");
    SHOW(kt.component_size(0, 4), "{0, 1, 2}");
    SHOW(kt.component_size(0, 5), "{0, 1, 2, 3, 4}");
    SHOW(kt.component_range(0, 4), "葉の並びの区間");

    api("【4】 kt.leaf_order() / leaf_pos(v) / range(x) / leaf_count(x)", "vector<int> / int / pair / int", "葉のオイラーツアー順・葉の位置・頂点 x の部分木の葉の区間・葉の数", "O(1)");
    SHOW(kt.leaf_order(), "各内部頂点の部分木は、この並びの連続した区間");
    SHOW(kt.leaf_pos(0), "");
    SHOW(kt.range(8), "頂点 8 = {0,1,2}");
    SHOW(kt.leaf_count(8), "");
    {
        const auto [l, r] = kt.component_range(0, 4);
        std::vector<int> members(kt.leaf_order().begin() + l, kt.leaf_order().begin() + r);
        note("区間 [" + to_s(l) + ", " + to_s(r) + ") の元の頂点 = " + to_s(members) + "  （この区間に対してセグメント木などが使える）");
    }

    api("【5】 kt.weight(x) / parent(x) / children(x) / is_leaf(x) / root(x)", "long long / int / pair / bool / int", "頂点 x の重み（葉は LLONG_MIN）・親（根は −1）・子・葉か・属する木の根", "O(1)");
    SHOW(kt.weight(8), "内部頂点 8 の重み = 併合した辺の重み");
    SHOW(kt.parent(8), "");
    SHOW(kt.children(8), "2 つの子");
    SHOW(kt.is_leaf(8), "");
    SHOW(kt.root(0), "頂点 0 が属する木の根");
    SHOW(kt.parent(9), "根は −1");
}

}  // namespace kt_demo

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
    kt_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    kt_test::benchmark();    // 速度計測
    kt_demo::demo();         // 使い方デモ
    return 0;
}
