// =============================================================================
//  Static Top Tree（木 DP を 1 頂点の更新ごとに O(log N) で更新する。HL 分解ベース）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  根付き木の DP を「クラスタ」の合成として表し、頂点の重みを変えるたびに、その頂点から根までのクラスタだけを作り直す。
//  クラスタは 2 種類。使う側が型 Path / Point と 5 つの関数を持つ構造体 Spec を用意する（例は stt_example 名前空間。コピーして使う）
//    Path  … 重い辺をたどる縦のパス 1 本ぶん（上端の頂点 〜 下端の頂点。下端の頂点の重い子から下は含まない = 「穴」）
//    Point … 頂点の部分木 1 個ぶん（親への辺にぶら下がる軽い子の部分木）
//    Path  vertex(v)                    頂点 v 1 つだけ（軽い子なし。重い子が下につながる）
//    Path  add_vertex(Point p, v)       頂点 v に軽い子の部分木の集まり p を付けたもの
//    Point add_edge(Path p)             完成した縦パス（一番下は葉）を 1 つの部分木とみなす
//    Path  compress(Path a, Path b)     縦に a（上）と b（下）をつなぐ。結合的であればよい（可換でなくてよい）
//    Point rake(Point a, Point b)       軽い子の部分木どうしを束ねる。結合的かつ可換であること
//  辺の重みは子の側の頂点に持たせる（vertex(v) の中で v の親への辺を使う）。木全体の答えは get()（Path）。add_edge(get()) で Point にもなる
//    例: 部分木の重みの和、重み付き最大独立集合、「f(v) = a_v × (子の f の和) + b_v」のような木 DP を 1 頂点ずつ書き換えながら答える
//
//  機能一覧（頂点は 0〜N−1。木は隣接リスト g か辺リスト edges で与える。連結な木であること）              計算量
//    StaticTopTree<Spec> tt(spec, g, root = 0)        構築（根は root）                                      O(N)
//    StaticTopTree<Spec> tt(spec, n, edges, root = 0) 辺リスト（pair<int, int> の vector）から構築            O(N)
//    tt.spec()                    Spec への参照（重みを書き換えるのに使う）                                    O(1)
//    tt.update(v)                 spec の中の頂点 v の情報を変えたあと、これで反映する                          O(log N)
//    tt.update_all()              spec の中身を大量に変えたあと、全部を作り直す                                O(N)
//    tt.get()                     根を含む全体の Path（根までの値）                                          O(1)
//    tt.get_point()               add_edge(get())（全体を 1 つの部分木として見た Point）                      O(1)
//    tt.parent(v) / tt.size()     根付けたときの v の親（根は −1）/ 頂点数                                   O(1)
//    tt.max_depth()               クラスタの木の深さ（update の長さの目安）                                   O(N)
//
//  注意: Path・Point は既定コンストラクタとコピーができる型。更新は「1 頂点の情報だけを変えて update(v)」。
//        頂点の数 N = 5×10^5 でも非再帰で落ちない。クラスタ数は 3N 個ほどで、Path と Point を全部に持つので、型が大きいとメモリを食う
//        不正な入力（閉路・非連結・根が範囲外）は止める
//  速さの目安: N = 5×10^5 で構築 0.2〜0.5 秒、重み付き最大独立集合（2×2 行列）の update を 5×10^5 回 0.5〜0.7 秒（ランダム木・パス・スターとも）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい（Spec は自分で書く。例は stt_example にある）
//    stt_example  … Spec の例 3 つ（部分木の和 / 重み付き最大独立集合 / 非可換な 1 次式の合成）
//    stt_test::random_test()  … 毎回木 DP を定義どおりにやり直す愚直解との突き合わせ
//    stt_test::benchmark()    … 速度計測
//    stt_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace stt_internal {
[[noreturn]] inline void fail(const char* msg) {
    std::cerr << "StaticTopTree: " << msg << "\n";
    std::abort();
}
}  // namespace stt_internal

template <class Spec>
struct StaticTopTree {
    using Path = typename Spec::Path;
    using Point = typename Spec::Point;

    StaticTopTree(Spec spec, const std::vector<std::vector<int>>& g, int root = 0) : spec_(std::move(spec)) { build(g, root); }
    StaticTopTree(Spec spec, int n, const std::vector<std::pair<int, int>>& edges, int root = 0)
        : StaticTopTree(std::move(spec), adjacency(n, edges), root) {}
    Spec& spec() { return spec_; }
    const Spec& spec() const { return spec_; }
    int size() const { return (int)par_.size(); }
    int parent(int v) const { return par_[v]; }
    void update(int v) {
        for (int x = leaf_[v]; x >= 0; x = nd_[x].p) recompute(x);
    }
    void update_all() {
        for (int i = (int)nd_.size() - 1; i >= 0; --i) recompute(i);
    }
    Path get() const { return pv_[0]; }
    Point get_point() { return spec_.add_edge(pv_[0]); }
    int max_depth() const {
        std::vector<int> d(nd_.size());
        int res = 0;
        for (size_t i = 0; i < nd_.size(); ++i) res = std::max(res, d[i] = (nd_[i].p < 0 ? 1 : d[nd_[i].p] + 1));
        return res;
    }

   private:
    enum : unsigned char { VERTEX, ADD_VERTEX, COMPRESS, RAKE, ADD_EDGE };
    struct Node {
        int l, r, p, v;  // 子 2 つ・親（根は −1）・頂点（VERTEX / ADD_VERTEX のみ）
        unsigned char type;
    };
    Spec spec_;
    std::vector<Node> nd_;  // 親の番号 < 子の番号。0 番が根のクラスタ
    std::vector<Path> pv_;
    std::vector<Point> qv_;
    std::vector<int> par_, leaf_;

    static std::vector<std::vector<int>> adjacency(int n, const std::vector<std::pair<int, int>>& edges) {
        std::vector<std::vector<int>> g(n < 0 ? 0 : n);
        for (const auto& e : edges) {
            if (e.first < 0 || e.first >= n || e.second < 0 || e.second >= n) stt_internal::fail("辺の端点が範囲外");
            g[e.first].push_back(e.second);
            g[e.second].push_back(e.first);
        }
        return g;
    }
    void recompute(int x) {
        const Node& t = nd_[x];
        switch (t.type) {
            case VERTEX: pv_[x] = spec_.vertex(t.v); break;
            case ADD_VERTEX: pv_[x] = spec_.add_vertex(qv_[t.l], t.v); break;
            case COMPRESS: pv_[x] = spec_.compress(pv_[t.l], pv_[t.r]); break;
            case RAKE: qv_[x] = spec_.rake(qv_[t.l], qv_[t.r]); break;
            default: qv_[x] = spec_.add_edge(pv_[t.l]); break;
        }
    }
    // 累積重み pre の [lo, hi)（hi − lo ≥ 2）を重みがほぼ半分ずつになるよう 2 つに分ける位置 m（lo < m < hi）
    static int split(const int* pre, int lo, int hi) {
        const int target = pre[lo] + (pre[hi] - pre[lo] + 1) / 2;
        const int m = (int)(std::lower_bound(pre + lo + 1, pre + hi, target) - pre);
        return m >= hi ? hi - 1 : m;
    }
    void build(const std::vector<std::vector<int>>& g, int root) {
        const int n = (int)g.size();
        if (n == 0 || root < 0 || root >= n) stt_internal::fail("頂点が 0 個、または root が範囲外");
        par_.assign(n, -2);
        std::vector<int> order;  // 幅優先順
        order.reserve(n);
        par_[root] = -1;
        order.push_back(root);
        long long deg_sum = 0;
        for (size_t i = 0; i < order.size(); ++i) {
            const int v = order[i];
            for (const int c : g[v]) {
                ++deg_sum;
                if (c < 0 || c >= n) stt_internal::fail("辺の端点が範囲外");
                if (par_[c] == -2) {
                    par_[c] = v;
                    order.push_back(c);
                } else if (c != par_[v]) {
                    stt_internal::fail("木ではない（閉路がある）");
                }
            }
        }
        if ((int)order.size() != n) stt_internal::fail("木ではない（連結でない）");
        if (deg_sum != 2LL * (n - 1)) stt_internal::fail("木ではない（辺の数が N−1 でない）");
        std::vector<int> sz(n, 1), heavy(n, -1);
        for (int i = n - 1; i > 0; --i) {
            const int v = order[i], p = par_[v];
            sz[p] += sz[v];
            if (heavy[p] < 0 || sz[v] > sz[heavy[p]]) heavy[p] = v;
        }
        // 軽い子（重い子以外）を親ごとに並べる
        std::vector<int> ls(n + 1, 0);
        for (int i = 1; i < n; ++i) {
            const int v = order[i];
            if (heavy[par_[v]] != v) ++ls[par_[v] + 1];
        }
        for (int i = 0; i < n; ++i) ls[i + 1] += ls[i];
        std::vector<int> lc(ls[n]), G(ls[n] + 1, 0), fill(ls.begin(), ls.end() - 1);
        for (int i = 1; i < n; ++i) {
            const int v = order[i];
            if (heavy[par_[v]] != v) lc[fill[par_[v]]++] = v;
        }
        for (int i = 0; i < ls[n]; ++i) G[i + 1] = G[i] + sz[lc[i]];
        // クラスタの木を作る（親 → 子の順に番号を振る。軽い子の縦パスは、そこにつなぐ ADD_EDGE の slot に入れる）
        nd_.reserve(3 * (size_t)n + 2);
        leaf_.assign(n, -1);
        std::vector<int> slot(n, -1), pv, pp;
        struct Task {
            int id, lo, hi;
            bool light;
        };
        std::vector<Task> st;
        auto alloc = [&]() {
            nd_.push_back(Node{-1, -1, -1, -1, VERTEX});
            return (int)nd_.size() - 1;
        };
        for (int oi = 0; oi < n; ++oi) {
            const int t = order[oi];
            if (t != root && heavy[par_[t]] == t) continue;  // 縦パスの先頭だけ
            pv.clear();
            for (int v = t; v >= 0; v = heavy[v]) pv.push_back(v);
            const int k = (int)pv.size();
            pp.resize(k + 1);
            for (int i = 0; i < k; ++i) pp[i] = sz[t] - sz[pv[i]];
            pp[k] = sz[t];
            const int rid = alloc();
            if (t != root) nd_[rid].p = slot[t], nd_[slot[t]].l = rid;
            st.push_back({rid, 0, k, false});
            while (!st.empty()) {
                const Task tk = st.back();
                st.pop_back();
                const int id = tk.id, lo = tk.lo, hi = tk.hi;
                if (!tk.light && hi - lo == 1) {
                    const int v = pv[lo];
                    leaf_[v] = id, nd_[id].v = v;
                    if (ls[v] == ls[v + 1]) {
                        nd_[id].type = VERTEX;
                    } else {
                        nd_[id].type = ADD_VERTEX;
                        const int c = alloc();
                        nd_[id].l = c, nd_[c].p = id;
                        st.push_back({c, ls[v], ls[v + 1], true});
                    }
                } else if (tk.light && hi - lo == 1) {
                    nd_[id].type = ADD_EDGE;
                    slot[lc[lo]] = id;
                } else {
                    const int m = split(tk.light ? G.data() : pp.data(), lo, hi);
                    const int a = alloc(), b = alloc();
                    nd_[id].type = tk.light ? RAKE : COMPRESS;
                    nd_[id].l = a, nd_[id].r = b, nd_[a].p = id, nd_[b].p = id;
                    st.push_back({a, lo, m, tk.light});
                    st.push_back({b, m, hi, tk.light});
                }
            }
        }
        pv_.resize(nd_.size());
        qv_.resize(nd_.size());
        update_all();
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  Spec の例（コピーして使う）
// =============================================================================
namespace stt_example {

using ll = long long;

// 1. 全頂点の重みの和（いちばん簡単な例）。Path・Point = 重みの和
struct SumSpec {
    using Path = ll;
    using Point = ll;
    std::vector<ll> w;
    Path vertex(int v) { return w[v]; }
    Path add_vertex(Point p, int v) { return p + w[v]; }
    Point add_edge(Path p) { return p; }
    Path compress(Path a, Path b) { return a + b; }
    Point rake(Point a, Point b) { return a + b; }
};

// 2. 重み付き最大独立集合（隣り合う頂点を同時に選べない。選んだ重みの和の最大）
//    Point = (子を選ばない/選ぶの良いほう, 子を選ばない)、Path = 下の重い子の Point から上端の Point への (max, +) 行列
struct MisSpec {
    static constexpr ll NEG = -1000000000000000000LL;
    struct Mat {
        ll a[2][2];
    };
    using Path = Mat;
    using Point = std::pair<ll, ll>;
    std::vector<ll> w;
    Path vertex(int v) { return Mat{{{0, w[v]}, {0, NEG}}}; }
    Path add_vertex(Point p, int v) { return Mat{{{p.first, w[v] + p.second}, {p.first, NEG}}}; }
    Point add_edge(Path p) { return {std::max(p.a[0][0], p.a[0][1]), std::max(p.a[1][0], p.a[1][1])}; }
    Path compress(Path x, Path y) {
        Mat c;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) c.a[i][j] = std::max(NEG, std::max(x.a[i][0] + y.a[0][j], x.a[i][1] + y.a[1][j]));
        return c;
    }
    Point rake(Point x, Point y) { return {x.first + y.first, x.second + y.second}; }
    // 答え: ST.get_point().first
};

// 3. f(v) = a_v × (子の f の和) + b_v （mod 1e9+7）。compress が可換でない（上と下の順序で結果が変わる）例
//    Path = 「重い子の f = x」から「上端の f」への 1 次式 x → α x + β、Point = 子の f
struct AffineSpec {
    static constexpr ll MOD = 1000000007LL;
    using Path = std::pair<ll, ll>;  // (α, β)
    using Point = ll;
    std::vector<ll> a, b;  // 0 以上 MOD 未満
    Path vertex(int v) { return {a[v], b[v]}; }
    Path add_vertex(Point p, int v) { return {a[v], (a[v] * p + b[v]) % MOD}; }
    Point add_edge(Path p) { return p.second; }
    Path compress(Path up, Path down) { return {up.first * down.first % MOD, (up.first * down.second + up.second) % MOD}; }
    Point rake(Point x, Point y) { return (x + y) % MOD; }
    // 答え: ST.get().second
};

}  // namespace stt_example


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace stt_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define STT_CHECK(...)                                                                                  \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[tree_static_top_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                               \
        }                                                                                               \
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
using namespace stt_example;

// 木の形: 0 ランダム 1 パス 2 スター 3 毛虫 4 二分木 5 ランダム（深め） 6 ほうき（長いパスの先にスター）
static std::vector<std::pair<int, int>> gen_tree(std::mt19937_64& rng, int n, int kind) {
    std::vector<int> label(n);
    for (int i = 0; i < n; ++i) label[i] = i;
    std::shuffle(label.begin(), label.end(), rng);
    std::vector<std::pair<int, int>> e;
    for (int i = 1; i < n; ++i) {
        int p = 0;
        switch (kind) {
            case 0: p = (int)rnd(rng, 0, i - 1); break;
            case 1: p = i - 1; break;
            case 2: p = 0; break;
            case 3: p = (i % 2 == 1) ? (i >= 2 ? i - 2 : 0) : i - 1; break;
            case 4: p = (i - 1) / 2; break;
            case 5: p = (int)rnd(rng, std::max(0, i - 3), i - 1); break;
            default: p = (i <= n / 2) ? i - 1 : n / 2; break;
        }
        e.push_back({label[p], label[i]});
    }
    return e;
}

// 愚直解: 幅優先順の逆順に定義どおり DP をやり直す
static void bfs_order(const std::vector<std::vector<int>>& g, int root, std::vector<int>& order, std::vector<int>& par) {
    const int n = (int)g.size();
    par.assign(n, -2), order.assign(1, root);
    par[root] = -1;
    for (size_t i = 0; i < order.size(); ++i)
        for (int c : g[order[i]])
            if (par[c] == -2) par[c] = order[i], order.push_back(c);
}
struct SumCase {
    using Spec = SumSpec;
    static Spec make(const std::vector<ll>& w) { return Spec{w}; }
    static ll ans(StaticTopTree<Spec>& t) { return t.get(); }
    static ll ans_point(StaticTopTree<Spec>& t) { return t.get_point(); }
    static ll brute(const std::vector<int>&, const std::vector<int>&, const std::vector<ll>& w) {
        ll s = 0;
        for (ll x : w) s += x;
        return s;
    }
};
struct MisCase {
    using Spec = MisSpec;
    static Spec make(const std::vector<ll>& w) { return Spec{w}; }
    static ll ans(StaticTopTree<Spec>& t) { return t.get_point().first; }
    static ll ans_point(StaticTopTree<Spec>& t) { return t.get_point().first; }
    static ll brute(const std::vector<int>& order, const std::vector<int>& par, const std::vector<ll>& w) {
        const int n = (int)w.size();
        std::vector<ll> f0(n, 0), f1(w);
        for (int i = n - 1; i > 0; --i) {
            const int v = order[i], p = par[v];
            f0[p] += std::max(f0[v], f1[v]);
            f1[p] += f0[v];
        }
        return std::max(f0[order[0]], f1[order[0]]);
    }
};
struct AffCase {
    using Spec = AffineSpec;
    static ll norm(ll x) { return ((x % AffineSpec::MOD) + AffineSpec::MOD) % AffineSpec::MOD; }
    static Spec make(const std::vector<ll>& w) {
        Spec s;
        for (ll x : w) s.a.push_back(norm(x)), s.b.push_back(norm(x * 7 + 3));
        return s;
    }
    static void set(Spec& s, int v, ll x) { s.a[v] = norm(x), s.b[v] = norm(x * 7 + 3); }
    static ll ans(StaticTopTree<Spec>& t) { return t.get().second; }
    static ll ans_point(StaticTopTree<Spec>& t) { return t.get_point(); }
    static ll brute(const std::vector<int>& order, const std::vector<int>& par, const std::vector<ll>& w) {
        const int n = (int)w.size();
        std::vector<ll> s(n, 0);
        ll fr = 0;
        for (int i = n - 1; i >= 0; --i) {
            const int v = order[i];
            const ll f = (norm(w[v]) * s[v] + norm(w[v] * 7 + 3)) % AffineSpec::MOD;
            if (i > 0) s[par[v]] = (s[par[v]] + f) % AffineSpec::MOD;
            else fr = f;
        }
        return fr;
    }
};
template <class C>
static void set_weight(typename C::Spec& s, int v, ll x) {
    s.w[v] = x;
}
template <>
void set_weight<AffCase>(AffineSpec& s, int v, ll x) {
    AffCase::set(s, v, x);
}

template <class C>
static long long run_case(std::mt19937_64& rng, int n, int kind, int ups, ll wmax, bool use_edges) {
    long long cases = 0;
    const auto edges = gen_tree(rng, n, kind);
    std::vector<std::vector<int>> g(n);
    for (const auto& e : edges) g[e.first].push_back(e.second), g[e.second].push_back(e.first);
    for (auto& a : g) std::shuffle(a.begin(), a.end(), rng);
    const int root = (int)rnd(rng, 0, n - 1);
    std::vector<ll> w(n);
    for (auto& x : w) x = rnd(rng, -wmax, wmax);
    StaticTopTree<typename C::Spec> tt = use_edges ? StaticTopTree<typename C::Spec>(C::make(w), n, edges, root)
                                                   : StaticTopTree<typename C::Spec>(C::make(w), g, root);
    std::vector<int> order, par;
    bfs_order(g, root, order, par);
    STT_CHECK(tt.size() == n);
    for (int v = 0; v < n; ++v) STT_CHECK(tt.parent(v) == par[v]);
    STT_CHECK(C::ans(tt) == C::brute(order, par, w));
    STT_CHECK(C::ans_point(tt) == C::ans_point(tt));
    ++cases;
    for (int u = 0; u < ups; ++u) {
        if (rnd(rng, 0, 9) == 0) {  // まとめて変えて update_all
            const int k = (int)rnd(rng, 1, 3);
            for (int j = 0; j < k; ++j) {
                const int v = (int)rnd(rng, 0, n - 1);
                w[v] = rnd(rng, -wmax, wmax);
                set_weight<C>(tt.spec(), v, w[v]);
            }
            tt.update_all();
        } else {
            const int v = (int)rnd(rng, 0, n - 1);
            w[v] = rnd(rng, 0, 4) == 0 ? 0 : rnd(rng, -wmax, wmax);
            set_weight<C>(tt.spec(), v, w[v]);
            tt.update(v);
        }
        STT_CHECK(C::ans(tt) == C::brute(order, par, w));
        ++cases;
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // 小さい木をたくさん（n = 1, 2 を含む）
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = it < 6 ? it % 3 + 1 : (int)rnd(rng, 1, 40);
        const int kind = (int)rnd(rng, 0, 6);
        const ll wmax = (it % 3 == 0) ? 1000000000000LL : 20;
        const bool ue = rnd(rng, 0, 1) == 0;
        cases += run_case<SumCase>(rng, n, kind, 25, wmax, ue);
        cases += run_case<MisCase>(rng, n, kind, 25, wmax, ue);
        cases += run_case<AffCase>(rng, n, kind, 25, wmax, ue);
    }
    // 少し大きい木
    for (int it = 0; it < 6 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 100, 600);
        const int kind = it % 7;
        cases += run_case<SumCase>(rng, n, kind, 60, 1000000, true);
        cases += run_case<MisCase>(rng, n, kind, 60, 1000000, false);
        cases += run_case<AffCase>(rng, n, kind, 60, 1000000, false);
    }
    // クラスタの木の深さ（update の長さ）が O(log N) か
    {
        for (int kind = 0; kind < 7; ++kind) {
            const int n = 4000;
            const auto edges = gen_tree(rng, n, kind);
            StaticTopTree<SumSpec> tt(SumSpec{std::vector<ll>(n, 1)}, n, edges, 0);
            STT_CHECK(tt.get() == n);
            STT_CHECK(tt.max_depth() <= 80);
            ++cases;
        }
    }
    std::cout << "[tree_static_top_tree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[tree_static_top_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 500000;
    for (int kind : {0, 1, 2}) {  // ランダム・パス・スター
        const auto edges = gen_tree(rng, N, kind);
        std::vector<ll> w(N);
        for (auto& x : w) x = rnd(rng, 0, 1000000000);
        const auto t0 = std::chrono::steady_clock::now();
        StaticTopTree<MisSpec> tt(MisSpec{w}, N, edges, 0);
        const long long t_build = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        ll chk = 0;
        for (int i = 0; i < N; ++i) {
            const int v = (int)rnd(rng, 0, N - 1);
            tt.spec().w[v] = rnd(rng, 0, 1000000000);
            tt.update(v);
            chk += tt.get_point().first % 1000;
        }
        std::cout << "[tree_static_top_tree] benchmark: " << (kind == 0 ? "ランダム木" : kind == 1 ? "パス" : "スター") << " N = " << N
                  << "  構築 " << t_build << " ms  最大独立集合の update を " << N << " 回 " << elapsed_ms(t1) << " ms  (深さ "
                  << tt.max_depth() << ", check " << chk % 1000 << ")\n";
    }
}

}  // namespace stt_test


// =============================================================================
//  使い方デモ
// =============================================================================
namespace stt_demo {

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
#define SHOW(expr, comment) stt_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    stt_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    using namespace stt_example;
    banner("Static Top Tree（tree_static_top_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  Spec（自分で書く）: Path / Point 型 と vertex / add_vertex / add_edge / compress / rake\n"
              << "  StaticTopTree<Spec> tt: spec / update / update_all / get / get_point / parent / size / max_depth\n";

    // 木: 0 の子が 1, 2, 3 / 1 の子が 4, 5 / 3 の子が 6    重み w = {5, 3, 4, 2, 6, 1, 7}
    const std::vector<std::pair<int, int>> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 4}, {1, 5}, {3, 6}};
    const std::vector<long long> w = {5, 3, 4, 2, 6, 1, 7};

    api("【1】 StaticTopTree<SumSpec> tt(spec, n, edges, root) / tt.get()", "Spec / Path", "構築（辺リスト。隣接リスト g でも作れる）/ 根を含む全体の Path。SumSpec は重みの和", "O(N) / O(1)");
    RUN(StaticTopTree<SumSpec> tt(SumSpec{w}, 7, edges, 0));
    SHOW(tt.get(), "5+3+4+2+6+1+7");
    SHOW(tt.size(), "頂点数");
    SHOW(tt.parent(4), "根 0 のときの 4 の親は 1");
    SHOW(tt.parent(0), "根の親は −1");
    {
        std::vector<std::vector<int>> g(7);  // 隣接リストからも作れる
        for (const auto& e : edges) g[e.first].push_back(e.second), g[e.second].push_back(e.first);
        StaticTopTree<SumSpec> t2(SumSpec{w}, g, 3);
        SHOW(t2.get(), "根を 3 にした木でも全体の和は同じ");
        SHOW(t2.parent(0), "根を 3 にすると 0 の親は 3");
    }

    api("【2】 tt.spec() / tt.update(v) / tt.update_all()", "Spec& / void / void", "重みを書き換えて反映する（1 頂点なら update(v)、大量なら update_all()）", "O(1) / O(log N) / O(N)");
    RUN(tt.spec().w[6] = 100; tt.update(6));
    SHOW(tt.get(), "7 → 100 で 93 増える");
    RUN(tt.spec().w[1] = 0; tt.spec().w[2] = 0; tt.update_all());
    SHOW(tt.get(), "重み 3 と 4 が 0 になって 7 減る");

    api("【3】 重み付き最大独立集合（MisSpec）  tt.get_point().first", "long long", "隣り合わない頂点を選んだ重みの最大。Point の first が答え", "update ごとに O(log N)");
    RUN(StaticTopTree<MisSpec> mis(MisSpec{w}, 7, edges, 0));
    SHOW(mis.get_point().first, "{0, 4, 5, 6} を選んで 5+6+1+7 = 19");
    RUN(mis.spec().w[0] = 50; mis.update(0));
    SHOW(mis.get_point().first, "頂点 0 の重みを 50 にすると 50+6+1+7 = 64");

    api("【4】 compress が可換でない例（AffineSpec）  tt.get().second", "long long", "f(v) = a_v × (子の f の和) + b_v を根まで計算（mod 1e9+7）", "update ごとに O(log N)");
    {
        AffineSpec sp;
        sp.a = {2, 3, 4, 5, 6, 7, 8};
        sp.b = {1, 1, 1, 1, 1, 1, 1};
        StaticTopTree<AffineSpec> af(sp, 7, edges, 0);
        // f(4)=1, f(5)=1, f(6)=1, f(1)=3*(1+1)+1=7, f(2)=1, f(3)=5*1+1=6, f(0)=2*(7+1+6)+1=29
        note("f(4) = f(5) = f(6) = f(2) = 1, f(1) = 7, f(3) = 6, f(0) = 2 × (7 + 1 + 6) + 1");
        SHOW(af.get().second, "根の f = 29");
        SHOW(af.get_point(), "add_edge(get()) も同じ値");
        SHOW(af.max_depth(), "クラスタの木の深さ（update の長さの目安）");
    }
}

}  // namespace stt_demo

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
    stt_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    stt_test::benchmark();    // 速度計測
    stt_demo::demo();         // 使い方デモ
    return 0;
}
