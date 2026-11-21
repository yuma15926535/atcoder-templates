// =============================================================================
//  Euler Tour Tree（辺の追加・削除がある森で、部分木の集計・部分木への作用・根の付け替え・連結判定を O(log N)（ならし））   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定。非再帰（スプレー木）
//
//  各木をオイラーツアー（頂点 1 個につき 1 ノード、辺 1 本につき行きと帰りの 2 ノード）の列としてスプレー木で持つ。
//  辺 u–v を切ると列が 2 つの区間に分かれるので、「辺を切ったときの片側の成分」の集計・作用が区間の操作で O(log N) になる
//  （木に根がなくても、辺の向きだけ指定すればよい）。木の根の付け替えは列の回転、link・cut は列のつなぎ替えで行う
//    例: 「辺の付け替えがある木で、部分木（辺を切った片側）の重みの和・部分木への加算」、動的な木の成分のサイズ・和
//    LinkCutTree（ds_link_cut_tree_lazy）はパスのクエリが得意、こちらは部分木・成分のクエリが得意
//
//  機能一覧（頂点は 0〜N−1。値は頂点に持つ。op は可換であること）                                     計算量（ならし）
//   [EulerTourTree<S, op, e, F, mapping, composition, id>]   ACL の lazy_segtree と同じ形（S・F は既定コンストラクタが使える型）
//    EulerTourTree t(n) / t(a)                 全部 e() / 頂点 i の値が a[i]。辺なしの森                          O(N)
//    t.link(u, v) / t.cut(u, v)                辺 u–v を足す（別の木であること）/ 消す（その辺があること）            O(log N)
//    t.connected(u, v) / t.has_edge(u, v)      同じ木か / 辺 u–v があるか                                       O(log N) / O(1)
//    t.reroot(v)                               v の木の列を v から始まるように回す（根の付け替え。結果は変わらない）   O(log N)
//    t.get(v) / t.set(v, x)                    頂点 v の値 / x に                                              O(log N)
//    t.prod_subtree(v, p)                      辺 v–p を切ったときの v 側の成分の値を op でまとめたもの（辺があること）  O(log N)
//    t.apply_subtree(v, p, f)                  同じ成分の頂点すべてに作用 f                                      O(log N)
//    t.subtree_size(v, p)                      同じ成分の頂点の数                                              O(log N)
//    t.prod_component(v) / t.apply_component(v, f) / t.component_size(v)    v のいる木全体の集計 / 作用 / 頂点の数   O(log N)
//    t.size()                                  頂点数                                                          O(1)
//      mapping(f, x) = 作用 f を値 x にかけたもの、composition(f, g) = g のあとに f（ACL と同じ）、id は使わない（並びを ACL とそろえてある）
//      S に個数を入れる（和に加算なら S = {和, 個数}）のも ACL と同じ。辺のノードには値 e() が入り、作用はかからない
//   [EulerTourTreeAddSum]   値は long long。加算と和だけでよいときの出来合い（上のクラスを S = {和, 個数} で使うだけ）
//    EulerTourTreeAddSum t(n) / t(a)           全部 0 / 頂点 i の値が a[i]
//    t.link / t.cut / t.connected / t.has_edge / t.reroot / t.size          （上と同じ）
//    t.get(v) / t.set(v, x) / t.add(v, x)      頂点の値 / x に / x を足す
//    t.subtree_sum(v, p) / t.subtree_add(v, p, x) / t.subtree_size(v, p)    辺 v–p を切ったときの v 側の成分の和 / 全部に x を足す / 頂点の数
//    t.component_sum(v) / t.component_add(v, x) / t.component_size(v)       v のいる木全体の和 / 全部に x を足す / 頂点の数
//
//  注意: link でつなぐと閉路ができる場合・cut などで無い辺を指定した場合は止める。辺に値を持たせたいときは辺を頂点にする
//        op は可換（成分の中の並びは回転で変わるので、順序に依存する集計はできない）。部分木は「辺を 1 本指定して切った片側」で、根を決めて親を探す必要はない
//        辺の検索に unordered_map を使う（link・cut・prod_subtree などで 1 回ずつ引く）。同じ辺を二重に張ることはできない
//  速さの目安: N = 2×10^5 で link を N−1 回 ランダム木 約 0.6 秒（パスは 0.1 秒）、そのあと cut+link・subtree_add・subtree_sum を 2×10^5 回ずつ ランダム木で 約 2.0〜2.4 秒、パスで 約 2.5〜3.1 秒（hash 引きとスプレーの定数が重め）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい（EulerTourTreeAddSum を使わないなら、その部分は消してもよい）
//    ett_test::random_test()  … 森を隣接リストで持ち、毎回 BFS で成分を調べる愚直解との突き合わせ
//    ett_test::benchmark()    … 速度計測
//    ett_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace ett_internal {
[[noreturn]] inline void fail(const char* func, const char* msg) {
    std::cerr << func << ": " << msg << "\n";
    std::abort();
}
struct SumLen {  // EulerTourTreeAddSum の値（和, 個数）
    long long sum, len;
};
inline SumLen sl_op(SumLen a, SumLen b) { return {a.sum + b.sum, a.len + b.len}; }
inline SumLen sl_e() { return {0, 0}; }
inline SumLen sl_mapping(long long f, SumLen x) { return {x.sum + f * x.len, x.len}; }
inline long long sl_composition(long long f, long long g) { return f + g; }
inline long long sl_id() { return 0; }
}  // namespace ett_internal

template <class S, S (*op)(S, S), S (*e)(), class F, S (*mapping)(F, S), F (*composition)(F, F), F (*id)()>
struct EulerTourTree {
    EulerTourTree() : EulerTourTree(0) {}
    explicit EulerTourTree(int n) : EulerTourTree(std::vector<S>(n, e())) {}
    explicit EulerTourTree(const std::vector<S>& a) : n_((int)a.size()), nd_(a.size() + 1 + 2 * (a.empty() ? 0 : a.size() - 1)) {
        nd_[0].val = nd_[0].agg = e();
        nd_[0].sz = nd_[0].cnt = 0;
        for (int i = 0; i < n_; ++i) nd_[i + 1].val = nd_[i + 1].agg = a[i];
        for (size_t i = n_ + 1; i < nd_.size(); ++i) nd_[i].val = nd_[i].agg = e(), nd_[i].cnt = 0;
        for (int k = n_ - 2; k >= 0; --k) free_.push_back(k);
        em_.reserve(2 * (size_t)n_ + 1);
        stk_.reserve(64);
    }
    int size() const { return n_; }
    void link(int u, int v) {
        chk(u, "link"), chk(v, "link");
        if (u == v || connected(u, v)) ett_internal::fail("EulerTourTree::link", "u と v はもう同じ木（閉路ができる）");
        const int ru = reroot_(u + 1), rv = reroot_(v + 1);
        const int k = free_.back();
        free_.pop_back();
        em_[key(u, v)] = k;
        const int a = arc(k, u, v), b = arc(k, v, u);  // 列: (u の木) a (v の木) b
        nd_[a] = Node(), nd_[b] = Node();
        nd_[a].val = nd_[a].agg = nd_[b].val = nd_[b].agg = e();
        nd_[a].cnt = nd_[b].cnt = 0;
        nd_[a].ch[0] = ru, nd_[ru].p = a;
        nd_[a].ch[1] = b, nd_[b].p = a;
        nd_[b].ch[0] = rv, nd_[rv].p = b;
        update(b);
        update(a);
    }
    void cut(int u, int v) {
        chk(u, "cut"), chk(v, "cut");
        const int k = edge(u, v, "cut");
        em_.erase(key(u, v));
        const auto [f, s] = open_(arc(k, u, v), arc(k, v, u));  // 列: P f M s S → P S と M に分ける
        const int P = nd_[f].ch[0], M = nd_[s].ch[0], R = nd_[s].ch[1];
        nd_[f].ch[0] = nd_[s].ch[0] = nd_[s].ch[1] = 0;
        if (P) nd_[P].p = 0;
        if (M) nd_[M].p = 0;
        if (R) nd_[R].p = 0;
        concat_(P, R);
        free_.push_back(k);
    }
    bool has_edge(int u, int v) const {
        if (u < 0 || u >= n_ || v < 0 || v >= n_ || u == v) return false;
        return em_.count(key(u, v)) > 0;
    }
    bool connected(int u, int v) {
        chk(u, "connected"), chk(v, "connected");
        if (u == v) return true;
        splay(u + 1);
        splay(v + 1);
        return nd_[u + 1].p != 0;  // 同じ木なら v をスプレーの根にしたとき u は根でなくなる
    }
    void reroot(int v) {
        chk(v, "reroot");
        reroot_(v + 1);
    }
    S get(int v) {
        chk(v, "get");
        splay(v + 1);
        return nd_[v + 1].val;
    }
    void set(int v, const S& x) {
        chk(v, "set");
        splay(v + 1);
        nd_[v + 1].val = x;
        update(v + 1);
    }
    S prod_subtree(int v, int p) {
        chk(v, "prod_subtree"), chk(p, "prod_subtree");
        const int k = edge(v, p, "prod_subtree");
        const int a = arc(k, p, v);  // v に入る向き
        const auto [f, s] = open_(a, arc(k, v, p));
        const S res = (f == a) ? nd_[nd_[s].ch[0]].agg : op(nd_[nd_[f].ch[0]].agg, nd_[nd_[s].ch[1]].agg);
        close_(f, s);
        return res;
    }
    void apply_subtree(int v, int p, const F& g) {
        chk(v, "apply_subtree"), chk(p, "apply_subtree");
        const int k = edge(v, p, "apply_subtree");
        const int a = arc(k, p, v);
        const auto [f, s] = open_(a, arc(k, v, p));
        if (f == a) {
            apply_node(nd_[s].ch[0], g);
        } else {
            apply_node(nd_[f].ch[0], g);
            apply_node(nd_[s].ch[1], g);
        }
        update(s);
        close_(f, s);
    }
    int subtree_size(int v, int p) {
        chk(v, "subtree_size"), chk(p, "subtree_size");
        const int k = edge(v, p, "subtree_size");
        const int a = arc(k, p, v);
        const auto [f, s] = open_(a, arc(k, v, p));
        const int res = (f == a) ? nd_[nd_[s].ch[0]].cnt : nd_[nd_[f].ch[0]].cnt + nd_[nd_[s].ch[1]].cnt;
        close_(f, s);
        return res;
    }
    S prod_component(int v) {
        chk(v, "prod_component");
        splay(v + 1);
        return nd_[v + 1].agg;
    }
    void apply_component(int v, const F& g) {
        chk(v, "apply_component");
        splay(v + 1);
        apply_node(v + 1, g);
    }
    int component_size(int v) {
        chk(v, "component_size");
        splay(v + 1);
        return nd_[v + 1].cnt;
    }

   private:
    struct Node {
        int ch[2] = {0, 0}, p = 0, sz = 1, cnt = 1;  // sz = 部分木のノード数、cnt = そのうちの頂点ノードの数
        bool has = false;
        S val{}, agg{};
        F lz{};
    };
    int n_;
    std::vector<Node> nd_;  // 0 番は番兵、1〜n が頂点、n+1 から辺の行きと帰りの 2 ノードずつ
    std::vector<int> free_, stk_;
    std::unordered_map<long long, int> em_;  // 辺 → 辺のノード対の番号
    void chk(int v, const char* f) const {
        if (v < 0 || v >= n_) ett_internal::fail(f, "頂点番号が範囲外");
    }
    long long key(int u, int v) const { return u < v ? (long long)u * n_ + v : (long long)v * n_ + u; }
    int arc(int k, int x, int y) const { return n_ + 1 + 2 * k + (x > y); }  // x → y の向きのノード
    int edge(int u, int v, const char* f) const {
        const auto it = em_.find(key(u, v));
        if (u == v || it == em_.end()) ett_internal::fail(f, "辺 u–v が無い");
        return it->second;
    }
    bool is_root(int x) const {
        const int p = nd_[x].p;
        return p == 0 || (nd_[p].ch[0] != x && nd_[p].ch[1] != x);
    }
    void apply_node(int x, const F& f) {
        if (!x || nd_[x].cnt == 0) return;  // 辺のノードだけの部分木には作用しない（値は e() のまま）
        Node& t = nd_[x];
        if (x <= n_) t.val = mapping(f, t.val);
        t.agg = mapping(f, t.agg);
        t.lz = t.has ? composition(f, t.lz) : f;
        t.has = true;
    }
    void push(int x) {
        Node& t = nd_[x];
        if (t.has) apply_node(t.ch[0], t.lz), apply_node(t.ch[1], t.lz), t.has = false;
    }
    void update(int x) {
        Node& t = nd_[x];
        const Node& l = nd_[t.ch[0]];
        const Node& r = nd_[t.ch[1]];
        t.sz = l.sz + r.sz + 1;
        t.cnt = l.cnt + r.cnt + (x <= n_);
        t.agg = op(op(l.agg, t.val), r.agg);
    }
    void rotate(int x) {
        const int p = nd_[x].p, g = nd_[p].p;
        const int d = nd_[p].ch[1] == x;
        const int c = nd_[x].ch[d ^ 1];
        if (!is_root(p)) nd_[g].ch[nd_[g].ch[1] == p] = x;
        nd_[x].p = g;
        nd_[x].ch[d ^ 1] = p, nd_[p].p = x;
        nd_[p].ch[d] = c;
        if (c) nd_[c].p = p;
        update(p);
    }
    void splay(int x) {
        stk_.clear();
        for (int y = x;; y = nd_[y].p) {
            stk_.push_back(y);
            if (is_root(y)) break;
        }
        for (size_t k = stk_.size(); k-- > 0;) push(stk_[k]);
        while (!is_root(x)) {
            const int p = nd_[x].p;
            if (!is_root(p)) rotate((nd_[nd_[p].p].ch[1] == p) == (nd_[p].ch[1] == x) ? p : x);
            rotate(x);
        }
        update(x);
    }
    // 根が a の列のうしろに根が b の列をつなぐ（どちらも空でもよい）。つないだ列の根を返す
    int concat_(int a, int b) {
        if (!a) return b;
        if (!b) return a;
        int x = a;
        while (nd_[x].ch[1]) x = nd_[x].ch[1];
        splay(x);
        nd_[x].ch[1] = b, nd_[b].p = x;
        update(x);
        return x;
    }
    // x の列を x から始まる向きに回して、列の根を返す（x が先頭の列 R と、その前の部分 L → R L）
    int reroot_(int x) {
        splay(x);
        const int L = nd_[x].ch[0];
        if (!L) return x;
        nd_[x].ch[0] = 0, nd_[L].p = 0;
        update(x);
        return concat_(x, L);
    }
    // 列で 2 つのノード a, b を前後に並べ f, s とし、「P f M s S」を f を根に（右は切り離して s を根に）した形にする。
    // P = f の左、M = s の左、S = s の右。見終わったら close_ で戻す
    std::pair<int, int> open_(int a, int b) {
        splay(a);
        const int ia = nd_[nd_[a].ch[0]].sz;
        splay(b);
        const int ib = nd_[nd_[b].ch[0]].sz;
        if (ia > ib) std::swap(a, b);
        splay(a);
        const int R = nd_[a].ch[1];
        nd_[a].ch[1] = 0, nd_[R].p = 0;
        splay(b);
        return {a, b};
    }
    void close_(int f, int s) {
        nd_[f].ch[1] = s, nd_[s].p = f;
        update(f);
    }
};

// 加算と和だけでよいとき（値は long long）
struct EulerTourTreeAddSum {
    explicit EulerTourTreeAddSum(int n = 0) : t_(std::vector<ett_internal::SumLen>(n, ett_internal::SumLen{0, 1})) {}
    explicit EulerTourTreeAddSum(const std::vector<long long>& a) : t_(make(a)) {}
    int size() const { return t_.size(); }
    void link(int u, int v) { t_.link(u, v); }
    void cut(int u, int v) { t_.cut(u, v); }
    bool has_edge(int u, int v) const { return t_.has_edge(u, v); }
    bool connected(int u, int v) { return t_.connected(u, v); }
    void reroot(int v) { t_.reroot(v); }
    long long get(int v) { return t_.get(v).sum; }
    void set(int v, long long x) { t_.set(v, {x, 1}); }
    void add(int v, long long x) { t_.set(v, {t_.get(v).sum + x, 1}); }
    long long subtree_sum(int v, int p) { return t_.prod_subtree(v, p).sum; }
    void subtree_add(int v, int p, long long x) { t_.apply_subtree(v, p, x); }
    int subtree_size(int v, int p) { return t_.subtree_size(v, p); }
    long long component_sum(int v) { return t_.prod_component(v).sum; }
    void component_add(int v, long long x) { t_.apply_component(v, x); }
    int component_size(int v) { return t_.component_size(v); }

   private:
    using Tree = EulerTourTree<ett_internal::SumLen, ett_internal::sl_op, ett_internal::sl_e, long long, ett_internal::sl_mapping,
                               ett_internal::sl_composition, ett_internal::sl_id>;
    Tree t_;
    static std::vector<ett_internal::SumLen> make(const std::vector<long long>& a) {
        std::vector<ett_internal::SumLen> s;
        for (long long x : a) s.push_back({x, 1});
        return s;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace ett_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define ETT_CHECK(...)                                                                                  \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[ds_euler_tour_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
using ett_internal::SumLen;

// ---- 愚直解: 森を隣接リストで持ち、BFS で成分を調べる ----
struct Forest {
    int n;
    std::vector<std::vector<int>> adj;
    explicit Forest(int n_) : n(n_), adj(n_) {}
    bool has_edge(int u, int v) const { return std::find(adj[u].begin(), adj[u].end(), v) != adj[u].end(); }
    void link(int u, int v) { adj[u].push_back(v), adj[v].push_back(u); }
    void cut(int u, int v) {
        adj[u].erase(std::find(adj[u].begin(), adj[u].end(), v));
        adj[v].erase(std::find(adj[v].begin(), adj[v].end(), u));
    }
    // u から、blocked を通らずに行ける頂点（blocked = −1 なら制限なし）
    std::vector<int> reach(int u, int blocked) const {
        std::vector<char> seen(n, 0);
        std::vector<int> order(1, u);
        seen[u] = 1;
        if (blocked >= 0) seen[blocked] = 1;
        for (size_t i = 0; i < order.size(); ++i)
            for (int c : adj[order[i]])
                if (!seen[c]) seen[c] = 1, order.push_back(c);
        return order;
    }
    bool connected(int u, int v) const {
        const auto o = reach(u, -1);
        return std::find(o.begin(), o.end(), v) != o.end();
    }
    std::vector<std::pair<int, int>> edges() const {
        std::vector<std::pair<int, int>> res;
        for (int u = 0; u < n; ++u)
            for (int v : adj[u])
                if (u < v) res.push_back({u, v});
        return res;
    }
};

// ---- EulerTourTree のテスト用設定（op は可換） ----
struct CfgSum {  // (和, 個数) と加算
    using S = SumLen;
    using F = ll;
    static S leaf(ll x) { return {x, 1}; }
    static S op(S a, S b) { return ett_internal::sl_op(a, b); }
    static S e() { return ett_internal::sl_e(); }
    static S map(F f, S x) { return ett_internal::sl_mapping(f, x); }
    static bool eq(S a, S b) { return a.sum == b.sum && a.len == b.len; }
    static S rand_leaf(std::mt19937_64& g) { return leaf(rnd(g, -50, 50)); }
    static F rand_f(std::mt19937_64& g) { return rnd(g, -50, 50); }
};
// 最小値と代入（遅延が「加算」でない）
static ll m_op(ll a, ll b) { return std::min(a, b); }
static ll m_e() { return LLONG_MAX; }
static ll m_map(ll f, ll) { return f; }
static ll m_comp(ll f, ll) { return f; }
static ll m_id() { return LLONG_MIN; }
struct CfgMin {
    using S = ll;
    using F = ll;
    static S leaf(ll x) { return x; }
    static S op(S a, S b) { return m_op(a, b); }
    static S e() { return m_e(); }
    static S map(F f, S x) { return m_map(f, x); }
    static bool eq(S a, S b) { return a == b; }
    static S rand_leaf(std::mt19937_64& g) { return rnd(g, -50, 50); }
    static F rand_f(std::mt19937_64& g) { return rnd(g, -50, 50); }
};
// 最大値と加算（e が −∞ の代わりの大きな負の数。辺のノードの扱いの確認）
static ll x_op(ll a, ll b) { return std::max(a, b); }
static ll x_e() { return -1000000000000000000LL; }
static ll x_map(ll f, ll x) { return x + f; }
static ll x_comp(ll f, ll g) { return f + g; }
static ll x_id() { return 0; }
struct CfgMax {
    using S = ll;
    using F = ll;
    static S leaf(ll x) { return x; }
    static S op(S a, S b) { return x_op(a, b); }
    static S e() { return x_e(); }
    static S map(F f, S x) { return x_map(f, x); }
    static bool eq(S a, S b) { return a == b; }
    static S rand_leaf(std::mt19937_64& g) { return rnd(g, -50, 50); }
    static F rand_f(std::mt19937_64& g) { return rnd(g, -50, 50); }
};

template <class Tree, class Cfg>
static long long generic_test(std::mt19937_64& rng, int n, int ops) {
    using S = typename Cfg::S;
    long long cases = 0;
    Forest fo(n);
    std::vector<S> val(n);
    for (auto& x : val) x = Cfg::rand_leaf(rng);
    Tree t(val);
    ETT_CHECK(t.size() == n);
    auto fold = [&](const std::vector<int>& vs) {
        S s = Cfg::e();
        for (int x : vs) s = Cfg::op(s, val[x]);
        return s;
    };
    auto rand_edge_dir = [&](int& v, int& p) {  // 辺 (v, p) を向きもランダムに選ぶ。無ければ false
        const auto es = fo.edges();
        if (es.empty()) return false;
        const auto e = es[rnd(rng, 0, (ll)es.size() - 1)];
        if (rnd(rng, 0, 1)) v = e.first, p = e.second;
        else v = e.second, p = e.first;
        return true;
    };
    for (int it = 0; it < ops; ++it) {
        const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
        switch (rnd(rng, 0, 10)) {
            case 0:
            case 1:
                if (u != v && !fo.connected(u, v)) fo.link(u, v), t.link(u, v);
                break;
            case 2: {
                int a = 0, b = 0;
                if (rand_edge_dir(a, b)) fo.cut(a, b), t.cut(a, b);
                break;
            }
            case 3:
                ETT_CHECK(t.connected(u, v) == (u == v || fo.connected(u, v)));
                ETT_CHECK(t.has_edge(u, v) == fo.has_edge(u, v));
                break;
            case 4:
                t.reroot(u);
                ETT_CHECK(Cfg::eq(t.prod_component(v), fo.connected(u, v) ? fold(fo.reach(u, -1)) : fold(fo.reach(v, -1))));
                break;
            case 5:
            case 6: {  // prod_subtree / subtree_size
                int a = 0, b = 0;
                if (rand_edge_dir(a, b)) {
                    const auto side = fo.reach(a, b);
                    ETT_CHECK(Cfg::eq(t.prod_subtree(a, b), fold(side)));
                    ETT_CHECK(t.subtree_size(a, b) == (int)side.size());
                }
                break;
            }
            case 7: {  // apply_subtree
                int a = 0, b = 0;
                if (rand_edge_dir(a, b)) {
                    const auto f = Cfg::rand_f(rng);
                    t.apply_subtree(a, b, f);
                    for (int x : fo.reach(a, b)) val[x] = Cfg::map(f, val[x]);
                }
                break;
            }
            case 8: {  // component
                const auto comp = fo.reach(u, -1);
                if (rnd(rng, 0, 1)) {
                    const auto f = Cfg::rand_f(rng);
                    t.apply_component(u, f);
                    for (int x : comp) val[x] = Cfg::map(f, val[x]);
                }
                ETT_CHECK(Cfg::eq(t.prod_component(u), fold(comp)));
                ETT_CHECK(t.component_size(u) == (int)comp.size());
                break;
            }
            default: {  // set / get
                const S x = Cfg::rand_leaf(rng);
                t.set(u, x), val[u] = x;
                ETT_CHECK(Cfg::eq(t.get(v), val[v]));
                break;
            }
        }
        ++cases;
    }
    for (int v = 0; v < n; ++v) {
        ETT_CHECK(Cfg::eq(t.get(v), val[v]));
        ++cases;
    }
    return cases;
}

static long long addsum_test(std::mt19937_64& rng, int n, int ops) {
    long long cases = 0;
    Forest fo(n);
    std::vector<ll> val(n);
    for (auto& x : val) x = rnd(rng, -50, 50);
    EulerTourTreeAddSum t(val);
    ETT_CHECK(t.size() == n);
    for (int it = 0; it < ops; ++it) {
        const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
        const auto es = fo.edges();
        int a = u, b = v;
        if (!es.empty()) {
            const auto e = es[rnd(rng, 0, (ll)es.size() - 1)];
            if (rnd(rng, 0, 1)) a = e.first, b = e.second;
            else a = e.second, b = e.first;
        }
        const bool have = !es.empty();
        switch (rnd(rng, 0, 9)) {
            case 0:
            case 1:
                if (u != v && !fo.connected(u, v)) fo.link(u, v), t.link(u, v);
                break;
            case 2:
                if (have) fo.cut(a, b), t.cut(a, b);
                break;
            case 3:
                ETT_CHECK(t.connected(u, v) == (u == v || fo.connected(u, v)));
                ETT_CHECK(t.has_edge(u, v) == fo.has_edge(u, v));
                break;
            case 4:
                t.reroot(u);
                break;
            case 5:
            case 6:
                if (have) {
                    const auto side = fo.reach(a, b);
                    ll s = 0;
                    for (int x : side) s += val[x];
                    ETT_CHECK(t.subtree_sum(a, b) == s);
                    ETT_CHECK(t.subtree_size(a, b) == (int)side.size());
                }
                break;
            case 7:
                if (have) {
                    const ll x = rnd(rng, -50, 50);
                    t.subtree_add(a, b, x);
                    for (int y : fo.reach(a, b)) val[y] += x;
                }
                break;
            case 8: {
                const auto comp = fo.reach(u, -1);
                if (rnd(rng, 0, 1)) {
                    const ll x = rnd(rng, -50, 50);
                    t.component_add(u, x);
                    for (int y : comp) val[y] += x;
                }
                ll s = 0;
                for (int x : comp) s += val[x];
                ETT_CHECK(t.component_sum(u) == s);
                ETT_CHECK(t.component_size(u) == (int)comp.size());
                break;
            }
            default: {
                const ll x = rnd(rng, -50, 50);
                if (rnd(rng, 0, 1)) t.set(u, x), val[u] = x;
                else t.add(u, x), val[u] += x;
                ETT_CHECK(t.get(v) == val[v]);
                break;
            }
        }
        ++cases;
    }
    for (int v = 0; v < n; ++v) {
        ETT_CHECK(t.get(v) == val[v]);
        ++cases;
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    using TreeSum = EulerTourTree<SumLen, ett_internal::sl_op, ett_internal::sl_e, ll, ett_internal::sl_mapping, ett_internal::sl_composition,
                                  ett_internal::sl_id>;
    using TreeMin = EulerTourTree<ll, m_op, m_e, ll, m_map, m_comp, m_id>;
    using TreeMax = EulerTourTree<ll, x_op, x_e, ll, x_map, x_comp, x_id>;
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = it < 3 ? it + 1 : (int)rnd(rng, 1, 12);
        cases += generic_test<TreeSum, CfgSum>(rng, n, 100);
        cases += generic_test<TreeMin, CfgMin>(rng, n, 100);
        cases += generic_test<TreeMax, CfgMax>(rng, n, 100);
        cases += addsum_test(rng, n, 100);
    }
    for (int it = 0; it < 4 * TEST_SCALE; ++it) {  // 少し大きい森（スプレーが深くなる）
        const int n = (int)rnd(rng, 60, 150);
        cases += generic_test<TreeSum, CfgSum>(rng, n, 600);
        cases += generic_test<TreeMin, CfgMin>(rng, n, 600);
        cases += addsum_test(rng, n, 600);
    }
    // 1 本のパス（長い鎖）
    {
        const int n = TEST_SCALE == 1 ? 300 : 3000;
        EulerTourTreeAddSum t(n);
        for (int i = 0; i + 1 < n; ++i) t.link(i, i + 1);
        t.subtree_add(n / 2, n / 2 - 1, 5);  // 後ろ半分に 5
        ETT_CHECK(t.component_sum(0) == 5LL * (n - n / 2));
        ETT_CHECK(t.subtree_sum(n / 2 - 1, n / 2) == 0);
        ETT_CHECK(t.subtree_size(n / 2, n / 2 - 1) == n - n / 2);
        t.cut(n / 2 - 1, n / 2);
        ETT_CHECK(!t.connected(0, n - 1) && t.component_sum(n - 1) == 5LL * (n - n / 2));
        cases += 4;
    }
    std::cout << "[ds_euler_tour_tree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_euler_tour_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 3000 : 200000;
    for (int shape = 0; shape < 2; ++shape) {  // 0: ランダムな木  1: 1 本の長いパス
        std::vector<std::pair<int, int>> es;
        for (int i = 1; i < N; ++i) es.push_back({shape == 0 ? (int)rnd(rng, 0, i - 1) : i - 1, i});
        EulerTourTreeAddSum t(N);
        const auto t0 = std::chrono::steady_clock::now();
        for (const auto& e : es) t.link(e.first, e.second);
        const long long t_link = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        ll chk = 0;
        for (int i = 0; i < N; ++i) {
            const auto& e = es[rnd(rng, 0, N - 2)];
            t.cut(e.first, e.second), t.link(e.first, e.second);
            t.subtree_add(e.second, e.first, rnd(rng, -9, 9));
            chk += t.subtree_sum(e.first, e.second) % 1000;
        }
        std::cout << "[ds_euler_tour_tree] benchmark: " << (shape == 0 ? "ランダム木" : "パス") << " N = " << N << "  link を N−1 回 " << t_link
                  << " ms、そのあと cut+link・subtree_add・subtree_sum を " << N << " 回ずつ " << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
    }
}

}  // namespace ett_test


// =============================================================================
//  使い方デモ
// =============================================================================
namespace ett_demo {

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
#define SHOW(expr, comment) ett_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    ett_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("Euler Tour Tree（ds_euler_tour_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  EulerTourTree<S, op, e, F, mapping, composition, id>:\n"
              << "     link / cut / connected / has_edge / reroot / get / set / prod_subtree / apply_subtree / subtree_size\n"
              << "     prod_component / apply_component / component_size / size\n"
              << "  EulerTourTreeAddSum（加算と和の出来合い）:\n"
              << "     link / cut / connected / has_edge / reroot / get / set / add / subtree_sum / subtree_add / subtree_size\n"
              << "     component_sum / component_add / component_size / size\n";

    // 木: 0–1, 1–2, 1–3, 3–4 、別の木: 5–6。値 = {1, 2, 3, 4, 5, 6, 7}
    api("【1】 EulerTourTreeAddSum t(a) / t.link(u, v) / t.cut(u, v) / t.connected(u, v) / t.has_edge(u, v)", "— / void / void / bool / bool",
        "値 a[i] で作る / 辺を足す（別の木であること）/ 辺を消す / 同じ木か / 辺があるか", "O(log N)（ならし）/ has_edge は O(1)");
    RUN(EulerTourTreeAddSum t(std::vector<long long>{1, 2, 3, 4, 5, 6, 7}));
    RUN(t.link(0, 1); t.link(1, 2); t.link(1, 3); t.link(3, 4); t.link(5, 6));
    SHOW(t.connected(0, 4), "0 と 4 は同じ木");
    SHOW(t.connected(0, 5), "別の木");
    SHOW(t.has_edge(1, 3), "辺 1–3 がある");
    SHOW(t.has_edge(0, 3), "辺はない");

    api("【2】 t.subtree_sum(v, p) / t.subtree_size(v, p)", "long long / int",
        "辺 v–p を切ったときの v 側の成分の和 / 頂点の数（根を決める必要はない。辺の向きだけ指定する）", "O(log N)");
    SHOW(t.subtree_sum(3, 1), "辺 1–3 の 3 側 = 頂点 3, 4 の値 4 + 5");
    SHOW(t.subtree_sum(1, 3), "辺 1–3 の 1 側 = 頂点 0, 1, 2 の値 1 + 2 + 3");
    SHOW(t.subtree_size(1, 3), "3 頂点");
    SHOW(t.subtree_sum(0, 1), "辺 0–1 の 0 側 = 頂点 0 だけ");

    api("【3】 t.subtree_add(v, p, x)", "void", "辺 v–p を切ったときの v 側の成分の頂点すべてに x を足す", "O(log N)");
    RUN(t.subtree_add(3, 1, 10));
    SHOW(t.subtree_sum(3, 1), "3, 4 に +10 で 14 + 15");
    SHOW(t.subtree_sum(1, 3), "反対側は変わらない");
    SHOW(t.get(4), "5 + 10");

    api("【4】 t.component_sum(v) / t.component_add(v, x) / t.component_size(v)", "long long / void / int",
        "v のいる木全体の和 / 全部に x を足す / 頂点の数", "O(log N)");
    SHOW(t.component_sum(0), "1+2+3 + 14+15 = 35");
    SHOW(t.component_size(0), "5 頂点");
    RUN(t.component_add(5, 100));
    SHOW(t.component_sum(6), "別の木 {5, 6}: 6+7 + 100×2");

    api("【5】 t.set(v, x) / t.add(v, x) / t.get(v)", "void / void / long long", "頂点の値を x に / x を足す / 頂点の値", "O(log N)");
    RUN(t.set(0, 50); t.add(0, 1));
    SHOW(t.get(0), "51");
    SHOW(t.subtree_sum(1, 3), "51 + 2 + 3");

    api("【6】 t.reroot(v) / t.cut(u, v)", "void / void", "根の付け替え（集計の結果は変わらない）/ 辺を消す", "O(log N)");
    RUN(t.reroot(4));
    SHOW(t.subtree_sum(1, 3), "reroot しても同じ");
    RUN(t.cut(1, 3));
    SHOW(t.connected(0, 4), "辺 1–3 を消したので別の木");
    SHOW(t.component_sum(4), "{3, 4} の成分 = 14 + 15");
    RUN(t.link(4, 5));
    SHOW(t.component_size(0), "{3, 4} と {5, 6} がつながって 4 頂点");
    SHOW(t.size(), "頂点数");

    api("【7】 EulerTourTree<S, op, e, F, mapping, composition, id> t(a)", "—", "任意の可換モノイド S と作用 F（ACL の lazy_segtree と同じ形）。例: 最大値 + 加算", "O(log N)");
    {
        using T = EulerTourTree<long long, ett_test::x_op, ett_test::x_e, long long, ett_test::x_map, ett_test::x_comp, ett_test::x_id>;
        T m(std::vector<long long>{3, 1, 4, 1, 5});
        m.link(0, 1), m.link(1, 2), m.link(2, 3), m.link(3, 4);
        note("T m({3, 1, 4, 1, 5}); パス 0–1–2–3–4 を link");
        SHOW(m.prod_subtree(2, 1), "辺 2–1 を切った 2 側 = {4, 1, 5} の最大");
        m.apply_subtree(2, 1, 10);
        SHOW(m.prod_subtree(2, 1), "+10 して最大 15");
        SHOW(m.prod_component(0), "全体の最大");
        SHOW(m.component_size(0), "5");
        SHOW(m.subtree_size(0, 1), "1");
        m.apply_component(0, -3);
        SHOW(m.get(2), "14 − 3 = 11");
        SHOW(m.get(0), "3 − 3 = 0");
        m.set(0, 100);
        SHOW(m.get(0), "100");
        m.cut(0, 1);
        SHOW(m.has_edge(0, 1), "切ったので false");
        m.reroot(2);
        SHOW(m.connected(1, 4), "同じ木");
        SHOW(m.size(), "5");
    }
}

}  // namespace ett_demo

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
    ett_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    ett_test::benchmark();    // 速度計測
    ett_demo::demo();         // 使い方デモ
    return 0;
}
