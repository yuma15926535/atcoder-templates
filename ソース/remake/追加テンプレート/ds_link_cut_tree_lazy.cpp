// =============================================================================
//  Link-Cut Tree（遅延作用つき）（辺の追加・削除がある森で、パスの集約・パスへの作用・部分木の和・LCA・連結判定を O(log N)（ならし））   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定。非再帰
//
//  森を「よく使うパス」ごとにスプレー木で持つ。根を好きな頂点に変えられる（evert）ので、辺 u–v をつなぐ・切る、u–v のパスの頂点の値を
//  まとめる・まとめて作用させる、同じ木か、LCA は何か、などを O(log N)（ならし）で答える。型が 2 つ入っている
//    LinkCutTreeLazy     … 値はモノイド S、パスへの作用は ACL の lazy_segtree と同じ形（S, op, e, F, mapping, composition, id）で渡す
//    LinkCutTreeSubtree  … 値は可換群 T（long long など。+ と − が使える型）。パスへの加算・パスの和・部分木の和（仮想的な部分木の和を持つ）
//    例: 「辺の追加・削除と、パス上の和・最大・最小、パスへの加算・代入」、「木の辺の付け替えと部分木の重みの和」、動的な最小全域木
//
//  機能一覧（頂点は 0〜N−1。値は頂点に持つ。辺に持たせたいときは辺を頂点にする）                         計算量（ならし）
//   [LinkCutTreeLazy<S, op, e, F, mapping, composition, id, Commutative = false>]   S・F は既定コンストラクタが使える型
//    LinkCutTreeLazy t(n) / t(a)         全部 e() / 頂点 i の値が a[i]。辺なしの森                           O(N)
//    t.link(u, v) / t.cut(u, v)          辺 u–v を足す（別の木であること）/ 消す（その辺があること）            O(log N)
//    t.connected(u, v) / t.has_edge(u, v) 同じ木か / 辺 u–v があるか                                          O(log N)
//    t.prod(u, v)                        パス u → v の頂点の値を、u から v の順に op でまとめた値（同じ木であること）  O(log N)
//    t.apply(u, v, f)                    パス u–v の頂点すべてに作用 f（同じ木であること）                       O(log N)
//    t.set(v, x) / t.get(v)              頂点 v の値を x に / 頂点 v の値                                       O(log N)
//    t.evert(v) / t.root(v)              v を木の根にする / v の木の今の根                                      O(log N)
//    t.parent(v)                         今の根から見た v の親（v が根なら −1）                                 O(log N)
//    t.lca(u, v, r)                      根を r にしたときの u と v の LCA（u, v, r が同じ木でなければ −1）        O(log N)
//    t.path_length(u, v)                 パス u–v の辺の数（別の木なら −1）                                     O(log N)
//    t.size()                            頂点数                                                              O(1)
//      mapping(f, x) = 作用 f を値 x にかけたもの、composition(f, g) = g のあとに f（ACL と同じ）、id は使わない（並びを ACL とそろえてある）
//      S に区間の長さを入れる（和に足し算をするなら S = {和, 個数}）のも ACL と同じ。Commutative = true なら op が可換のとき逆向きの集計を省いて速くなる
//   [LinkCutTreeSubtree<T = long long>]   値は T（足し算・引き算・T(int) への変換ができる）
//    LinkCutTreeSubtree t(n) / t(a)      全部 0 / 頂点 i の値が a[i]                                          O(N)
//    t.link / t.cut / t.connected / t.has_edge / t.evert / t.root / t.parent / t.lca / t.path_length / t.size   （上と同じ）
//    t.get(v) / t.set(v, x) / t.add(v, x)     頂点 v の値 / x に / x を足す                                    O(log N)
//    t.path_sum(u, v) / t.path_add(u, v, x)   パス u–v の頂点の値の和 / すべてに x を足す（同じ木であること）      O(log N)
//    t.subtree_sum(v, p)                 p を根にしたときの v の部分木の和（p が v の隣なら辺 v–p を切ったときの v 側の成分）  O(log N)
//    t.subtree_sum(v)                    今の根（root(v)）から見た v の部分木の和                              O(log N)
//    t.tree_sum(v)                       v のいる木全体の和                                                   O(log N)
//
//  注意: link でつなぐと閉路ができる場合・cut で無い辺を指定した場合・prod / apply / path_sum / path_add / subtree_sum(v, p) で別の木を指定した場合は止める
//        prod は常に u から v の向きに op をかける（非可換でもよい）。evert は内部で頻繁に使うので、根は操作のたびに変わりうる（root(v) で確認する）
//        LinkCutTreeSubtree では「パスへの作用」は加算だけ、LinkCutTreeLazy では部分木の和は持たない。両方ほしいときは Subtree 側（加算と和）を使う
//  速さの目安: N = 2×10^5 で link を N−1 回 約 0.15 秒、そのあと cut+link・apply（path_add）・prod（subtree_sum）を 2×10^5 回ずつ ランダム木で 約 0.6〜1.0 秒、1 本のパスで 約 1.2〜1.9 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい（片方の型だけ使うなら、もう片方は消してもよい）
//    lctl_test::random_test()  … 森を隣接リストで持ち、パスを幅優先探索で探す愚直解との突き合わせ
//    lctl_test::benchmark()    … 速度計測
//    lctl_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace lctl_internal {
[[noreturn]] inline void fail(const char* func, const char* msg) {
    std::cerr << func << ": " << msg << "\n";
    std::abort();
}
}  // namespace lctl_internal

// ---------------------------------------------------------------------------
//  モノイドの値 + パスへの遅延作用
// ---------------------------------------------------------------------------
template <class S, S (*op)(S, S), S (*e)(), class F, S (*mapping)(F, S), F (*composition)(F, F), F (*id)(), bool Commutative = false>
struct LinkCutTreeLazy {
    LinkCutTreeLazy() : LinkCutTreeLazy(0) {}
    explicit LinkCutTreeLazy(int n) : LinkCutTreeLazy(std::vector<S>(n, e())) {}
    explicit LinkCutTreeLazy(const std::vector<S>& a) : n_((int)a.size()), nd_(a.size() + 1) {
        nd_[0].val = nd_[0].sum = nd_[0].rsum = e();
        nd_[0].sz = 0;
        for (int i = 0; i < n_; ++i) nd_[i + 1].val = nd_[i + 1].sum = nd_[i + 1].rsum = a[i];
        stk_.reserve(64);
    }
    int size() const { return n_; }
    void link(int u, int v) {
        chk(u, "link"), chk(v, "link");
        ++u, ++v;
        evert_(u);
        if (root_(v) == u) lctl_internal::fail("LinkCutTreeLazy::link", "u と v はもう同じ木（閉路ができる）");
        nd_[u].p = v;
    }
    void cut(int u, int v) {
        chk(u, "cut"), chk(v, "cut");
        if (!adjacent_(u + 1, v + 1)) lctl_internal::fail("LinkCutTreeLazy::cut", "辺 u–v が無い");
        const int a = u + 1, b = v + 1;  // adjacent_ のあと b がスプレーの根で、a がその左の子
        nd_[b].ch[0] = 0, nd_[a].p = 0;
        update(b);
    }
    bool has_edge(int u, int v) {
        chk(u, "has_edge"), chk(v, "has_edge");
        return adjacent_(u + 1, v + 1);
    }
    bool connected(int u, int v) {
        chk(u, "connected"), chk(v, "connected");
        return u == v || root_(u + 1) == root_(v + 1);
    }
    S prod(int u, int v) {
        chk(u, "prod"), chk(v, "prod");
        ++u, ++v;
        make_path_(u, v, "LinkCutTreeLazy::prod");
        return nd_[v].sum;
    }
    void apply(int u, int v, F f) {
        chk(u, "apply"), chk(v, "apply");
        ++u, ++v;
        make_path_(u, v, "LinkCutTreeLazy::apply");
        apply_node(v, f);
    }
    int path_length(int u, int v) {
        chk(u, "path_length"), chk(v, "path_length");
        ++u, ++v;
        evert_(u);
        access(v);
        if (u != v && nd_[u].p == 0) return -1;
        return nd_[v].sz - 1;
    }
    void set(int v, const S& x) {
        chk(v, "set");
        ++v;
        splay(v);
        nd_[v].val = x;
        update(v);
    }
    S get(int v) {
        chk(v, "get");
        ++v;
        splay(v);
        return nd_[v].val;
    }
    void evert(int v) {
        chk(v, "evert");
        evert_(v + 1);
    }
    int root(int v) {
        chk(v, "root");
        return root_(v + 1) - 1;
    }
    int parent(int v) {
        chk(v, "parent");
        ++v;
        access(v);
        int x = nd_[v].ch[0];
        if (!x) return -1;
        while (true) {
            push(x);
            if (!nd_[x].ch[1]) break;
            x = nd_[x].ch[1];
        }
        splay(x);
        return x - 1;
    }
    int lca(int u, int v, int r) {
        chk(u, "lca"), chk(v, "lca"), chk(r, "lca");
        ++u, ++v, ++r;
        evert_(r);
        access(u);
        if (u != r && nd_[r].p == 0) return -1;  // u が r と別の木（同じ木なら r は u のスプレーの中で根ではない）
        const int l = access(v);
        splay(r);
        if (v != r && nd_[v].p == 0) return -1;
        return l - 1;
    }

   private:
    struct Node {
        int ch[2] = {0, 0}, p = 0, sz = 1;
        bool rev = false, has = false;
        S val{}, sum{}, rsum{};  // sum = 左 → 右の順、rsum = 右 → 左の順（Commutative のときは使わない）
        F lz{};
    };
    int n_;
    std::vector<Node> nd_;  // 0 番は「なし」を表す番兵（sum = e()、sz = 0。中身は変えない）
    std::vector<int> stk_;
    void chk(int v, const char* f) const {
        if (v < 0 || v >= n_) lctl_internal::fail(f, "頂点番号が範囲外");
    }
    bool is_root(int x) const {
        const int p = nd_[x].p;
        return p == 0 || (nd_[p].ch[0] != x && nd_[p].ch[1] != x);
    }
    void toggle(int x) {
        if (!x) return;
        std::swap(nd_[x].ch[0], nd_[x].ch[1]);
        if constexpr (!Commutative) std::swap(nd_[x].sum, nd_[x].rsum);
        nd_[x].rev = !nd_[x].rev;
    }
    void apply_node(int x, const F& f) {
        if (!x) return;
        Node& t = nd_[x];
        t.val = mapping(f, t.val);
        t.sum = mapping(f, t.sum);
        if constexpr (!Commutative) t.rsum = mapping(f, t.rsum);
        t.lz = t.has ? composition(f, t.lz) : f;
        t.has = true;
    }
    void push(int x) {
        Node& t = nd_[x];
        if (t.rev) toggle(t.ch[0]), toggle(t.ch[1]), t.rev = false;
        if (t.has) apply_node(t.ch[0], t.lz), apply_node(t.ch[1], t.lz), t.has = false;
    }
    void update(int x) {
        Node& t = nd_[x];
        const Node& l = nd_[t.ch[0]];
        const Node& r = nd_[t.ch[1]];
        t.sz = l.sz + r.sz + 1;
        t.sum = op(op(l.sum, t.val), r.sum);
        if constexpr (!Commutative) t.rsum = op(op(r.rsum, t.val), l.rsum);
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
    int access(int x) {  // 根から x までを 1 本のパスにして x をスプレーの根にする。最後にくっつけた頂点（LCA に使う）を返す
        int last = 0;
        for (int y = x; y; y = nd_[y].p) {
            splay(y);
            nd_[y].ch[1] = last;
            update(y);
            last = y;
        }
        splay(x);
        return last;
    }
    void evert_(int x) {
        access(x);
        toggle(x);
    }
    int root_(int x) {
        access(x);
        while (true) {
            push(x);
            if (!nd_[x].ch[0]) break;
            x = nd_[x].ch[0];
        }
        splay(x);
        return x;
    }
    void make_path_(int u, int v, const char* f) {  // u を根にして v までのパスをスプレーの根 v にまとめる
        evert_(u);
        access(v);
        if (u != v && nd_[u].p == 0) lctl_internal::fail(f, "u と v が別の木");
    }
    bool adjacent_(int u, int v) {  // 辺 u–v があるか。あれば v がスプレーの根、u がその左の子になっている
        evert_(u);
        access(v);
        return nd_[v].ch[0] == u && nd_[u].ch[1] == 0;
    }
};

// ---------------------------------------------------------------------------
//  可換群の値 + 部分木の和 + パスへの加算
// ---------------------------------------------------------------------------
template <class T = long long>
struct LinkCutTreeSubtree {
    LinkCutTreeSubtree() : LinkCutTreeSubtree(0) {}
    explicit LinkCutTreeSubtree(int n) : LinkCutTreeSubtree(std::vector<T>(n, T())) {}
    explicit LinkCutTreeSubtree(const std::vector<T>& a) : n_((int)a.size()), nd_(a.size() + 1) {
        nd_[0].cnt = 0;
        for (int i = 0; i < n_; ++i) nd_[i + 1].val = nd_[i + 1].psum = nd_[i + 1].all = a[i];
        stk_.reserve(64);
    }
    int size() const { return n_; }
    void link(int u, int v) {
        chk(u, "link"), chk(v, "link");
        ++u, ++v;
        evert_(u);
        if (root_(v) == u) lctl_internal::fail("LinkCutTreeSubtree::link", "u と v はもう同じ木（閉路ができる）");
        access(v);
        nd_[u].p = v;
        nd_[v].virt += nd_[u].all;
        update(v);
    }
    void cut(int u, int v) {
        chk(u, "cut"), chk(v, "cut");
        ++u, ++v;
        if (!adjacent_(u, v)) lctl_internal::fail("LinkCutTreeSubtree::cut", "辺 u–v が無い");
        nd_[v].ch[0] = 0, nd_[u].p = 0;
        update(v);
    }
    bool has_edge(int u, int v) {
        chk(u, "has_edge"), chk(v, "has_edge");
        return adjacent_(u + 1, v + 1);
    }
    bool connected(int u, int v) {
        chk(u, "connected"), chk(v, "connected");
        return u == v || root_(u + 1) == root_(v + 1);
    }
    T get(int v) {
        chk(v, "get");
        ++v;
        splay(v);
        return nd_[v].val;
    }
    void set(int v, const T& x) {
        chk(v, "set");
        ++v;
        access(v);
        nd_[v].val = x;
        update(v);
    }
    void add(int v, const T& x) {
        chk(v, "add");
        ++v;
        access(v);
        nd_[v].val += x;
        update(v);
    }
    T path_sum(int u, int v) {
        chk(u, "path_sum"), chk(v, "path_sum");
        ++u, ++v;
        make_path_(u, v, "LinkCutTreeSubtree::path_sum");
        return nd_[v].psum;
    }
    void path_add(int u, int v, const T& x) {
        chk(u, "path_add"), chk(v, "path_add");
        ++u, ++v;
        make_path_(u, v, "LinkCutTreeSubtree::path_add");
        apply_add(v, x);
    }
    T subtree_sum(int v, int p) {
        chk(v, "subtree_sum"), chk(p, "subtree_sum");
        ++v, ++p;
        evert_(p);
        access(v);
        if (v != p && nd_[p].p == 0) lctl_internal::fail("LinkCutTreeSubtree::subtree_sum", "v と p が別の木");
        return nd_[v].val + nd_[v].virt;
    }
    T subtree_sum(int v) {
        chk(v, "subtree_sum");
        ++v;
        access(v);
        return nd_[v].val + nd_[v].virt;
    }
    T tree_sum(int v) {
        chk(v, "tree_sum");
        ++v;
        access(v);
        return nd_[v].all;
    }
    int path_length(int u, int v) {
        chk(u, "path_length"), chk(v, "path_length");
        ++u, ++v;
        evert_(u);
        access(v);
        if (u != v && nd_[u].p == 0) return -1;
        return nd_[v].cnt - 1;
    }
    void evert(int v) {
        chk(v, "evert");
        evert_(v + 1);
    }
    int root(int v) {
        chk(v, "root");
        return root_(v + 1) - 1;
    }
    int parent(int v) {
        chk(v, "parent");
        ++v;
        access(v);
        int x = nd_[v].ch[0];
        if (!x) return -1;
        while (true) {
            push(x);
            if (!nd_[x].ch[1]) break;
            x = nd_[x].ch[1];
        }
        splay(x);
        return x - 1;
    }
    int lca(int u, int v, int r) {
        chk(u, "lca"), chk(v, "lca"), chk(r, "lca");
        ++u, ++v, ++r;
        evert_(r);
        access(u);
        if (u != r && nd_[r].p == 0) return -1;
        const int l = access(v);
        splay(r);
        if (v != r && nd_[v].p == 0) return -1;
        return l - 1;
    }

   private:
    struct Node {
        int ch[2] = {0, 0}, p = 0, cnt = 1;  // cnt = スプレーの部分木にある頂点の数（仮想的な子は含まない）
        bool rev = false, has = false;
        T val{}, psum{}, virt{}, all{}, ad{};  // psum = スプレーの部分木の和、virt = 仮想的な子の部分木の和、all = それ全部 + 仮想的な子、ad = 遅延する加算
    };
    int n_;
    std::vector<Node> nd_;
    std::vector<int> stk_;
    void chk(int v, const char* f) const {
        if (v < 0 || v >= n_) lctl_internal::fail(f, "頂点番号が範囲外");
    }
    bool is_root(int x) const {
        const int p = nd_[x].p;
        return p == 0 || (nd_[p].ch[0] != x && nd_[p].ch[1] != x);
    }
    void toggle(int x) {
        if (!x) return;
        std::swap(nd_[x].ch[0], nd_[x].ch[1]);
        nd_[x].rev = !nd_[x].rev;
    }
    void apply_add(int x, const T& a) {
        if (!x) return;
        Node& t = nd_[x];
        const T d = T(t.cnt) * a;
        t.val += a, t.psum += d, t.all += d;
        if (t.has) t.ad += a;
        else t.ad = a;
        t.has = true;
    }
    void push(int x) {
        Node& t = nd_[x];
        if (t.rev) toggle(t.ch[0]), toggle(t.ch[1]), t.rev = false;
        if (t.has) apply_add(t.ch[0], t.ad), apply_add(t.ch[1], t.ad), t.has = false;
    }
    void update(int x) {
        Node& t = nd_[x];
        const Node& l = nd_[t.ch[0]];
        const Node& r = nd_[t.ch[1]];
        t.cnt = l.cnt + r.cnt + 1;
        t.psum = l.psum + t.val + r.psum;
        t.all = l.all + r.all + t.val + t.virt;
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
    int access(int x) {
        int last = 0;
        for (int y = x; y; y = nd_[y].p) {
            splay(y);
            const int r = nd_[y].ch[1];
            if (r) nd_[y].virt += nd_[r].all;  // 今までの下のパスは仮想的な子になる
            if (last) nd_[y].virt -= nd_[last].all;
            nd_[y].ch[1] = last;
            update(y);
            last = y;
        }
        splay(x);
        return last;
    }
    void evert_(int x) {
        access(x);
        toggle(x);
    }
    int root_(int x) {
        access(x);
        while (true) {
            push(x);
            if (!nd_[x].ch[0]) break;
            x = nd_[x].ch[0];
        }
        splay(x);
        return x;
    }
    void make_path_(int u, int v, const char* f) {
        evert_(u);
        access(v);
        if (u != v && nd_[u].p == 0) lctl_internal::fail(f, "u と v が別の木");
    }
    bool adjacent_(int u, int v) {
        evert_(u);
        access(v);
        return nd_[v].ch[0] == u && nd_[u].ch[1] == 0;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  使い方の例（LinkCutTreeLazy に渡す S・F とその演算。ACL の lazy_segtree と同じ形。コピーして使う）
// =============================================================================
namespace lctl_example {

// 値 = (和, 個数)、作用 = 全部に加算。パスへの加算・パスの和
struct S {
    long long sum, len;
    bool operator==(const S& o) const { return sum == o.sum && len == o.len; }
};
inline S op(S a, S b) { return {a.sum + b.sum, a.len + b.len}; }
inline S e() { return {0, 0}; }
inline S mapping(long long f, S x) { return {x.sum + f * x.len, x.len}; }
inline long long composition(long long f, long long g) { return f + g; }
inline long long id() { return 0; }
using Tree = LinkCutTreeLazy<S, op, e, long long, mapping, composition, id, true>;  // op が可換なので最後に true

}  // namespace lctl_example

// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace lctl_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define LCTL_CHECK(...)                                                                                 \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[ds_link_cut_tree_lazy] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

// ---- 愚直解: 森を隣接リストで持ち、幅優先探索で調べる ----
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
    // r から幅優先。par[x] = −2 なら到達できない
    void bfs(int r, std::vector<int>& order, std::vector<int>& par) const {
        par.assign(n, -2), order.assign(1, r);
        par[r] = -1;
        for (size_t i = 0; i < order.size(); ++i)
            for (int c : adj[order[i]])
                if (par[c] == -2) par[c] = order[i], order.push_back(c);
    }
    bool connected(int u, int v) const {
        std::vector<int> o, p;
        bfs(u, o, p);
        return p[v] != -2;
    }
    std::vector<int> path(int u, int v) const {  // u → v の頂点列。別の木なら空
        std::vector<int> o, p, res;
        bfs(u, o, p);
        if (p[v] == -2) return res;
        for (int x = v; x != -1; x = p[x]) res.push_back(x);
        std::reverse(res.begin(), res.end());
        return res;
    }
    int lca(int u, int v, int r) const {  // 根 r での LCA。どれかが別の木なら −1
        std::vector<int> o, p;
        bfs(r, o, p);
        if (p[u] == -2 || p[v] == -2) return -1;
        std::vector<int> dep(n, 0);
        for (size_t i = 1; i < o.size(); ++i) dep[o[i]] = dep[p[o[i]]] + 1;
        while (u != v) {
            if (dep[u] < dep[v]) std::swap(u, v);
            u = p[u];
        }
        return u;
    }
    std::vector<std::pair<int, int>> edges() const {
        std::vector<std::pair<int, int>> res;
        for (int u = 0; u < n; ++u)
            for (int v : adj[u])
                if (u < v) res.push_back({u, v});
        return res;
    }
};

// ---- LinkCutTreeLazy のテスト用設定 ----
struct CfgSum {  // (和, 個数) と加算
    using S = lctl_example::S;
    using F = ll;
    static S leaf(ll x) { return {x, 1}; }
    static S op(S a, S b) { return lctl_example::op(a, b); }
    static S e() { return lctl_example::e(); }
    static S map(F f, S x) { return lctl_example::mapping(f, x); }
    static S rand_leaf(std::mt19937_64& g) { return leaf(rnd(g, -50, 50)); }
    static F rand_f(std::mt19937_64& g) { return rnd(g, -50, 50); }
};
// 非可換: 列の多項式ハッシュ（h, B^len, Σ B^i）と、全部に c を足す作用。向きを間違えると結果が変わる
const ll HM = 1000000007LL, HB = 131;
using HS = std::array<ll, 3>;
static HS h_op(HS a, HS b) { return {(a[0] + a[1] * b[0]) % HM, a[1] * b[1] % HM, (a[2] + a[1] * b[2]) % HM}; }
static HS h_e() { return {0, 1, 0}; }
static HS h_map(ll c, HS x) { return {(x[0] + c * x[2]) % HM, x[1], x[2]}; }
static ll h_comp(ll f, ll g) { return (f + g) % HM; }
static ll h_id() { return 0; }
struct CfgHash {
    using S = HS;
    using F = ll;
    static S leaf(ll x) { return {(x % HM + HM) % HM, HB, 1}; }
    static S op(S a, S b) { return h_op(a, b); }
    static S e() { return h_e(); }
    static S map(F f, S x) { return h_map(f, x); }
    static S rand_leaf(std::mt19937_64& g) { return leaf(rnd(g, 0, HM - 1)); }
    static F rand_f(std::mt19937_64& g) { return rnd(g, 0, HM - 1); }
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
    static S rand_leaf(std::mt19937_64& g) { return rnd(g, -50, 50); }
    static F rand_f(std::mt19937_64& g) { return rnd(g, -50, 50); }
};

template <class Tree, class Cfg>
static long long lazy_test(std::mt19937_64& rng, int n, int ops) {
    using S = typename Cfg::S;
    long long cases = 0;
    Forest fo(n);
    std::vector<S> val(n);
    for (auto& x : val) x = Cfg::rand_leaf(rng);
    Tree t(val);
    LCTL_CHECK(t.size() == n);
    auto fold = [&](const std::vector<int>& p) {
        S s = Cfg::e();
        for (int x : p) s = Cfg::op(s, val[x]);
        return s;
    };
    for (int it = 0; it < ops; ++it) {
        const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1), r = (int)rnd(rng, 0, n - 1);
        switch (rnd(rng, 0, 11)) {
            case 0:
            case 1:  // link
                if (u != v && !fo.connected(u, v)) fo.link(u, v), t.link(u, v);
                break;
            case 2: {  // cut
                const auto es = fo.edges();
                if (!es.empty()) {
                    auto e = es[rnd(rng, 0, (ll)es.size() - 1)];
                    if (rnd(rng, 0, 1)) std::swap(e.first, e.second);
                    fo.cut(e.first, e.second), t.cut(e.first, e.second);
                }
                break;
            }
            case 3:
                LCTL_CHECK(t.connected(u, v) == (u == v || fo.connected(u, v)));
                LCTL_CHECK(t.has_edge(u, v) == fo.has_edge(u, v));
                break;
            case 4:
            case 5: {  // prod（u → v の順）
                const auto p = fo.path(u, v);
                if (!p.empty()) LCTL_CHECK(t.prod(u, v) == fold(p));
                LCTL_CHECK(t.path_length(u, v) == (int)p.size() - 1);
                break;
            }
            case 6:
            case 7: {  // apply
                const auto p = fo.path(u, v);
                if (!p.empty()) {
                    const auto f = Cfg::rand_f(rng);
                    t.apply(u, v, f);
                    for (int x : p) val[x] = Cfg::map(f, val[x]);
                }
                break;
            }
            case 8: {  // set / get
                const S x = Cfg::rand_leaf(rng);
                t.set(u, x), val[u] = x;
                LCTL_CHECK(t.get(v) == val[v]);
                break;
            }
            case 9: {  // evert / root
                t.evert(u);
                LCTL_CHECK(t.root(u) == u);
                LCTL_CHECK(t.parent(u) == -1);
                LCTL_CHECK(t.root(v) == (fo.connected(u, v) ? u : t.root(v)));
                break;
            }
            case 10:
                LCTL_CHECK(t.lca(u, v, r) == fo.lca(u, v, r));
                break;
            default: {  // parent（今の根から見て）
                const int rt = t.root(u);
                std::vector<int> o, p;
                fo.bfs(rt, o, p);
                LCTL_CHECK(t.parent(u) == p[u]);
                break;
            }
        }
        ++cases;
    }
    for (int v = 0; v < n; ++v) {
        LCTL_CHECK(t.get(v) == val[v]);
        ++cases;
    }
    return cases;
}

// ---- LinkCutTreeSubtree のテスト ----
template <class T>
static long long subtree_test(std::mt19937_64& rng, int n, int ops) {
    long long cases = 0;
    Forest fo(n);
    std::vector<T> val(n);
    for (auto& x : val) x = (T)rnd(rng, -50, 50);
    LinkCutTreeSubtree<T> t(val);
    LCTL_CHECK(t.size() == n);
    // 根 r から見た v の部分木の和
    auto sub = [&](int v, int r) {
        std::vector<int> o, p;
        fo.bfs(r, o, p);
        std::vector<T> s(val);
        for (int i = (int)o.size() - 1; i > 0; --i) s[p[o[i]]] += s[o[i]];
        return s[v];
    };
    for (int it = 0; it < ops; ++it) {
        const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1), r = (int)rnd(rng, 0, n - 1);
        switch (rnd(rng, 0, 13)) {
            case 0:
            case 1:
                if (u != v && !fo.connected(u, v)) fo.link(u, v), t.link(u, v);
                break;
            case 2: {
                const auto es = fo.edges();
                if (!es.empty()) {
                    auto e = es[rnd(rng, 0, (ll)es.size() - 1)];
                    if (rnd(rng, 0, 1)) std::swap(e.first, e.second);
                    fo.cut(e.first, e.second), t.cut(e.first, e.second);
                }
                break;
            }
            case 3:
                LCTL_CHECK(t.connected(u, v) == (u == v || fo.connected(u, v)));
                LCTL_CHECK(t.has_edge(u, v) == fo.has_edge(u, v));
                break;
            case 4: {
                const auto p = fo.path(u, v);
                if (!p.empty()) {
                    T s = T();
                    for (int x : p) s += val[x];
                    LCTL_CHECK(t.path_sum(u, v) == s);
                }
                LCTL_CHECK(t.path_length(u, v) == (int)p.size() - 1);
                break;
            }
            case 5:
            case 6: {
                const auto p = fo.path(u, v);
                if (!p.empty()) {
                    const T x = (T)rnd(rng, -50, 50);
                    t.path_add(u, v, x);
                    for (int y : p) val[y] += x;
                }
                break;
            }
            case 7: {
                const T x = (T)rnd(rng, -50, 50);
                if (rnd(rng, 0, 1)) t.set(u, x), val[u] = x;
                else t.add(u, x), val[u] += x;
                LCTL_CHECK(t.get(v) == val[v]);
                break;
            }
            case 8:
                t.evert(u);
                LCTL_CHECK(t.root(u) == u && t.parent(u) == -1);
                break;
            case 9:
                if (fo.connected(u, r)) LCTL_CHECK(t.subtree_sum(u, r) == sub(u, r));
                break;
            case 10: {
                const int rt = t.root(u);
                LCTL_CHECK(t.subtree_sum(u) == sub(u, rt));
                std::vector<int> o, p;
                fo.bfs(rt, o, p);
                LCTL_CHECK(t.parent(u) == p[u]);
                break;
            }
            case 11: {
                std::vector<int> o, p;
                fo.bfs(u, o, p);
                T s = T();
                for (int x : o) s += val[x];
                LCTL_CHECK(t.tree_sum(u) == s);
                break;
            }
            case 12:
                LCTL_CHECK(t.lca(u, v, r) == fo.lca(u, v, r));
                break;
            default:  // 辺で隣り合う頂点の部分木（辺 v–p を切ったときの v 側）
                if (!fo.adj[u].empty()) {
                    const int p = fo.adj[u][rnd(rng, 0, (ll)fo.adj[u].size() - 1)];
                    LCTL_CHECK(t.subtree_sum(u, p) == sub(u, p));
                }
                break;
        }
        ++cases;
    }
    for (int v = 0; v < n; ++v) {
        LCTL_CHECK(t.get(v) == val[v]);
        ++cases;
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    using TreeSum = lctl_example::Tree;
    using TreeSumNC = LinkCutTreeLazy<lctl_example::S, lctl_example::op, lctl_example::e, ll, lctl_example::mapping, lctl_example::composition,
                                      lctl_example::id, false>;
    using TreeHash = LinkCutTreeLazy<HS, h_op, h_e, ll, h_map, h_comp, h_id>;
    using TreeMin = LinkCutTreeLazy<ll, m_op, m_e, ll, m_map, m_comp, m_id, true>;
    for (int it = 0; it < 120 * TEST_SCALE; ++it) {
        const int n = it < 3 ? it + 1 : (int)rnd(rng, 1, 12);
        cases += lazy_test<TreeSum, CfgSum>(rng, n, 80);
        cases += lazy_test<TreeSumNC, CfgSum>(rng, n, 80);
        cases += lazy_test<TreeHash, CfgHash>(rng, n, 80);
        cases += lazy_test<TreeMin, CfgMin>(rng, n, 80);
        cases += subtree_test<ll>(rng, n, 80);
        cases += subtree_test<int>(rng, n, 40);
    }
    for (int it = 0; it < 4 * TEST_SCALE; ++it) {  // 少し大きい森（スプレーが深くなる）
        const int n = (int)rnd(rng, 60, 150);
        cases += lazy_test<TreeSum, CfgSum>(rng, n, 600);
        cases += lazy_test<TreeHash, CfgHash>(rng, n, 600);
        cases += lazy_test<TreeMin, CfgMin>(rng, n, 600);
        cases += subtree_test<ll>(rng, n, 600);
    }
    // 1 本のパス（長い鎖）で端から端まで
    {
        const int n = TEST_SCALE == 1 ? 300 : 3000;
        TreeSum t(std::vector<lctl_example::S>(n, lctl_example::S{0, 1}));
        LinkCutTreeSubtree<ll> s(n);
        for (int i = 0; i + 1 < n; ++i) t.link(i, i + 1), s.link(i + 1, i);
        t.apply(0, n - 1, 2), s.path_add(n - 1, 0, 2);
        t.apply(n / 2, n - 1, 3), s.path_add(n / 2, n - 1, 3);
        LCTL_CHECK(t.prod(0, n - 1).sum == 2LL * n + 3LL * (n - n / 2));
        LCTL_CHECK(s.path_sum(0, n - 1) == 2LL * n + 3LL * (n - n / 2));
        LCTL_CHECK(s.subtree_sum(n / 2, n / 2 - 1) == 5LL * (n - n / 2));
        LCTL_CHECK(t.path_length(0, n - 1) == n - 1 && t.lca(0, n - 1, n / 2) == n / 2);
        cases += 6;
    }
    std::cout << "[ds_link_cut_tree_lazy] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_link_cut_tree_lazy] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 3000 : 200000;
    for (int shape = 0; shape < 2; ++shape) {  // 0: ランダムな木  1: 1 本の長いパス
        std::vector<std::pair<int, int>> es;
        for (int i = 1; i < N; ++i) es.push_back({shape == 0 ? (int)rnd(rng, 0, i - 1) : i - 1, i});
        // 遅延つき（和・個数 + 加算）
        {
            lctl_example::Tree t(std::vector<lctl_example::S>(N, lctl_example::S{0, 1}));
            const auto t0 = std::chrono::steady_clock::now();
            for (const auto& e : es) t.link(e.first, e.second);
            const long long t_link = elapsed_ms(t0);
            const auto t1 = std::chrono::steady_clock::now();
            ll chk = 0;
            for (int i = 0; i < N; ++i) {
                const auto& e = es[rnd(rng, 0, N - 2)];
                t.cut(e.first, e.second), t.link(e.first, e.second);
                const int u = (int)rnd(rng, 0, N - 1), v = (int)rnd(rng, 0, N - 1);
                t.apply(u, v, rnd(rng, -9, 9));
                chk += t.prod((int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1)).sum % 1000;
            }
            std::cout << "[ds_link_cut_tree_lazy] benchmark: LinkCutTreeLazy " << (shape == 0 ? "ランダム木" : "パス") << " N = " << N << "  link を N−1 回 "
                      << t_link << " ms、そのあと cut+link・apply・prod を " << N << " 回ずつ " << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
        }
        // 部分木の和つき
        {
            LinkCutTreeSubtree<ll> t(N);
            const auto t0 = std::chrono::steady_clock::now();
            for (const auto& e : es) t.link(e.first, e.second);
            const long long t_link = elapsed_ms(t0);
            const auto t1 = std::chrono::steady_clock::now();
            ll chk = 0;
            for (int i = 0; i < N; ++i) {
                const auto& e = es[rnd(rng, 0, N - 2)];
                t.cut(e.first, e.second), t.link(e.first, e.second);
                t.path_add((int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1), rnd(rng, -9, 9));
                chk += t.subtree_sum(e.second, e.first) % 1000;
            }
            std::cout << "[ds_link_cut_tree_lazy] benchmark: LinkCutTreeSubtree " << (shape == 0 ? "ランダム木" : "パス") << " N = " << N << "  link を N−1 回 "
                      << t_link << " ms、そのあと cut+link・path_add・subtree_sum を " << N << " 回ずつ " << elapsed_ms(t1) << " ms  (check "
                      << chk % 1000 << ")\n";
        }
    }
}

}  // namespace lctl_test


// =============================================================================
//  使い方デモ
// =============================================================================
namespace lctl_demo {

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
#define SHOW(expr, comment) lctl_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    lctl_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("Link-Cut Tree（ds_link_cut_tree_lazy） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  LinkCutTreeLazy<S, op, e, F, mapping, composition, id, Commutative>:\n"
              << "     link / cut / connected / has_edge / prod / apply / set / get / evert / root / parent / lca / path_length / size\n"
              << "  LinkCutTreeSubtree<T>:\n"
              << "     link / cut / connected / has_edge / get / set / add / path_sum / path_add / subtree_sum(v, p) / subtree_sum(v) / tree_sum\n"
              << "     evert / root / parent / lca / path_length / size\n";

    // 木: 0–1, 1–2, 1–3, 3–4 、別の木: 5–6。値 = {1, 2, 3, 4, 5, 6, 7}
    api("【1】 LinkCutTreeLazy t(a) / t.link(u, v) / t.cut(u, v) / t.connected(u, v) / t.has_edge(u, v)", "— / void / void / bool / bool",
        "値 a[i] で作る（和と個数 + 加算の例: lctl_example::Tree）/ 辺を足す / 辺を消す / 同じ木か / 辺があるか", "O(log N)（ならし）");
    RUN(lctl_example::Tree t(std::vector<lctl_example::S>{{1, 1}, {2, 1}, {3, 1}, {4, 1}, {5, 1}, {6, 1}, {7, 1}}));
    RUN(t.link(0, 1); t.link(1, 2); t.link(1, 3); t.link(3, 4); t.link(5, 6));
    SHOW(t.connected(0, 4), "0 と 4 は同じ木");
    SHOW(t.connected(0, 5), "別の木");
    SHOW(t.has_edge(1, 3), "辺 1–3 がある");
    SHOW(t.has_edge(0, 3), "辺はない（同じ木だが隣ではない）");

    api("【2】 t.prod(u, v) / t.apply(u, v, f) / t.path_length(u, v)", "S / void / int",
        "パス u → v の頂点の値のまとめ / パスの頂点すべてに作用 / パスの辺の数（別の木は −1。prod・apply は止まる）", "O(log N)");
    SHOW(t.prod(0, 4).sum, "0, 1, 3, 4 の値 1+2+4+5");
    SHOW(t.path_length(0, 4), "0–1–3–4 で 3 辺");
    SHOW(t.path_length(0, 5), "別の木は −1");
    RUN(t.apply(2, 4, 10));  // 2–1–3–4 の頂点に +10
    SHOW(t.prod(0, 4).sum, "パス 0, 1, 3, 4 のうち 1・3・4 が +10 になって 1 + 12 + 14 + 15 = 42");
    SHOW(t.prod(2, 3).sum, "パス 2, 1, 3 で 13 + 12 + 14");

    api("【3】 t.set(v, x) / t.get(v)", "void / S", "頂点の値を x に / 頂点の値", "O(log N)");
    RUN(t.set(0, lctl_example::S{100, 1}));
    SHOW(t.get(0).sum, "100");
    SHOW(t.prod(0, 2).sum, "100 + 12 + 13");

    api("【4】 t.evert(v) / t.root(v) / t.parent(v) / t.lca(u, v, r)", "void / int / int / int",
        "v を根にする / 今の根 / 今の根から見た親（根は −1）/ 根を r にしたときの LCA（別の木があれば −1）", "O(log N)");
    RUN(t.evert(0));
    SHOW(t.root(4), "根は 0");
    SHOW(t.parent(4), "0 を根にすると 4 の親は 3");
    SHOW(t.parent(0), "根の親は −1");
    SHOW(t.lca(2, 4, 0), "根 0 での 2 と 4 の LCA は 1");
    SHOW(t.lca(2, 4, 4), "根 4 にすると 2 と 4 の LCA は 4");
    SHOW(t.lca(2, 5, 0), "別の木は −1");
    RUN(t.cut(1, 3));
    SHOW(t.connected(0, 4), "辺 1–3 を消したので別の木");

    api("【5】 LinkCutTreeSubtree<long long> s(n) / s.add / s.set / s.get / s.path_sum / s.path_add", "— / void / void / T / T / void",
        "可換群の値。頂点の値を足す・書き換える / パスの和 / パスにすべて足す", "O(log N)");
    RUN(LinkCutTreeSubtree<long long> s(std::vector<long long>{1, 2, 3, 4, 5, 6, 7}));
    RUN(s.link(0, 1); s.link(1, 2); s.link(1, 3); s.link(3, 4); s.link(5, 6));
    SHOW(s.path_sum(2, 4), "3 + 2 + 4 + 5");
    RUN(s.path_add(0, 4, 10));
    SHOW(s.path_sum(0, 4), "1+2+4+5 に 10 × 4 を足して 52");
    RUN(s.add(2, 100); s.set(6, 70));
    SHOW(s.get(2), "3 + 100");
    SHOW(s.get(6), "70");

    api("【6】 s.subtree_sum(v, p) / s.subtree_sum(v) / s.tree_sum(v)", "T", "p を根にしたときの v の部分木の和（p が隣なら辺 v–p を切った v 側）/ 今の根から見た v の部分木の和 / 木全体の和", "O(log N)");
    SHOW(s.subtree_sum(3, 1), "辺 1–3 の 3 側 = 頂点 3, 4 の値 14 + 15");
    SHOW(s.subtree_sum(1, 3), "辺 1–3 の 1 側 = 頂点 0, 1, 2 の値 11 + 12 + 103");
    SHOW(s.tree_sum(0), "0〜4 の全部の和");
    RUN(s.evert(0));
    SHOW(s.subtree_sum(1), "根 0 から見た 1 の部分木 = 1, 2, 3, 4");
    SHOW(s.lca(2, 4, 0), "根 0 での 2 と 4 の LCA は 1");
    SHOW(s.parent(2), "根 0 から見て 2 の親は 1");
    SHOW(s.path_length(0, 4), "3 辺");
    SHOW(s.size(), "頂点数");
}

}  // namespace lctl_demo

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
    lctl_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    lctl_test::benchmark();    // 速度計測
    lctl_demo::demo();         // 使い方デモ
    return 0;
}
