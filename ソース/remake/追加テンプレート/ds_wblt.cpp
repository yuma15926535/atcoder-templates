// =============================================================================
//  WBLT（重み平衡の葉木：列の連結・分割・挿入・削除・区間反転・区間集約・区間作用。永続版つき）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  列を「葉に要素を置き、内側の節点は左右の部分木の集約だけを持つ」重み平衡木（WBLT）で持つ。節点の左右の葉の数の比が常に 3 倍以内
//  なので、どんな操作の後でも深さは O(log N)（Splay や Treap のようなならし・乱数に頼らない）。そのため
//  「同じ列を自分自身に連結する」「同じ列を何度もコピーして別々に書き換える」永続版（kPersistent = true）が安全に作れる。
//  集約と作用は ACL の lazy_segtree と同じ形のテンプレート引数 <S, op, e, F, mapping, composition, id> で渡す
//  （op は非可換でもよい。反転があっても正しく動くよう逆順の集約も持つ。op が可換なら kCommutative = true で省ける）
//    例: 「列を切って貼る・反転する問題（暗黙キー Treap の代わり）」「過去の版を残して、その版から枝分かれして操作する」
//        「文字列を自分自身と連結して倍々に伸ばし、その区間を集約する」
//
//  機能一覧（S = 要素の型。位置は 0 始まり、区間は [l, r)。NP = 通常版 / P = 永続版）            計算量（最悪）
//    WbltSeq<S, op, e, F, mapping, composition, id, kCommutative=false, kPersistent=false> t   空の列
//    WbltSeqNoAct<S, op, e, kCommutative=false, kPersistent=false> t   作用なし版（F の関数を渡さなくてよい）
//    WbltSeqP<..., kCommutative=false> t                               永続版（kPersistent = true の別名）
//    t(n) / t(vector<S>)                  e() が n 個 / 配列から構築                              O(n)
//    t.size() / t.empty()                 要素数 / 空か                                           O(1)
//    t.insert(pos, x) / t.push_back(x) / t.push_front(x)    挿入（0 <= pos <= size）                O(log N)
//    t.erase(pos)                         pos 番目を削除して、その値を返す                           O(log N)
//    t.erase(l, r)                        [l, r) を削除                                           O(log N)
//    t.get(pos) / t.set(pos, x)           pos 番目の値 / 値を x にする                              O(log N)
//    t.prod(l, r) / t.all_prod()          op で [l, r) を左から畳んだ値（空区間は e()）/ 全体        O(log N) / O(1)
//    t.apply(l, r, f) / t.apply(pos, f) / t.apply_all(f)    区間（1 点・全体）に作用 f              O(log N)
//    t.reverse(l, r) / t.reverse_all()    区間（全体）を反転                                        O(log N)
//    auto u = t.split(k)                  t を先頭 k 個にして、残りを u に返す                       O(log N)
//    t.merge(u)                           t の後ろに u をつなぐ。NP: u は空になる（自分自身は不可）。 P: u はそのまま残る（自分自身も可）  O(log N)
//    t.to_vector() / t.copy()             全要素を vector で / 複製（P は O(1) で版を共有、NP は O(N)）  O(N) / 上記
//    t.clear()                            全削除                                                  O(N)（P は O(1)）
//    t.is_balanced()                      検査用: 全節点の大きさの合計・重み平衡が成り立っているか   O(N)
//    WbltSeq::node_count() / WbltSeq::reset_pool()   使用ノード数 / 全部の木を捨ててからノードを全解放する（P のメモリ管理用）
//
//  注意: 全部の木が 1 つのノードプールを共有する（型ごと）ので、split / merge で別の木に移せる。op と mapping は
//        mapping(f, op(a, b)) == op(mapping(f, a), mapping(f, b)) を満たすこと（ACL の lazy_segtree と同じ条件）。再帰の深さは O(log N)
//        永続版: 節点を書き換えず、操作のたびに根から葉への道を作り直す。1 回の操作でおよそ 40〜100 個の節点が増え、減らない
//        （実測: S・F が long long で 1 節点 約 48 バイト、1 操作あたり約 60 節点 → 10^5 回で約 290 MB）。操作回数 × 100 × sizeof(節点) がメモリ上限に収まるか確認する。木を全部捨てたら reset_pool() で戻せる
//        通常版は split / merge / erase で捨てた節点を再利用する。あふれは S・F の型の責任
//  速さの目安: N = 2×10^5 で、非可換な集約+アフィン作用の列に 反転・作用・prod・get を計 2×10^5 回 約 1.2 秒、min+加算で 約 1.0 秒、
//          insert 2×10^5 回 + erase 10^5 回 + split/merge 10^5 回 約 1.2 秒。永続版は N = 3×10^4 の列から 3×10^4 回操作して約 0.25 秒
//          （反転と分割は split / merge を使うので Splay 木（ds_splay_tree）の 3 倍ほど遅い。最悪の深さが保証されること・永続版が必要なときに使う）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    wblt_test::random_test()  … vector での愚直解（反転・作用・分割・連結・永続版の過去の版）との突き合わせ
//    wblt_test::benchmark()    … 速度計測
//    wblt_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
#include <type_traits>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace wblt_internal {
template <class S>
S no_mapping(char, S s) { return s; }
inline char no_composition(char, char) { return 0; }
inline char no_id() { return 0; }
}  // namespace wblt_internal

template <class S, S (*op)(S, S), S (*e)(), class F, S (*mapping)(F, S), F (*composition)(F, F), F (*id)(), bool kCommutative = false, bool kPersistent = false>
class WbltSeq {
    struct Node {
        int ch[2], sz;  // 葉は sz = 1（ch は使わない）
        S prod, rprod;  // 部分木の集約 / 逆順に並べたときの集約（葉では prod が要素）。kCommutative では rprod を使わない
        F lz;
        bool rev, has;
        Node(const S& v, const F& f) : ch{0, 0}, sz(1), prod(v), rprod(v), lz(f), rev(false), has(false) {}
    };
    static inline std::vector<Node> pool_;  // 0 番は番兵（sz = 0）
    static inline std::vector<int> free_;
    static constexpr int DELTA = 3;  // 左右の大きさの比がこの値を超えたら回転する
    int root_ = 0;

    static void init_() {
        if (pool_.empty()) {
            pool_.emplace_back(e(), id());
            pool_[0].sz = 0;
        }
    }
    static int alloc_(const Node& nd) {
        if (!kPersistent && !free_.empty()) {
            const int x = free_.back();
            free_.pop_back();
            pool_[x] = nd;
            return x;
        }
        pool_.push_back(nd);
        return (int)pool_.size() - 1;
    }
    static void release_(int x) {
        if constexpr (!kPersistent) free_.push_back(x);
    }
    static int sz_(int x) { return pool_[x].sz; }
    static int leaf_(const S& v) { return alloc_(Node(v, id())); }
    static int make_(int l, int r) {
        Node nd(e(), id());
        nd.ch[0] = l;
        nd.ch[1] = r;
        nd.sz = pool_[l].sz + pool_[r].sz;
        nd.prod = op(pool_[l].prod, pool_[r].prod);
        if constexpr (!kCommutative) nd.rprod = op(pool_[r].rprod, pool_[l].rprod);
        return alloc_(nd);
    }
    static void apply_map_(int x, const F& f) {
        Node& n = pool_[x];
        n.prod = mapping(f, n.prod);
        if constexpr (!kCommutative) n.rprod = mapping(f, n.rprod);
        if (n.sz > 1) {
            n.lz = n.has ? composition(f, n.lz) : f;
            n.has = true;
        }
    }
    static void apply_rev_(int x) {
        Node& n = pool_[x];
        if (n.sz == 1) return;
        std::swap(n.ch[0], n.ch[1]);
        if constexpr (!kCommutative) std::swap(n.prod, n.rprod);
        n.rev = !n.rev;
    }
    // 節点 x にタグを付けた節点を返す（永続版は複製してから。通常版はその場で）
    static int tagged_(int x, bool rv, bool hs, const F& f) {
        if constexpr (kPersistent) {
            const Node cp = pool_[x];
            x = alloc_(cp);
        }
        if (rv) apply_rev_(x);
        if (hs) apply_map_(x, f);
        return x;
    }
    // 内部節点 t の（タグを反映した）左右の子。通常版は t の中身を書き換えて push する。永続版は t を変えずタグ付きの子を複製する
    static void children_(int t, int& l, int& r) {
        l = pool_[t].ch[0];
        r = pool_[t].ch[1];
        if (pool_[t].rev || pool_[t].has) {
            const bool rv = pool_[t].rev, hs = pool_[t].has;
            const F f = pool_[t].lz;
            if constexpr (!kPersistent) pool_[t].rev = pool_[t].has = false;
            l = tagged_(l, rv, hs, f);
            r = tagged_(r, rv, hs, f);
        }
    }
    static int balance_(int l, int r) {  // 左右の大きさがつり合うように（必要なら回転して）つなぐ
        const int sl = sz_(l), sr = sz_(r);
        int a, b;
        if (sl > DELTA * sr) {  // 左が重い（左は内部節点）
            int ll, lr;
            children_(l, ll, lr);
            release_(l);
            if (sz_(lr) < 2 * sz_(ll)) return make_(ll, make_(lr, r));
            children_(lr, a, b);
            release_(lr);
            const int x = make_(ll, a);
            return make_(x, make_(b, r));
        }
        if (sr > DELTA * sl) {  // 右が重い
            int rl, rr;
            children_(r, rl, rr);
            release_(r);
            if (sz_(rl) < 2 * sz_(rr)) return make_(make_(l, rl), rr);
            children_(rl, a, b);
            release_(rl);
            const int x = make_(l, a);
            return make_(x, make_(b, rr));
        }
        return make_(l, r);
    }
    static int merge_(int a, int b) {
        if (!a) return b;
        if (!b) return a;
        const int sa = sz_(a), sb = sz_(b);
        int l, r;
        if (sa > DELTA * sb) {
            children_(a, l, r);
            release_(a);
            const int m = merge_(r, b);
            return balance_(l, m);
        }
        if (sb > DELTA * sa) {
            children_(b, l, r);
            release_(b);
            const int m = merge_(a, l);
            return balance_(m, r);
        }
        return make_(a, b);
    }
    // 先頭 k 個 → L、残り → R
    static void split_(int t, int k, int& L, int& R) {
        if (k <= 0) {
            L = 0;
            R = t;
            return;
        }
        if (k >= sz_(t)) {
            L = t;
            R = 0;
            return;
        }
        int l, r;
        children_(t, l, r);
        release_(t);
        const int sl = sz_(l);
        if (k == sl) {
            L = l;
            R = r;
        } else if (k < sl) {
            int a, b;
            split_(l, k, a, b);
            L = a;
            R = merge_(b, r);
        } else {
            int a, b;
            split_(r, k - sl, a, b);
            L = merge_(l, a);
            R = b;
        }
    }
    static int set_(int t, int k, const S& x) {
        if (sz_(t) == 1) {
            release_(t);
            return leaf_(x);
        }
        int l, r;
        children_(t, l, r);
        release_(t);
        const int sl = sz_(l);
        if (k < sl) {
            const int nl = set_(l, k, x);
            return make_(nl, r);
        }
        const int nr = set_(r, k - sl, x);
        return make_(l, nr);
    }
    static int apply_(int t, int l, int r, const F& f) {  // t の [l, r)（範囲外は無視）に作用
        const int n = sz_(t);
        if (r <= 0 || l >= n) return t;
        if (l <= 0 && r >= n) return tagged_(t, false, true, f);
        int a, b;
        children_(t, a, b);
        release_(t);
        const int sa = sz_(a);
        a = apply_(a, l, r, f);
        b = apply_(b, l - sa, r - sa, f);
        return make_(a, b);
    }
    // 節点を書き換えずに [l, r) の集約を求める。上から溜めたタグ（trev: 反転, has / f: 作用）を持ち回る
    static S query_(int x, int l, int r, bool trev, bool has, const F& f) {
        const Node& n = pool_[x];
        if (l <= 0 && r >= n.sz) {
            const S& v = (trev && !kCommutative) ? n.rprod : n.prod;
            return has ? mapping(f, v) : v;
        }
        const bool crev = trev != n.rev;
        bool chas = has || n.has;
        F cf = (has && n.has) ? composition(f, n.lz) : (has ? f : (n.has ? n.lz : id()));
        const int a = n.ch[trev ? 1 : 0], b = n.ch[trev ? 0 : 1];
        const int sa = sz_(a);
        if (r <= sa) return query_(a, l, r, crev, chas, cf);
        if (l >= sa) return query_(b, l - sa, r - sa, crev, chas, cf);
        const S x1 = query_(a, l, r, crev, chas, cf);
        return op(x1, query_(b, l - sa, r - sa, crev, chas, cf));
    }
    static int build_(const std::vector<S>& a, int lo, int hi) {  // 深さ O(log N) の再帰
        if (hi - lo == 1) return leaf_(a[lo]);
        const int mid = (lo + hi) >> 1;
        const int l = build_(a, lo, mid);
        const int r = build_(a, mid, hi);
        return make_(l, r);
    }
    static void free_tree_(int t) {
        if constexpr (!kPersistent) {
            std::vector<int> st;
            if (t) st.push_back(t);
            while (!st.empty()) {
                const int x = st.back();
                st.pop_back();
                if (pool_[x].sz > 1) {
                    st.push_back(pool_[x].ch[0]);
                    st.push_back(pool_[x].ch[1]);
                }
                free_.push_back(x);
            }
        }
    }
    static int build_all_(const std::vector<S>& a) { return a.empty() ? 0 : build_(a, 0, (int)a.size()); }

   public:
    static constexpr bool persistent = kPersistent;
    WbltSeq() { init_(); }
    explicit WbltSeq(int n) {
        init_();
        root_ = build_all_(std::vector<S>(n, e()));
    }
    explicit WbltSeq(const std::vector<S>& a) {
        init_();
        root_ = build_all_(a);
    }
    WbltSeq(const WbltSeq& o) : root_(o.root_) { static_assert(kPersistent, "コピーできるのは永続版（kPersistent = true）だけ。通常版は copy() か std::move を使う"); }
    WbltSeq& operator=(const WbltSeq& o) {
        static_assert(kPersistent, "コピーできるのは永続版（kPersistent = true）だけ。通常版は copy() か std::move を使う");
        root_ = o.root_;
        return *this;
    }
    WbltSeq(WbltSeq&& o) noexcept : root_(o.root_) { o.root_ = 0; }
    WbltSeq& operator=(WbltSeq&& o) noexcept {
        if (this != &o) {
            free_tree_(root_);
            root_ = o.root_;
            o.root_ = 0;
        }
        return *this;
    }
    ~WbltSeq() { free_tree_(root_); }

    static size_t node_count() { return pool_.empty() ? 0 : pool_.size() - 1 - free_.size(); }
    static void reset_pool() {  // 全部の木を捨てたあとで呼ぶ（生きている木があると壊れる）
        pool_.clear();
        free_.clear();
        init_();
    }
    int size() const { return pool_[root_].sz; }
    bool empty() const { return root_ == 0; }
    void clear() {
        free_tree_(root_);
        root_ = 0;
    }
    void insert(int pos, const S& x) {
        int a, b;
        split_(root_, pos, a, b);
        const int m = merge_(a, leaf_(x));
        root_ = merge_(m, b);
    }
    void push_back(const S& x) { root_ = merge_(root_, leaf_(x)); }
    void push_front(const S& x) { root_ = merge_(leaf_(x), root_); }
    S erase(int pos) {
        int a, bc, m, c;
        split_(root_, pos, a, bc);
        split_(bc, 1, m, c);
        const S v = pool_[m].prod;
        release_(m);
        root_ = merge_(a, c);
        return v;
    }
    void erase(int l, int r) {
        if (l >= r) return;
        int a, bc, m, c;
        split_(root_, l, a, bc);
        split_(bc, r - l, m, c);
        free_tree_(m);
        root_ = merge_(a, c);
    }
    S get(int pos) const { return query_(root_, pos, pos + 1, false, false, id()); }
    void set(int pos, const S& x) { root_ = set_(root_, pos, x); }
    S prod(int l, int r) const {
        if (l >= r) return e();
        return query_(root_, l, r, false, false, id());
    }
    S all_prod() const { return pool_[root_].prod; }
    void apply(int l, int r, const F& f) {
        if (l < r) root_ = apply_(root_, l, r, f);
    }
    void apply(int pos, const F& f) { apply(pos, pos + 1, f); }
    void apply_all(const F& f) {
        if (root_) root_ = tagged_(root_, false, true, f);
    }
    void reverse(int l, int r) {
        if (r - l <= 1) return;
        int a, bc, m, c;
        split_(root_, l, a, bc);
        split_(bc, r - l, m, c);
        m = tagged_(m, true, false, id());
        const int x = merge_(a, m);
        root_ = merge_(x, c);
    }
    void reverse_all() {
        if (root_) root_ = tagged_(root_, true, false, id());
    }
    WbltSeq split(int k) {  // 先頭 k 個を残し、残りを返す
        WbltSeq res;
        int a, b;
        split_(root_, k, a, b);
        root_ = a;
        res.root_ = b;
        return res;
    }
    void merge(std::conditional_t<kPersistent, const WbltSeq&, WbltSeq&> o) {
        const int r = o.root_;
        if constexpr (!kPersistent) {
            if (this == &o) return;
            o.root_ = 0;
        }
        root_ = merge_(root_, r);
    }
    void merge(WbltSeq&& o) { merge(o); }
    std::vector<S> to_vector() const {
        struct Fr {
            int x;
            bool rv, hs;
            F f;
        };
        std::vector<S> res;
        res.reserve(size());
        std::vector<Fr> st;
        if (root_) st.push_back(Fr{root_, false, false, id()});
        while (!st.empty()) {
            const Fr c = st.back();
            st.pop_back();
            const Node& n = pool_[c.x];
            if (n.sz == 1) {
                res.push_back(c.hs ? mapping(c.f, n.prod) : n.prod);
                continue;
            }
            const bool crev = c.rv != n.rev;
            const bool chas = c.hs || n.has;
            const F cf = (c.hs && n.has) ? composition(c.f, n.lz) : (c.hs ? c.f : (n.has ? n.lz : id()));
            st.push_back(Fr{n.ch[c.rv ? 0 : 1], crev, chas, cf});  // 後ろ側を先に積む
            st.push_back(Fr{n.ch[c.rv ? 1 : 0], crev, chas, cf});
        }
        return res;
    }
    WbltSeq copy() const {
        if constexpr (kPersistent) {
            WbltSeq r;
            r.root_ = root_;
            return r;
        } else {
            return WbltSeq(to_vector());
        }
    }
    bool is_balanced() const {  // 検査用
        std::vector<int> st;
        if (root_) st.push_back(root_);
        while (!st.empty()) {
            const int x = st.back();
            st.pop_back();
            const Node& n = pool_[x];
            if (n.sz == 1) continue;
            if (n.sz < 2 || !n.ch[0] || !n.ch[1]) return false;
            const int a = pool_[n.ch[0]].sz, b = pool_[n.ch[1]].sz;
            if (a + b != n.sz || a > DELTA * b || b > DELTA * a) return false;
            st.push_back(n.ch[0]);
            st.push_back(n.ch[1]);
        }
        return true;
    }
};
template <class S, S (*op)(S, S), S (*e)(), bool kCommutative = false, bool kPersistent = false>
using WbltSeqNoAct = WbltSeq<S, op, e, char, wblt_internal::no_mapping<S>, wblt_internal::no_composition, wblt_internal::no_id, kCommutative, kPersistent>;
template <class S, S (*op)(S, S), S (*e)(), class F, S (*mapping)(F, S), F (*composition)(F, F), F (*id)(), bool kCommutative = false>
using WbltSeqP = WbltSeq<S, op, e, F, mapping, composition, id, kCommutative, true>;
// ======================= ここまでテンプレート本体 =======================

// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace wblt_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define WB_CHECK(...)                                                                              \
    do {                                                                                           \
        if (!(__VA_ARGS__)) {                                                                      \
            std::cerr << "[ds_wblt] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";     \
            std::exit(1);                                                                          \
        }                                                                                          \
    } while (0)

using ll = long long;
using ull = unsigned long long;

// [lo, hi] の一様乱数
[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const ull w = (ull)hi - (ull)lo + 1;
    return (ll)((ull)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// ---- 非可換な集約 + アフィン作用（列の多項式ハッシュ。反転すると集約が変わる）----
static const ull MOD = 1000000007ULL, BASE = 91138233ULL;
struct HS {
    ull h, p, g;  // 列 a の Σ a_i B^(n-1-i) / B^n / Σ_{j<n} B^j
    bool operator==(const HS& o) const { return h == o.h && p == o.p && g == o.g; }
};
struct Aff {
    ull a, b;  // x → a x + b
};
static HS hs_op(HS a, HS b) { return HS{(a.h * b.p + b.h) % MOD, a.p * b.p % MOD, (b.g + b.p * a.g) % MOD}; }
static HS hs_e() { return HS{0, 1, 0}; }
static HS hs_map(Aff f, HS s) { return HS{(f.a * s.h + f.b * s.g) % MOD, s.p, s.g}; }
static Aff aff_comp(Aff f, Aff g) { return Aff{f.a * g.a % MOD, (f.a * g.b + f.b) % MOD}; }
static Aff aff_id() { return Aff{1, 0}; }
static HS leaf(ull x) { return HS{x % MOD, BASE, 1}; }
using HSeq = WbltSeq<HS, hs_op, hs_e, Aff, hs_map, aff_comp, aff_id>;
using HSeqP = WbltSeqP<HS, hs_op, hs_e, Aff, hs_map, aff_comp, aff_id>;

// ---- 可換（min）+ 区間加算 ----
static ll mn_op(ll a, ll b) { return std::min(a, b); }
static ll mn_e() { return (ll)4e18; }
static ll mn_map(ll f, ll s) { return s >= (ll)4e18 ? s : s + f; }
static ll add_comp(ll f, ll g) { return f + g; }
static ll add_id() { return 0; }
using MSeq = WbltSeq<ll, mn_op, mn_e, ll, mn_map, add_comp, add_id, true>;
using MSeqP = WbltSeq<ll, mn_op, mn_e, ll, mn_map, add_comp, add_id, true, true>;

// ---- 作用なし（和）----
static ll sum_op(ll a, ll b) { return a + b; }
static ll sum_e() { return 0; }
using PSeq = WbltSeqNoAct<ll, sum_op, sum_e, true>;

static ll cases;

static HS naive_prod(const std::vector<ull>& v, int l, int r) {
    HS s = hs_e();
    for (int i = l; i < r; ++i) s = hs_op(s, leaf(v[i]));
    return s;
}
template <class Seq>
static bool same(const Seq& t, const std::vector<ull>& v) {
    std::vector<HS> a = t.to_vector();
    if (a.size() != v.size() || (int)v.size() != t.size()) return false;
    for (size_t i = 0; i < v.size(); ++i)
        if (!(a[i] == leaf(v[i]))) return false;
    return t.all_prod() == naive_prod(v, 0, (int)v.size()) && t.is_balanced();
}

// 非可換集約 + アフィン作用 + 反転 + 分割・連結 を混ぜた操作列（通常版・永続版どちらでも）
template <class Seq>
static void test_hash(std::mt19937_64& rng, int maxN, int ops) {
    Seq t;
    std::vector<ull> v;
    const int n0 = (int)rnd(rng, 0, maxN);
    if (rng() & 1) {
        std::vector<HS> a;
        for (int i = 0; i < n0; ++i) v.push_back((ull)rnd(rng, 0, MOD - 1)), a.push_back(leaf(v.back()));
        t = Seq(a);
    } else {
        for (int i = 0; i < n0; ++i) {
            v.push_back((ull)rnd(rng, 0, MOD - 1));
            if (rng() & 1) t.push_back(leaf(v.back()));
            else t.insert((int)v.size() - 1, leaf(v.back()));
        }
    }
    WB_CHECK(same(t, v));
    for (int it = 0; it < ops; ++it) {
        const int n = (int)v.size();
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        const int k = (int)rnd(rng, 0, 13);
        if (k <= 1 && (int)v.size() < maxN * 2) {
            const int pos = (int)rnd(rng, 0, n);
            const ull x = (ull)rnd(rng, 0, MOD - 1);
            if (pos == 0 && (rng() & 1)) t.push_front(leaf(x));
            else t.insert(pos, leaf(x));
            v.insert(v.begin() + pos, x);
        } else if (k == 2 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            WB_CHECK(t.erase(pos) == leaf(v[pos]));
            v.erase(v.begin() + pos);
        } else if (k == 3 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            WB_CHECK(t.get(pos) == leaf(v[pos]));
            if (rng() & 1) {
                const ull x = (ull)rnd(rng, 0, MOD - 1);
                t.set(pos, leaf(x));
                v[pos] = x;
            }
        } else if (k == 4 || k == 5) {
            WB_CHECK(t.prod(l, r) == naive_prod(v, l, r));
        } else if (k == 6 || k == 7) {
            Aff f{rnd(rng, 0, 3) == 0 ? 0ULL : (ull)rnd(rng, 0, MOD - 1), (ull)rnd(rng, 0, MOD - 1)};
            if (rng() % 5 == 0 && n > 0) {  // 1 点
                const int pos = (int)rnd(rng, 0, n - 1);
                t.apply(pos, f);
                v[pos] = (f.a * v[pos] + f.b) % MOD;
            } else {
                t.apply(l, r, f);
                for (int i = l; i < r; ++i) v[i] = (f.a * v[i] + f.b) % MOD;
            }
        } else if (k == 8 || k == 9) {
            t.reverse(l, r);
            std::reverse(v.begin() + l, v.begin() + r);
        } else if (k == 10 || k == 11) {  // 分割して、別の順に連結（片方を反転・作用してから戻すことも）
            const int pos = (int)rnd(rng, 0, n);
            Seq u = t.split(pos);
            WB_CHECK(t.size() == pos && u.size() == n - pos);
            std::vector<ull> a(v.begin(), v.begin() + pos), b(v.begin() + pos, v.end());
            if (rng() % 3 == 0) {
                u.reverse_all();
                std::reverse(b.begin(), b.end());
            }
            if (rng() % 3 == 0) {
                Aff f{(ull)rnd(rng, 0, MOD - 1), (ull)rnd(rng, 0, MOD - 1)};
                t.apply_all(f);
                for (auto& x : a) x = (f.a * x + f.b) % MOD;
            }
            if (rng() & 1) {
                t.merge(u);
                if (!Seq::persistent) WB_CHECK(u.empty());
                a.insert(a.end(), b.begin(), b.end());
                v = a;
            } else {
                u.merge(std::move(t));
                t = std::move(u);
                b.insert(b.end(), a.begin(), a.end());
                v = b;
            }
        } else if (k == 12 && n > 0) {
            t.erase(l, r);
            v.erase(v.begin() + l, v.begin() + r);
        } else {
            WB_CHECK(same(t, v));
            Seq c = t.copy();
            WB_CHECK(same(c, v));
        }
        WB_CHECK(t.size() == (int)v.size());
        if (it % 4 == 0) WB_CHECK(t.is_balanced());
        ++cases;
    }
    WB_CHECK(same(t, v));
}

// 可換（min）+ 区間加算
template <class Seq>
static void test_min(std::mt19937_64& rng, int maxN, int ops) {
    Seq t;
    std::vector<ll> v;
    const int n0 = (int)rnd(rng, 0, maxN);
    for (int i = 0; i < n0; ++i) v.push_back(rnd(rng, -20, 20));
    t = Seq(v);
    for (int it = 0; it < ops; ++it) {
        const int n = (int)v.size();
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        const int k = (int)rnd(rng, 0, 8);
        if (k == 0) {
            const int pos = (int)rnd(rng, 0, n);
            const ll x = rnd(rng, -20, 20);
            t.insert(pos, x);
            v.insert(v.begin() + pos, x);
        } else if (k == 1 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            WB_CHECK(t.erase(pos) == v[pos]);
            v.erase(v.begin() + pos);
        } else if (k == 2 || k == 3) {
            ll m = mn_e();
            for (int i = l; i < r; ++i) m = std::min(m, v[i]);
            WB_CHECK(t.prod(l, r) == m);
        } else if (k == 4) {
            const ll f = rnd(rng, -5, 5);
            t.apply(l, r, f);
            for (int i = l; i < r; ++i) v[i] += f;
        } else if (k == 5) {
            t.reverse(l, r);
            std::reverse(v.begin() + l, v.begin() + r);
        } else if (k == 6) {
            const int pos = (int)rnd(rng, 0, n);
            Seq u = t.split(pos);
            std::vector<ll> a(v.begin(), v.begin() + pos), b(v.begin() + pos, v.end());
            u.merge(t);  // 前後を入れ替える
            t = std::move(u);
            b.insert(b.end(), a.begin(), a.end());
            v = b;
        } else if (k == 7 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            WB_CHECK(t.get(pos) == v[pos]);
        } else {
            std::vector<ll> a = t.to_vector();
            WB_CHECK(a == v);
            ll m = mn_e();
            for (ll x : v) m = std::min(m, x);
            WB_CHECK(t.all_prod() == m);
        }
        WB_CHECK(t.size() == (int)v.size());
        ++cases;
    }
    WB_CHECK(t.to_vector() == v && t.is_balanced());
}

// 作用なし版（和）
static void test_plain(std::mt19937_64& rng, int maxN, int ops) {
    PSeq t(3);
    std::vector<ll> v(3, 0);
    for (int it = 0; it < ops; ++it) {
        const int n = (int)v.size();
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        const int k = (int)rnd(rng, 0, 5);
        if (k == 0 && n < maxN) {
            const int pos = (int)rnd(rng, 0, n);
            const ll x = rnd(rng, -100, 100);
            t.insert(pos, x);
            v.insert(v.begin() + pos, x);
        } else if (k == 1 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            WB_CHECK(t.erase(pos) == v[pos]);
            v.erase(v.begin() + pos);
        } else if (k == 2) {
            ll s = 0;
            for (int i = l; i < r; ++i) s += v[i];
            WB_CHECK(t.prod(l, r) == s);
        } else if (k == 3) {
            t.reverse(l, r);
            std::reverse(v.begin() + l, v.begin() + r);
        } else if (n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            const ll x = rnd(rng, -100, 100);
            t.set(pos, x);
            v[pos] = x;
            WB_CHECK(t.get(pos) == x);
        }
        WB_CHECK(t.size() == (int)v.size());
        ++cases;
    }
    WB_CHECK(t.to_vector() == v && t.is_balanced());
}

// 永続版: 過去の版から枝分かれして操作し、あとで全部の版が変わっていないことを確かめる。別の版どうしの連結・自分自身との連結も混ぜる
static void test_snapshots(std::mt19937_64& rng, int maxN, int ops) {
    std::vector<HSeqP> vs;
    std::vector<std::vector<ull>> ns;
    vs.emplace_back();
    ns.emplace_back();
    for (int it = 0; it < ops; ++it) {
        const int i = (int)rnd(rng, 0, (ll)vs.size() - 1);
        HSeqP t = vs[i];  // O(1) のコピー（版を共有）
        std::vector<ull> v = ns[i];
        const int n = (int)v.size();
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        const int k = (int)rnd(rng, 0, 9);
        if (k <= 1 && n < maxN) {
            const int pos = (int)rnd(rng, 0, n);
            const ull x = (ull)rnd(rng, 0, MOD - 1);
            t.insert(pos, leaf(x));
            v.insert(v.begin() + pos, x);
        } else if (k == 2 && n > 0) {
            t.erase(l, r);
            v.erase(v.begin() + l, v.begin() + r);
        } else if (k == 3) {
            Aff f{(ull)rnd(rng, 0, MOD - 1), (ull)rnd(rng, 0, MOD - 1)};
            t.apply(l, r, f);
            for (int q = l; q < r; ++q) v[q] = (f.a * v[q] + f.b) % MOD;
        } else if (k == 4) {
            t.reverse(l, r);
            std::reverse(v.begin() + l, v.begin() + r);
        } else if (k == 5 && n > 0) {  // 自分自身と連結（倍にする）
            if (n * 2 <= maxN * 4) {
                t.merge(t);
                std::vector<ull> w = v;
                v.insert(v.end(), w.begin(), w.end());
            }
        } else if (k == 6) {  // 別の版と連結
            const int j = (int)rnd(rng, 0, (ll)vs.size() - 1);
            if ((int)(v.size() + ns[j].size()) <= maxN * 4) {
                t.merge(vs[j]);
                v.insert(v.end(), ns[j].begin(), ns[j].end());
            }
        } else if (k == 7) {  // 分割して入れ替える（元の版 vs[i] は残る）
            HSeqP u = t.split(l);
            u.merge(t);
            t = u;
            std::rotate(v.begin(), v.begin() + l, v.end());
        } else if (k == 8 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            WB_CHECK(t.get(pos) == leaf(v[pos]));
            const ull x = (ull)rnd(rng, 0, MOD - 1);
            t.set(pos, leaf(x));
            v[pos] = x;
        } else {
            WB_CHECK(t.prod(l, r) == naive_prod(v, l, r));
        }
        WB_CHECK(same(t, v));
        if (vs.size() < 60) {
            vs.push_back(t);
            ns.push_back(v);
        } else {
            const int j = (int)rnd(rng, 0, (ll)vs.size() - 1);
            vs[j] = t;
            ns[j] = v;
        }
        ++cases;
    }
    for (size_t i = 0; i < vs.size(); ++i) WB_CHECK(same(vs[i], ns[i]));
}

static void random_test() {
    std::mt19937_64 rng(20261121);
    cases = 0;
    // 空・1 要素・小さい列を大量に
    for (int it = 0; it < 200 * TEST_SCALE; ++it) test_hash<HSeq>(rng, (int)rnd(rng, 0, 3), 30);
    for (int it = 0; it < 200 * TEST_SCALE; ++it) test_hash<HSeq>(rng, 12, 60);
    for (int it = 0; it < 30 * TEST_SCALE; ++it) test_hash<HSeq>(rng, 120, 150);
    for (int it = 0; it < 200 * TEST_SCALE; ++it) test_hash<HSeqP>(rng, (int)rnd(rng, 0, 3), 30);
    for (int it = 0; it < 150 * TEST_SCALE; ++it) test_hash<HSeqP>(rng, 12, 60);
    for (int it = 0; it < 20 * TEST_SCALE; ++it) test_hash<HSeqP>(rng, 120, 150);
    for (int it = 0; it < 80 * TEST_SCALE; ++it) test_min<MSeq>(rng, 30, 60);
    for (int it = 0; it < 80 * TEST_SCALE; ++it) test_min<MSeqP>(rng, 30, 60);
    for (int it = 0; it < 40 * TEST_SCALE; ++it) test_plain(rng, 40, 60);
    test_hash<HSeq>(rng, 1500, 1000 * TEST_SCALE);
    for (int it = 0; it < 10 * TEST_SCALE; ++it) test_snapshots(rng, 20, 60);
    test_snapshots(rng, 200, 100 * TEST_SCALE);
    HSeqP::reset_pool();
    // 永続版で自分自身を倍々に連結（重み平衡が崩れない）
    {
        HSeqP t;
        std::vector<ull> v;
        for (int i = 0; i < 5; ++i) v.push_back(rnd(rng, 0, MOD - 1)), t.push_back(leaf(v.back()));
        for (int rep = 0; rep < 9; ++rep) {
            t.merge(t);
            const std::vector<ull> w = v;
            v.insert(v.end(), w.begin(), w.end());
            WB_CHECK(t.is_balanced());
            WB_CHECK(t.prod(0, (int)v.size()) == naive_prod(v, 0, (int)v.size()));
            t.apply((int)v.size() / 3, (int)v.size() / 2, Aff{3, 5});
            for (size_t q = v.size() / 3; q < v.size() / 2; ++q) v[q] = (3 * v[q] + 5) % MOD;
            ++cases;
        }
        WB_CHECK(same(t, v));
        // 巨大な列（約 6.7 億個。節点は共有されるので O(log N) 個）でも取得できる
        HSeqP big = t.copy();
        const int n0 = (int)v.size();
        for (int rep = 0; rep < 18; ++rep) big.merge(big);
        WB_CHECK(big.size() == n0 << 18);
        for (int q = 0; q < 200; ++q) {
            const int i = (int)rnd(rng, 0, (ll)n0 * (1 << 18) - 1);
            WB_CHECK(big.get(i) == leaf(v[i % n0]));
        }
        WB_CHECK(big.prod(5, 5 + n0) == hs_op(naive_prod(v, 5, n0), naive_prod(v, 0, 5)));
        ++cases;
    }
    // 一直線に伸ばす（push_back / push_front を N 回）
    {
        const int N = TEST_SCALE == 1 ? 20000 : 200000;
        PSeq t;
        for (int i = 0; i < N; ++i) t.push_back(i);
        WB_CHECK(t.size() == N && t.is_balanced());
        WB_CHECK(t.get(0) == 0 && t.get(N - 1) == N - 1 && t.get(N / 2) == N / 2);
        WB_CHECK(t.prod(0, N) == (ll)N * (N - 1) / 2);
        PSeq s;
        for (int i = 0; i < N; ++i) s.push_front(i);
        WB_CHECK(s.get(0) == N - 1 && s.prod(1, N) == (ll)N * (N - 1) / 2 - (N - 1) && s.is_balanced());
        cases += 8;
    }
    std::cout << "[ds_wblt] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_wblt] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    ll chk = 0;
    {  // 非可換 + アフィン作用（もっとも重い型）
        std::vector<HS> a(N);
        for (int i = 0; i < N; ++i) a[i] = leaf(rng() % MOD);
        const auto t0 = std::chrono::steady_clock::now();
        HSeq t(a);
        for (int i = 0; i < N; ++i) {
            int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N);
            if (l > r) std::swap(l, r);
            const int k = i % 4;
            if (k == 0) t.reverse(l, r);
            else if (k == 1) t.apply(l, r, Aff{rng() % MOD, rng() % MOD});
            else if (k == 2) chk += (ll)t.prod(l, r).h;
            else chk += (ll)t.get(l < N ? l : N - 1).h;
        }
        std::cout << "[ds_wblt] benchmark: 非可換+アフィン作用 N=" << N << " 構築 + 反転・作用・prod・get を計 " << N << " 回 " << elapsed_ms(t0) << " ms\n";
    }
    {  // 可換 min + 加算
        std::vector<ll> a(N);
        for (int i = 0; i < N; ++i) a[i] = rnd(rng, -1000000, 1000000);
        const auto t0 = std::chrono::steady_clock::now();
        MSeq t(a);
        for (int i = 0; i < N; ++i) {
            int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N);
            if (l > r) std::swap(l, r);
            if (i % 3 == 0) t.reverse(l, r);
            else if (i % 3 == 1) t.apply(l, r, rnd(rng, -9, 9));
            else chk += t.prod(l, r);
        }
        std::cout << "[ds_wblt] benchmark: min+加算 N=" << N << " 反転・作用・prod を計 " << N << " 回 " << elapsed_ms(t0) << " ms\n";
    }
    {  // 挿入・削除・分割・連結
        PSeq t;
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; ++i) t.insert((int)rnd(rng, 0, t.size()), i);
        for (int i = 0; i < N / 2; ++i) chk += t.erase((int)rnd(rng, 0, t.size() - 1));
        for (int i = 0; i < N / 2; ++i) {
            PSeq u = t.split((int)rnd(rng, 0, t.size()));
            u.merge(t);
            t = std::move(u);
        }
        std::cout << "[ds_wblt] benchmark: insert " << N << " 回 + erase " << N / 2 << " 回 + split/merge " << N / 2 << " 回 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
    {  // 永続版（メモリを食うので回数を絞る）
        const int M = TEST_SCALE == 1 ? 2000 : 30000;
        std::vector<ll> a(M);
        for (int i = 0; i < M; ++i) a[i] = rnd(rng, -1000000, 1000000);
        const auto t0 = std::chrono::steady_clock::now();
        MSeqP base(a);
        const size_t n0 = MSeqP::node_count();
        std::vector<MSeqP> vers{base};
        for (int i = 0; i < M; ++i) {
            MSeqP t = vers[rnd(rng, 0, (ll)vers.size() - 1)];
            int l = (int)rnd(rng, 0, t.size()), r = (int)rnd(rng, 0, t.size());
            if (l > r) std::swap(l, r);
            const int k = i % 4;
            if (k == 0) t.reverse(l, r);
            else if (k == 1) t.apply(l, r, rnd(rng, -9, 9));
            else if (k == 2) chk += t.prod(l, r);
            else {
                MSeqP u = t.split(l);
                u.merge(t);
                t = u;
            }
            if (vers.size() < 50) vers.push_back(t);
            else vers[rnd(rng, 0, 49)] = t;
        }
        const size_t n1 = MSeqP::node_count();
        std::cout << "[ds_wblt] benchmark: 永続版 N=" << M << " から過去の版を選んで反転・作用・prod・split+merge を計 " << M << " 回 " << elapsed_ms(t0) << " ms、増えた節点 "
                  << (n1 - n0) << " 個（1 操作あたり約 " << (n1 - n0) / M << " 個）  (check " << chk % 1000 << ")\n";
    }
}

}  // namespace wblt_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace wblt_demo {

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
#define SHOW(expr, comment) wblt_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    wblt_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static std::pair<long long, long long> d_op(std::pair<long long, long long> a, std::pair<long long, long long> b) { return {a.first + b.first, a.second + b.second}; }
static std::pair<long long, long long> d_e() { return {0, 0}; }
static std::pair<long long, long long> d_map(long long f, std::pair<long long, long long> s) { return {s.first + f * s.second, s.second}; }
static long long d_comp(long long f, long long g) { return f + g; }
static long long d_id() { return 0; }
// 要素は (値, 1)。集約は (和, 個数)。作用は「区間に c を足す」
using Seq = WbltSeq<std::pair<long long, long long>, d_op, d_e, long long, d_map, d_comp, d_id, true>;
using SeqP = WbltSeqP<std::pair<long long, long long>, d_op, d_e, long long, d_map, d_comp, d_id, true>;
static std::pair<long long, long long> el(long long x) { return {x, 1}; }
template <class T>
static std::vector<long long> vals(const T& t) {
    std::vector<long long> r;
    for (const auto& p : t.to_vector()) r.push_back(p.first);
    return r;
}

static void demo() {
    banner("WBLT（ds_wblt） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  WbltSeq<S, op, e, F, mapping, composition, id, kCommutative, kPersistent> t / WbltSeqNoAct<S, op, e, kCommutative, kPersistent> / WbltSeqP<...>（永続版）\n"
              << "  t(n) / t(vector<S>) / size / empty / insert / push_back / push_front / erase(pos) / erase(l, r) / get / set\n"
              << "  prod / all_prod / apply(l, r, f) / apply(pos, f) / apply_all / reverse / reverse_all / split / merge / to_vector / copy / clear\n"
              << "  is_balanced（検査用）/ node_count / reset_pool\n"
              << "  ここでは S = (和, 個数)、F = 「足す数」の例（op が可換なので kCommutative = true）\n";

    api("【1】 Seq t(vector<S>) / push_back(x) / push_front(x) / insert(pos, x) / to_vector()", "— / — / — / — / vector<S>", "構築 / 末尾に追加 / 先頭に追加 / pos 番目に挿入 / 全要素", "O(N) / O(log N) / O(log N) / O(log N) / O(N)");
    RUN(Seq t(std::vector<std::pair<long long, long long>>{el(10), el(20), el(30)}));
    RUN(t.push_back(el(40)); t.push_front(el(5)); t.insert(2, el(15)));
    SHOW(vals(t), "5 10 15 20 30 40 になる");
    SHOW(t.size(), "要素数");

    api("【2】 get(pos) / set(pos, x) / erase(pos) / erase(l, r)", "S / — / S / —", "k 番目の値 / 値を置き換える / 削除して値を返す / 区間削除", "O(log N)");
    SHOW(t.get(2).first, "2 番目（0 始まり）");
    RUN(t.set(2, el(100)));
    SHOW(t.erase(0).first, "先頭を削除して返す");
    RUN(t.erase(1, 3));
    SHOW(vals(t), "[10, 100, 20, 30, 40] から [1, 3) を消した");

    api("【3】 prod(l, r) / all_prod() / apply(l, r, f) / apply(pos, f) / apply_all(f)", "S / S / — / — / —", "[l, r) の集約（和, 個数）/ 全体の集約 / 区間に f を作用", "O(log N)");
    RUN(Seq u(std::vector<std::pair<long long, long long>>{el(1), el(2), el(3), el(4), el(5)}));
    SHOW(u.prod(1, 4), "2 + 3 + 4 = 9、3 個");
    RUN(u.apply(1, 4, 10));
    SHOW(u.prod(1, 4).first, "各要素に 10 を足したので 39");
    RUN(u.apply(0, 100); u.apply_all(1000));
    SHOW(vals(u), "0 番目に 100、全体に 1000 を足した");
    SHOW(u.all_prod().first, "全体の和");

    api("【4】 reverse(l, r) / reverse_all()", "void", "区間を反転（区間作用・集約とも正しく動く）", "O(log N)");
    RUN(Seq w(std::vector<std::pair<long long, long long>>{el(1), el(2), el(3), el(4), el(5), el(6)}));
    RUN(w.reverse(1, 5));
    SHOW(vals(w), "[1, 5) を反転");
    RUN(w.reverse_all());
    SHOW(vals(w), "全体を反転");

    api("【5】 auto v = t.split(k) / t.merge(v)", "Seq / —", "先頭 k 個を t に残して残りを返す / t の後ろに v をつなぐ（通常版は v が空になる）", "O(log N)");
    RUN(Seq a(std::vector<std::pair<long long, long long>>{el(1), el(2), el(3), el(4), el(5)}));
    RUN(Seq b = a.split(2));
    SHOW(vals(a), "先頭 2 個");
    SHOW(vals(b), "残り");
    RUN(b.merge(a));
    SHOW(vals(b), "順番を入れ替えて連結（切って後ろに回す）");
    SHOW(a.empty(), "merge した側は空になる");

    api("【6】 永続版 SeqP：コピーは O(1)（版を共有）。過去の版は変わらない / 自分自身との連結もできる", "SeqP", "コピーして操作しても元は変わらない。節点は減らないので回数に注意", "O(log N) / コピー O(1)");
    RUN(SeqP p(std::vector<std::pair<long long, long long>>{el(1), el(2), el(3)}));
    RUN(SeqP q = p);
    RUN(q.apply_all(100); q.push_back(el(7)));
    SHOW(vals(p), "p は変わらない");
    SHOW(vals(q), "q だけ変わる");
    RUN(q.merge(q));
    SHOW(vals(q), "自分自身を連結して 2 倍の長さに");
    SHOW(q.is_balanced(), "平衡は崩れない");
    SHOW(SeqP::node_count() > 0, "使用中の節点数は node_count()（永続版は減らない）");

    api("【7】 copy() / clear() / WbltSeqNoAct / reset_pool()", "Seq / — / — / —", "複製（通常版はコピー代入が無いので copy()）/ 全削除 / 作用なし版 / 永続版の全解放（全部の木を捨てたあと）", "O(N) / O(N) / — / O(節点数)");
    RUN(Seq c = b.copy());
    RUN(c.push_back(el(99)));
    SHOW(b.size(), "複製なので b は変わらない");
    SHOW(c.size(), "");
    RUN(c.clear());
    SHOW(c.empty(), "");
    note("作用なしなら:  using T = WbltSeqNoAct<long long, sum_op, sum_e, true>;  （op = 和、e = 0 の関数を自分で用意する）");
}

}  // namespace wblt_demo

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
    wblt_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    wblt_test::benchmark();    // 速度計測
    wblt_demo::demo();         // 使い方デモ
    return 0;
}
