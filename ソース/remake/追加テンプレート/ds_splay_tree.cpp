// =============================================================================
//  Splay 木（列を持つ平衡二分木：挿入・削除・分割・連結・区間反転・区間集約・区間作用・k 番目）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  列（暗黙のキー）を Splay 木で持つ。位置で挿入・削除でき、区間 [l, r) の集約（モノイド）・区間作用（遅延）・反転ができる。
//  集約と作用は ACL の lazy_segtree と同じ形のテンプレート引数 <S, op, e, F, mapping, composition, id> で渡す
//  （op は非可換でもよい。反転があっても正しく動くよう、逆順の集約も持つ。op が可換なら最後の引数 true で省ける）
//    例: 「列の区間反転・区間加算・区間和／区間 min」「列の切り貼り（切って別の位置に連結）」「配列の i 番目の削除と挿入」
//
//  機能一覧（S = 要素の型。位置は 0 始まり、区間は [l, r)）                                       計算量（ならし）
//    SplayTreeSeq<S, op, e, F, mapping, composition, id, kCommutative=false> t   空の列
//    SplayTreeSeqNoAct<S, op, e, kCommutative=false> t       作用なし版（F を使わない。区間集約・反転・分割・連結だけ使う）
//    t(n) / t(vector<S>)                  e() が n 個 / 配列から構築                              O(n)
//    t.size() / t.empty()                 要素数 / 空か                                           O(1)
//    t.insert(pos, x)                     pos 番目に x を挿入（0 <= pos <= size）                  O(log N)
//    t.push_back(x) / t.push_front(x)     末尾 / 先頭に追加                                        O(log N)
//    t.erase(pos)                         pos 番目を削除して、その値を返す                           O(log N)
//    t.erase(l, r)                        [l, r) を削除                                           O(log N)
//    t.get(pos) / t.set(pos, x)           pos 番目の値 / 値を x にする（k 番目の取得）               O(log N)
//    t.prod(l, r)                         op で [l, r) を左から畳んだ値（空区間は e()）              O(log N)
//    t.all_prod()                         全体の集約                                              O(1)
//    t.apply(l, r, f) / t.apply(pos, f) / t.apply_all(f)    区間（1 点・全体）に作用 f              O(log N)
//    t.reverse(l, r) / t.reverse_all()    区間（全体）を反転                                        O(log N) / O(1)
//    auto u = t.split(k)                  t を先頭 k 個にして、残り（[k, size)）を u に返す          O(log N)
//    t.merge(u)                           t の後ろに u をつなぐ（u は空になる。u に std::move も可）  O(log N)
//    t.to_vector() / t.copy()             全要素を vector で / 複製（O(N)。コピー代入は無いので copy() を使う）
//    t.clear()                            全削除（ノードは再利用される）                           O(N)
//
//  注意: 全部の木が 1 つのノードプールを共有する（型ごと）ので、split / merge で別の木に移せる。同じ木を自分自身に merge しない。
//        get / prod なども木の形を変える（splay する）ので const ではない。op と mapping は mapping(f, op(a, b)) == op(mapping(f, a), mapping(f, b)) を満たすこと
//        （ACL の lazy_segtree と同じ条件）。再帰は構築時の深さ O(log N) のみで、他は非再帰（列が一直線に伸びても大丈夫）
//        あふれは S・F の型の責任（和なら long long、mod なら自前の型）
//  速さの目安: N = 2×10^5 で、非可換な集約+アフィン作用の列に 反転・作用・prod・get を計 2×10^5 回 約 0.6 秒、min+加算で 約 0.45 秒、
//          insert 2×10^5 回 + erase 10^5 回 + split/merge 10^5 回 約 0.45 秒（定数は大きめ。区間反転が不要で作用だけなら遅延セグ木のほうが速い）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    splay_test::random_test()  … vector での愚直解（反転・作用・分割・連結を混ぜた操作列）との突き合わせ
//    splay_test::benchmark()    … 速度計測
//    splay_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace splay_internal {
template <class S>
S no_mapping(char, S s) { return s; }
inline char no_composition(char, char) { return 0; }
inline char no_id() { return 0; }
}  // namespace splay_internal

template <class S, S (*op)(S, S), S (*e)(), class F, S (*mapping)(F, S), F (*composition)(F, F), F (*id)(), bool kCommutative = false>
class SplayTreeSeq {
    struct Node {
        int ch[2], p, sz;
        S val, prod, rprod;  // rprod は部分木を逆順に並べたときの集約（kCommutative のときは使わない）
        F lz;
        bool rev, has;
        Node(const S& v, const F& f) : ch{0, 0}, p(0), sz(1), val(v), prod(v), rprod(v), lz(f), rev(false), has(false) {}
    };
    static inline std::vector<Node> pool_;  // 0 番は番兵（sz = 0, prod = e()）
    static inline std::vector<int> free_;
    int root_ = 0;

    static void init_() {
        if (pool_.empty()) {
            pool_.emplace_back(e(), id());
            pool_[0].sz = 0;
        }
    }
    static int newnode_(const S& v) {
        if (!free_.empty()) {
            const int x = free_.back();
            free_.pop_back();
            pool_[x] = Node(v, id());
            return x;
        }
        pool_.emplace_back(v, id());
        return (int)pool_.size() - 1;
    }
    static void upd_(int x) {
        Node* t = pool_.data();
        Node& n = t[x];
        const Node& l = t[n.ch[0]];
        const Node& r = t[n.ch[1]];
        n.sz = l.sz + r.sz + 1;
        n.prod = op(op(l.prod, n.val), r.prod);
        if constexpr (!kCommutative) n.rprod = op(op(r.rprod, n.val), l.rprod);
    }
    static void apply_map_(int x, const F& f) {
        if (!x) return;
        Node& n = pool_[x];
        n.val = mapping(f, n.val);
        n.prod = mapping(f, n.prod);
        if constexpr (!kCommutative) n.rprod = mapping(f, n.rprod);
        n.lz = n.has ? composition(f, n.lz) : f;
        n.has = true;
    }
    static void apply_rev_(int x) {
        if (!x) return;
        Node& n = pool_[x];
        std::swap(n.ch[0], n.ch[1]);
        if constexpr (!kCommutative) std::swap(n.prod, n.rprod);
        n.rev = !n.rev;
    }
    static void push_(int x) {
        Node& n = pool_[x];
        if (n.rev) {
            apply_rev_(n.ch[0]);
            apply_rev_(n.ch[1]);
            n.rev = false;
        }
        if (n.has) {
            apply_map_(n.ch[0], n.lz);
            apply_map_(n.ch[1], n.lz);
            n.has = false;
        }
    }
    static void rotate_(int x) {
        Node* t = pool_.data();
        const int y = t[x].p, z = t[y].p;
        const int dx = t[y].ch[1] == x;
        const int b = t[x].ch[dx ^ 1];
        t[y].ch[dx] = b;
        if (b) t[b].p = y;
        t[x].ch[dx ^ 1] = y;
        t[y].p = x;
        t[x].p = z;
        if (z) t[z].ch[t[z].ch[1] == y] = x;
        upd_(y);
    }
    // x を goal の子まで持ち上げる（x から根までの push は済んでいること）
    static void splay_(int x, int goal) {
        Node* t = pool_.data();
        while (t[x].p != goal) {
            const int y = t[x].p, z = t[y].p;
            if (z != goal) rotate_((t[y].ch[1] == x) == (t[z].ch[1] == y) ? y : x);
            rotate_(x);
        }
        upd_(x);
    }
    // 部分木 x の中の k 番目を、push しながら探す
    static int descend_(int x, int k) {
        for (;;) {
            push_(x);
            const int l = pool_[x].ch[0];
            const int ls = pool_[l].sz;
            if (k < ls) {
                x = l;
            } else if (k == ls) {
                return x;
            } else {
                k -= ls + 1;
                x = pool_[x].ch[1];
            }
        }
    }
    int find_(int k) {  // k 番目を根にする
        const int x = descend_(root_, k);
        splay_(x, 0);
        return root_ = x;
    }
    // 部分木がちょうど [l, r) になっている節点を返す（0 <= l < r <= size）。更新したら fix_up_ を呼ぶ
    int seg_(int l, int r) {
        const int n = size();
        if (l == 0 && r == n) return root_;
        if (l == 0) {
            find_(r);
            return pool_[root_].ch[0];
        }
        find_(l - 1);
        if (r == n) return pool_[root_].ch[1];
        const int x = descend_(pool_[root_].ch[1], r - l);
        splay_(x, root_);
        return pool_[x].ch[0];
    }
    static void fix_up_(int t) {
        for (int y = pool_[t].p; y; y = pool_[y].p) upd_(y);
    }
    static int join_(int a, int b) {  // 根 a の列の後ろに根 b の列
        if (!a) return b;
        if (!b) return a;
        const int x = descend_(a, pool_[a].sz - 1);
        splay_(x, 0);
        pool_[x].ch[1] = b;
        pool_[b].p = x;
        upd_(x);
        return x;
    }
    static int build_(const std::vector<S>& a, int lo, int hi) {  // 深さ O(log N) の再帰
        if (lo >= hi) return 0;
        const int mid = (lo + hi) >> 1;
        const int x = newnode_(a[mid]);
        const int l = build_(a, lo, mid), r = build_(a, mid + 1, hi);
        pool_[x].ch[0] = l;
        pool_[x].ch[1] = r;
        if (l) pool_[l].p = x;
        if (r) pool_[r].p = x;
        upd_(x);
        return x;
    }

   public:
    SplayTreeSeq() { init_(); }
    explicit SplayTreeSeq(int n) {
        init_();
        root_ = build_(std::vector<S>(n, e()), 0, n);
    }
    explicit SplayTreeSeq(const std::vector<S>& a) {
        init_();
        root_ = build_(a, 0, (int)a.size());
    }
    SplayTreeSeq(const SplayTreeSeq&) = delete;
    SplayTreeSeq& operator=(const SplayTreeSeq&) = delete;
    SplayTreeSeq(SplayTreeSeq&& o) noexcept : root_(o.root_) { o.root_ = 0; }
    SplayTreeSeq& operator=(SplayTreeSeq&& o) noexcept {
        if (this != &o) {
            clear();
            root_ = o.root_;
            o.root_ = 0;
        }
        return *this;
    }
    ~SplayTreeSeq() { clear(); }

    int size() const { return pool_[root_].sz; }
    bool empty() const { return root_ == 0; }
    void clear() {
        std::vector<int> st;
        if (root_) st.push_back(root_);
        while (!st.empty()) {
            const int x = st.back();
            st.pop_back();
            if (pool_[x].ch[0]) st.push_back(pool_[x].ch[0]);
            if (pool_[x].ch[1]) st.push_back(pool_[x].ch[1]);
            free_.push_back(x);
        }
        root_ = 0;
    }
    void insert(int pos, const S& x) {
        const int n = size();
        const int nd = newnode_(x);
        if (pos >= n) {
            root_ = join_(root_, nd);
        } else if (pos <= 0) {
            pool_[nd].ch[1] = root_;
            pool_[root_].p = nd;
            upd_(nd);
            root_ = nd;
        } else {
            const int r = find_(pos);  // r の左 = [0, pos)
            const int l = pool_[r].ch[0];
            pool_[r].ch[0] = 0;
            pool_[nd].ch[0] = l;
            pool_[l].p = nd;
            pool_[nd].ch[1] = r;
            pool_[r].p = nd;
            upd_(r);
            upd_(nd);
            root_ = nd;
        }
    }
    void push_back(const S& x) { insert(size(), x); }
    void push_front(const S& x) { insert(0, x); }
    S erase(int pos) {
        const int r = find_(pos);
        const S v = pool_[r].val;
        const int l = pool_[r].ch[0], rr = pool_[r].ch[1];
        if (l) pool_[l].p = 0;
        if (rr) pool_[rr].p = 0;
        free_.push_back(r);
        root_ = join_(l, rr);
        return v;
    }
    void erase(int l, int r) {
        if (l >= r) return;
        const int t = seg_(l, r);
        const int pa = pool_[t].p;  // 親（根）から t を切り離す
        if (pa) {
            pool_[pa].ch[pool_[pa].ch[1] == t] = 0;
            upd_(pa);
            fix_up_(pa);
            pool_[t].p = 0;
        } else {
            root_ = 0;
        }
        std::vector<int> st{t};
        while (!st.empty()) {
            const int x = st.back();
            st.pop_back();
            if (pool_[x].ch[0]) st.push_back(pool_[x].ch[0]);
            if (pool_[x].ch[1]) st.push_back(pool_[x].ch[1]);
            free_.push_back(x);
        }
    }
    S get(int pos) { return pool_[find_(pos)].val; }
    void set(int pos, const S& x) {
        const int r = find_(pos);
        pool_[r].val = x;
        upd_(r);
    }
    S prod(int l, int r) {
        if (l >= r) return e();
        return pool_[seg_(l, r)].prod;
    }
    S all_prod() const { return pool_[root_].prod; }
    void apply(int l, int r, const F& f) {
        if (l >= r) return;
        const int t = seg_(l, r);
        apply_map_(t, f);
        fix_up_(t);
    }
    void apply(int pos, const F& f) { apply(pos, pos + 1, f); }
    void apply_all(const F& f) { apply_map_(root_, f); }
    void reverse(int l, int r) {
        if (r - l <= 1) return;
        const int t = seg_(l, r);
        apply_rev_(t);
        fix_up_(t);
    }
    void reverse_all() { apply_rev_(root_); }
    SplayTreeSeq split(int k) {  // 先頭 k 個を残し、残りを返す
        SplayTreeSeq res;
        if (k >= size()) return res;
        if (k <= 0) {
            res.root_ = root_;
            root_ = 0;
            return res;
        }
        const int r = find_(k);
        const int l = pool_[r].ch[0];
        pool_[l].p = 0;
        pool_[r].ch[0] = 0;
        upd_(r);
        res.root_ = r;
        root_ = l;
        return res;
    }
    void merge(SplayTreeSeq& o) {
        if (this == &o) return;
        root_ = join_(root_, o.root_);
        o.root_ = 0;
    }
    void merge(SplayTreeSeq&& o) { merge(o); }
    std::vector<S> to_vector() {
        std::vector<S> res;
        res.reserve(size());
        std::vector<int> st;
        int x = root_;
        while (x || !st.empty()) {
            while (x) {
                push_(x);
                st.push_back(x);
                x = pool_[x].ch[0];
            }
            x = st.back();
            st.pop_back();
            res.push_back(pool_[x].val);
            x = pool_[x].ch[1];
        }
        return res;
    }
    SplayTreeSeq copy() { return SplayTreeSeq(to_vector()); }
};
template <class S, S (*op)(S, S), S (*e)(), bool kCommutative = false>
using SplayTreeSeqNoAct = SplayTreeSeq<S, op, e, char, splay_internal::no_mapping<S>, splay_internal::no_composition, splay_internal::no_id, kCommutative>;
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace splay_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define SP_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[ds_splay_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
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
using HSeq = SplayTreeSeq<HS, hs_op, hs_e, Aff, hs_map, aff_comp, aff_id>;

// ---- 可換（min）+ 区間加算 ----
static ll mn_op(ll a, ll b) { return std::min(a, b); }
static ll mn_e() { return (ll)4e18; }
static ll mn_map(ll f, ll s) { return s >= (ll)4e18 ? s : s + f; }
static ll add_comp(ll f, ll g) { return f + g; }
static ll add_id() { return 0; }
using MSeq = SplayTreeSeq<ll, mn_op, mn_e, ll, mn_map, add_comp, add_id, true>;

// ---- 作用なし（和）----
static ll sum_op(ll a, ll b) { return a + b; }
static ll sum_e() { return 0; }
using PSeq = SplayTreeSeqNoAct<ll, sum_op, sum_e, true>;

static ll cases;

static HS naive_prod(const std::vector<ull>& v, int l, int r) {
    HS s = hs_e();
    for (int i = l; i < r; ++i) s = hs_op(s, leaf(v[i]));
    return s;
}
static bool same(HSeq& t, const std::vector<ull>& v) {
    std::vector<HS> a = t.to_vector();
    if (a.size() != v.size() || (int)v.size() != t.size()) return false;
    for (size_t i = 0; i < v.size(); ++i)
        if (!(a[i] == leaf(v[i]))) return false;
    return t.all_prod() == naive_prod(v, 0, (int)v.size());
}

// 非可換集約 + アフィン作用 + 反転 + 分割・連結 を混ぜた操作列
static void test_hash(std::mt19937_64& rng, int maxN, int ops) {
    HSeq t;
    std::vector<ull> v;
    const int n0 = (int)rnd(rng, 0, maxN);
    if (rng() & 1) {
        std::vector<HS> a;
        for (int i = 0; i < n0; ++i) v.push_back((ull)rnd(rng, 0, MOD - 1)), a.push_back(leaf(v.back()));
        t = HSeq(a);
    } else {
        for (int i = 0; i < n0; ++i) {
            v.push_back((ull)rnd(rng, 0, MOD - 1));
            if (rng() & 1) t.push_back(leaf(v.back()));
            else t.insert((int)v.size() - 1, leaf(v.back()));
        }
    }
    SP_CHECK(same(t, v));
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
            SP_CHECK(t.erase(pos) == leaf(v[pos]));
            v.erase(v.begin() + pos);
        } else if (k == 3 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            SP_CHECK(t.get(pos) == leaf(v[pos]));
            if (rng() & 1) {
                const ull x = (ull)rnd(rng, 0, MOD - 1);
                t.set(pos, leaf(x));
                v[pos] = x;
            }
        } else if (k == 4 || k == 5) {
            SP_CHECK(t.prod(l, r) == naive_prod(v, l, r));
        } else if (k == 6 || k == 7) {
            Aff f{(ull)rnd(rng, 0, 3) == 0 ? 0 : (ull)rnd(rng, 0, MOD - 1), (ull)rnd(rng, 0, MOD - 1)};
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
            HSeq u = t.split(pos);
            SP_CHECK(t.size() == pos && u.size() == n - pos);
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
                SP_CHECK(u.empty());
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
            SP_CHECK(same(t, v));
            HSeq c = t.copy();
            SP_CHECK(same(c, v));
        }
        SP_CHECK(t.size() == (int)v.size());
        ++cases;
    }
    SP_CHECK(same(t, v));
}

// 可換（min）+ 区間加算
static void test_min(std::mt19937_64& rng, int maxN, int ops) {
    MSeq t;
    std::vector<ll> v;
    const int n0 = (int)rnd(rng, 0, maxN);
    for (int i = 0; i < n0; ++i) v.push_back(rnd(rng, -20, 20));
    t = MSeq(v);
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
            SP_CHECK(t.erase(pos) == v[pos]);
            v.erase(v.begin() + pos);
        } else if (k == 2 || k == 3) {
            ll m = mn_e();
            for (int i = l; i < r; ++i) m = std::min(m, v[i]);
            SP_CHECK(t.prod(l, r) == m);
        } else if (k == 4) {
            const ll f = rnd(rng, -5, 5);
            t.apply(l, r, f);
            for (int i = l; i < r; ++i) v[i] += f;
        } else if (k == 5) {
            t.reverse(l, r);
            std::reverse(v.begin() + l, v.begin() + r);
        } else if (k == 6) {
            const int pos = (int)rnd(rng, 0, n);
            MSeq u = t.split(pos);
            std::vector<ll> a(v.begin(), v.begin() + pos), b(v.begin() + pos, v.end());
            u.merge(t);  // 前後を入れ替える
            t = std::move(u);
            b.insert(b.end(), a.begin(), a.end());
            v = b;
        } else if (k == 7 && n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            SP_CHECK(t.get(pos) == v[pos]);
        } else {
            std::vector<ll> a = t.to_vector();
            SP_CHECK(a == v);
            ll m = mn_e();
            for (ll x : v) m = std::min(m, x);
            SP_CHECK(t.all_prod() == m);
        }
        SP_CHECK(t.size() == (int)v.size());
        ++cases;
    }
    SP_CHECK(t.to_vector() == v);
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
            SP_CHECK(t.erase(pos) == v[pos]);
            v.erase(v.begin() + pos);
        } else if (k == 2) {
            ll s = 0;
            for (int i = l; i < r; ++i) s += v[i];
            SP_CHECK(t.prod(l, r) == s);
        } else if (k == 3) {
            t.reverse(l, r);
            std::reverse(v.begin() + l, v.begin() + r);
        } else if (n > 0) {
            const int pos = (int)rnd(rng, 0, n - 1);
            const ll x = rnd(rng, -100, 100);
            t.set(pos, x);
            v[pos] = x;
            SP_CHECK(t.get(pos) == x);
        }
        SP_CHECK(t.size() == (int)v.size());
        ++cases;
    }
    SP_CHECK(t.to_vector() == v);
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    cases = 0;
    // 空・1 要素・小さい列を大量に
    for (int it = 0; it < 300 * TEST_SCALE; ++it) test_hash(rng, (int)rnd(rng, 0, 3), 30);
    for (int it = 0; it < 300 * TEST_SCALE; ++it) test_hash(rng, 12, 60);
    for (int it = 0; it < 40 * TEST_SCALE; ++it) test_hash(rng, 120, 150);
    for (int it = 0; it < 100 * TEST_SCALE; ++it) test_min(rng, 30, 60);
    for (int it = 0; it < 50 * TEST_SCALE; ++it) test_plain(rng, 40, 60);
    test_hash(rng, 1500, 2000 * TEST_SCALE);
    // 一直線に伸びる列（深さ N の木でも落ちない）
    {
        const int N = TEST_SCALE == 1 ? 20000 : 200000;
        PSeq t;
        for (int i = 0; i < N; ++i) t.push_back(i);
        SP_CHECK(t.size() == N);
        SP_CHECK(t.get(0) == 0 && t.get(N - 1) == N - 1 && t.get(N / 2) == N / 2);
        SP_CHECK(t.prod(0, N) == (ll)N * (N - 1) / 2);
        PSeq s;
        for (int i = 0; i < N; ++i) s.push_front(i);
        SP_CHECK(s.get(0) == N - 1 && s.prod(1, N) == (ll)N * (N - 1) / 2 - (N - 1));
        cases += 8;
    }
    std::cout << "[ds_splay_tree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_splay_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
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
        std::cout << "[ds_splay_tree] benchmark: 非可換+アフィン作用 N=" << N << " 構築 + 反転・作用・prod・get を計 " << N << " 回 " << elapsed_ms(t0) << " ms\n";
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
        std::cout << "[ds_splay_tree] benchmark: min+加算 N=" << N << " 反転・作用・prod を計 " << N << " 回 " << elapsed_ms(t0) << " ms\n";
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
        std::cout << "[ds_splay_tree] benchmark: insert " << N << " 回 + erase " << N / 2 << " 回 + split/merge " << N / 2 << " 回 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
}

}  // namespace splay_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace splay_demo {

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
#define SHOW(expr, comment) splay_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    splay_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static std::pair<long long, long long> d_op(std::pair<long long, long long> a, std::pair<long long, long long> b) { return {a.first + b.first, a.second + b.second}; }
static std::pair<long long, long long> d_e() { return {0, 0}; }
static std::pair<long long, long long> d_map(long long f, std::pair<long long, long long> s) { return {s.first + f * s.second, s.second}; }
static long long d_comp(long long f, long long g) { return f + g; }
static long long d_id() { return 0; }
// 要素は (値, 1)。集約は (和, 個数)。作用は「区間に c を足す」
using Seq = SplayTreeSeq<std::pair<long long, long long>, d_op, d_e, long long, d_map, d_comp, d_id, true>;
static std::pair<long long, long long> el(long long x) { return {x, 1}; }
static std::vector<long long> vals(Seq& t) {
    std::vector<long long> r;
    for (const auto& p : t.to_vector()) r.push_back(p.first);
    return r;
}

static void demo() {
    banner("Splay 木（ds_splay_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  SplayTreeSeq<S, op, e, F, mapping, composition, id, kCommutative> t / SplayTreeSeqNoAct<S, op, e, kCommutative>\n"
              << "  t(n) / t(vector<S>) / size / empty / insert / push_back / push_front / erase(pos) / erase(l, r) / get / set\n"
              << "  prod / all_prod / apply(l, r, f) / apply(pos, f) / apply_all / reverse / reverse_all / split / merge / to_vector / copy / clear\n"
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

    api("【4】 reverse(l, r) / reverse_all()", "void", "区間を反転（区間作用・集約とも正しく動く）", "O(log N) / O(1)");
    RUN(Seq w(std::vector<std::pair<long long, long long>>{el(1), el(2), el(3), el(4), el(5), el(6)}));
    RUN(w.reverse(1, 5));
    SHOW(vals(w), "[1, 5) を反転");
    RUN(w.reverse_all());
    SHOW(vals(w), "全体を反転");

    api("【5】 auto v = t.split(k) / t.merge(v)", "Seq / —", "先頭 k 個を t に残して残りを返す / t の後ろに v をつなぐ（v は空になる）", "O(log N)");
    RUN(Seq a(std::vector<std::pair<long long, long long>>{el(1), el(2), el(3), el(4), el(5)}));
    RUN(Seq b = a.split(2));
    SHOW(vals(a), "先頭 2 個");
    SHOW(vals(b), "残り");
    RUN(b.merge(a));
    SHOW(vals(b), "順番を入れ替えて連結（切って後ろに回す）");
    SHOW(a.empty(), "merge した側は空になる");

    api("【6】 copy() / clear() / SplayTreeSeqNoAct", "Seq / — / —", "複製（コピー代入は無い）/ 全削除 / 作用なし版（F の関数を渡さなくてよい）", "O(N)");
    RUN(Seq c = b.copy());
    RUN(c.push_back(el(99)));
    SHOW(b.size(), "複製なので b は変わらない");
    SHOW(c.size(), "");
    RUN(c.clear());
    SHOW(c.empty(), "");
    note("作用なしなら:  using T = SplayTreeSeqNoAct<long long, sum_op, sum_e, true>;  （op = 和、e = 0 の関数を自分で用意する）");
}

}  // namespace splay_demo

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
    splay_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    splay_test::benchmark();    // 速度計測
    splay_demo::demo();         // 使い方デモ
    return 0;
}
