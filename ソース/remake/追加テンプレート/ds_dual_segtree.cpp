// =============================================================================
//  双対セグメント木（区間に作用を適用・1 点の作用を取る。作用は非可換でもよい）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  遅延セグメント木から「区間の積」を取り除いたもの。区間 [l, r) に作用 f を適用し、あとで各要素に溜まった作用を 1 点ずつ取り出す。
//  作用の型 F と composition(f, g)（= f ∘ g：先に g、あとに f を適用した合成）、恒等作用 id() を ACL の segtree と同じ形でテンプレート引数に渡す。
//    ★ 合成順: apply(l, r, f) のとき、各要素の作用 a_i は a_i ← composition(f, a_i) になる（あとから来た作用 f が外側）。
//      get(i) は「最初の apply が一番内側、最後の apply が一番外側」で合成した作用を返す。
//  出来合いの作用（Act*）と、元の配列に作用をかけた値を返す ValueDualSegTree<Act> もある。
//    例: 区間代入・区間加算・区間 chmin/chmax・区間アフィン変換をまとめてやって最後に全要素を出す、
//        クエリを後ろから見て「最後に代入された値」を取る（ACL の lazy_segtree より軽い）
//
//  機能一覧（添字は 0 始まり・区間は [l, r)）                                                   計算量
//    DualSegTree<F, composition, id> t(n)   n 個の要素すべてに恒等作用 id() を持つ木           O(N)
//    t.apply(l, r, f)                       [l, r) の各要素に作用 f を適用（合成順は上の ★）    O(log N)
//    t.get(i)                               要素 i に溜まった作用（F 型）を返す                 O(log N)
//    t.set(i, f)                            要素 i の作用を f に置き換える                      O(log N)
//    t.all()                                全要素の作用を vector<F> で返す                    O(N)
//    t.size()                               要素数
//
//    出来合いの作用（どれも f(x) で値 x に作用させる。id() は恒等）
//      ActAssign{has, v}       x → v（代入。has = false なら恒等）       ActAssign::set_to(v) で作る
//      ActAdd{v}               x → x + v
//      ActChmin{v} / ActChmax{v}   x → min(x, v) / max(x, v)（恒等は v = LLONG_MAX / LLONG_MIN）
//      ActAffine{b, c}         x → b·x + c（long long。途中であふれない範囲で使う）
//      ActAffineMod<MOD>{b, c} x → (b·x + c) mod MOD（0 ≤ x, b, c < MOD < 2^31）
//    ValueDualSegTree<Act> v(a)   配列 a（vector<long long>）に作用をかけていく
//      v.apply(l, r, f) O(log N) ／ v.get(i)（作用後の値）O(log N) ／ v.set(i, x)（要素 i を x に戻す）O(log N) ／ v.all() O(N) ／ v.size()
//
//  注意: 作用の合成が O(1) であること。値の更新と取り出しの順は自由（apply と get は何度混ぜてもよい）。
//        範囲外の l, r は禁止（0 ≤ l ≤ r ≤ n）。l == r は何もしない。
//  速さの目安: N = 2×10^5 で ActAffineMod の apply と get を 2×10^5 回ずつ 約 0.33 秒（ランダムな区間・点）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dseg_test::random_test()  … 文字列連結（非可換）・各出来合いの作用を愚直な配列操作と突き合わせ
//    dseg_test::benchmark()    … 速度計測
//    dseg_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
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
template <class F, F (*composition)(F, F), F (*id)()>
struct DualSegTree {
    DualSegTree() : DualSegTree(0) {}
    explicit DualSegTree(int n) : n_(n) {
        while ((1 << log_) < n_) ++log_;
        size_ = 1 << log_;
        tag_.assign(2 * size_, id());
    }
    int size() const { return n_; }
    void apply(int l, int r, F f) {  // [l, r) に f を適用（f が外側）
        if (l >= r) return;
        l += size_, r += size_;
        for (int i = log_; i >= 1; --i) {
            if (((l >> i) << i) != l) push(l >> i);
            if (((r >> i) << i) != r) push((r - 1) >> i);
        }
        while (l < r) {
            if (l & 1) tag_[l] = composition(f, tag_[l]), ++l;
            if (r & 1) --r, tag_[r] = composition(f, tag_[r]);
            l >>= 1, r >>= 1;
        }
    }
    F get(int i) const {  // 葉から根へ。親の作用のほうが新しい
        i += size_;
        F res = tag_[i];
        for (i >>= 1; i >= 1; i >>= 1) res = composition(tag_[i], res);
        return res;
    }
    void set(int i, F f) {
        i += size_;
        for (int d = log_; d >= 1; --d) push(i >> d);
        tag_[i] = f;
    }
    std::vector<F> all() {
        for (int k = 1; k < size_; ++k) push(k);
        return std::vector<F>(tag_.begin() + size_, tag_.begin() + size_ + n_);
    }

   private:
    int n_, log_ = 0, size_;
    std::vector<F> tag_;
    void push(int k) {
        tag_[2 * k] = composition(tag_[k], tag_[2 * k]);
        tag_[2 * k + 1] = composition(tag_[k], tag_[2 * k + 1]);
        tag_[k] = id();
    }
};

// ---- 出来合いの作用（compose(f, g) = f ∘ g、id() = 恒等） ----
struct ActAssign {
    bool has = false;
    long long v = 0;
    static ActAssign set_to(long long v) { return {true, v}; }
    static ActAssign compose(ActAssign f, ActAssign g) { return f.has ? f : g; }
    static ActAssign id() { return {false, 0}; }
    long long operator()(long long x) const { return has ? v : x; }
};
struct ActAdd {
    long long v = 0;
    static ActAdd compose(ActAdd f, ActAdd g) { return {f.v + g.v}; }
    static ActAdd id() { return {0}; }
    long long operator()(long long x) const { return x + v; }
};
struct ActChmin {
    long long v = LLONG_MAX;
    static ActChmin compose(ActChmin f, ActChmin g) { return {std::min(f.v, g.v)}; }
    static ActChmin id() { return {LLONG_MAX}; }
    long long operator()(long long x) const { return std::min(x, v); }
};
struct ActChmax {
    long long v = LLONG_MIN;
    static ActChmax compose(ActChmax f, ActChmax g) { return {std::max(f.v, g.v)}; }
    static ActChmax id() { return {LLONG_MIN}; }
    long long operator()(long long x) const { return std::max(x, v); }
};
struct ActAffine {  // x → b·x + c
    long long b = 1, c = 0;
    static ActAffine compose(ActAffine f, ActAffine g) { return {f.b * g.b, f.b * g.c + f.c}; }
    static ActAffine id() { return {1, 0}; }
    long long operator()(long long x) const { return b * x + c; }
};
template <long long MOD>
struct ActAffineMod {  // x → (b·x + c) mod MOD
    long long b = 1, c = 0;
    static ActAffineMod compose(ActAffineMod f, ActAffineMod g) { return {f.b * g.b % MOD, (f.b * g.c + f.c) % MOD}; }
    static ActAffineMod id() { return {1, 0}; }
    long long operator()(long long x) const { return (b * x + c) % MOD; }
};

// 配列 a に作用をかけていく（get は作用後の値）
template <class Act>
struct ValueDualSegTree {
    ValueDualSegTree() : ValueDualSegTree(std::vector<long long>()) {}
    explicit ValueDualSegTree(const std::vector<long long>& a) : a_(a), t_((int)a.size()) {}
    int size() const { return (int)a_.size(); }
    void apply(int l, int r, Act f) { t_.apply(l, r, f); }
    long long get(int i) const { return t_.get(i)(a_[i]); }
    void set(int i, long long x) { a_[i] = x, t_.set(i, Act::id()); }  // 要素 i を値 x にし、作用を捨てる
    std::vector<long long> all() {
        const std::vector<Act> f = t_.all();
        std::vector<long long> res(a_.size());
        for (size_t i = 0; i < a_.size(); ++i) res[i] = f[i](a_[i]);
        return res;
    }

   private:
    std::vector<long long> a_;
    DualSegTree<Act, Act::compose, Act::id> t_;
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dseg_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DSEG_CHECK(...)                                                                          \
    do {                                                                                         \
        if (!(__VA_ARGS__)) {                                                                    \
            std::cerr << "[ds_dual_segtree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                        \
        }                                                                                        \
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

// 非可換な作用: 文字列の連結（composition(f, g) = f + g。あとから来た作用が左）
static std::string cat(std::string f, std::string g) { return f + g; }
static std::string cat_id() { return std::string(); }

// 出来合いの作用 Act の検査。gen: 乱数 → 作用、ap: (作用, 値) → 値（愚直。Act::operator() は使わない）
template <class Act, class Gen, class Ap>
static void test_value(std::mt19937_64& rng, Gen gen, Ap ap, ll lo, ll hi, int iters, ll& cases) {
    for (int it = 0; it < iters; ++it) {
        const int n = (int)rnd(rng, 0, 14);
        std::vector<ll> a(n);
        for (auto& x : a) x = rnd(rng, lo, hi);
        ValueDualSegTree<Act> v(a);
        DSEG_CHECK(v.size() == n);
        const int ops = (int)rnd(rng, 1, 25);
        for (int t = 0; t < ops; ++t) {
            const int k = (int)rnd(rng, 0, 9);
            if (k <= 5) {
                int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
                if (l > r) std::swap(l, r);
                const Act f = rnd(rng, 0, 9) == 0 ? Act::id() : gen(rng);
                v.apply(l, r, f);
                for (int i = l; i < r; ++i) a[i] = ap(f, a[i]);
            } else if (k == 6 && n > 0) {
                const int i = (int)rnd(rng, 0, n - 1);
                const ll x = rnd(rng, lo, hi);
                v.set(i, x);
                a[i] = x;
            } else if (k == 7) {
                DSEG_CHECK(v.all() == a);
                ++cases;
            }
            for (int i = 0; i < n; ++i) DSEG_CHECK(v.get(i) == a[i]);
            ++cases;
        }
        DSEG_CHECK(v.all() == a);
        ++cases;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) 非可換（文字列連結）: 各要素の文字列は「あとの apply が左」になるはず
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 20);
        DualSegTree<std::string, cat, cat_id> t(n);
        std::vector<std::string> a(n);
        DSEG_CHECK(t.size() == n);
        const int ops = (int)rnd(rng, 1, 30);
        for (int q = 0; q < ops; ++q) {
            const int k = (int)rnd(rng, 0, 9);
            const std::string f(1, (char)('a' + rnd(rng, 0, 25)));
            if (k <= 5) {
                int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
                if (l > r) std::swap(l, r);
                t.apply(l, r, f);
                for (int i = l; i < r; ++i) a[i] = f + a[i];
            } else if (k == 6 && n > 0) {
                const int i = (int)rnd(rng, 0, n - 1);
                t.set(i, f);
                a[i] = f;
            } else if (k == 7) {
                DSEG_CHECK(t.all() == a);
                ++cases;
            }
            for (int i = 0; i < n; ++i) DSEG_CHECK(t.get(i) == a[i]);
            ++cases;
        }
        DSEG_CHECK(t.all() == a);
        ++cases;
    }
    // (2) 出来合いの作用
    const int it2 = 150 * TEST_SCALE;
    test_value<ActAssign>(
        rng, [](std::mt19937_64& g) { return ActAssign::set_to(rnd(g, -50, 50)); }, [](const ActAssign& f, ll x) { return f.has ? f.v : x; }, -50, 50, it2, cases);
    test_value<ActAdd>(
        rng, [](std::mt19937_64& g) { return ActAdd{rnd(g, -50, 50)}; }, [](const ActAdd& f, ll x) { return x + f.v; }, -50, 50, it2, cases);
    test_value<ActChmin>(
        rng, [](std::mt19937_64& g) { return ActChmin{rnd(g, -50, 50)}; }, [](const ActChmin& f, ll x) { return x < f.v ? x : f.v; }, -50, 50, it2, cases);
    test_value<ActChmax>(
        rng, [](std::mt19937_64& g) { return ActChmax{rnd(g, -50, 50)}; }, [](const ActChmax& f, ll x) { return x > f.v ? x : f.v; }, -50, 50, it2, cases);
    test_value<ActAffine>(
        rng, [](std::mt19937_64& g) { return ActAffine{rnd(g, -2, 2), rnd(g, -5, 5)}; }, [](const ActAffine& f, ll x) { return f.b * x + f.c; }, -5, 5, it2, cases);
    {
        constexpr ll MOD = 1000000007LL;
        test_value<ActAffineMod<MOD>>(
            rng, [](std::mt19937_64& g) { return ActAffineMod<MOD>{rnd(g, 0, MOD - 1), rnd(g, 0, MOD - 1)}; },
            [](const ActAffineMod<MOD>& f, ll x) { return (ll)(((__int128)f.b * x + f.c) % MOD); }, 0, MOD - 1, it2, cases);
    }
    std::cout << "[ds_dual_segtree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_dual_segtree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    const auto t0 = std::chrono::steady_clock::now();
    using Aff = ActAffineMod<998244353LL>;
    std::vector<ll> a(N);
    for (auto& x : a) x = rnd(rng, 0, 998244352);
    ValueDualSegTree<Aff> v(a);
    ll chk = 0;
    for (int q = 0; q < N; ++q) {
        int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N);
        if (l > r) std::swap(l, r);
        v.apply(l, r, Aff{rnd(rng, 0, 998244352), rnd(rng, 0, 998244352)});
        chk += v.get((int)rnd(rng, 0, N - 1));
    }
    std::cout << "[ds_dual_segtree] benchmark: ActAffineMod の apply と get を " << N << " 回ずつ " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace dseg_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dseg_demo {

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
#define SHOW(expr, comment) dseg_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    dseg_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("双対セグメント木（ds_dual_segtree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  DualSegTree<F, composition, id> t(n): apply(l, r, f) / get(i) / set(i, f) / all() / size()\n"
              << "  作用: ActAssign / ActAdd / ActChmin / ActChmax / ActAffine / ActAffineMod<MOD>\n"
              << "  ValueDualSegTree<Act> v(a): apply(l, r, f) / get(i) / set(i, x) / all() / size()\n"
              << "  合成順: あとから apply した作用が外側（composition(新, 古)）\n";

    using Add = ActAdd;
    api("【1】 ValueDualSegTree<ActAdd> ： apply(l, r, f) / get(i) / all()", "void / long long / vector", "区間加算 / 作用後の値 / 全要素", "O(log N) / O(log N) / O(N)");
    RUN(ValueDualSegTree<Add> v(std::vector<long long>{1, 2, 3, 4, 5}));
    RUN(v.apply(1, 4, Add{10}));
    RUN(v.apply(0, 3, Add{100}));
    SHOW(v.get(2), "3 + 10 + 100");
    SHOW(v.all(), "[1,2,3,4,5] に [1,4) へ +10、[0,3) へ +100");
    SHOW(v.size(), "要素数");

    using Asg = ActAssign;
    api("【2】 ActAssign / ActChmin / ActChmax ： 区間代入・区間 chmin・区間 chmax", "—", "あとから来た作用が外側（あとの代入が勝つ）", "O(log N)");
    RUN(ValueDualSegTree<Asg> w(std::vector<long long>{0, 0, 0, 0, 0, 0}));
    RUN(w.apply(0, 6, Asg::set_to(7)); w.apply(2, 4, Asg::set_to(1)));
    SHOW(w.all(), "全部 7 にしたあと [2,4) を 1 に");
    RUN(ValueDualSegTree<ActChmin> c1(std::vector<long long>{5, 1, 9, 4}));
    RUN(c1.apply(0, 4, ActChmin{4}));
    SHOW(c1.all(), "min(x, 4)");
    RUN(ValueDualSegTree<ActChmax> c2(std::vector<long long>{5, 1, 9, 4}));
    RUN(c2.apply(1, 3, ActChmax{6}));
    SHOW(c2.all(), "[1,3) だけ max(x, 6)");
    RUN(w.set(0, 42));
    SHOW(w.get(0), "set(i, x) で要素 i を x に戻す（作用は捨てる）");

    api("【3】 ActAffine / ActAffineMod<MOD> ： 区間アフィン変換 x → b·x + c", "—", "非可換。あとの作用が外側 → 先に ×2、あとで +3 なら 2x+3", "O(log N)");
    RUN(ValueDualSegTree<ActAffine> u(std::vector<long long>{1, 1, 1, 1}));
    RUN(u.apply(0, 4, ActAffine{2, 0}); u.apply(1, 3, ActAffine{1, 3}));
    SHOW(u.all(), "[1,3) は (1·2)+3 = 5、他は 2");
    using Aff7 = ActAffineMod<1000000007LL>;
    RUN(ValueDualSegTree<Aff7> um(std::vector<long long>{1, 2, 3}));
    RUN(um.apply(0, 3, Aff7{1000000000, 5}));
    SHOW(um.all(), "10^9·x + 5 を mod 10^9+7 で");

    api("【4】 DualSegTree<F, composition, id> ： 自分で作った作用の型", "—", "composition(f, g) = f ∘ g（g が先）。ここでは「文字列を左に足す」作用", "O(log N)");
    code("static std::string cat(std::string f, std::string g) { return f + g; }");
    code("static std::string cat_id() { return \"\"; }");
    RUN(DualSegTree<std::string, dseg_test::cat, dseg_test::cat_id> t(4));
    RUN(t.apply(0, 4, "a"); t.apply(1, 3, "b"); t.apply(2, 4, "c"));
    SHOW(t.get(2), "a → b → c の順にかけたので \"cba\"");
    SHOW(t.all(), "全要素の作用");
    RUN(t.set(0, "z"));
    SHOW(t.get(0), "set(i, f) で作用を f に置き換え");
    SHOW(t.size(), "要素数");
}

}  // namespace dseg_demo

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
    dseg_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dseg_test::benchmark();    // 速度計測
    dseg_demo::demo();         // 使い方デモ
    return 0;
}
