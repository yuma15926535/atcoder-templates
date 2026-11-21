// =============================================================================
//  Karatsuba 法（任意の環の多項式の積・平方）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  係数の型 T に「+ − ×」と「0」があれば動く（long long・__int128・mod 付き整数・double・行列など）。
//  NTT が使えない（mod が NTT 向きでない・あふれを気にしたくない・係数が行列など）ときの O(N^1.58) の畳み込み。
//  係数の掛け算の順序は守る（a の係数 × b の係数）ので、行列のように可換でない環でもよい。長さが違う 2 つは長いほうを
//  短いほうの長さで区切って掛けるので O(max × min^0.58)。短いもの（既定では 32 以下）は愚直に掛ける
//    例: 「mod が 998244353 でない畳み込み」「係数が 2×2 行列の多項式の積」「long long の係数をあふれずに（__int128 で）畳み込む」
//
//  機能一覧（a, b は vector<T>。結果の長さは |a| + |b| − 1。どちらかが空なら空）                      計算量
//    karatsuba_multiply(a, b)                 多項式 a × b                                      O(N^1.58)
//    karatsuba_multiply(a, b, zero, th)       0 を表す値 zero（既定は T()）と愚直にする長さの閾値 th（既定 32）を指定
//    karatsuba_square(a)                      多項式 a × a（乗算が 3 本で済むぶん少し速い）           O(N^1.58)
//    karatsuba_square(a, zero, th)
//
//  注意: T() が 0 になる型であること（行列で大きさが実行時に決まるなどで T() が 0 でないときは zero に 0 を渡す）。
//        T の演算は a + b、a − b、a * b、代入だけを使う（+= などは使わない）。あふれは T の責任（long long に mod なしで
//        大きい値を入れるとあふれる。__int128 を使うか mod 付き整数を使う）
//  速さの目安: long long の積 10^5 × 10^5 約 0.5 秒（平方は約 0.3 秒）、mod 付き整数の積 10^5 × 10^5 約 0.8 秒、long long の積 2×10^5 × 10^3 約 0.04 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    karatsuba_test::random_test()  … 定義どおりの O(NM) の積との突き合わせ（long long・__int128・mod 付き・double・行列）
//    karatsuba_test::benchmark()    … 速度計測
//    karatsuba_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace karatsuba_internal {
// out[0, na + nb − 1) ← a × b（愚直）
template <class T>
inline void naive(const T* a, int na, const T* b, int nb, T* out, const T& zero) {
    for (int i = 0; i < na + nb - 1; ++i) out[i] = zero;
    for (int i = 0; i < na; ++i)
        for (int j = 0; j < nb; ++j) out[i + j] = out[i + j] + a[i] * b[j];
}
// a, b の長さは n = base × 2^k。out[0, 2n − 1) ← a × b。buf は作業領域（4n 以上）。SQ のときは b を使わない（a × a）
template <bool SQ, class T>
void rec(const T* a, const T* b, int n, int base, T* out, T* buf, const T& zero) {
    if (n == base) {
        naive(a, n, SQ ? a : b, n, out, zero);
        return;
    }
    const int h = n / 2;
    rec<SQ>(a, b, h, base, out, buf, zero);                  // z0 = a0 × b0 → out[0, 2h − 1)
    rec<SQ>(a + h, b + h, h, base, out + 2 * h, buf, zero);  // z2 = a1 × b1 → out[2h, 4h − 1)
    out[2 * h - 1] = zero;
    T* sa = buf;
    for (int i = 0; i < h; ++i) sa[i] = a[i] + a[i + h];
    T* sb = buf + h;
    if (!SQ)
        for (int i = 0; i < h; ++i) sb[i] = b[i] + b[i + h];
    T* z1 = buf + 2 * h;  // (a0 + a1)(b0 + b1) − z0 − z2 = a0 b1 + a1 b0
    rec<SQ>(sa, SQ ? sa : sb, h, base, z1, buf + 4 * h, zero);
    for (int i = 0; i < 2 * h - 1; ++i) z1[i] = (z1[i] - out[i]) - out[2 * h + i];
    for (int i = 0; i < 2 * h - 1; ++i) out[h + i] = out[h + i] + z1[i];
}
template <class T>
std::vector<T> multiply(const std::vector<T>& a, const std::vector<T>& b, bool sq, const T& zero, int th) {
    const int na = (int)a.size(), nb = (int)b.size();
    if (na == 0 || nb == 0) return {};
    if (th < 1) th = 1;
    std::vector<T> res(na + nb - 1, zero);
    if (std::min(na, nb) <= th) {
        naive(a.data(), na, b.data(), nb, res.data(), zero);
        return res;
    }
    const bool split_a = na >= nb;  // 長いほうを短いほうの長さ blk ごとに区切る
    const int blk = split_a ? nb : na, len = split_a ? na : nb;
    int base = blk, k = 0;
    while (base > th) base = (base + 1) / 2, ++k;
    const int N = base << k;
    std::vector<T> pa(N, zero), pb(sq ? 0 : N, zero), buf(4 * (size_t)N + 8, zero), tmp(2 * (size_t)N - 1, zero);
    for (int pos = 0; pos < len; pos += blk) {
        const int lc = std::min(blk, len - pos);
        const T* x = split_a ? a.data() + pos : a.data();
        const T* y = split_a ? b.data() : b.data() + pos;
        const int lx = split_a ? lc : na, ly = split_a ? nb : lc;
        std::copy(x, x + lx, pa.begin());
        std::fill(pa.begin() + lx, pa.end(), zero);
        if (sq) {
            rec<true>(pa.data(), pa.data(), N, base, tmp.data(), buf.data(), zero);
        } else {
            std::copy(y, y + ly, pb.begin());
            std::fill(pb.begin() + ly, pb.end(), zero);
            rec<false>(pa.data(), pb.data(), N, base, tmp.data(), buf.data(), zero);
        }
        for (int i = 0; i < lx + ly - 1; ++i) res[pos + i] = res[pos + i] + tmp[i];
    }
    return res;
}
}  // namespace karatsuba_internal
template <class T>
std::vector<T> karatsuba_multiply(const std::vector<T>& a, const std::vector<T>& b, const T& zero = T(), int threshold = 32) {
    return karatsuba_internal::multiply(a, b, false, zero, threshold);
}
template <class T>
std::vector<T> karatsuba_square(const std::vector<T>& a, const T& zero = T(), int threshold = 32) {
    return karatsuba_internal::multiply(a, a, true, zero, threshold);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace karatsuba_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define KA_CHECK(...)                                                                                 \
    do {                                                                                              \
        if (!(__VA_ARGS__)) {                                                                         \
            std::cerr << "[math_karatsuba] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                             \
        }                                                                                             \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;

// mod 998244353 の整数（+ − × と 0 だけ）
struct Mod {
    static constexpr ll P = 998244353;
    ll v = 0;
    Mod() = default;
    explicit Mod(ll x) : v(((x % P) + P) % P) {}
    friend Mod operator+(Mod a, Mod b) { Mod r; r.v = a.v + b.v >= P ? a.v + b.v - P : a.v + b.v; return r; }
    friend Mod operator-(Mod a, Mod b) { Mod r; r.v = a.v - b.v < 0 ? a.v - b.v + P : a.v - b.v; return r; }
    friend Mod operator*(Mod a, Mod b) { Mod r; r.v = a.v * b.v % P; return r; }
    friend bool operator==(Mod a, Mod b) { return a.v == b.v; }
};
// 2×2 行列（mod 1000000007）。掛け算は可換でない
struct Mat {
    static constexpr ll P = 1000000007;
    ll a[2][2] = {{0, 0}, {0, 0}};
    friend Mat operator+(const Mat& x, const Mat& y) {
        Mat r;
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) r.a[i][j] = (x.a[i][j] + y.a[i][j]) % P;
        return r;
    }
    friend Mat operator-(const Mat& x, const Mat& y) {
        Mat r;
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) r.a[i][j] = ((x.a[i][j] - y.a[i][j]) % P + P) % P;
        return r;
    }
    friend Mat operator*(const Mat& x, const Mat& y) {
        Mat r;
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) for (int k = 0; k < 2; ++k) r.a[i][j] = (r.a[i][j] + x.a[i][k] * y.a[k][j]) % P;
        return r;
    }
    friend bool operator==(const Mat& x, const Mat& y) {
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) if (x.a[i][j] != y.a[i][j]) return false;
        return true;
    }
};
// 0 が T() でない型（zero を渡す必要がある）: 値 + 1000 で持つ整数（0 は表す値が 1000）
struct Off {
    ll v = 12345;  // T() は 0 ではない
    friend Off operator+(Off a, Off b) { Off r; r.v = a.v + b.v - 1000; return r; }
    friend Off operator-(Off a, Off b) { Off r; r.v = a.v - b.v + 1000; return r; }
    friend Off operator*(Off a, Off b) { Off r; r.v = (a.v - 1000) * (b.v - 1000) + 1000; return r; }
    friend bool operator==(Off a, Off b) { return a.v == b.v; }
};

// 愚直: 定義どおり
template <class T>
static std::vector<T> brute(const std::vector<T>& a, const std::vector<T>& b, const T& zero) {
    if (a.empty() || b.empty()) return {};
    std::vector<T> r(a.size() + b.size() - 1, zero);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) r[i + j] = r[i + j] + a[i] * b[j];
    return r;
}

template <class T, class Gen>
static long long test_type(std::mt19937_64& rng, int iters, int maxlen, const T& zero, bool use_zero_arg, Gen gen) {
    long long cases = 0;
    for (int it = 0; it < iters; ++it) {
        const int mode = (int)rnd(rng, 0, 3);
        int na = (int)rnd(rng, 0, maxlen), nb = (int)rnd(rng, 0, maxlen);
        if (mode == 1) nb = std::min(nb, (int)rnd(rng, 0, 5));  // 長さが大きく違う
        if (mode == 2) nb = na;                                  // 同じ長さ
        if (mode == 3 && it % 2) std::swap(na, nb);
        std::vector<T> a(na, zero), b(nb, zero);
        for (auto& x : a) x = gen(rng);
        for (auto& x : b) x = gen(rng);
        const int th = (int)rnd(rng, 1, 40);
        const auto expect = brute(a, b, zero);
        const auto r1 = use_zero_arg ? karatsuba_multiply(a, b, zero, th) : karatsuba_multiply(a, b);
        const auto r2 = use_zero_arg ? karatsuba_multiply(a, b, zero, 1) : karatsuba_multiply(a, b, T(), th);
        KA_CHECK(r1 == expect);
        KA_CHECK(r2 == expect);
        const auto sq_expect = brute(a, a, zero);
        KA_CHECK((use_zero_arg ? karatsuba_square(a, zero, th) : karatsuba_square(a, T(), th)) == sq_expect);
        KA_CHECK((use_zero_arg ? karatsuba_square(a, zero, 1) : karatsuba_square(a)) == sq_expect);
        cases += 4;
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    const int maxlen = TEST_SCALE == 1 ? 90 : 150;
    // long long（値は小さく）
    cases += test_type<ll>(rng, 250 * TEST_SCALE, maxlen, 0LL, false, [](std::mt19937_64& g) { return rnd(g, -1000, 1000); });
    // 長めの入力（再帰が深い）
    cases += test_type<ll>(rng, 12 * TEST_SCALE, 700, 0LL, false, [](std::mt19937_64& g) { return rnd(g, -1000, 1000); });
    // long long（0 を明示して渡す・負の値だけ・全部同じ値）
    cases += test_type<ll>(rng, 100 * TEST_SCALE, maxlen, 0LL, true, [](std::mt19937_64& g) { return rnd(g, -1000000, -1); });
    cases += test_type<ll>(rng, 100 * TEST_SCALE, maxlen, 0LL, true, [](std::mt19937_64&) { return 7LL; });
    // __int128（大きい値）
    cases += test_type<__int128>(rng, 100 * TEST_SCALE, maxlen, (__int128)0, false, [](std::mt19937_64& g) { return (__int128)rnd(g, -1000000000000000LL, 1000000000000000LL); });
    // mod 付き整数
    cases += test_type<Mod>(rng, 200 * TEST_SCALE, maxlen, Mod(), false, [](std::mt19937_64& g) { return Mod(rnd(g, 0, Mod::P - 1)); });
    // double（整数値なので誤差なし）
    cases += test_type<double>(rng, 100 * TEST_SCALE, maxlen, 0.0, false, [](std::mt19937_64& g) { return (double)rnd(g, -50, 50); });
    // 可換でない環（2×2 行列）
    cases += test_type<Mat>(rng, 150 * TEST_SCALE, maxlen, Mat(), false, [](std::mt19937_64& g) {
        Mat m;
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) m.a[i][j] = rnd(g, 0, Mat::P - 1);
        return m;
    });
    // T() が 0 でない型（zero を渡す）
    {
        Off z;
        z.v = 1000;
        cases += test_type<Off>(rng, 100 * TEST_SCALE, maxlen, z, true, [](std::mt19937_64& g) { Off o; o.v = rnd(g, -100, 100) + 1000; return o; });
    }
    // 空・1 要素
    KA_CHECK(karatsuba_multiply(std::vector<ll>{}, std::vector<ll>{1, 2}).empty());
    KA_CHECK(karatsuba_multiply(std::vector<ll>{1, 2}, std::vector<ll>{}).empty());
    KA_CHECK(karatsuba_square(std::vector<ll>{}).empty());
    KA_CHECK((karatsuba_multiply(std::vector<ll>{3}, std::vector<ll>{4}) == std::vector<ll>{12}));
    KA_CHECK((karatsuba_square(std::vector<ll>{-5}) == std::vector<ll>{25}));
    cases += 5;
    std::cout << "[math_karatsuba] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_karatsuba] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 3000 : 100000;
    {
        std::vector<ll> a(N), b(N);
        for (auto& x : a) x = rnd(rng, -1000, 1000);
        for (auto& x : b) x = rnd(rng, -1000, 1000);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = karatsuba_multiply(a, b);
        std::cout << "[math_karatsuba] benchmark: long long の積 " << N << " × " << N << "  " << elapsed_ms(t0) << " ms  (check " << r[N] % 1000 << ")\n";
        const auto t1 = std::chrono::steady_clock::now();
        const auto r2 = karatsuba_square(a);
        std::cout << "[math_karatsuba] benchmark: long long の平方 " << N << "  " << elapsed_ms(t1) << " ms  (check " << r2[N] % 1000 << ")\n";
    }
    {
        std::vector<Mod> a(N), b(N);
        for (auto& x : a) x = Mod(rnd(rng, 0, Mod::P - 1));
        for (auto& x : b) x = Mod(rnd(rng, 0, Mod::P - 1));
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = karatsuba_multiply(a, b);
        std::cout << "[math_karatsuba] benchmark: mod 付き整数の積 " << N << " × " << N << "  " << elapsed_ms(t0) << " ms  (check " << r[N].v % 1000 << ")\n";
    }
    {
        const int L = TEST_SCALE == 1 ? 20000 : 200000, S = 1000;  // 長さが違う
        std::vector<ll> a(L), b(S);
        for (auto& x : a) x = rnd(rng, -1000, 1000);
        for (auto& x : b) x = rnd(rng, -1000, 1000);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = karatsuba_multiply(a, b);
        std::cout << "[math_karatsuba] benchmark: long long の積 " << L << " × " << S << "  " << elapsed_ms(t0) << " ms  (check " << r[S] % 1000 << ")\n";
    }
}

}  // namespace karatsuba_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace karatsuba_demo {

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
#define SHOW(expr, comment) karatsuba_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    karatsuba_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Karatsuba 法（math_karatsuba） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  karatsuba_multiply(a, b [, zero, threshold]) / karatsuba_square(a [, zero, threshold])\n";

    api("【1】 karatsuba_multiply(a, b)", "vector<T>", "多項式の積（係数は a[i] が x^i の係数）。結果の長さは |a| + |b| − 1", "O(N^1.58)");
    RUN(std::vector<long long> a = {1, 2, 3});
    RUN(std::vector<long long> b = {4, 5});
    SHOW(karatsuba_multiply(a, b), "(1 + 2x + 3x²)(4 + 5x) = 4 + 13x + 22x² + 15x³");
    SHOW(karatsuba_multiply(a, std::vector<long long>{}), "どちらかが空なら空");
    {
        std::vector<long long> x(100, 1), y(100, 1);
        const auto r = karatsuba_multiply(x, y);
        note("1 が 100 個ずつの積 → 長さ " + to_s(r.size()) + "、r[0] = " + to_s(r[0]) + "、r[99] = " + to_s(r[99]) + "、r[198] = " + to_s(r[198]));
    }

    api("【2】 karatsuba_square(a)", "vector<T>", "a × a（乗算の回数が 3 本で済む）", "O(N^1.58)");
    SHOW(karatsuba_square(a), "(1 + 2x + 3x²)² = 1 + 4x + 10x² + 12x³ + 9x⁴");

    api("【3】 いろいろな型（__int128・double・mod 付き整数・行列）", "vector<T>", "T に + − × があれば動く。T() が 0 でない型は zero を渡す", "O(N^1.58)");
    SHOW((long long)(karatsuba_multiply(std::vector<__int128>{(__int128)1000000000000LL, 1}, std::vector<__int128>{(__int128)1000000000000LL, 1})[0] / 1000000000000LL),
         "__int128 なら 10^24 でもあふれない（10^12 × 10^12 を 10^12 で割った値）");
    SHOW(karatsuba_multiply(std::vector<double>{0.5, 1.5}, std::vector<double>{2.0, 4.0}), "double");
    note("閾値は第 4 引数（愚直にする長さ。既定 32）。karatsuba_multiply(a, b, 0LL, 16) のように 0 とセットで渡す");
    SHOW(karatsuba_multiply(a, b, 0LL, 16), "zero = 0LL、閾値 16 を指定");
}

}  // namespace karatsuba_demo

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
    karatsuba_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    karatsuba_test::benchmark();    // 速度計測
    karatsuba_demo::demo();         // 使い方デモ
    return 0;
}
