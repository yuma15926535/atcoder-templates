// =============================================================================
//  二平方和・三平方和・四平方和（n = x^2 + y^2 の全表現と個数 r2(n)、n = x^2 + y^2 + z^2 の判定と 1 つの表現、n = a^2 + b^2 + c^2 + d^2 の 1 つの表現）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  n を素因数分解（Miller–Rabin + Pollard rho を本体に持つ）し、p ≡ 3 (mod 4) の指数がすべて偶数なら n は 2 つの平方数の和。
//  p ≡ 1 (mod 4) は p = a^2 + b^2（−1 の平方根から Cornacchia）、2 = (1+i)(1−i) として、ガウス整数 a + bi のノルム n の元を全部作る。
//  三平方和は Legendre の定理（4^a (8b + 7) の形でない）で判定し、z を大きい方から動かして n − z^2 が二平方和になるものを探す。
//  四平方和は 4 で割れるだけ割ってから、7 (mod 8) のときは 1 つ平方数を引いて三平方和にする
//    例: 「x^2 + y^2 = N の整数解を全部」「N を 2 つの平方数の和で書けるか」「格子点（x, y）で原点からの距離^2 が N のものの個数 r2(N)」
//
//  機能一覧（n は long long。long long の最大 9.2×10^18 まで動く（テスト済み））                      計算量
//    two_squares(n, ordered = false, with_sign = false)   x^2 + y^2 = n の整数の組 (x, y) を全部（辞書順）  素因数分解 + O(r2(n))
//        ordered = false なら x ≤ y の組だけ（(x, y) と (y, x) を同じとみなす）、true なら両方を別々に数える
//        with_sign = false なら x, y ≥ 0 だけ、true なら負の値も含める。(false, false) が「0 ≤ x ≤ y の組」、(true, true) が全部（r2(n) 個）
//        n = 0 なら {(0, 0)}、n < 0 や表せないなら空
//    two_squares_any(n)                  x^2 + y^2 = n の 1 組 optional<pair>（0 ≤ x ≤ y）。なければ nullopt         素因数分解
//    count_two_squares(n)                r2(n)：x^2 + y^2 = n の整数解の個数（符号・順序も区別。r2(0) = 1）           素因数分解
//    is_sum_of_two_squares(n)            n が 2 つの平方数の和（0 を含む）で表せるか                                素因数分解
//    is_sum_of_three_squares(n)          n が 3 つの平方数の和（0 を含む）で表せるか（4^a (8b + 7) でない）          O(log n)
//    three_squares(n)                    x^2 + y^2 + z^2 = n の 1 組 optional<array<ll, 3>>（0 ≤ x ≤ y ≤ z）。なければ nullopt   平均 O(素因数分解 × 数回)
//    four_squares(n)                     a^2 + b^2 + c^2 + d^2 = n の 1 組 array<ll, 4>（0 ≤ a ≤ b ≤ c ≤ d。n ≥ 0 は必ず表せる）
//
//  注意: 素因数分解は決定的な Miller–Rabin と Pollard rho（Brent）。n < 0 を four_squares に渡すと abort する。
//        r2(n) の最大は n ≤ 10^18 で約 1 万（個数が多い n の全表現を作るのは重い）
//  速さの目安: n ≈ 10^18 の two_squares（x, y から作った n）・three_squares・four_squares がどれも 2000 個で 約 0.06〜0.13 秒（1 個あたり 約 30〜60 マイクロ秒）、r2 = 8192 の n の全表現が 約 数ミリ秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    tsq_test::random_test()  … 全探索（x, y, z を全部試す）・試し割りの素因数分解との突き合わせ
//    tsq_test::benchmark()    … 速度計測
//    tsq_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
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
namespace two_squares_internal {
typedef unsigned long long u64;
typedef unsigned __int128 u128;
typedef long long i64;
inline u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
inline u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1 % m;
    a %= m;
    for (; e; e >>= 1) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
    }
    return r;
}
inline u64 gcd_u(u64 a, u64 b) {
    while (b) {
        const u64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}
inline u64 isqrt_u(u64 n) {
    u64 r = (u64)std::sqrt((long double)n);
    while ((u128)r * r > n) --r;
    while ((u128)(r + 1) * (r + 1) <= n) ++r;
    return r;
}
inline bool is_prime(u64 n) {  // 決定的な Miller–Rabin（64 ビット全部）
    static const u64 B[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return false;
    for (u64 p : B)
        if (n % p == 0) return n == p;
    u64 d = n - 1;
    const int s = __builtin_ctzll(d);
    d >>= s;
    for (u64 a : B) {
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int i = 1; i < s && comp; ++i) {
            x = mulmod(x, x, n);
            if (x == n - 1) comp = false;
        }
        if (comp) return false;
    }
    return true;
}
inline u64 find_factor(u64 n) {  // 奇数の合成数 n の自明でない約数（Brent 版 Pollard rho）
    if (n % 2 == 0) return 2;
    for (u64 c = 1;; ++c) {
        auto f = [&](u64 x) { return mulmod(x, x, n) + c; };  // n < 2^63 なので足してもあふれない
        u64 x = 2, y = 2, xs = 2, g = 1, q = 1;
        u64 r = 1;
        do {
            x = y;
            for (u64 i = 0; i < r; ++i) y = f(y) % n;
            u64 k = 0;
            do {
                xs = y;
                for (u64 i = 0; i < 128 && i < r - k; ++i) {
                    y = f(y) % n;
                    q = mulmod(q, x > y ? x - y : y - x, n);
                }
                g = gcd_u(q, n);
                k += 128;
            } while (k < r && g == 1);
            r <<= 1;
        } while (g == 1);
        if (g == n) {
            do {
                xs = f(xs) % n;
                g = gcd_u(x > xs ? x - xs : xs - x, n);
            } while (g == 1);
        }
        if (g != n) return g;
    }
}
// n ≥ 1 の素因数分解（素数の昇順、(p, 指数)）
inline std::vector<std::pair<u64, int>> factorize(u64 n) {
    std::vector<u64> ps;
    for (u64 p = 2; p < 100 && p * p <= n; ++p)
        while (n % p == 0) ps.push_back(p), n /= p;
    std::vector<u64> st;
    if (n > 1) st.push_back(n);
    while (!st.empty()) {
        const u64 m = st.back();
        st.pop_back();
        if (m == 1) continue;
        if (is_prime(m)) {
            ps.push_back(m);
            continue;
        }
        const u64 r = isqrt_u(m);
        if (r * r == m) {
            st.push_back(r);
            st.push_back(r);
            continue;
        }
        const u64 d = find_factor(m);
        st.push_back(d);
        st.push_back(m / d);
    }
    std::sort(ps.begin(), ps.end());
    std::vector<std::pair<u64, int>> fs;
    for (u64 p : ps) {
        if (!fs.empty() && fs.back().first == p) ++fs.back().second;
        else fs.push_back({p, 1});
    }
    return fs;
}
// p ≡ 1 (mod 4) の素数 p = a^2 + b^2 の (a, b)（Cornacchia：−1 の平方根 t から p と t のユークリッドの互除法）
inline std::pair<u64, u64> prime_two_squares(u64 p) {
    u64 t = 0;
    for (u64 g = 2;; ++g) {
        t = powmod(g, (p - 1) / 4, p);
        if (mulmod(t, t, p) == p - 1) break;
    }
    if (t < p - t) t = p - t;
    u64 r0 = p, r1 = t;
    while ((u128)r1 * r1 > p) {
        const u64 r = r0 % r1;
        r0 = r1;
        r1 = r;
    }
    const u64 a = r1, b = isqrt_u(p - a * a);
    if (a * a + b * b != p) {
        std::cerr << "two_squares: internal error\n";
        std::abort();
    }
    return {a, b};
}
struct Gauss {
    i64 re, im;
};
inline Gauss gmul(Gauss a, Gauss b) {  // ノルムが n 以下の元どうしの積は成分が 3.1×10^9 以下
    return {(i64)((__int128)a.re * b.re - (__int128)a.im * b.im), (i64)((__int128)a.re * b.im + (__int128)a.im * b.re)};
}
inline bool representable(const std::vector<std::pair<u64, int>>& fs) {  // p ≡ 3 (mod 4) の指数がすべて偶数か
    for (const auto& pe : fs)
        if (pe.first % 4 == 3 && pe.second % 2 == 1) return false;
    return true;
}
// ノルムが n のガウス整数を（単数 ±1, ±i 倍を除いて）作る。all = false なら 1 つだけ
inline std::vector<Gauss> gaussian_elements(const std::vector<std::pair<u64, int>>& fs, bool all) {
    std::vector<Gauss> cur{{1, 0}};
    for (const auto& pe : fs) {
        const u64 p = pe.first;
        const int e = pe.second;
        std::vector<Gauss> ch;
        if (p == 2) {
            Gauss z{1, 0};
            for (int k = 0; k < e; ++k) z = gmul(z, Gauss{1, 1});
            ch.push_back(z);
        } else if (p % 4 == 3) {
            i64 q = 1;
            for (int k = 0; k < e / 2; ++k) q *= (i64)p;
            ch.push_back(Gauss{q, 0});
        } else {
            const auto ab = prime_two_squares(p);
            const Gauss pi{(i64)ab.first, (i64)ab.second}, pc{(i64)ab.first, -(i64)ab.second};
            std::vector<Gauss> pw(e + 1, Gauss{1, 0}), cw(e + 1, Gauss{1, 0});
            for (int k = 1; k <= e; ++k) pw[k] = gmul(pw[k - 1], pi), cw[k] = gmul(cw[k - 1], pc);
            if (all) {
                for (int k = 0; k <= e; ++k) ch.push_back(gmul(pw[k], cw[e - k]));  // π^k conj(π)^(e−k)
            } else {
                ch.push_back(pw[e]);
            }
        }
        std::vector<Gauss> nx;
        nx.reserve(cur.size() * ch.size());
        for (const Gauss& z : cur)
            for (const Gauss& w : ch) nx.push_back(gmul(z, w));
        cur.swap(nx);
    }
    return cur;
}
inline bool three_squares_form(long long n) {  // n ≥ 0 が 4^a (8b + 7) でない
    while (n > 0 && n % 4 == 0) n /= 4;
    return n % 8 != 7;
}
}  // namespace two_squares_internal

// x^2 + y^2 = n の整数の組を全部（辞書順）。ordered = false なら x ≤ y だけ、with_sign = false なら x, y ≥ 0 だけ
inline std::vector<std::pair<long long, long long>> two_squares(long long n, bool ordered = false, bool with_sign = false) {
    using namespace two_squares_internal;
    std::vector<std::pair<long long, long long>> res;
    if (n < 0) return res;
    if (n == 0) {
        res.push_back({0, 0});
        return res;
    }
    const auto fs = factorize((u64)n);
    if (!representable(fs)) return res;
    for (const Gauss& z : gaussian_elements(fs, true)) {
        const i64 x[4] = {z.re, -z.im, -z.re, z.im}, y[4] = {z.im, z.re, -z.im, -z.re};  // z に 1, i, −1, −i をかけた 4 つ
        for (int k = 0; k < 4; ++k) {
            if (!with_sign && (x[k] < 0 || y[k] < 0)) continue;
            if (!ordered && x[k] > y[k]) continue;
            res.push_back({x[k], y[k]});
        }
    }
    std::sort(res.begin(), res.end());
    return res;
}
inline std::optional<std::pair<long long, long long>> two_squares_any(long long n) {
    using namespace two_squares_internal;
    if (n < 0) return std::nullopt;
    if (n == 0) return std::make_pair(0LL, 0LL);
    const auto fs = factorize((u64)n);
    if (!representable(fs)) return std::nullopt;
    const Gauss z = gaussian_elements(fs, false)[0];
    long long a = z.re < 0 ? -z.re : z.re, b = z.im < 0 ? -z.im : z.im;
    if (a > b) std::swap(a, b);
    return std::make_pair(a, b);
}
inline long long count_two_squares(long long n) {  // r2(n) = 4 × Π_{p ≡ 1 (4)} (e + 1)（p ≡ 3 (4) の指数に奇数があれば 0）
    using namespace two_squares_internal;
    if (n < 0) return 0;
    if (n == 0) return 1;
    const auto fs = factorize((u64)n);
    if (!representable(fs)) return 0;
    long long r = 4;
    for (const auto& pe : fs)
        if (pe.first % 4 == 1) r *= pe.second + 1;
    return r;
}
inline bool is_sum_of_two_squares(long long n) {
    using namespace two_squares_internal;
    if (n < 0) return false;
    if (n == 0) return true;
    return representable(factorize((u64)n));
}
inline bool is_sum_of_three_squares(long long n) { return n >= 0 && two_squares_internal::three_squares_form(n); }
inline std::optional<std::array<long long, 3>> three_squares(long long n) {
    using namespace two_squares_internal;
    if (!is_sum_of_three_squares(n)) return std::nullopt;
    long long scale = 1;  // 4 で割れるなら全部偶数なので、n / 4 の表現を 2 倍する
    while (n > 0 && n % 4 == 0) n /= 4, scale *= 2;
    for (long long z = (long long)isqrt_u((u64)n); z >= 0; --z) {
        const auto xy = two_squares_any(n - z * z);
        if (!xy) continue;
        std::array<long long, 3> r = {xy->first, xy->second, z};
        std::sort(r.begin(), r.end());
        for (auto& v : r) v *= scale;
        return r;
    }
    return std::nullopt;  // ここには来ない（Legendre の定理）
}
inline std::array<long long, 4> four_squares(long long n) {
    using namespace two_squares_internal;
    if (n < 0) {
        std::cerr << "four_squares: n must be >= 0\n";
        std::abort();
    }
    long long scale = 1;
    while (n > 0 && n % 4 == 0) n /= 4, scale *= 2;
    long long x = 0;
    if (n % 8 == 7) {  // 平方数を 1 つ引くと 3 つの平方数の和にできる形になる
        x = (long long)isqrt_u((u64)n);
        while (x % 4 == 0) --x;  // n − x^2 が 7 (mod 8) にならないように
    }
    const auto t = *three_squares(n - x * x);
    std::array<long long, 4> r = {x, t[0], t[1], t[2]};
    std::sort(r.begin(), r.end());
    for (auto& v : r) v *= scale;
    return r;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace tsq_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define TSQ_CHECK(...)                                                                          \
    do {                                                                                       \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[math_two_squares] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

typedef std::pair<ll, ll> P;
typedef unsigned long long ull;
using two_squares_internal::isqrt_u;

static std::vector<P> filt(const std::vector<P>& full, bool ordered, bool with_sign) {  // 全部の組（符号・順序つき）から条件に合うものだけ
    std::vector<P> r;
    for (const P& p : full) {
        if (!with_sign && (p.first < 0 || p.second < 0)) continue;
        if (!ordered && p.first > p.second) continue;
        r.push_back(p);
    }
    return r;
}
// x, y を全部試す（n が小さいとき）
static std::vector<P> brute_full(ll n) {
    std::vector<P> r;
    const ll R = (ll)isqrt_u((ull)n) + 1;
    for (ll x = -R; x <= R; ++x)
        for (ll y = -R; y <= R; ++y)
            if (x * x + y * y == n) r.push_back({x, y});
    return r;
}
// 平方数かを調べる全探索（n ≤ 10^9 くらい）で r2 を数える
static ll brute_r2(ll n) {
    ll cnt = 0;
    for (ll x = 0; x * x <= n; ++x) {
        const ll m = n - x * x, y = (ll)isqrt_u((ull)m);
        if (y * y != m) continue;
        cnt += (x == 0 ? 1 : 2) * (y == 0 ? 1 : 2);
    }
    return cnt;
}
// 試し割りで素因数分解（n ≤ 10^13 くらい）
static std::vector<std::pair<ll, int>> trial_factor(ll n) {
    std::vector<std::pair<ll, int>> f;
    for (ll p = 2; p * p <= n; ++p) {
        int e = 0;
        while (n % p == 0) n /= p, ++e;
        if (e) f.push_back({p, e});
    }
    if (n > 1) f.push_back({n, 1});
    return f;
}
static ll slow_r2(ll n) {  // 素因数の指数から（試し割り）
    ll r = 4;
    for (auto& pe : trial_factor(n)) {
        if (pe.first % 4 == 3 && pe.second % 2) return 0;
        if (pe.first % 4 == 1) r *= pe.second + 1;
    }
    return r;
}
static bool sum2_ok(const P& p, ll n) { return (__int128)p.first * p.first + (__int128)p.second * p.second == n; }
static bool sum_k_ok(const ll* v, int k, ll n) {
    __int128 s = 0;
    for (int i = 0; i < k; ++i) s += (__int128)v[i] * v[i];
    return s == n;
}
// two_squares の 4 通りの条件・個数・1 組 を、全部の組 full（符号・順序つき。全探索や構成から作ったもの）と比べる
static long long check_all_forms(ll n, const std::vector<P>& full) {
    long long c = 0;
    for (int f = 0; f < 4; ++f) {
        const bool ordered = f & 1, with_sign = f & 2;
        TSQ_CHECK(two_squares(n, ordered, with_sign) == filt(full, ordered, with_sign));
        ++c;
    }
    TSQ_CHECK(two_squares(n) == two_squares(n, false, false));
    TSQ_CHECK(count_two_squares(n) == (ll)full.size());
    TSQ_CHECK(is_sum_of_two_squares(n) == !full.empty());
    const auto any = two_squares_any(n);
    TSQ_CHECK(any.has_value() == !full.empty());
    if (any) TSQ_CHECK(sum2_ok(*any, n) && any->first >= 0 && any->first <= any->second);
    return c + 4;
}
static void check_three_four(ll n, bool expect3) {
    TSQ_CHECK(is_sum_of_three_squares(n) == expect3);
    const auto t = three_squares(n);
    TSQ_CHECK(t.has_value() == expect3);
    if (t) {
        const ll v[3] = {(*t)[0], (*t)[1], (*t)[2]};
        TSQ_CHECK(sum_k_ok(v, 3, n) && 0 <= v[0] && v[0] <= v[1] && v[1] <= v[2]);
    }
    const auto q = four_squares(n);
    TSQ_CHECK(sum_k_ok(q.data(), 4, n) && 0 <= q[0] && q[0] <= q[1] && q[1] <= q[2] && q[2] <= q[3]);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // 1. 小さい n：全部試す
    const int NS = TEST_SCALE == 1 ? 1200 : 5000;
    {
        std::vector<char> s3(NS + 1, 0);
        const int R = (int)isqrt_u(NS) + 1;
        for (int x = 0; x <= R; ++x)
            for (int y = x; y <= R; ++y)
                for (int z = y; z <= R; ++z)
                    if (x * x + y * y + z * z <= NS) s3[x * x + y * y + z * z] = 1;
        for (int n = 0; n <= NS; ++n) {
            const auto full = brute_full(n);
            cases += check_all_forms(n, full);
            check_three_four(n, s3[n]);
            cases += 3;
        }
        TSQ_CHECK(two_squares(-5).empty() && count_two_squares(-5) == 0 && !is_sum_of_two_squares(-1) && !is_sum_of_three_squares(-1) && !three_squares(-3));
        ++cases;
    }
    // 2. 素数判定・素因数分解（試し割り・篩と比べる）
    {
        const int M = 100000;
        std::vector<char> comp(M, 0);
        for (int i = 2; i * i < M; ++i)
            if (!comp[i])
                for (int j = i * i; j < M; j += i) comp[j] = 1;
        for (int n = 0; n < M; ++n) TSQ_CHECK(two_squares_internal::is_prime(n) == (n >= 2 && !comp[n]));
        cases += M;
        // カーマイケル数・強擬素数・大きな素数
        for (ull c : {561ULL, 1105ULL, 1729ULL, 2465ULL, 3215031751ULL, 3825123056546413051ULL, 2152302898747ULL, 4759123141ULL}) TSQ_CHECK(!two_squares_internal::is_prime(c));
        for (ull c : {999999999999999989ULL, 1000000007ULL, 998244353ULL, 4611686018427387847ULL, 9223372036854775783ULL}) TSQ_CHECK(two_squares_internal::is_prime(c));
        cases += 13;
        for (int it = 0; it < 300 * TEST_SCALE; ++it) {
            const ll n = it % 3 == 0 ? rnd(rng, 1, 1000000000000LL) : (it % 3 == 1 ? rnd(rng, 1, 1000) * rnd(rng, 1, 1000) * rnd(rng, 1, 1000) : rnd(rng, 1, 100000));
            const auto f = two_squares_internal::factorize((ull)n);
            const auto g = trial_factor(n);
            TSQ_CHECK(f.size() == g.size());
            for (size_t i = 0; i < f.size(); ++i) TSQ_CHECK((ll)f[i].first == g[i].first && f[i].second == g[i].second);
            TSQ_CHECK(count_two_squares(n) == slow_r2(n));
            cases += 2;
        }
        // 2 つの 10^9 くらいの素数の積・素数の平方（Pollard rho が必要）
        auto next_prime = [&](ll x) {
            while (!two_squares_internal::is_prime((ull)x)) ++x;
            return x;
        };
        for (int it = 0; it < 20 * TEST_SCALE; ++it) {
            const ll p = next_prime(rnd(rng, 100000000, 2000000000)), q = next_prime(rnd(rng, 100000000, 2000000000));
            auto f = two_squares_internal::factorize((ull)p * (ull)q);
            TSQ_CHECK((p == q && f.size() == 1 && f[0].second == 2) || (p != q && f.size() == 2));
            ull prod = 1;
            for (auto& pe : f)
                for (int k = 0; k < pe.second; ++k) prod *= pe.first;
            TSQ_CHECK(prod == (ull)p * (ull)q);
            const ll r = next_prime(rnd(rng, 1000, 3000000000LL));
            f = two_squares_internal::factorize((ull)r * (ull)r);
            TSQ_CHECK(f.size() == 1 && (ll)f[0].first == r && f[0].second == 2);
            cases += 3;
        }
    }
    // 3. 中くらいの n（≤ 10^9）：個数を全探索で
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const ll n = rnd(rng, 1, it % 2 ? 1000000000LL : 10000000LL);
        const ll r2 = brute_r2(n);
        TSQ_CHECK(count_two_squares(n) == r2);
        const auto full = two_squares(n, true, true);
        TSQ_CHECK((ll)full.size() == r2);
        for (const P& p : full) TSQ_CHECK(sum2_ok(p, n));
        TSQ_CHECK(is_sum_of_two_squares(n) == (r2 > 0));
        TSQ_CHECK(std::is_sorted(full.begin(), full.end()) && std::adjacent_find(full.begin(), full.end()) == full.end());
        TSQ_CHECK(two_squares(n, false, false).size() * 8 >= (size_t)r2 && two_squares(n, false, false).size() * 8 <= (size_t)r2 + 8);  // 8 個ずつの対称性（x = 0, x = y の分だけずれる）
        cases += 5;
    }
    // 4. 大きい n：x^2 + y^2 の形に作る
    for (int it = 0; it < 200 * TEST_SCALE; ++it) {
        const ll lim = it % 4 == 0 ? 3000000000LL : (it % 4 == 1 ? 1000000000LL : (it % 4 == 2 ? 100000LL : 3037000499LL));
        const ll x = rnd(rng, 0, lim), y = rnd(rng, 0, lim);
        const __int128 n128 = (__int128)x * x + (__int128)y * y;
        if (n128 <= 0 || n128 > (__int128)9000000000000000000LL) continue;
        const ll n = (ll)n128;
        TSQ_CHECK(is_sum_of_two_squares(n));
        const auto full = two_squares(n, true, true);
        for (const P& p : full) TSQ_CHECK(sum2_ok(p, n));
        TSQ_CHECK(std::is_sorted(full.begin(), full.end()) && std::adjacent_find(full.begin(), full.end()) == full.end());
        TSQ_CHECK(std::binary_search(full.begin(), full.end(), P(x, y)) && std::binary_search(full.begin(), full.end(), P(-y, x)));
        TSQ_CHECK((ll)full.size() == count_two_squares(n));
        const auto nn = two_squares(n);
        TSQ_CHECK(std::binary_search(nn.begin(), nn.end(), P(std::min(x, y), std::max(x, y))));
        const auto a1 = two_squares_any(n);
        TSQ_CHECK(a1 && sum2_ok(*a1, n));
        cases += 7;
    }
    // 5. 個数が多い n：p ≡ 1 (mod 4) の素数の積（× 2 の累乗 × p ≡ 3 (mod 4) の素数の偶数乗）。個数は作り方から分かる
    {
        const ll ps[] = {5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101, 109, 113, 137, 149};
        for (int it = 0; it < 60 * TEST_SCALE; ++it) {
            __int128 n = 1;
            ll expect = 4;
            const int len = (int)(sizeof(ps) / sizeof(ps[0]));
            for (int t = 0; t < 12; ++t) {
                const ll p = ps[rnd(rng, 0, len - 1)];
                if (n * p > (__int128)1000000000000000000LL) continue;
                n *= p;
            }
            // expect を n から数え直す（ps は互いに素な素数なので指数は割り算で分かる）
            for (ll p : ps) {
                int e = 0;
                __int128 m = n;
                while (m % p == 0) m /= p, ++e;
                expect *= e + 1;
            }
            if (rng() & 1 && n * 2 <= (__int128)1000000000000000000LL) n *= 2 << (rng() % 3);
            if (rng() & 1 && n * 9 <= (__int128)1000000000000000000LL) n *= 9;
            if (rng() & 1 && n * 49 <= (__int128)1000000000000000000LL) n *= 49;
            const ll N = (ll)n;
            const auto full = two_squares(N, true, true);
            TSQ_CHECK((ll)full.size() == expect);
            TSQ_CHECK(count_two_squares(N) == expect);
            for (const P& p : full) TSQ_CHECK(sum2_ok(p, N));
            TSQ_CHECK(std::is_sorted(full.begin(), full.end()) && std::adjacent_find(full.begin(), full.end()) == full.end());
            TSQ_CHECK(two_squares(N, false, false) == filt(full, false, false));
            // 3 (mod 4) の素数が奇数乗で入っていると 0
            if (N <= 1000000000000000000LL) TSQ_CHECK(count_two_squares(N * 3) == 0);
            cases += 7;
        }
    }
    // 6. 三平方・四平方（大きい n）
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        ll n;
        switch (it % 6) {
            case 0: n = rnd(rng, 0, 4000000000000000000LL); break;
            case 1: n = rnd(rng, 0, 1000000LL) * 4000000000LL + rnd(rng, 0, 7); break;
            case 2: {  // 4^a (8b + 7)
                n = 8 * rnd(rng, 0, 1000000) + 7;
                for (int k = (int)rnd(rng, 0, 9); k > 0; --k) n *= 4;
                break;
            }
            case 3: n = rnd(rng, 0, 9223372036854775807LL); break;
            case 4: n = (1LL << rnd(rng, 0, 62)) - rnd(rng, 0, 3); break;
            default: n = rnd(rng, 0, 100000000LL); break;
        }
        if (n < 0) n = 0;
        bool exp3 = true;
        {
            ll m = n;
            while (m > 0 && m % 4 == 0) m /= 4;
            exp3 = m % 8 != 7;
        }
        check_three_four(n, exp3);
        cases += 3;
    }
    for (ll n : {0LL, 1LL, 2LL, 3LL, 7LL, 15LL, 28LL, 112LL, 4611686018427387904LL, 9223372036854775807LL, 9223372036854775806LL, 999999999999999989LL}) {
        const bool exp3 = [&] {
            ll m = n;
            while (m > 0 && m % 4 == 0) m /= 4;
            return m % 8 != 7;
        }();
        check_three_four(n, exp3);
        cases += 3;
    }
    std::cout << "[math_two_squares] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_two_squares] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int Q = TEST_SCALE == 1 ? 100 : 2000;
    ll chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) {
        const ll x = rnd(rng, 0, 1000000000), y = rnd(rng, 0, 1000000000);
        chk += (ll)two_squares(x * x + y * y).size();
    }
    const long long t_two = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) {
        const auto t = three_squares(rnd(rng, 1, 1000000000000000000LL));
        chk += t ? (*t)[2] % 7 : 0;
    }
    const long long t_three = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) chk += four_squares(rnd(rng, 1, 1000000000000000000LL))[3] % 7;
    const long long t_four = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    ll big_cnt = 0;  // 個数が最大級の n（5·13·17·29·37·41·53·61·73·89·97 = 約 10^17）の全表現
    {
        const ll n = 5LL * 13 * 17 * 29 * 37 * 41 * 53 * 61 * 73 * 89 * 97;
        big_cnt = (ll)two_squares(n, true, true).size();
    }
    const long long t_big = elapsed_ms(t0);
    std::cout << "[math_two_squares] benchmark: n ≈ 10^18 を " << Q << " 個ずつ  two_squares " << t_two << " ms / three_squares " << t_three << " ms / four_squares " << t_four
              << " ms,  r2 = " << big_cnt << " の全表現 " << t_big << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace tsq_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace tsq_demo {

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
#define SHOW(expr, comment) tsq_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    tsq_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

template <size_t N>
static std::vector<long long> av(const std::array<long long, N>& a) {
    return std::vector<long long>(a.begin(), a.end());
}
template <size_t N>
static std::optional<std::vector<long long>> av(const std::optional<std::array<long long, N>>& a) {
    if (!a) return std::nullopt;
    return std::vector<long long>(a->begin(), a->end());
}

static void demo() {
    banner("二平方和・三平方和・四平方和（math_two_squares） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  two_squares(n, ordered, with_sign) / two_squares_any(n) / count_two_squares(n) / is_sum_of_two_squares(n)\n"
              << "  is_sum_of_three_squares(n) / three_squares(n) / four_squares(n)\n";

    api("【1】 two_squares(n, ordered = false, with_sign = false)", "vector<pair<ll, ll>>", "x^2 + y^2 = n の整数の組を辞書順に全部。ordered = false は x ≤ y のみ、with_sign = false は x, y ≥ 0 のみ", "素因数分解 + O(r2(n))");
    SHOW(two_squares(25), "(0, 5) と (3, 4)（0 ≤ x ≤ y）");
    SHOW(two_squares(25, true), "(5, 0)(4, 3) など順序違いも別に");
    SHOW(two_squares(25, false, true), "x ≤ y で負も含める");
    SHOW(two_squares(2, true, true), "(±1, ±1) の 4 通り");
    SHOW(two_squares(65), "65 = 1 + 64 = 16 + 49");
    SHOW(two_squares(21), "表せない → 空");
    SHOW(two_squares(0), "{(0, 0)}");
    SHOW(two_squares(1000000007LL * 2).size(), "n が大きくてもよい（1000000007 ≡ 3 mod 4 なので表せない → 0）");
    SHOW(two_squares(1000000000000000000LL).size(), "10^18 = 2^18 · 5^18 は 0 ≤ x ≤ y の組が 10 個（r2 = 76）");

    api("【2】 two_squares_any(n) / count_two_squares(n) / is_sum_of_two_squares(n)", "optional<pair<ll, ll>> / long long / bool", "1 組だけ / r2(n)（符号・順序も区別した解の個数）/ 表せるか", "素因数分解");
    SHOW(two_squares_any(1000000000000000000LL), "");
    SHOW(two_squares_any(3), "表せない");
    SHOW(count_two_squares(25), "(±5, 0) (0, ±5) (±3, ±4) (±4, ±3) = 12 通り");
    SHOW(count_two_squares(5LL * 13 * 17 * 29), "4 × 2^4 = 64");
    SHOW(is_sum_of_two_squares(45), "45 = 9 + 36");
    SHOW(is_sum_of_two_squares(21), "3 と 7（≡ 3 mod 4）が奇数乗");

    api("【3】 is_sum_of_three_squares(n) / three_squares(n)", "bool / optional<array<ll, 3>>", "3 つの平方数の和（0 を含む）で表せるか（4^a (8b + 7) でない）/ 1 組（0 ≤ x ≤ y ≤ z）", "O(log n) / 素因数分解 × 数回");
    SHOW(is_sum_of_three_squares(7), "7 = 4^0 (8·0 + 7) → 不可");
    SHOW(is_sum_of_three_squares(28), "28 = 4 · 7 → 不可");
    SHOW(av(three_squares(6)), "6 = 1 + 1 + 4");
    SHOW(av(three_squares(1000000000000000000LL)), "");
    SHOW(av(three_squares(999999999999999997LL)), "");
    SHOW(av(three_squares(28)), "表せない");

    api("【4】 four_squares(n)", "array<ll, 4>", "4 つの平方数の和（0 を含む）で必ず表せる（Lagrange）。その 1 組（小さい順）", "素因数分解 × 数回");
    SHOW(av(four_squares(7)), "7 = 1 + 1 + 1 + 4");
    SHOW(av(four_squares(31)), "31 = 1 + 1 + 4 + 25");
    SHOW(av(four_squares(9223372036854775807LL)), "LLONG_MAX でも動く");
}

}  // namespace tsq_demo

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
    tsq_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    tsq_test::benchmark();    // 速度計測
    tsq_demo::demo();         // 使い方デモ
    return 0;
}
