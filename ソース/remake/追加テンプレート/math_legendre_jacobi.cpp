// =============================================================================
//  ルジャンドル記号・ヤコビ記号・mod 素数の平方根（Tonelli–Shanks / Cipolla / Hensel 持ち上げ）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  (a/p) は p が奇素数のとき a が mod p の平方剰余か（1）、非剰余か（−1）、p の倍数か（0）を返す。
//  (a/n) は n が正の奇数のヤコビ記号。n が素数なら (a/p) と同じ。
//  x² ≡ a (mod p) の解は、Tonelli–Shanks（p ≡ 1 mod 4 でも速い）と Cipolla（F_{p²} の累乗）の 2 通りを用意する。
//  mod p^k への持ち上げ（Hensel）は、mod p の解から 1 段ずつ x += t·p^i で上げる。
//
//  機能一覧（a, p, n は long long。p は奇素数（p ≤ 10^18）、n は正の奇数）                      計算量
//    legendre_symbol(a, p)               (a/p) ∈ {1, −1, 0}（Euler の規準・累乗）                 O(log p)
//    jacobi_symbol(a, n)                 (a/n) ∈ {1, −1, 0}（相互法則。n ≥ 1, 奇数）               O(log n)
//    is_quadratic_residue_prime(a, p)    x² ≡ a (mod p) に解があるか（a ≡ 0 も true）              O(log p)
//    sqrt_mod_prime_tonelli(a, p)        解の 1 つ（無ければ nullopt）                             O(log² p) 最悪
//    sqrt_mod_prime_cipolla(a, p)        解の 1 つ（無ければ nullopt）                             O(log p)
//    sqrt_mod_prime_pair(a, p)           両方の解 {r, p − r}（a ≡ 0 のときは {0, 0}、無ければ nullopt）  O(log² p)
//    sqrt_mod_prime_power(a, p, k)       x² ≡ a (mod p^k) の解の 1 つ（a は p と互いに素。p^k < 2^62）  O(k log p)
//
//  注意: p や n は奇数（p = 2 は未対応）。sqrt_mod_prime_power は a が p の倍数だと nullopt を返す（未対応）。
//        積は __int128 で計算するので p ≤ 10^18 まで。Cipolla の非剰余探索は 1, 2, 3, ... の順に試す。
//  速さの目安（Release、p ≈ 2^60 の素数）: Tonelli–Shanks は 2000 回で 8 ms、Cipolla は 2000 回で 13 ms。
//              jacobi_symbol（n ≈ 10^18）は 10^6 回で 654 ms、legendre_symbol は 10^6 回で 987 ms。
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    legendre_test::random_test()  … 全部の x を試す愚直解・素因数分解したヤコビ記号と突き合わせ
//    legendre_test::benchmark()    … 速度計測
//    legendre_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace legendre_internal {
// (x * y) mod m。積が 64 bit を超えるので __int128 を使う
inline unsigned long long mul_mod_u(unsigned long long x, unsigned long long y, unsigned long long m) {
    return (unsigned long long)((unsigned __int128)x * y % m);
}
// x^e mod m
inline unsigned long long pow_mod_u(unsigned long long x, unsigned long long e, unsigned long long m) {
    unsigned long long r = 1 % m;
    x %= m;
    while (e > 0) {
        if (e & 1ULL) r = mul_mod_u(r, x, m);
        x = mul_mod_u(x, x, m);
        e >>= 1;
    }
    return r;
}
// a を [0, p) に正規化
inline unsigned long long norm_u(long long a, unsigned long long p) {
    long long r = a % (long long)p;
    if (r < 0) r += (long long)p;
    return (unsigned long long)r;
}
}  // namespace legendre_internal

// (a/p)。p は奇素数。Euler の規準 a^((p−1)/2) ≡ (a/p) (mod p)
inline int legendre_symbol(long long a, long long p) {
    const unsigned long long m = (unsigned long long)p;
    const unsigned long long x = legendre_internal::norm_u(a, m);
    if (x == 0) return 0;
    return legendre_internal::pow_mod_u(x, (m - 1) / 2, m) == 1 ? 1 : -1;
}

// (a/n)。n は正の奇数。相互法則で a を小さくしながら計算する
inline int jacobi_symbol(long long a, long long n) {
    long long m = n;
    long long x = a % m;
    if (x < 0) x += m;
    int result = 1;
    while (x != 0) {
        while ((x & 1LL) == 0) {  // 2 の因子: (2/m) は m mod 8 が 3, 5 のとき −1
            x >>= 1;
            const long long r8 = m & 7;
            if (r8 == 3 || r8 == 5) result = -result;
        }
        std::swap(x, m);  // 相互法則: 両方が 3 mod 4 なら符号が反転する
        if ((x & 3) == 3 && (m & 3) == 3) result = -result;
        x %= m;
    }
    return m == 1 ? result : 0;
}

// x² ≡ a (mod p) に解があるか（a ≡ 0 のときも true）
inline bool is_quadratic_residue_prime(long long a, long long p) {
    return legendre_symbol(a, p) != -1;
}

// 解の 1 つ（Tonelli–Shanks）。p − 1 = q · 2^s と分解して非剰余 z を使う
inline std::optional<long long> sqrt_mod_prime_tonelli(long long a, long long p) {
    using namespace legendre_internal;
    const unsigned long long m = (unsigned long long)p;
    const unsigned long long x = norm_u(a, m);
    if (x == 0) return 0LL;
    if (pow_mod_u(x, (m - 1) / 2, m) != 1) return std::nullopt;
    if (m % 4 == 3) return (long long)pow_mod_u(x, (m + 1) / 4, m);
    unsigned long long q = m - 1;
    int s = 0;
    while (q % 2 == 0) {
        q /= 2;
        ++s;
    }
    unsigned long long z = 2;  // 非剰余を探す
    while (pow_mod_u(z, (m - 1) / 2, m) != m - 1) ++z;
    unsigned long long c = pow_mod_u(z, q, m);
    unsigned long long r = pow_mod_u(x, (q + 1) / 2, m);
    unsigned long long t = pow_mod_u(x, q, m);
    int M = s;
    while (t != 1) {
        int i = 0;  // t^(2^i) = 1 となる最小の i
        unsigned long long tt = t;
        while (tt != 1) {
            tt = mul_mod_u(tt, tt, m);
            ++i;
        }
        unsigned long long b = c;  // b = c^(2^(M − i − 1))
        for (int j = 0; j < M - i - 1; ++j) b = mul_mod_u(b, b, m);
        r = mul_mod_u(r, b, m);
        c = mul_mod_u(b, b, m);
        t = mul_mod_u(t, c, m);
        M = i;
    }
    return (long long)r;
}

// 解の 1 つ（Cipolla）。w = t² − x が非剰余になる t を探し、(t + √w)^((p+1)/2) の実部が答え
inline std::optional<long long> sqrt_mod_prime_cipolla(long long a, long long p) {
    using namespace legendre_internal;
    const unsigned long long m = (unsigned long long)p;
    const unsigned long long x = norm_u(a, m);
    if (x == 0) return 0LL;
    if (pow_mod_u(x, (m - 1) / 2, m) != 1) return std::nullopt;
    unsigned long long t = 1, w = 0;
    for (;; ++t) {
        w = (mul_mod_u(t % m, t % m, m) + m - x) % m;
        if (pow_mod_u(w, (m - 1) / 2, m) == m - 1) break;
    }
    // F_p[√w] の元 (re, im) の累乗。(a1 + b1 √w)(a2 + b2 √w) = (a1 a2 + b1 b2 w) + (a1 b2 + a2 b1) √w
    auto mul = [&](std::pair<unsigned long long, unsigned long long> u, std::pair<unsigned long long, unsigned long long> v) {
        const unsigned long long re = (mul_mod_u(u.first, v.first, m) + mul_mod_u(mul_mod_u(u.second, v.second, m), w, m)) % m;
        const unsigned long long im = (mul_mod_u(u.first, v.second, m) + mul_mod_u(u.second, v.first, m)) % m;
        return std::make_pair(re, im);
    };
    std::pair<unsigned long long, unsigned long long> res{1 % m, 0}, base{t % m, 1};
    unsigned long long e = (m + 1) / 2;
    while (e > 0) {
        if (e & 1ULL) res = mul(res, base);
        base = mul(base, base);
        e >>= 1;
    }
    return (long long)res.first;
}

// 両方の解 {r, p − r}。a ≡ 0 のときは {0, 0}。解が無ければ nullopt
inline std::optional<std::pair<long long, long long>> sqrt_mod_prime_pair(long long a, long long p) {
    const auto r = sqrt_mod_prime_tonelli(a, p);
    if (!r) return std::nullopt;
    return std::make_pair(*r, (p - *r) % p);
}

// x² ≡ a (mod p^k) の解の 1 つ（a は p と互いに素。答えは [0, p^k)）。mod p の解から 1 段ずつ持ち上げる
inline std::optional<long long> sqrt_mod_prime_power(long long a, long long p, int k) {
    using namespace legendre_internal;
    const unsigned long long P = (unsigned long long)p;
    unsigned long long M = 1;
    for (int i = 0; i < k; ++i) M *= P;  // p^k < 2^62 を想定
    if (norm_u(a, P) == 0) return std::nullopt;  // p の倍数は未対応
    const auto r0 = sqrt_mod_prime_tonelli(a, p);
    if (!r0) return std::nullopt;
    const unsigned long long A = norm_u(a, M);
    unsigned long long x = (unsigned long long)*r0;
    unsigned long long pw = P;  // 今の法（x² ≡ A mod pw）
    for (int i = 1; i < k; ++i) {
        // x + t·pw で x² ≡ A (mod pw·p) にする。t ≡ −((x² − A)/pw) · (2x)^(−1) (mod p)
        const __int128 diff = (__int128)x * x - (__int128)A;
        const __int128 q = diff / (__int128)pw;  // 割り切れる
        __int128 qm = q % (__int128)P;
        if (qm < 0) qm += (__int128)P;
        const unsigned long long qp = (P - (unsigned long long)qm) % P;
        const unsigned long long inv2x = pow_mod_u((2 * x) % P, P - 2, P);
        const unsigned long long t = mul_mod_u(qp, inv2x, P);
        x = x + t * pw;
        pw *= P;
    }
    return (long long)(x % M);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace legendre_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

[[maybe_unused]] static long long g_checks = 0;  // 実行した検査の数

#define LJ_CHECK(...)                                                                          \
    do {                                                                                       \
        ++g_checks;                                                                            \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[math_legendre_jacobi] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
using ull = unsigned long long;

// 愚直: x² ≡ a (mod p) の解を全部の x で調べる
static std::vector<ll> brute_roots(ll a, ll p) {
    std::vector<ll> r;
    const ll aa = ((a % p) + p) % p;
    for (ll x = 0; x < p; ++x)
        if (x * x % p == aa) r.push_back(x);
    return r;
}
// 愚直: (a/p) は解の個数から決める
static int brute_legendre(ll a, ll p) {
    if (((a % p) + p) % p == 0) return 0;
    return brute_roots(a, p).empty() ? -1 : 1;
}
// (a/p) を Euler の規準で（大きい p 用。解の全探索はできないので）
static int euler_legendre(ll a, ll p) {
    const ll x = ((a % p) + p) % p;
    if (x == 0) return 0;
    return legendre_internal::pow_mod_u((ull)x, (ull)(p - 1) / 2, (ull)p) == 1 ? 1 : -1;
}
// 愚直: (a/n) を n の素因数分解から組み立てる（小さい素数は全探索、大きい素数は Euler の規準）
static int brute_jacobi(ll a, ll n) {
    int res = 1;
    auto leg = [&](ll p) { return p <= 2000 ? brute_legendre(a, p) : euler_legendre(a, p); };
    for (ll p = 3; p * p <= n; p += 2) {
        while (n % p == 0) {
            n /= p;
            res *= leg(p);
        }
    }
    if (n > 1) res *= leg(n);
    return res;
}
// 素数判定（Miller–Rabin。64 bit の決定的な底）
static bool is_prime_u64(ull n) {
    if (n < 2) return false;
    for (ull p : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        if (n % p == 0) return n == p;
    }
    ull d = n - 1;
    int s = 0;
    while (d % 2 == 0) d /= 2, ++s;
    for (ull a : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        ull x = legendre_internal::pow_mod_u(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool ok = false;
        for (int i = 1; i < s && !ok; ++i) {
            x = legendre_internal::mul_mod_u(x, x, n);
            if (x == n - 1) ok = true;
        }
        if (!ok) return false;
    }
    return true;
}
// 2^(bits−1) 付近の奇素数を乱数で作る
static ll random_prime(std::mt19937_64& rng, int bits) {
    while (true) {
        ull v = (rng() >> (64 - bits)) | (1ULL << (bits - 1)) | 1ULL;
        if (is_prime_u64(v)) return (ll)v;
    }
}
// 解が返った値 r が x² ≡ a (mod p) を満たすか、解の集合が愚直解と一致するかを確かめる
static void check_roots_small(ll a, ll p) {
    const auto brute = brute_roots(a, p);
    const auto pr = sqrt_mod_prime_pair(a, p);
    const auto tr = sqrt_mod_prime_tonelli(a, p);
    const auto cr = sqrt_mod_prime_cipolla(a, p);
    LJ_CHECK(pr.has_value() == !brute.empty());
    LJ_CHECK(tr.has_value() == !brute.empty());
    LJ_CHECK(cr.has_value() == !brute.empty());
    if (brute.empty()) return;
    const ll aa = ((a % p) + p) % p;
    LJ_CHECK((*tr) * (*tr) % p == aa);
    LJ_CHECK((*cr) * (*cr) % p == aa);
    std::vector<ll> got = {pr->first, pr->second};
    std::sort(got.begin(), got.end());
    got.erase(std::unique(got.begin(), got.end()), got.end());
    LJ_CHECK(got == brute);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    // 小さい素数で全部の a を試す
    for (ll p : {3LL, 5LL, 7LL, 11LL, 13LL, 17LL, 19LL, 23LL, 29LL, 31LL, 37LL, 97LL, 101LL, 257LL, 401LL}) {
        for (ll a = -2 * p; a <= 2 * p; ++a) {
            LJ_CHECK(legendre_symbol(a, p) == brute_legendre(a, p));
            LJ_CHECK(jacobi_symbol(a, p) == brute_legendre(a, p));
            LJ_CHECK(is_quadratic_residue_prime(a, p) == (brute_legendre(a, p) != -1));
            check_roots_small(a, p);
        }
    }
    // ヤコビ記号: 小さい奇数 n に対して素因数分解した値と比べる
    for (ll n = 1; n <= 301; n += 2) {
        for (ll a = -40; a <= 40; ++a) LJ_CHECK(jacobi_symbol(a, n) == brute_jacobi(a, n));
    }
    // ヤコビ記号（乱数の大きめ n）と素因数分解の値
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const ll n = rnd(rng, 1, 2000000) | 1;
        const ll a = rnd(rng, -10000000, 10000000);
        LJ_CHECK(jacobi_symbol(a, n) == brute_jacobi(a, n));
    }
    // p^k の持ち上げ: 法 p^k の解を愚直に探して、存在の有無と答えの正しさを確かめる
    for (ll p : {3LL, 5LL, 7LL, 11LL, 13LL}) {
        for (int k = 1; k <= 3; ++k) {
            ll M = 1;
            for (int i = 0; i < k; ++i) M *= p;
            for (ll a = 1; a < M; ++a) {
                if (a % p == 0) continue;
                bool exists = false;
                for (ll x = 0; x < M && !exists; ++x) exists = (x * x % M == a);
                const auto r = sqrt_mod_prime_power(a, p, k);
                LJ_CHECK(r.has_value() == exists);
                if (exists) LJ_CHECK((*r) * (*r) % M == a);
            }
        }
    }
    // 大きい素数: 二次剰余は平方から作る。Tonelli と Cipolla が一致し、非剰余では nullopt
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const ll p = random_prime(rng, 2 + (int)rnd(rng, 3, 60));
        const ull P = (ull)p;
        const ull y = (ull)rnd(rng, 1, p - 1);
        const ll a = (ll)legendre_internal::mul_mod_u(y, y, P);
        LJ_CHECK(legendre_symbol(a, p) == 1);
        LJ_CHECK(jacobi_symbol(a, p) == 1);
        const auto tr = sqrt_mod_prime_tonelli(a, p);
        const auto cr = sqrt_mod_prime_cipolla(a, p);
        LJ_CHECK(tr.has_value() && cr.has_value());
        LJ_CHECK(legendre_internal::mul_mod_u((ull)*tr, (ull)*tr, P) == (ull)a);
        LJ_CHECK(legendre_internal::mul_mod_u((ull)*cr, (ull)*cr, P) == (ull)a);
        // 非剰余（a = 非剰余）
        for (ll z = 2; z < 50; ++z) {
            if (legendre_symbol(z, p) == -1) {
                LJ_CHECK(!sqrt_mod_prime_tonelli(z, p).has_value());
                LJ_CHECK(!sqrt_mod_prime_cipolla(z, p).has_value());
                LJ_CHECK(!sqrt_mod_prime_pair(z, p).has_value());
                LJ_CHECK(legendre_symbol(z, p) == jacobi_symbol(z, p));
                break;
            }
        }
    }
    // 大きい p（10^18 付近）で jacobi の大きい n を素因数分解した値と比べる（小さい因数を試し割り）
    for (int it = 0; it < 40 * TEST_SCALE; ++it) {
        const ll n = rnd(rng, 3, 1000000000LL) | 1;
        const ll a = rnd(rng, -1000000000000LL, 1000000000000LL);
        LJ_CHECK(jacobi_symbol(a, n) == brute_jacobi(a, n));
    }
    std::cout << "[math_legendre_jacobi] random_test: OK (" << g_checks << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_legendre_jacobi] benchmark: (デバッグビルドなので規模を小さくした。速度は Release ビルドで確認する)\n";
    const int Q = TEST_SCALE == 1 ? 200 : 2000;
    // 素数を先に作っておく（計測の外）
    std::vector<ll> primes;
    for (int i = 0; i < Q; ++i) primes.push_back(random_prime(rng, 60));
    std::vector<ll> as;  // 二次剰余（y² mod p）だけ
    for (ll p : primes) {
        const ull y = (ull)rnd(rng, 1, p - 1);
        as.push_back((ll)legendre_internal::mul_mod_u(y, y, (ull)p));
    }

    auto t0 = std::chrono::steady_clock::now();
    long long sum = 0;
    for (int i = 0; i < Q; ++i) {
        const auto r = sqrt_mod_prime_tonelli(as[i], primes[i]);
        LJ_CHECK(r.has_value());
        sum += *r % 7;
    }
    std::cout << "[math_legendre_jacobi] benchmark: sqrt_mod_prime_tonelli  p ≈ 2^60 を " << Q << " 回 " << elapsed_ms(t0) << " ms  (check " << sum % 10 << ")\n";

    t0 = std::chrono::steady_clock::now();
    sum = 0;
    for (int i = 0; i < Q; ++i) {
        const auto r = sqrt_mod_prime_cipolla(as[i], primes[i]);
        LJ_CHECK(r.has_value());
        sum += *r % 7;
    }
    std::cout << "[math_legendre_jacobi] benchmark: sqrt_mod_prime_cipolla  p ≈ 2^60 を " << Q << " 回 " << elapsed_ms(t0) << " ms  (check " << sum % 10 << ")\n";

    const int J = TEST_SCALE == 1 ? 20000 : 1000000;
    std::vector<ll> ns, xs;
    for (int i = 0; i < J; ++i) {
        ns.push_back(rnd(rng, 1, 1000000000000000000LL) | 1);
        xs.push_back(rnd(rng, -1000000000000000000LL, 1000000000000000000LL));
    }
    t0 = std::chrono::steady_clock::now();
    sum = 0;
    for (int i = 0; i < J; ++i) sum += jacobi_symbol(xs[i], ns[i]);
    std::cout << "[math_legendre_jacobi] benchmark: jacobi_symbol  n ≈ 10^18 を " << J << " 回 " << elapsed_ms(t0) << " ms  (check " << sum << ")\n";

    t0 = std::chrono::steady_clock::now();
    sum = 0;
    for (int i = 0; i < J; ++i) sum += legendre_symbol(xs[i], primes[i % Q]);
    std::cout << "[math_legendre_jacobi] benchmark: legendre_symbol  p ≈ 2^60 を " << J << " 回 " << elapsed_ms(t0) << " ms  (check " << sum << ")\n";

    // 法 p^2 = (10^9+7)^2 での持ち上げ。a = y² は必ず二次剰余
    const ll P = 1000000007LL;
    t0 = std::chrono::steady_clock::now();
    sum = 0;
    for (int i = 1; i <= 100000; ++i) {
        const ll a = (ll)((ull)i * (ull)i % (ull)P);
        const auto r = sqrt_mod_prime_power(a, P, 2);
        LJ_CHECK(r.has_value());
        sum += *r % 3;
    }
    std::cout << "[math_legendre_jacobi] benchmark: sqrt_mod_prime_power  p^k = (10^9+7)^2 を 10^5 回 " << elapsed_ms(t0) << " ms  (check " << sum % 2 << ")\n";
}

}  // namespace legendre_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace legendre_demo {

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
#define SHOW(expr, comment) legendre_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    legendre_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("ルジャンドル・ヤコビ記号と平方根（math_legendre_jacobi） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  legendre_symbol / jacobi_symbol / is_quadratic_residue_prime\n"
              << "  sqrt_mod_prime_tonelli / sqrt_mod_prime_cipolla / sqrt_mod_prime_pair / sqrt_mod_prime_power\n";

    api("【1】 legendre_symbol(a, p)", "int（1, −1, 0）", "(a/p)。p は奇素数。Euler の規準で計算", "O(log p)");
    SHOW(legendre_symbol(2, 7), "3² = 9 ≡ 2 (mod 7) なので平方剰余");
    SHOW(legendre_symbol(3, 7), "平方は 1, 2, 4 だけ（非剰余）");
    SHOW(legendre_symbol(14, 7), "7 の倍数なので 0");
    SHOW(legendre_symbol(-1, 13), "13 ≡ 1 (mod 4) なので −1 は平方剰余");

    api("【2】 jacobi_symbol(a, n)", "int（1, −1, 0）", "(a/n)。n は正の奇数。相互法則で計算（n が合成数でも使える）", "O(log n)");
    SHOW(jacobi_symbol(2, 15), "(2/3)(2/5) = (−1)(−1) = 1");
    SHOW(jacobi_symbol(5, 21), "(5/3)(5/7) = (2/3)(5/7) = (−1)(−1) = 1");
    SHOW(jacobi_symbol(3, 9), "3 と 9 は互いに素でない（9 の因数 3）ので 0");

    api("【3】 is_quadratic_residue_prime(a, p)", "bool", "x² ≡ a (mod p) に解があるか（a ≡ 0 も true）", "O(log p)");
    SHOW(is_quadratic_residue_prime(2, 7), "2 は平方剰余");
    SHOW(is_quadratic_residue_prime(3, 7), "3 は非剰余");

    api("【4】 sqrt_mod_prime_pair(a, p)", "optional<pair>", "両方の解 {r, p − r}。Tonelli–Shanks で 1 つ求めて作る。無ければ nullopt", "O(log² p)");
    SHOW(sqrt_mod_prime_pair(2, 7), "3² = 9 ≡ 2 と 4² = 16 ≡ 2");
    SHOW(sqrt_mod_prime_pair(3, 7), "非剰余なので nullopt");
    SHOW(sqrt_mod_prime_pair(0, 7), "a ≡ 0 のときは {0, 0}");

    api("【5】 sqrt_mod_prime_tonelli(a, p) / sqrt_mod_prime_cipolla(a, p)", "optional<long long>", "解の 1 つ（2 つの方法。大きい p 向けは両方とも速い）", "O(log² p) / O(log p)");
    SHOW(sqrt_mod_prime_tonelli(10, 13), "6² = 36 ≡ 10 (mod 13) なので 6 か 7");
    SHOW(sqrt_mod_prime_cipolla(10, 13), "同じく 6 か 7（どちらが出るかは方法による）");

    api("【6】 sqrt_mod_prime_power(a, p, k)", "optional<long long>", "x² ≡ a (mod p^k) の解の 1 つ（a は p と互いに素）。mod p の解から Hensel 持ち上げ", "O(k log p)");
    RUN(auto r49 = sqrt_mod_prime_power(2, 7, 2));
    SHOW(r49, "法 49 での解の 1 つ");
    SHOW(sqrt_mod_prime_power(2, 7, 1), "k = 1 は mod 7 の解");
    SHOW(sqrt_mod_prime_power(7, 7, 2), "p の倍数は未対応なので nullopt");
}

}  // namespace legendre_demo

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
    legendre_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    legendre_test::benchmark();    // 速度計測
    legendre_demo::demo();         // 使い方デモ
    return 0;
}
