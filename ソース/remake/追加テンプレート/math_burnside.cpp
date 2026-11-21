// =============================================================================
//  バーンサイドの補題（ネックレス・ブレスレットの数、各色の個数を指定した数、一般の置換群での塗り分けの数）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  「回転・裏返しで同じものを同一視した塗り分けの数」を、群の各元で動かない塗り方の数の平均で求める（バーンサイド）。
//  長さ n の輪を k 色で塗る数（回転だけ → ネックレス、回転と裏返し → ブレスレット）と、色ごとの個数を決めたネックレス、
//  置換の列（群の全部の元）を渡す一般の場合がある。mod 版の mod は素数、「そのままの数」は __int128 に収まるとき optional で返す
//    例: ネックレス・ブレスレットの数え上げ（mod 998244353 など）、正多面体・格子の対称性を同一視した塗り分けの数
//
//  機能一覧（n は輪の長さ、k は色数。いずれも long long）                                        計算量
//    necklace_count_mod(n, k, mod)         回転で同じものを同一視した数 mod p。(1/n) Σ_{d|n} φ(d) k^{n/d}    O(√n + d(n) log n)
//    bracelet_count_mod(n, k, mod)         回転と裏返しで同一視した数 mod p（mod は 3 以上の素数）            同上
//    necklace_count(n, k)                  同じ数をそのまま。optional<__int128>（合計が収まらなければ nullopt）  同上
//    bracelet_count(n, k)                  ブレスレットをそのまま。optional<__int128>                       同上
//    necklace_count_by_color_mod(c, mod)   色 i を c[i] 個ずつ使うネックレスの数 mod p。(1/n) Σ_{d | gcd(c)} φ(d)·(n/d)!/Π(c_i/d)!   O(n + m·d(g) + √g)
//    necklace_count_by_color(c)            同じ数をそのまま。optional<__int128>                              O(m·d(g) + √g)
//    burnside_count_mod(perms, k, mod)     置換 perms[g]（g は群の元すべて。perms[g][i] = i の行き先）で同一視した k 色の塗り分けの数 mod p。Σ k^{サイクル数} / |G|   O(|G|·n)
//    burnside_count(perms, k)              同じ数をそのまま。optional<__int128>
//    permutation_cycle_count(perm)         置換のサイクルの数                                              O(n)
//
//  注意
//    - mod 版は mod が素数で、割る数（n・2n・|G|・色の個数の合計 n）が mod の倍数でないこと。ブレスレットは mod ≥ 3。
//      necklace_count_by_color_mod は n! を作るので n = Σc が mod 未満かつ 10^7 程度まで。n = 0（空の輪）は 1 を返す
//    - そのままの数は __int128（約 1.7×10^38）に合計が収まるときだけ。収まらなければ nullopt（結果は収まる場合でも合計が収まらなければ nullopt）
//    - 約数の列挙は試し割りなので n（や gcd）は 10^12 程度まで。10^18 級の n では間に合わない
//    - burnside_count は perms が群になっていること（全部の元を 1 回ずつ含む。単位元も）を前提にする。群でないと割り切れない・意味のない値になる。perms は空でない
//    - 色数 k は 0 以上。n = 0 の輪は 1 通り
//  速さの目安: n ≤ 10^9 のネックレス・ブレスレット mod を 10^4 回ずつ 約 0.55 秒（1 回約 30 マイクロ秒。ほぼ試し割りの時間）、n = 963761198400（約数 6720 個）を 100 回 約 0.2 秒、巡回群 |G| = 1000 の burnside_count_mod 約 0.004 秒、色 1000 種・n = 2×10^5 の necklace_count_by_color_mod 約 0.004 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    burn_test::random_test()  … 全塗り分けを列挙して回転・裏返し・群の作用での正規形で数えたものと突き合わせ
//    burn_test::benchmark()    … 速度計測
//    burn_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace burnside_internal {
using i128 = __int128;
using u64 = unsigned long long;

inline long long mulmod(long long a, long long b, long long m) { return (long long)((unsigned __int128)(u64)a * (u64)b % (u64)m); }
inline long long powmod(long long b, long long e, long long m) {
    long long r = 1 % m;
    for (b = ((b % m) + m) % m; e > 0; e >>= 1, b = mulmod(b, b, m))
        if (e & 1) r = mulmod(r, b, m);
    return r;
}
inline long long invmod(long long a, long long m) { return powmod(a, m - 2, m); }  // m は素数

struct DivPhi {
    long long d, phi;
};
// n の約数 d とオイラー関数 φ(d)（試し割りで素因数分解。n ≥ 1）
inline std::vector<DivPhi> divisors_phi(long long n) {
    std::vector<DivPhi> ds = {{1, 1}};
    auto add_prime = [&ds](long long q, int e) {
        const size_t sz = ds.size();
        long long pk = 1;
        for (int j = 1; j <= e; ++j) {
            pk *= q;
            for (size_t i = 0; i < sz; ++i) ds.push_back({ds[i].d * pk, ds[i].phi * (pk / q) * (q - 1)});
        }
    };
    for (long long q = 2; q <= n / q; q += (q == 2 ? 1 : 2)) {
        if (n % q) continue;
        int e = 0;
        while (n % q == 0) n /= q, ++e;
        add_prime(q, e);
    }
    if (n > 1) add_prime(n, 1);
    return ds;
}
inline i128 gcd128(i128 a, i128 b) {
    while (b) {
        const i128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}
// 桁あふれ判定つきの __int128 の演算（あふれたら false）
inline bool mul_ok(i128 a, i128 b, i128& r) { return !__builtin_mul_overflow(a, b, &r); }
inline bool add_ok(i128 a, i128 b, i128& r) { return !__builtin_add_overflow(a, b, &r); }
inline bool pow_ok(long long k, long long e, i128& r) {
    r = 1;
    for (long long i = 0; i < e; ++i) {
        if (!mul_ok(r, k, r)) return false;
        if (r == 0) return true;  // k = 0
        if (r == 1 && k == 1) return true;
    }
    return true;
}
// C(n, k) を正確に（あふれたら false）。途中で約分するので結果が収まるならあふれない
inline bool binom_ok(long long n, long long k, i128& r) {
    if (k < 0 || k > n) {
        r = 0;
        return true;
    }
    k = std::min(k, n - k);
    r = 1;
    for (long long i = 1; i <= k; ++i) {
        const i128 g = gcd128(r, i);
        const i128 den = (i128)i / g;
        i128 num = (i128)(n - k + i) / den;
        r /= g;
        if (!mul_ok(r, num, r)) return false;
    }
    return true;
}
// 置換が表す n 個の輪の中のサイクル数
inline int cycle_count(const std::vector<int>& perm) {
    const int n = (int)perm.size();
    std::vector<char> seen(n, 0);
    int c = 0;
    for (int i = 0; i < n; ++i) {
        if (seen[i]) continue;
        ++c;
        for (int j = i; !seen[j]; j = perm[j]) seen[j] = 1;
    }
    return c;
}
}  // namespace burnside_internal

// 回転で同一視した長さ n・k 色のネックレスの数 mod p（p は素数、n % p ≠ 0）
inline long long necklace_count_mod(long long n, long long k, long long mod) {
    using namespace burnside_internal;
    if (n <= 0) return 1 % mod;
    long long s = 0;
    for (const auto& dp : divisors_phi(n)) s = (s + mulmod(dp.phi % mod, powmod(k, n / dp.d, mod), mod)) % mod;
    return mulmod(s, invmod(n % mod, mod), mod);
}
// 回転と裏返しで同一視したブレスレットの数 mod p（p は 3 以上の素数、n % p ≠ 0）
inline long long bracelet_count_mod(long long n, long long k, long long mod) {
    using namespace burnside_internal;
    if (n <= 0) return 1 % mod;
    long long s = 0;
    for (const auto& dp : divisors_phi(n)) s = (s + mulmod(dp.phi % mod, powmod(k, n / dp.d, mod), mod)) % mod;
    long long refl;  // 裏返し n 個ぶんの動かない塗り方の合計
    if (n & 1) refl = mulmod(n % mod, powmod(k, (n + 1) / 2, mod), mod);
    else refl = mulmod((n / 2) % mod, (powmod(k, n / 2 + 1, mod) + powmod(k, n / 2, mod)) % mod, mod);
    return mulmod((s + refl) % mod, invmod((2 * (n % mod)) % mod, mod), mod);
}
// そのままの数（__int128 に合計が収まらなければ nullopt）
inline std::optional<__int128> necklace_count(long long n, long long k) {
    using namespace burnside_internal;
    if (n <= 0) return (i128)1;
    i128 s = 0;
    for (const auto& dp : divisors_phi(n)) {
        i128 t, u;
        if (!pow_ok(k, n / dp.d, t) || !mul_ok(t, dp.phi, u) || !add_ok(s, u, s)) return std::nullopt;
    }
    return s / n;
}
inline std::optional<__int128> bracelet_count(long long n, long long k) {
    using namespace burnside_internal;
    if (n <= 0) return (i128)1;
    i128 s = 0;
    for (const auto& dp : divisors_phi(n)) {
        i128 t, u;
        if (!pow_ok(k, n / dp.d, t) || !mul_ok(t, dp.phi, u) || !add_ok(s, u, s)) return std::nullopt;
    }
    i128 t, u;
    if (n & 1) {
        if (!pow_ok(k, (n + 1) / 2, t) || !mul_ok(t, n, u) || !add_ok(s, u, s)) return std::nullopt;
    } else {
        i128 t2;
        if (!pow_ok(k, n / 2, t) || !mul_ok(t, k, t2) || !add_ok(t, t2, t) || !mul_ok(t, n / 2, u) || !add_ok(s, u, s)) return std::nullopt;
    }
    return s / (2 * (i128)n);
}

// 色 i を c[i] 個ずつ使うネックレスの数 mod p（p は素数で p > n = Σc）
inline long long necklace_count_by_color_mod(const std::vector<long long>& c, long long mod) {
    using namespace burnside_internal;
    long long n = 0, g = 0;
    for (long long x : c) n += x, g = std::gcd(g, x);
    if (n == 0) return 1 % mod;
    std::vector<long long> fact(n + 1), ifact(n + 1);
    fact[0] = 1 % mod;
    for (long long i = 1; i <= n; ++i) fact[i] = mulmod(fact[i - 1], i % mod, mod);
    ifact[n] = invmod(fact[n], mod);
    for (long long i = n; i >= 1; --i) ifact[i - 1] = mulmod(ifact[i], i % mod, mod);
    long long s = 0;
    for (const auto& dp : divisors_phi(g)) {
        long long t = fact[n / dp.d];
        for (long long x : c) t = mulmod(t, ifact[x / dp.d], mod);
        s = (s + mulmod(dp.phi % mod, t, mod)) % mod;
    }
    return mulmod(s, invmod(n % mod, mod), mod);
}
inline std::optional<__int128> necklace_count_by_color(const std::vector<long long>& c) {
    using namespace burnside_internal;
    long long n = 0, g = 0;
    for (long long x : c) n += x, g = std::gcd(g, x);
    if (n == 0) return (i128)1;
    i128 s = 0;
    for (const auto& dp : divisors_phi(g)) {
        i128 t = 1, b, u;
        long long rest = n / dp.d;  // 多項係数 = C(rest, c_0/d) C(rest − c_0/d, c_1/d) ...
        for (long long x : c) {
            if (!binom_ok(rest, x / dp.d, b) || !mul_ok(t, b, t)) return std::nullopt;
            rest -= x / dp.d;
        }
        if (!mul_ok(t, dp.phi, u) || !add_ok(s, u, s)) return std::nullopt;
    }
    return s / n;
}

// 置換のサイクルの数
inline int permutation_cycle_count(const std::vector<int>& perm) { return burnside_internal::cycle_count(perm); }
// 一般のバーンサイド: 群の全部の元 perms で同一視した k 色の塗り分けの数 mod p（p は素数、|G| % p ≠ 0）
inline long long burnside_count_mod(const std::vector<std::vector<int>>& perms, long long k, long long mod) {
    using namespace burnside_internal;
    if (perms.empty()) return 0;
    long long s = 0;
    for (const auto& pm : perms) s = (s + powmod(k, cycle_count(pm), mod)) % mod;
    return mulmod(s, invmod((long long)perms.size() % mod, mod), mod);
}
inline std::optional<__int128> burnside_count(const std::vector<std::vector<int>>& perms, long long k) {
    using namespace burnside_internal;
    if (perms.empty()) return std::nullopt;
    i128 s = 0;
    for (const auto& pm : perms) {
        i128 t;
        if (!pow_ok(k, cycle_count(pm), t) || !add_ok(s, t, s)) return std::nullopt;
    }
    return s / (i128)perms.size();
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace burn_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define BU_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[math_burnside] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                   \
        }                                                                                                   \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
using i128 = __int128;
static ll cases = 0;

static std::string i128_str(i128 x) {
    if (x == 0) return "0";
    std::string s;
    const bool neg = x < 0;
    if (neg) x = -x;
    while (x > 0) s += (char)('0' + (int)(x % 10)), x /= 10;
    if (neg) s += '-';
    std::reverse(s.begin(), s.end());
    return s;
}

// 愚直: 全塗り分け（k^n 通り）を列挙し、群の作用で動かした中の最小を正規形にして数える。counts が空でなければ色の個数を指定
static ll brute_orbits(int n, int k, const std::vector<std::vector<int>>& group, const std::vector<ll>& counts = {}) {
    std::set<std::vector<int>> canon;
    std::vector<int> col(n, 0);
    ll total = 1;
    for (int i = 0; i < n; ++i) total *= k;
    for (ll code = 0; code < total; ++code) {
        ll x = code;
        for (int i = 0; i < n; ++i) col[i] = (int)(x % k), x /= k;
        if (!counts.empty()) {
            std::vector<ll> cnt(k, 0);
            for (int v : col) ++cnt[v];
            if (cnt != counts) continue;
        }
        std::vector<int> best = col;
        for (const auto& g : group) {
            std::vector<int> t(n);
            for (int i = 0; i < n; ++i) t[g[i]] = col[i];
            best = std::min(best, t);
        }
        canon.insert(best);
    }
    return (ll)canon.size();
}
static std::vector<std::vector<int>> cyclic_group(int n) {
    std::vector<std::vector<int>> g;
    for (int r = 0; r < n; ++r) {
        std::vector<int> p(n);
        for (int i = 0; i < n; ++i) p[i] = (i + r) % n;
        g.push_back(p);
    }
    return g;
}
static std::vector<std::vector<int>> dihedral_group(int n) {
    auto g = cyclic_group(n);
    for (int r = 0; r < n; ++r) {
        std::vector<int> p(n);
        for (int i = 0; i < n; ++i) p[i] = ((r - i) % n + n) % n;
        g.push_back(p);
    }
    // n = 1, 2 では重複する元ができるので取り除く（群の元は 1 回ずつ）
    std::sort(g.begin(), g.end());
    g.erase(std::unique(g.begin(), g.end()), g.end());
    return g;
}
// 生成元から閉包で群を作る
static std::vector<std::vector<int>> generate_group(int n, const std::vector<std::vector<int>>& gens) {
    std::set<std::vector<int>> s;
    std::vector<int> id(n);
    std::iota(id.begin(), id.end(), 0);
    s.insert(id);
    std::vector<std::vector<int>> q = {id};
    while (!q.empty()) {
        const auto a = q.back();
        q.pop_back();
        for (const auto& g : gens) {
            std::vector<int> b(n);
            for (int i = 0; i < n; ++i) b[i] = g[a[i]];
            if (s.insert(b).second) q.push_back(b);
        }
    }
    return std::vector<std::vector<int>>(s.begin(), s.end());
}

// 愚直（定義どおり）: 回転 r の動かない塗り方は k^{gcd(r, n)}、裏返しは cycle_count から
static i128 classical_necklace(int n, int k) {  // (1/n) Σ_r k^{gcd(r, n)}（n ≤ 40, k 小）
    i128 s = 0;
    for (int r = 0; r < n; ++r) {
        i128 t = 1;
        for (int i = 0; i < std::gcd(r, n); ++i) t *= k;
        s += t;
    }
    return s / n;
}

static void test_small(std::mt19937_64& rng) {
    const std::vector<ll> mods = {998244353, 1000000007, 101, 13};
    for (int n = 1; n <= 8; ++n)
        for (int k = 1; k <= 4; ++k) {
            if (n >= 8 && k > 3) continue;
            const ll nk = brute_orbits(n, k, cyclic_group(n));
            const ll br = brute_orbits(n, k, dihedral_group(n));
            for (ll m : mods) {
                if (n % m == 0 || m == 2) continue;
                BU_CHECK(necklace_count_mod(n, k, m) == nk % m);
                BU_CHECK(bracelet_count_mod(n, k, m) == br % m);
                BU_CHECK(burnside_count_mod(cyclic_group(n), k, m) == nk % m);
                BU_CHECK(burnside_count_mod(dihedral_group(n), k, m) == br % m);
                ++cases;
            }
            BU_CHECK(necklace_count(n, k) && *necklace_count(n, k) == nk);
            BU_CHECK(bracelet_count(n, k) && *bracelet_count(n, k) == br);
            BU_CHECK(burnside_count(cyclic_group(n), k) && *burnside_count(cyclic_group(n), k) == nk);
            BU_CHECK(burnside_count(dihedral_group(n), k) && *burnside_count(dihedral_group(n), k) == br);
            ++cases;
        }
    // k = 0・n = 0
    BU_CHECK(*necklace_count(5, 0) == 0 && *bracelet_count(5, 0) == 0 && necklace_count_mod(5, 0, 998244353) == 0);
    BU_CHECK(*necklace_count(0, 3) == 1 && *bracelet_count(0, 3) == 1 && necklace_count_mod(0, 3, 998244353) == 1);
    BU_CHECK(*necklace_count(7, 1) == 1 && *bracelet_count(7, 1) == 1 && necklace_count_mod(1000000000000LL, 1, 998244353) == 1);
    // 各色の個数を指定したもの
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int k = (int)rnd(rng, 1, 3), n = (int)rnd(rng, 1, 8);
        std::vector<ll> c(k, 0);
        for (int i = 0; i < n; ++i) ++c[rnd(rng, 0, k - 1)];
        const ll b = brute_orbits(n, k, cyclic_group(n), c);
        for (ll m : mods)
            if (n % m) BU_CHECK(necklace_count_by_color_mod(c, m) == b % m);
        BU_CHECK(necklace_count_by_color(c) && *necklace_count_by_color(c) == b);
        ++cases;
    }
    // 色の個数の全部の組での合計 = necklace_count(n, k)
    for (int n = 1; n <= 14; ++n)
        for (int k = 1; k <= 3; ++k) {
            i128 tot = 0;
            ll totm = 0;
            std::vector<ll> c(k, 0);
            std::vector<std::vector<ll>> all;
            // k = 1, 2, 3 の組を全部作る
            if (k == 1) all = {{n}};
            if (k == 2)
                for (int a = 0; a <= n; ++a) all.push_back({a, n - a});
            if (k == 3)
                for (int a = 0; a <= n; ++a)
                    for (int b = 0; a + b <= n; ++b) all.push_back({a, b, n - a - b});
            for (const auto& cc : all) {
                tot += *necklace_count_by_color(cc);
                totm = (totm + necklace_count_by_color_mod(cc, 998244353)) % 998244353;
            }
            BU_CHECK(tot == *necklace_count(n, k));
            BU_CHECK(totm == necklace_count_mod(n, k, 998244353));
            ++cases;
        }
    BU_CHECK(*necklace_count_by_color({}) == 1 && necklace_count_by_color_mod({}, 7) == 1);
    BU_CHECK(*necklace_count_by_color({0, 0}) == 1);
    BU_CHECK(*necklace_count_by_color({4, 0}) == 1 && *necklace_count_by_color({2, 2}) == 2);
}

// ランダムな置換群（生成元 1〜2 個）
static void test_groups(std::mt19937_64& rng) {
    const std::vector<ll> mods = {998244353, 1000000007, 1009};
    for (int it = 0; it < 80 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 6);
        std::vector<std::vector<int>> gens;
        const int ng = (int)rnd(rng, 1, 2);
        for (int g = 0; g < ng; ++g) {
            std::vector<int> p(n);
            std::iota(p.begin(), p.end(), 0);
            std::shuffle(p.begin(), p.end(), rng);
            gens.push_back(p);
        }
        const auto grp = generate_group(n, gens);
        const int k = (int)rnd(rng, 1, 3);
        const ll b = brute_orbits(n, k, grp);
        for (ll m : mods)
            if ((ll)grp.size() % m) BU_CHECK(burnside_count_mod(grp, k, m) == b % m);
        BU_CHECK(burnside_count(grp, k) && *burnside_count(grp, k) == b);
        // サイクル数
        for (const auto& p : grp) {
            std::vector<char> seen(n, 0);
            int cyc = 0;
            for (int i = 0; i < n; ++i)
                if (!seen[i]) {
                    ++cyc;
                    for (int j = i; !seen[j]; j = p[j]) seen[j] = 1;
                }
            BU_CHECK(permutation_cycle_count(p) == cyc);
        }
        ++cases;
    }
    BU_CHECK(burnside_count_mod({}, 3, 7) == 0 && !burnside_count({}, 3));
}

static void test_medium(std::mt19937_64& rng) {
    // 回転の和の古典的な式（Σ k^{gcd(r, n)}）と比べる
    for (int n = 1; n <= 40; ++n)
        for (int k = 1; k <= 6; ++k) {
            double lg = n * std::log((double)k);
            const auto v = necklace_count(n, k);
            if (lg < 80) {
                BU_CHECK(v && *v == classical_necklace(n, k));
            }
            if (lg > 90) BU_CHECK(!v);  // 確実にあふれる
            // mod 版との一致（そのままの数 % p）
            if (v)
                for (ll m : {998244353LL, 1000000007LL}) BU_CHECK(necklace_count_mod(n, k, m) == (ll)(*v % m));
            const auto bv = bracelet_count(n, k);
            if (bv) {
                BU_CHECK(*bv <= *v && 2 * *bv >= *v);  // ブレスレットはネックレスの 1/2 以上 1 倍以下
                for (ll m : {998244353LL, 1000000007LL}) BU_CHECK(bracelet_count_mod(n, k, m) == (ll)(*bv % m));
                // 裏返しの動かない数を dihedral の置換から数える（n が小さいとき）
                if (n <= 14 && lg < 70) BU_CHECK(*bv == *burnside_count(dihedral_group(n), k));
            }
            if (lg < 80) BU_CHECK(bv.has_value());
            ++cases;
        }
    // n が素数: (k^n − k)/n + k
    for (ll q : {2LL, 3LL, 5LL, 7LL, 101LL, 999983LL, 1000000007LL, 998244353LL}) {
        for (ll k : {1LL, 2LL, 3LL, 10LL, 1000000006LL}) {
            const ll m = 998244353;
            if (q % m == 0) continue;
            const ll lhs = necklace_count_mod(q, k, m);
            const ll kq = burnside_internal::powmod(k, q, m);
            const ll rhs = ((kq - k % m + m) % m * burnside_internal::invmod(q % m, m) + k) % m;
            BU_CHECK(lhs == rhs);
            ++cases;
        }
    }
    // 巨大な n（約数が多い）でも動く。n = 963761198400 の約数は 6720 個
    BU_CHECK(burnside_internal::divisors_phi(963761198400LL).size() == 6720);
    {
        const auto ds = burnside_internal::divisors_phi(720);
        ll sp = 0;
        for (auto& d : ds) sp += d.phi;
        BU_CHECK(sp == 720 && ds.size() == 30);  // Σ_{d|n} φ(d) = n
        for (auto& d : ds) {
            ll cnt = 0;
            for (ll i = 1; i <= d.d; ++i) cnt += std::gcd(i, d.d) == 1;
            BU_CHECK(720 % d.d == 0 && d.phi == cnt);
        }
    }
    for (ll n : {1LL, 2LL, 36LL, 1LL << 40, 963761198400LL, 999999999989LL, 1000000007LL * 3}) {
        const ll m = 998244353;
        BU_CHECK(necklace_count_mod(n, 2, m) >= 0);
        // n が素数または 2 べきなどで Σ φ(d) = n なので k = 1 なら 1
        BU_CHECK(necklace_count_mod(n, 1, m) == 1);
        BU_CHECK(bracelet_count_mod(n, 1, m) == 1);
        ++cases;
    }
    // 色の個数指定: 大きい個数（mod）と、2 色の場合の別の式 (1/n) Σ_{d|g} φ(d) C(n/d, a/d)
    for (int it = 0; it < 30; ++it) {
        const ll a = rnd(rng, 0, 60), b = rnd(rng, 0, 60);
        if (a + b == 0) continue;
        const ll m = 1000000007;
        std::vector<ll> c = {a, b};
        // 二項係数を Pascal で
        static std::vector<std::vector<ll>> pas;
        if (pas.empty()) {
            pas.assign(130, std::vector<ll>(130, 0));
            for (int i = 0; i < 130; ++i) {
                pas[i][0] = 1;
                for (int j = 1; j <= i; ++j) pas[i][j] = (pas[i - 1][j - 1] + (j <= i - 1 ? pas[i - 1][j] : 0)) % m;
            }
        }
        ll s = 0;
        const ll g = std::gcd(a, b);
        for (ll d = 1; d <= g; ++d)
            if (g % d == 0) {
                ll phi = 0;
                for (ll i = 1; i <= d; ++i) phi += std::gcd(i, d) == 1;
                s = (s + phi % m * pas[(a + b) / d][a / d]) % m;
            }
        const ll expect = s * burnside_internal::invmod((a + b) % m, m) % m;
        BU_CHECK(necklace_count_by_color_mod(c, m) == expect);
        const auto ex = necklace_count_by_color(c);
        if (ex) BU_CHECK((ll)(*ex % m) == expect);
        if (a + b <= 100) BU_CHECK(ex.has_value());  // C(100, 50) ≈ 10^29 は収まる
        ++cases;
    }
    // そのままの数があふれるとき nullopt
    BU_CHECK(!necklace_count(200, 10) && !bracelet_count(200, 10) && !necklace_count(1000000, 2));
    BU_CHECK(!burnside_count(cyclic_group(130), 10));
    BU_CHECK(!necklace_count_by_color({200, 200}));
    // 境界: 2^126 付近。k = 2, n = 127 → 2^127 は収まらない（合計 > 2^127 − 1）
    BU_CHECK(necklace_count(126, 2).has_value() && !necklace_count(127, 2).has_value() && necklace_count(100, 2).has_value());
    BU_CHECK(*necklace_count(64, 2) == classical_necklace(64, 2) && *necklace_count(63, 3) == classical_necklace(63, 3));
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    test_small(rng);
    test_groups(rng);
    test_medium(rng);
    std::cout << "[math_burnside] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_burnside] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const ll m = 998244353;
    ll chk = 0;
    int Q = TEST_SCALE == 1 ? 200 : 10000;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) chk += necklace_count_mod(rnd(rng, 1, 1000000000), rnd(rng, 1, 1000000000), m) + bracelet_count_mod(rnd(rng, 1, 1000000000), 3, m);
    const ll t1 = elapsed_ms(t0);
    Q = TEST_SCALE == 1 ? 3 : 100;
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) chk += necklace_count_mod(963761198400LL, 5 + i, m);
    const ll t2 = elapsed_ms(t0);
    const int L = TEST_SCALE == 1 ? 200 : 1000;  // 長さ L の置換が L 個（巡回群）
    const auto grp = cyclic_group(L);
    t0 = std::chrono::steady_clock::now();
    chk += burnside_count_mod(grp, 7, m);
    const ll t3 = elapsed_ms(t0);
    std::vector<ll> c(TEST_SCALE == 1 ? 20 : 1000, TEST_SCALE == 1 ? 6 : 200);  // 色 1000 種類 × 200 個 → n = 2×10^5
    t0 = std::chrono::steady_clock::now();
    chk += necklace_count_by_color_mod(c, m);
    const ll t4 = elapsed_ms(t0);
    std::cout << "[math_burnside] benchmark: n ≤ 10^9 のネックレス・ブレスレット mod を各 " << (TEST_SCALE == 1 ? 200 : 10000) << " 回 " << t1 << " ms / n = 963761198400（約数 6720 個）を "
              << Q << " 回 " << t2 << " ms / 巡回群 |G| = " << L << " の burnside_count_mod " << t3 << " ms / 色 " << c.size() << " 種の necklace_count_by_color_mod (n = "
              << (ll)c.size() * c[0] << ") " << t4 << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace burn_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace burn_demo {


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
#define SHOW(expr, comment) burn_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    burn_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


using burn_test::i128_str;
using i128 = __int128;
static void demo() {
    banner("バーンサイドの補題（math_burnside） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  necklace_count_mod(n, k, mod) / bracelet_count_mod(n, k, mod) / necklace_count(n, k) / bracelet_count(n, k)\n"
              << "  necklace_count_by_color_mod(c, mod) / necklace_count_by_color(c) / burnside_count_mod(perms, k, mod) / burnside_count(perms, k) / permutation_cycle_count(perm)\n";

    api("【1】 necklace_count_mod(n, k, mod) / necklace_count(n, k)", "long long / optional<__int128>", "長さ n・k 色の輪を回転で同一視した数（(1/n) Σ_{d|n} φ(d) k^{n/d}）。mod は素数・n % mod ≠ 0。そのままの数は収まらなければ nullopt", "O(√n + d(n) log n)");
    SHOW(necklace_count_mod(6, 2, 998244353), "長さ 6・2 色のネックレス = 14");
    SHOW(i128_str(*necklace_count(10, 3)), "そのままの数（__int128 は文字列にして表示）");
    SHOW(necklace_count(200, 10).has_value(), "10^200 は __int128 に収まらず nullopt");
    SHOW(necklace_count_mod(1000000000000LL, 1000000000, 998244353), "n = 10^12 でも約数を試し割りして求まる");

    api("【2】 bracelet_count_mod(n, k, mod) / bracelet_count(n, k)", "long long / optional<__int128>", "回転と裏返しで同一視した数（ブレスレット）。mod は 3 以上の素数", "O(√n + d(n) log n)");
    SHOW(bracelet_count_mod(6, 2, 998244353), "長さ 6・2 色のブレスレット = 13");
    SHOW(i128_str(*bracelet_count(10, 3)), "そのままの数");

    api("【3】 necklace_count_by_color_mod(c, mod) / necklace_count_by_color(c)", "long long / optional<__int128>", "色 i をちょうど c[i] 個使うネックレスの数 (1/n) Σ_{d | gcd(c)} φ(d)·多項係数。mod は素数で n = Σc より大きい", "O(n + m·d(g))");
    SHOW(necklace_count_by_color_mod({2, 2}, 998244353), "aabb と abab の 2 通り");
    SHOW(i128_str(*necklace_count_by_color({2, 2, 2})), "色 3 種を 2 個ずつ = 16");
    SHOW(i128_str(*necklace_count_by_color({4, 2, 0})), "個数 0 の色があってもよい = 3");

    api("【4】 burnside_count_mod(perms, k, mod) / burnside_count(perms, k)", "long long / optional<__int128>", "群の全部の元 perms（perms[g][i] = i の行き先）で同一視した k 色の塗り分けの数 = Σ k^{サイクル数} / |G|", "O(|G|·n)");
    RUN(std::vector<std::vector<int>> g4 = {{0, 1, 2, 3}, {1, 2, 3, 0}, {2, 3, 0, 1}, {3, 0, 1, 2}});
    SHOW(burnside_count_mod(g4, 2, 998244353), "4 回転の群・2 色 = 6（ネックレス）");
    RUN(g4.insert(g4.end(), {{0, 3, 2, 1}, {1, 0, 3, 2}, {2, 1, 0, 3}, {3, 2, 1, 0}}));
    SHOW(i128_str(*burnside_count(g4, 2)), "裏返しも入れた 8 元（二面体群）= 6（ブレスレット）");
    SHOW(i128_str(*burnside_count(g4, 3)), "3 色なら 21");

    api("【5】 permutation_cycle_count(perm)", "int", "置換のサイクルの数", "O(n)");
    SHOW(permutation_cycle_count({1, 0, 3, 2, 4}), "(0 1)(2 3)(4) の 3 個");
}

}  // namespace burn_demo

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
    burn_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    burn_test::benchmark();    // 速度計測
    burn_demo::demo();         // 使い方デモ
    return 0;
}
