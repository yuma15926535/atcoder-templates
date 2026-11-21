// =============================================================================
//  集合冪級数の合成・exp・log・冪（f(a)、exp / log / a^k / 1/a、部分集合畳み込み。mod 998244353、N ≤ 20）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  集合冪級数 a は長さ 2^N の配列（a[S] は集合 S の係数。S の i ビット目 = 要素 i）。積は部分集合畳み込み
//  (a * b)[S] = Σ_{T ⊆ S} a[T] b[S∖T]。1 変数の多項式 f（係数は低い次数から）に対し f(a) = Σ f_i a^i を、
//  最後の要素 x について a = a0 + x a1（x^2 = 0）と分けると f^{(k)}(a0 + x a1) = f^{(k)}(a0) + x a1 f^{(k+1)}(a0)
//  となることを使い、要素を 1 つずつ増やしながら f^{(k)}(a)（k = 0..N−m）を持つ DP で求める（各段でランク付きゼータ変換の畳み込み）。
//  a[∅] ≠ 0 でも扱える（f の a[∅] での微分係数を最初に求める）
//    例: 「連結なものだけ数える（log）」「組分けの数え上げ（exp）」「Σ_k f_k a^k の形の数え上げ」
//
//  機能一覧（a, b は長さ 2^N の vector<long long>。値は mod 998244353 で 0 以上 mod 未満の long long で返す）          計算量
//    sps_subset_convolution(a, b)     部分集合畳み込み                                                      O(2^N N^2)
//    sps_compose(a, f)                f(a) = Σ f_i a^i（f は係数の配列。次数はいくつでもよい。a[∅] ≠ 0 でもよい）   O(2^N N^2 + deg f · N)
//    sps_exp(a)                       exp(a)（a[∅] = 0 が必要）                                              O(2^N N^2)
//    sps_log(a)                       log(a)（a[∅] = 1 が必要）                                              O(2^N N^2)
//    sps_pow(a, k)                    a^k（k は 0 以上の long long。a[∅] = 0 でもよい）                        O(2^N N^2 + log k)
//    sps_inv(a)                       1/a（a[∅] ≠ 0 が必要）                                                 O(2^N N^2)
//
//  注意: 配列の長さが 2 の冪でない・条件を満たさないときは標準エラーに出して abort する。
//        N ≤ 20（メモリは 2^N × N × 4 バイトの表が 3 つほど）。mod は 998244353 固定（N + 1 より大きい素数ならよい）
//  速さの目安: N = 18 で 部分集合畳み込み・合成・exp・log が各 約 0.5 秒、N = 20 で 合成 約 3 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    spsc_test::random_test()  … 部分集合畳み込みを繰り返す愚直解（f(a) = Σ f_i a^i）との突き合わせ
//    spsc_test::benchmark()    … 速度計測
//    spsc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace spsc_internal {
typedef unsigned int u32;
typedef unsigned long long u64;
constexpr u32 MOD = 998244353;
typedef std::vector<u32> Poly;

[[noreturn]] inline void fail(const char* func, const char* msg) {
    std::cerr << func << ": " << msg << "\n";
    std::abort();
}
inline u32 madd(u32 a, u32 b) { a += b; return a >= MOD ? a - MOD : a; }
inline u32 msub(u32 a, u32 b) { return a >= b ? a - b : a + MOD - b; }
inline u32 mmul(u32 a, u32 b) { return (u32)((u64)a * b % MOD); }
inline u32 mpow(u32 a, u64 e) {
    u32 r = 1;
    while (e) {
        if (e & 1) r = mmul(r, a);
        a = mmul(a, a);
        e >>= 1;
    }
    return r;
}
inline u32 minv(u32 a) { return mpow(a, MOD - 2); }
inline u32 mod_ll(long long x) {
    long long r = x % (long long)MOD;
    if (r < 0) r += MOD;
    return (u32)r;
}
// 長さ 2^n → n（そうでなければ abort）
inline int log2_size(size_t sz, const char* func) {
    int n = 0;
    while (((size_t)1 << n) < sz) ++n;
    if (((size_t)1 << n) != sz) fail(func, "length must be a power of two");
    if (n > 22) fail(func, "N too large");
    return n;
}
// ランク付きゼータ変換: hat[S * (m + 1) + r] = Σ_{T ⊆ S, |T| = r} a[T]
inline Poly ranked_zeta(const Poly& a, int m) {
    const size_t sz = (size_t)1 << m, R = (size_t)m + 1;
    Poly hat(sz * R, 0);
    for (size_t S = 0; S < sz; ++S) hat[S * R + (size_t)__builtin_popcountll(S)] = a[S];
    for (int b = 0; b < m; ++b) {
        const size_t bit = (size_t)1 << b;
        for (size_t S = 0; S < sz; ++S)
            if (S & bit) {
                u32* x = &hat[S * R];
                const u32* y = &hat[(S ^ bit) * R];
                for (size_t r = 0; r < R; ++r) x[r] = madd(x[r], y[r]);
            }
    }
    return hat;
}
// hatA（ランク付きゼータ済み）と b の部分集合畳み込み（長さ 2^m）
inline Poly conv_hat(const Poly& hatA, const Poly& b, int m) {
    const size_t sz = (size_t)1 << m, R = (size_t)m + 1;
    Poly hb = ranked_zeta(b, m);
    Poly c(sz * R, 0);
    for (size_t S = 0; S < sz; ++S) {
        const u32* x = &hatA[S * R];
        const u32* y = &hb[S * R];
        u32* z = &c[S * R];
        for (size_t k = 0; k < R; ++k) {
            u64 acc = 0;
            for (size_t i = 0; i <= k; ++i) {
                acc += (u64)x[i] * y[k - i];
                if ((i & 15) == 15) acc %= MOD;
            }
            z[k] = (u32)(acc % MOD);
        }
    }
    for (int bt = 0; bt < m; ++bt) {
        const size_t bit = (size_t)1 << bt;
        for (size_t S = 0; S < sz; ++S)
            if (S & bit) {
                u32* x = &c[S * R];
                const u32* y = &c[(S ^ bit) * R];
                for (size_t r = 0; r < R; ++r) x[r] = msub(x[r], y[r]);
            }
    }
    Poly res(sz);
    for (size_t S = 0; S < sz; ++S) res[S] = c[S * R + (size_t)__builtin_popcountll(S)];
    return res;
}
inline Poly subset_conv(const Poly& a, const Poly& b, int m) { return conv_hat(ranked_zeta(a, m), b, m); }
// D[k] = f^{(k)}(a[∅])（k = 0..n）から f(a) を求める
inline Poly compose_derivs(const Poly& a, int n, const Poly& D) {
    std::vector<Poly> G(n + 1);
    for (int k = 0; k <= n; ++k) G[k] = Poly(1, D[k]);
    for (int m = 0; m < n; ++m) {
        const size_t sz = (size_t)1 << m;
        const Poly am(a.begin() + sz, a.begin() + 2 * sz);  // 要素 m を含む部分の係数
        const Poly hatA = ranked_zeta(am, m);
        for (int k = 0; k + m < n; ++k) {
            Poly up = conv_hat(hatA, G[k + 1], m);
            G[k].insert(G[k].end(), up.begin(), up.end());
        }
        G.resize(n - m);
    }
    return G[0];
}
inline Poly to_poly(const std::vector<long long>& v) {
    Poly p(v.size());
    for (size_t i = 0; i < v.size(); ++i) p[i] = mod_ll(v[i]);
    return p;
}
inline std::vector<long long> to_ll(const Poly& p) { return std::vector<long long>(p.begin(), p.end()); }
}  // namespace spsc_internal

inline std::vector<long long> sps_subset_convolution(const std::vector<long long>& a, const std::vector<long long>& b) {
    using namespace spsc_internal;
    if (a.size() != b.size()) fail("sps_subset_convolution", "lengths differ");
    const int n = log2_size(a.size(), "sps_subset_convolution");
    return to_ll(subset_conv(to_poly(a), to_poly(b), n));
}
inline std::vector<long long> sps_compose(const std::vector<long long>& a, const std::vector<long long>& f) {
    using namespace spsc_internal;
    const int n = log2_size(a.size(), "sps_compose");
    const Poly pa = to_poly(a);
    const u32 c = pa[0];
    // D[k] = f^{(k)}(c) = k! Σ_i f_i C(i, k) c^{i−k}。f を c で割る合成除法を k 回くりかえす（O(deg f · N)）
    Poly g = to_poly(f);
    if (g.empty()) g.push_back(0);
    Poly D(n + 1, 0);
    u32 fk = 1;
    for (int k = 0; k <= n; ++k) {
        // Horner: g(z) = (z − c) q(z) + r。r = g(c)、q が次の g
        const int d = (int)g.size();
        Poly q(d > 1 ? d - 1 : 0, 0);
        u32 carry = 0;
        for (int i = d - 1; i >= 0; --i) {
            const u32 cur = madd(g[i], mmul(carry, c));
            if (i == 0) D[k] = mmul(cur, fk);  // g(c) = cur。f^{(k)}(c)/k! にあたるので k! を掛ける
            else q[i - 1] = cur;
            carry = cur;
        }
        g = q;
        if (g.empty()) g.push_back(0);
        fk = mmul(fk, (u32)(k + 1));
    }
    return to_ll(compose_derivs(pa, n, D));
}
inline std::vector<long long> sps_exp(const std::vector<long long>& a) {
    using namespace spsc_internal;
    const int n = log2_size(a.size(), "sps_exp");
    if (mod_ll(a[0]) != 0) fail("sps_exp", "a[0] must be 0");
    return to_ll(compose_derivs(to_poly(a), n, Poly(n + 1, 1)));
}
inline std::vector<long long> sps_log(const std::vector<long long>& a) {
    using namespace spsc_internal;
    const int n = log2_size(a.size(), "sps_log");
    if (mod_ll(a[0]) != 1) fail("sps_log", "a[0] must be 1");
    Poly D(n + 1, 0);  // log^{(k)}(1) = (−1)^{k−1} (k−1)!
    u32 fact = 1;
    for (int k = 1; k <= n; ++k) {
        D[k] = (k & 1) ? fact : msub(0, fact);
        fact = mmul(fact, (u32)k);
    }
    return to_ll(compose_derivs(to_poly(a), n, D));
}
inline std::vector<long long> sps_pow(const std::vector<long long>& a, long long k) {
    using namespace spsc_internal;
    const int n = log2_size(a.size(), "sps_pow");
    if (k < 0) fail("sps_pow", "k must be >= 0");
    const Poly pa = to_poly(a);
    const u32 c = pa[0];
    Poly D(n + 1, 0);  // (z^k)^{(j)} = k (k−1) … (k−j+1) z^{k−j}
    u32 ff = 1;
    for (int j = 0; j <= n; ++j) {
        if ((long long)j > k) break;
        D[j] = mmul(ff, mpow(c, (u64)(k - j)));
        ff = mmul(ff, mod_ll(k - j));
    }
    return to_ll(compose_derivs(pa, n, D));
}
inline std::vector<long long> sps_inv(const std::vector<long long>& a) {
    using namespace spsc_internal;
    const int n = log2_size(a.size(), "sps_inv");
    const Poly pa = to_poly(a);
    if (pa[0] == 0) fail("sps_inv", "a[0] must be nonzero");
    const u32 ic = minv(pa[0]);
    Poly D(n + 1, 0);  // (1/z)^{(j)} = (−1)^j j! z^{−j−1}
    u32 p = ic, fact = 1;
    for (int j = 0; j <= n; ++j) {
        D[j] = mmul(fact, p);
        if (j & 1) D[j] = msub(0, D[j]);
        fact = mmul(fact, (u32)(j + 1));
        p = mmul(p, ic);
    }
    return to_ll(compose_derivs(pa, n, D));
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace spsc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define SPSC_CHECK(...)                                                                                    \
    do {                                                                                                   \
        if (!(__VA_ARGS__)) {                                                                              \
            std::cerr << "[math_set_power_series_comp] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                  \
        }                                                                                                  \
    } while (0)

using ll = long long;
using VL = std::vector<ll>;
static const ll P = 998244353;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}
static ll pw(ll a, ll e) {
    ll r = 1;
    a = ((a % P) + P) % P;
    while (e) {
        if (e & 1) r = (__int128)r * a % P;
        a = (__int128)a * a % P;
        e >>= 1;
    }
    return r;
}
static ll inv(ll a) { return pw(a, P - 2); }

// ---- 愚直解: 部分集合を全部調べる畳み込み ----
static VL naive_conv(const VL& a, const VL& b) {
    const size_t sz = a.size();
    VL c(sz, 0);
    for (size_t S = 0; S < sz; ++S) {
        ll s = 0;
        for (size_t T = S;; T = (T - 1) & S) {  // T ⊆ S
            s = (s + (__int128)a[T] * b[S ^ T] % P) % P;
            if (T == 0) break;
        }
        c[S] = s;
    }
    return c;
}
static VL unit(size_t sz) {
    VL e(sz, 0);
    e[0] = 1;
    return e;
}
static VL add_scaled(VL x, const VL& y, ll c) {
    for (size_t i = 0; i < x.size(); ++i) x[i] = (x[i] + (__int128)c * y[i]) % P;
    return x;
}
// f(a) = Σ f_i a^i を a^i を順に掛けて求める
static VL naive_compose(const VL& a, const VL& f) {
    VL res(a.size(), 0), pwr = unit(a.size());
    for (size_t i = 0; i < f.size(); ++i) {
        res = add_scaled(res, pwr, ((f[i] % P) + P) % P);
        pwr = naive_conv(pwr, a);
    }
    return res;
}
static VL naive_pow(const VL& a, ll k) {
    VL r = unit(a.size()), x = a;
    while (k) {
        if (k & 1) r = naive_conv(r, x);
        x = naive_conv(x, x);
        k >>= 1;
    }
    return r;
}
static VL rand_sps(std::mt19937_64& rng, int n, int kind) {  // kind: 0 一般, 1 a[∅] = 0, 2 a[∅] = 1
    VL a(1u << n);
    for (auto& v : a) v = (rnd(rng, 0, 7) == 0) ? P - 1 - rnd(rng, 0, 1) : rnd(rng, 0, P - 1);
    if (rnd(rng, 0, 5) == 0)
        for (auto& v : a) v = rnd(rng, -2, 2) < 0 ? P - 1 : rnd(rng, 0, 2);
    if (kind == 1) a[0] = 0;
    if (kind == 2) a[0] = 1;
    if (kind == 0 && a[0] == 0) a[0] = 5;
    return a;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    ll cases = 0;
    for (int n = 0; n <= (TEST_SCALE == 1 ? 6 : 8); ++n) {
        for (int it = 0; it < (n <= 5 ? 12 : 3) * (TEST_SCALE == 1 ? 1 : 3); ++it) {
            const size_t sz = (size_t)1 << n;
            VL a = rand_sps(rng, n, 0), b = rand_sps(rng, n, 0);
            SPSC_CHECK(sps_subset_convolution(a, b) == naive_conv(a, b));
            // 合成: a[∅] が 0 / 一般、f の次数 0〜10（n より大きくても）
            const int d = (int)rnd(rng, 0, 10);
            VL f(d + 1);
            for (auto& v : f) v = rnd(rng, 0, P - 1);
            if (it % 3 == 0) f.assign(d + 1, 0), f[(size_t)rnd(rng, 0, d)] = rnd(rng, 1, 5);
            VL a0 = a;
            if (it % 2 == 0) a0[0] = 0;
            SPSC_CHECK(sps_compose(a0, f) == naive_compose(a0, f));
            SPSC_CHECK(sps_compose(a, f) == naive_compose(a, f));
            SPSC_CHECK(sps_compose(a, VL()) == VL(sz, 0));
            // exp
            VL e = rand_sps(rng, n, 1);
            VL ex(sz, 0), pwr = unit(sz);
            ll fi = 1;
            for (int i = 0; i <= n + 1; ++i) {
                ex = add_scaled(ex, pwr, inv(fi));
                pwr = naive_conv(pwr, e);
                fi = fi * (i + 1) % P;
            }
            SPSC_CHECK(sps_exp(e) == ex);
            // log
            VL l = rand_sps(rng, n, 2);
            VL lm = l;
            lm[0] = 0;
            VL lg(sz, 0);
            pwr = unit(sz);
            for (int i = 1; i <= n + 1; ++i) {
                pwr = naive_conv(pwr, lm);
                lg = add_scaled(lg, pwr, (i & 1) ? inv(i) : (P - inv(i)) % P);
            }
            SPSC_CHECK(sps_log(l) == lg);
            // exp と log は逆
            SPSC_CHECK(sps_exp(sps_log(l)) == l);
            SPSC_CHECK(sps_log(sps_exp(e)) == e);
            // 冪・逆元
            for (ll k : {0LL, 1LL, 2LL, 3LL, 5LL, 11LL, (ll)1e18}) {
                SPSC_CHECK(sps_pow(a, k) == naive_pow(a, k));
                SPSC_CHECK(sps_pow(a0, k) == naive_pow(a0, k));
                cases += 2;
            }
            VL ia = sps_inv(a);
            SPSC_CHECK(naive_conv(a, ia) == unit(sz));
            SPSC_CHECK(sps_inv(ia) == a);
            cases += 11;
        }
    }
    {  // 少し大きい N（愚直は 3^N）
        const int n = TEST_SCALE == 1 ? 8 : 10;
        const VL a = rand_sps(rng, n, 0), b = rand_sps(rng, n, 0);
        SPSC_CHECK(sps_subset_convolution(a, b) == naive_conv(a, b));
        VL f = {3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8};
        SPSC_CHECK(sps_compose(a, f) == naive_compose(a, f));
        VL e = rand_sps(rng, n, 1);
        SPSC_CHECK(sps_exp(sps_log(add_scaled(unit(e.size()), e, 1))) == add_scaled(unit(e.size()), e, 1));
        cases += 3;
    }
    SPSC_CHECK(sps_exp(VL{0}) == VL{1} && sps_log(VL{1}) == VL{0} && sps_pow(VL{3}, 4) == VL{81} && sps_inv(VL{2}) == VL{(P + 1) / 2});
    cases += 1;
    std::cout << "[math_set_power_series_comp] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_set_power_series_comp] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int n = TEST_SCALE == 1 ? 9 : 18;
    VL a = rand_sps(rng, n, 1), b = rand_sps(rng, n, 0);
    VL f(n + 1);
    for (auto& v : f) v = rnd(rng, 0, P - 1);
    ll chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    chk += sps_subset_convolution(a, b)[(1u << n) - 1];
    std::cout << "[math_set_power_series_comp] benchmark: sps_subset_convolution N = " << n << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += sps_compose(a, f)[(1u << n) - 1];
    std::cout << "[math_set_power_series_comp] benchmark: sps_compose N = " << n << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += sps_exp(a)[(1u << n) - 1];
    std::cout << "[math_set_power_series_comp] benchmark: sps_exp N = " << n << "  " << elapsed_ms(t0) << " ms\n";
    VL c = b;
    c[0] = 1;
    t0 = std::chrono::steady_clock::now();
    chk += sps_log(c)[(1u << n) - 1];
    std::cout << "[math_set_power_series_comp] benchmark: sps_log N = " << n << "  " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace spsc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace spsc_demo {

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
#define SHOW(expr, comment) spsc_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    spsc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    using VL = std::vector<long long>;
    banner("集合冪級数の合成（math_set_power_series_comp） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧（a は長さ 2^N、a[S] は集合 S の係数。値は mod 998244353）\n"
              << "  sps_subset_convolution / sps_compose / sps_exp / sps_log / sps_pow / sps_inv\n";

    api("【1】 sps_subset_convolution(a, b)", "vector<long long>", "(a * b)[S] = Σ_{T ⊆ S} a[T] b[S∖T]", "O(2^N N^2)");
    SHOW(sps_subset_convolution(VL{0, 1, 1, 0}, VL{0, 1, 1, 0}), "要素 0 と 1 の (x0 + x1)^2 = 2 x0 x1");

    api("【2】 sps_compose(a, f)", "vector<long long>", "f(a) = Σ f_i a^i（f は係数の配列。a[∅] ≠ 0 でもよい）", "O(2^N N^2)");
    SHOW(sps_compose(VL{0, 1, 1, 0}, VL{1, 1, 1, 1}), "1 + a + a^2 + a^3（a = x0 + x1）");
    SHOW(sps_compose(VL{2, 1, 0, 0}, VL{0, 0, 1}), "(2 + x0)^2 = 4 + 4 x0");

    api("【3】 sps_exp(a) / sps_log(a)", "vector<long long>", "exp(a)（a[∅] = 0）/ log(a)（a[∅] = 1）。連結な部分の数え上げ ↔ 組分けの数え上げ", "O(2^N N^2)");
    SHOW(sps_exp(VL{0, 1, 1, 0}), "exp(x0 + x1) = 1 + x0 + x1 + x0 x1");
    SHOW(sps_log(VL{1, 1, 1, 1}), "log(1 + x0 + x1 + x0 x1) = x0 + x1");

    api("【4】 sps_pow(a, k) / sps_inv(a)", "vector<long long>", "a^k（k ≥ 0。a[∅] = 0 でもよい）/ 1/a（a[∅] ≠ 0）", "O(2^N N^2)");
    SHOW(sps_pow(VL{0, 1, 1, 0}, 2), "(x0 + x1)^2 = 2 x0 x1");
    SHOW(sps_inv(VL{1, 1, 0, 0}), "1 / (1 + x0) = 1 − x0（mod 上で 998244352）");
}

}  // namespace spsc_demo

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
    spsc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    spsc_test::benchmark();    // 速度計測
    spsc_demo::demo();         // 使い方デモ
    return 0;
}
