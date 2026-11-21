// =============================================================================
//  ⌊N/i⌋ の点だけで持つ累積和（ディリクレ積・ディリクレ逆元・杜教篩、φ・μ の累積和）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  数論的関数 f の累積和 F(v) = Σ_{n ≤ v} f(n) を、v = ⌊N/i⌋ の形の点（約 2√N 個）だけで持つ。
//  これだけで「f * g（ディリクレ積）の累積和」「f の逆元の累積和」「g と f * g の累積和から f の累積和（杜教篩）」が
//  N が 10^10 程度でも求まる。表は vector<T> で、番号は QuotientTable が付ける
//    例: φ の累積和・メビウス関数の累積和（Σμ）、Σ_{i ≤ N} (約数の個数)・Σ gcd(i, N) 系の式の和、乗法的関数の累積和全般
//        （ABC・ARC のレート 1000 前後ではほぼ出ないが、AtCoder の和を求める問題の一般形）
//
//  機能一覧（T は long long・__int128・modint など + − × ÷ と T(long long) が使える型）                  計算量
//    QuotientTable qt(N) / qt(N, K)   点 v = 0〜K（全部）と v = ⌊N/i⌋ > K（i ≤ N/(K+1)）の表の番号付け。K を省くと K = ⌊√N⌋   O(1)
//      qt.size() / qt.value(k) / qt.index(v)   点の個数 / k 番目の点（小さい順） / 点 v の番号（v = ⌊N/i⌋ か 0〜K のものだけ）   O(1)
//      qt.index_div(i)                 ⌊N/i⌋ の番号                                                                          O(1)
//      qt.small_limit() / qt.large_count()   K / 大きい側の点の個数 N/(K+1)
//      QuotientTable::balanced_limit(N)    0.4 N^{2/3} の K（前半を篩う版の目安。qt(N, QuotientTable::balanced_limit(N))）
//    make_prefix_table<T>(qt, fn)     F[k] = fn(value(k))（v ≥ 1。F[0] = 0）で表を作る。fn は累積和を返す関数                O(点の数)
//    point_values(qt, F)              0〜K の f(a)（F の隣どうしの差）の vector（f[0] = 0）                                   O(K)
//    dirichlet_prefix_mul(qt, F, G)   f * g の累積和の表                                         O(K log K + N / √K)（K = N^{2/3} で O(N^{2/3})）
//    dirichlet_prefix_inverse(qt, F)  f の逆元（f * g = ε）の累積和の表。f(1) が逆元をもつこと（整数なら ±1）                 同上
//    dirichlet_prefix_divide(qt, G, H, F_small)   H = f * g が表で渡されたとき f の累積和の表（g(1) が逆元をもつこと）
//                                     F_small = 0〜K の f の累積和（空なら前半も自分で求める O(K^{1.5})）                  O(N / √K)（F_small あり）
//    du_jiao_sieve<T>(qt, g_prefix, h_prefix, f_small)   杜教篩：g_prefix(v)・h_prefix(v) を v ごとに呼ぶ関数で渡す版（上と同じ） 同上
//    totient_prefix_table<T>(qt)      Σ_{n ≤ v} φ(n) の表（前半は線形篩）                                                    O(K + N / √K)
//    mobius_prefix_table<T>(qt)       Σ_{n ≤ v} μ(n) の表（メルテンス関数）
//
//  使い方の流れ:  QuotientTable qt(N, QuotientTable::balanced_limit(N));  auto F = totient_prefix_table<__int128>(qt);
//                 答え = F[qt.index(N)]（= F.back()）。N 以外の点は F[qt.index(N / i)]
//  注意: 累積和が long long に収まらないなら T を __int128 か modint に（Σφ(n ≤ N) は N = 5×10^9 を超えると long long に収まらない）。
//        long long の T で逆元・杜教篩を使うときは f(1)・g(1) が ±1 のときだけ（割り算が割り切れる）。
//        表の大きさは K + N/(K+1) + 1。K を大きくすると速いが、メモリは 8 バイト × 点の数 × 表の数。N ≤ 10^12 くらいまで
//  速さの目安: N = 10^10 で Σφ（__int128）約 0.43 秒・Σμ（long long）約 0.23 秒（K = balanced_limit）。N = 10^11 の Σμ で約 1 秒。
//              K = √N のままなら N = 10^9 の Σμ が約 0.11 秒（O(N^{3/4})）。1 * 1 と 1 の逆元（N = 10^9）で約 0.12 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dirp_test::random_test()  … 愚直なディリクレ積・逆元・φ・μ との突き合わせ（long long・__int128・mod の 3 種類の T）
//    dirp_test::benchmark()    … 速度計測
//    dirp_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace dirp_internal {
inline long long isqrt_floor(long long n) {  // ⌊√n⌋
    if (n <= 0) return 0;
    long long r = (long long)std::sqrt((double)n);
    while (r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    return r;
}
}  // namespace dirp_internal

// ⌊N/i⌋ の点の番号付け。小さい点は 0〜K を全部、大きい点は ⌊N/i⌋（i = N/(K+1) 〜 1、値の小さい順）
struct QuotientTable {
    long long N, K, t;  // N / 小さい側の上限 / 大きい側の点の個数（i = 1〜t）
    explicit QuotientTable(long long n, long long small_limit = 0) : N(n < 0 ? 0 : n) {
        K = std::min(N, std::max(small_limit, dirp_internal::isqrt_floor(N)));  // √N 以上（N が上限）
        t = N / (K + 1);
    }
    static long long balanced_limit(long long n) {  // 0.4 N^{2/3}（実測で速い係数）
        if (n <= 0) return 0;
        return std::min(n, (long long)(0.4 * std::pow((double)n, 2.0 / 3.0)));
    }
    long long size() const { return K + 1 + t; }
    long long small_limit() const { return K; }
    long long large_count() const { return t; }
    long long value(long long k) const { return k <= K ? k : N / (K + 1 + t - k); }
    long long index(long long v) const { return v <= K ? v : K + 1 + t - N / v; }  // v は 0〜K か ⌊N/i⌋
    long long index_div(long long i) const { return index(N / i); }                // ⌊N/i⌋ の番号（i ≥ 1）
};

namespace dirp_internal {
// 点 n（番号は n ≤ K なら n、そうでなければ n = ⌊N/i⌋ の i から決まる）での
//   Σ_{a ≤ r} f(a) G(n/a) + Σ_{b ≤ r} g(b) F(n/b) − F(r) G(r)    （r = ⌊√n⌋。ディリクレ積の累積和の双曲線法）
// から a = 1 の項（a0 = 2 のとき）・b = 1 の項（b0 = 2 のとき）を除いたもの
template <class T>
T hyper_part(const QuotientTable& qt, const T* F, const T* G, long long n, long long i, int a0, int b0) {
    const long long K = qt.K, t = qt.t, base = K + 1 + t;
    const long long r = isqrt_floor(n);
    const long long cut = n > K ? std::min(r, t / i) : 0;  // a ≤ cut なら n/a も大きい側の点（番号 base − i a）
    const long long self = n > K ? base - i : n;
    T s = T();
    if (a0 <= 1) s += (F[1] - F[0]) * G[self];
    if (b0 <= 1) s += (G[1] - G[0]) * F[self];
    long long a = 2;
    for (; a <= cut; ++a) {
        const long long id = base - i * a;
        s += (F[a] - F[a - 1]) * G[id] + (G[a] - G[a - 1]) * F[id];
    }
    for (; a <= r; ++a) {
        const long long id = n / a;
        s += (F[a] - F[a - 1]) * G[id] + (G[a] - G[a - 1]) * F[id];
    }
    s -= F[r] * G[r];
    return s;
}
}  // namespace dirp_internal

template <class T, class Fn>
std::vector<T> make_prefix_table(const QuotientTable& qt, Fn fn) {  // fn(v) = Σ_{n ≤ v} f(n)
    std::vector<T> F((size_t)qt.size(), T());
    for (long long k = 1; k < qt.size(); ++k) F[k] = fn(qt.value(k));
    return F;
}

template <class T>
std::vector<T> point_values(const QuotientTable& qt, const std::vector<T>& F) {  // f(0〜K)
    std::vector<T> f((size_t)qt.K + 1, T());
    for (long long a = 1; a <= qt.K; ++a) f[a] = F[a] - F[a - 1];
    return f;
}

// f * g の累積和の表
template <class T>
std::vector<T> dirichlet_prefix_mul(const QuotientTable& qt, const std::vector<T>& F, const std::vector<T>& G) {
    const long long K = qt.K, t = qt.t;
    std::vector<T> H((size_t)qt.size(), T());
    const std::vector<T> f = point_values(qt, F), g = point_values(qt, G);
    for (long long d = 1; d <= K; ++d) {  // 小さい側は調和級数で
        const T fd = f[d];
        for (long long m = d, e = 1; m <= K; m += d, ++e) H[m] += fd * g[e];
    }
    for (long long n = 1; n <= K; ++n) H[n] += H[n - 1];
    for (long long j = 0; j < t; ++j) {  // 大きい側は双曲線法（値の小さい順）
        const long long i = t - j;
        H[K + 1 + j] = dirp_internal::hyper_part(qt, F.data(), G.data(), qt.N / i, i, 1, 1);
    }
    return H;
}

// f の逆元（f * g = ε となる g）の累積和の表。f(1) = F[1] が逆元をもつこと
template <class T>
std::vector<T> dirichlet_prefix_inverse(const QuotientTable& qt, const std::vector<T>& F) {
    const long long K = qt.K, t = qt.t;
    std::vector<T> G((size_t)qt.size(), T());
    if (K < 1) return G;
    const std::vector<T> f = point_values(qt, F);
    const T inv = T(1) / f[1];
    std::vector<T> acc((size_t)K + 1, T());  // acc[n] = Σ_{d | n, d ≥ 2} f(d) g(n / d)
    for (long long i = 1; i <= K; ++i) {
        const T gi = i == 1 ? inv : (T() - acc[i]) * inv;
        G[i] = G[i - 1] + gi;
        for (long long j = 2, m = 2 * i; m <= K; ++j, m += i) acc[m] += f[j] * gi;
    }
    for (long long j = 0; j < t; ++j) {
        const long long i = t - j, k = K + 1 + j;
        G[k] = (T(1) - dirp_internal::hyper_part(qt, F.data(), G.data(), qt.N / i, i, 2, 1)) * inv;
    }
    return G;
}

// H = f * g の累積和の表 H と g の累積和の表 G から、f の累積和の表を返す。g(1) = G[1] が逆元をもつこと。
// F_small が空でないなら 0〜K の f の累積和（長さ K + 1）で、前半に使う（H の前半は見ない）。空なら前半も求める（O(K^{1.5})）
template <class T>
std::vector<T> dirichlet_prefix_divide(const QuotientTable& qt, const std::vector<T>& G, const std::vector<T>& H,
                                       const std::vector<T>& F_small = std::vector<T>()) {
    const long long K = qt.K, t = qt.t;
    std::vector<T> F((size_t)qt.size(), T());
    if (K < 1) return F;
    const T inv = T(1) / G[1];
    if (!F_small.empty()) {
        if ((long long)F_small.size() != K + 1) throw std::invalid_argument("dirichlet_prefix_divide: F_small の長さが K + 1 でない");
        for (long long a = 0; a <= K; ++a) F[a] = F_small[a];
    } else {
        F[1] = H[1] * inv;
        for (long long n = 2; n <= K; ++n) F[n] = (H[n] - dirp_internal::hyper_part(qt, F.data(), G.data(), n, 0, 1, 2)) * inv;
    }
    for (long long j = 0; j < t; ++j) {
        const long long i = t - j, k = K + 1 + j;
        F[k] = (H[k] - dirp_internal::hyper_part(qt, F.data(), G.data(), qt.N / i, i, 1, 2)) * inv;
    }
    return F;
}

// 杜教篩：g_prefix(v) = Σ_{n ≤ v} g(n)、h_prefix(v) = Σ_{n ≤ v} (f * g)(n) を v ごとに呼ぶ関数で渡す（v ≥ 1）。
// f_small は 0〜K の f の累積和（空なら前半も求める）。T は明示する:  du_jiao_sieve<long long>(qt, g, h, f_small)
template <class T, class GS, class HS>
std::vector<T> du_jiao_sieve(const QuotientTable& qt, GS g_prefix, HS h_prefix, const std::vector<T>& f_small = std::vector<T>()) {
    const std::vector<T> G = make_prefix_table<T>(qt, g_prefix);
    std::vector<T> H((size_t)qt.size(), T());
    for (long long k = f_small.empty() ? 1 : qt.K + 1; k < qt.size(); ++k) H[k] = h_prefix(qt.value(k));
    return dirichlet_prefix_divide(qt, G, H, f_small);
}

namespace dirp_internal {
template <class T>
T triangular(long long v) {  // v (v + 1) / 2
    long long a = v, b = v + 1;
    if (a % 2 == 0) a /= 2; else b /= 2;
    return T(a) * T(b);
}
}  // namespace dirp_internal

// Σ_{n ≤ v} φ(n) の表（φ * 1 = id より、g = 1・h = v(v+1)/2）
template <class T>
std::vector<T> totient_prefix_table(const QuotientTable& qt) {
    const long long K = qt.K;
    std::vector<T> f_small((size_t)K + 1, T());
    if (K >= 1) {  // 線形篩で φ を K まで
        std::vector<int> phi((size_t)K + 1, 0), primes;
        phi[1] = 1;
        for (long long i = 2; i <= K; ++i) {
            if (phi[i] == 0) phi[i] = (int)(i - 1), primes.push_back((int)i);
            for (const int p : primes) {
                if (i * p > K) break;
                if (i % p == 0) { phi[i * p] = phi[i] * p; break; }
                phi[i * p] = phi[i] * (p - 1);
            }
        }
        for (long long a = 1; a <= K; ++a) f_small[a] = f_small[a - 1] + T((long long)phi[a]);
    }
    return du_jiao_sieve<T>(
        qt, [](long long v) { return T(v); }, [](long long v) { return dirp_internal::triangular<T>(v); }, f_small);
}

// Σ_{n ≤ v} μ(n) の表（μ * 1 = ε より、g = 1・h = 1）
template <class T>
std::vector<T> mobius_prefix_table(const QuotientTable& qt) {
    const long long K = qt.K;
    std::vector<T> f_small((size_t)K + 1, T());
    if (K >= 1) {
        std::vector<signed char> mu((size_t)K + 1, 0);
        std::vector<int> primes;
        std::vector<char> comp((size_t)K + 1, 0);
        mu[1] = 1;
        for (long long i = 2; i <= K; ++i) {
            if (!comp[i]) mu[i] = -1, primes.push_back((int)i);
            for (const int p : primes) {
                if (i * p > K) break;
                comp[i * p] = 1;
                if (i % p == 0) { mu[i * p] = 0; break; }
                mu[i * p] = (signed char)-mu[i];
            }
        }
        for (long long a = 1; a <= K; ++a) f_small[a] = f_small[a - 1] + T((long long)mu[a]);
    }
    return du_jiao_sieve<T>(
        qt, [](long long v) { return T(v); }, [](long long) { return T(1); }, f_small);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dirp_mod {  // テスト・デモ用の mod 998244353（本体には入れない。提出時は ACL の modint などを使う）
struct M {
    static constexpr long long MOD = 998244353;
    long long v;
    M(long long x = 0) : v(((x % MOD) + MOD) % MOD) {}
    M& operator+=(const M& o) { v += o.v; if (v >= MOD) v -= MOD; return *this; }
    M& operator-=(const M& o) { v -= o.v; if (v < 0) v += MOD; return *this; }
    M& operator*=(const M& o) { v = v * o.v % MOD; return *this; }
    friend M operator+(M a, const M& b) { return a += b; }
    friend M operator-(M a, const M& b) { return a -= b; }
    friend M operator*(M a, const M& b) { return a *= b; }
    M inv() const {
        long long r = 1, b = v, e = MOD - 2;
        for (; e; e >>= 1, b = b * b % MOD) if (e & 1) r = r * b % MOD;
        return M(r);
    }
    friend M operator/(M a, const M& b) { return a *= b.inv(); }
    friend bool operator==(const M& a, const M& b) { return a.v == b.v; }
    friend bool operator!=(const M& a, const M& b) { return a.v != b.v; }
    friend std::ostream& operator<<(std::ostream& os, const M& a) { return os << a.v; }
};
}  // namespace dirp_mod

namespace dirp_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DIRP_CHECK(...)                                                                                       \
    do {                                                                                                      \
        if (!(__VA_ARGS__)) {                                                                                 \
            std::cerr << "[math_dirichlet_prefix] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                     \
        }                                                                                                     \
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
static ll g_cases = 0;

// 表の番号付けの検査
static void check_table(const QuotientTable& qt) {
    const ll N = qt.N, K = qt.K;
    DIRP_CHECK(qt.small_limit() == K && qt.large_count() == qt.t);
    std::vector<ll> vals;
    for (ll k = 0; k < qt.size(); ++k) vals.push_back(qt.value(k));
    for (size_t k = 1; k < vals.size(); ++k) DIRP_CHECK(vals[k - 1] < vals[k]);  // 小さい順・重複なし
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(qt.index(qt.value(k)) == k);
    DIRP_CHECK(vals.front() == 0 && vals.back() == N);
    // 点の集合 = {0〜K} ∪ {⌊N/i⌋}
    std::vector<ll> want;
    for (ll v = 0; v <= K; ++v) want.push_back(v);
    for (ll i = 1; i <= N; ++i) want.push_back(N / i);
    std::sort(want.begin(), want.end());
    want.erase(std::unique(want.begin(), want.end()), want.end());
    DIRP_CHECK(want == vals);
    for (ll i = 1; i <= N; ++i) DIRP_CHECK(qt.value(qt.index_div(i)) == N / i);
    g_cases += qt.size() + N;
}

// ある T で、愚直なディリクレ積・逆元・杜教篩と突き合わせる。unit = true なら f(1)・g(1) は ±1、false なら 0 以外の任意の値
template <class T>
static void check_ops(ll N, ll K, std::mt19937_64& rng, ll lim, bool unit) {
    const QuotientTable qt(N, K);
    check_table(qt);
    auto rv = [&]() { return T(rnd(rng, -lim, lim)); };
    auto rv1 = [&]() { return unit ? T(rng() & 1 ? 1 : -1) : T(rnd(rng, 1, lim)); };
    std::vector<T> f((size_t)N + 1), g((size_t)N + 1);
    for (ll n = 1; n <= N; ++n) f[n] = rv(), g[n] = rv();
    if (N >= 1) f[1] = rv1(), g[1] = rv1();
    // 愚直: h = f * g、f の逆元 fi
    std::vector<T> h((size_t)N + 1), fi((size_t)N + 1);
    for (ll d = 1; d <= N; ++d)
        for (ll e = 1; d * e <= N; ++e) h[d * e] += f[d] * g[e];
    if (N >= 1) {
        fi[1] = T(1) / f[1];
        for (ll n = 2; n <= N; ++n) {
            T s = T();
            for (ll d = 2; d <= n; ++d)
                if (n % d == 0) s += f[d] * fi[n / d];
            fi[n] = (T() - s) * fi[1];
        }
    }
    auto pre = [&](const std::vector<T>& a) {
        std::vector<T> p((size_t)N + 1);
        for (ll n = 1; n <= N; ++n) p[n] = p[n - 1] + a[n];
        return p;
    };
    const std::vector<T> Fp = pre(f), Gp = pre(g), Hp = pre(h), Ip = pre(fi);
    auto table = [&](const std::vector<T>& p) { return make_prefix_table<T>(qt, [&](ll v) { return p[v]; }); };
    const std::vector<T> F = table(Fp), G = table(Gp), H = table(Hp), I = table(Ip);
    DIRP_CHECK(F.size() == (size_t)qt.size());
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(F[k] == Fp[qt.value(k)]);
    { const std::vector<T> pv = point_values(qt, F); for (ll a = 0; a <= qt.K; ++a) DIRP_CHECK(pv[a] == f[a]); }
    // ディリクレ積
    const std::vector<T> M = dirichlet_prefix_mul(qt, F, G);
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(M[k] == H[k]);
    // 逆元
    const std::vector<T> Inv = dirichlet_prefix_inverse(qt, F);
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(Inv[k] == I[k]);
    const std::vector<T> E = dirichlet_prefix_mul(qt, F, Inv);  // f * f^{-1} = ε
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(E[k] == T(qt.value(k) >= 1 ? 1 : 0));
    // 割り算（杜教篩）: 前半あり・なし、表で渡す版・関数で渡す版
    std::vector<T> Fs(Fp.begin(), Fp.begin() + (ptrdiff_t)qt.K + 1);
    const std::vector<T> D1 = dirichlet_prefix_divide(qt, G, H, Fs);
    const std::vector<T> D2 = dirichlet_prefix_divide(qt, G, H);
    const std::vector<T> D3 = du_jiao_sieve<T>(qt, [&](ll v) { return Gp[v]; }, [&](ll v) { return Hp[v]; }, Fs);
    const std::vector<T> D4 = du_jiao_sieve<T>(qt, [&](ll v) { return Gp[v]; }, [&](ll v) { return Hp[v]; });
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(D1[k] == F[k] && D2[k] == F[k] && D3[k] == F[k] && D4[k] == F[k]);
    g_cases += qt.size() * 7;
}

// φ・μ の累積和を愚直（定義どおり）と
template <class T>
static void check_phi_mu(ll N, ll K) {
    std::vector<ll> phi((size_t)N + 1), mu((size_t)N + 1);
    for (ll n = 1; n <= N; ++n) {
        ll c = 0;
        for (ll a = 1; a <= n; ++a) {  // gcd(a, n) = 1 の個数
            ll x = a, y = n;
            while (y) { const ll z = x % y; x = y; y = z; }
            c += x == 1;
        }
        phi[n] = c;
        ll m = n, s = 1;  // μ(n) を素因数分解で
        for (ll p = 2; p * p <= m; ++p) {
            if (m % p) continue;
            m /= p;
            if (m % p == 0) s = 0;
            while (m % p == 0) m /= p;
            if (s) s = -s;
        }
        if (m > 1 && s) s = -s;
        mu[n] = s;
    }
    std::vector<ll> pp((size_t)N + 1), pm((size_t)N + 1);
    for (ll n = 1; n <= N; ++n) pp[n] = pp[n - 1] + phi[n], pm[n] = pm[n - 1] + mu[n];
    const QuotientTable qt(N, K);
    const std::vector<T> A = totient_prefix_table<T>(qt), B = mobius_prefix_table<T>(qt);
    DIRP_CHECK(A.size() == (size_t)qt.size() && B.size() == (size_t)qt.size());
    for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(A[k] == T(pp[qt.value(k)]) && B[k] == T(pm[qt.value(k)]));
    g_cases += qt.size() * 2;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    using dirp_mod::M;
    // 小さい N を全部 × K をいろいろ
    const ll Nmax = TEST_SCALE == 1 ? 24 : 40;
    for (ll N = 0; N <= Nmax; ++N) {
        for (ll K = 0; K <= N + 2; ++K) {
            check_ops<ll>(N, K, rng, 3, true);
            check_ops<M>(N, K, rng, 900000000, false);
            check_phi_mu<ll>(N, K);
        }
    }
    // 少し大きい N（K は乱数）
    const int rounds = 30 * TEST_SCALE;
    for (int it = 0; it < rounds; ++it) {
        const ll N = rnd(rng, 25, TEST_SCALE == 1 ? 150 : 400);
        const ll K = it % 3 == 0 ? 0 : it % 3 == 1 ? QuotientTable::balanced_limit(N) : rnd(rng, 0, N + 3);
        check_ops<ll>(N, K, rng, 1, true);  // 逆元の値が急に大きくなるので小さい値で
        check_ops<M>(N, K, rng, 900000000, false);
        check_ops<__int128>(N, K, rng, 2, true);
        check_phi_mu<ll>(N, K);
        check_phi_mu<__int128>(N, K);
        check_phi_mu<M>(N, K);
    }
    // 大きめの N: 篩で求めた φ・μ の累積和と、別々の K の結果が一致すること、有名な値
    {
        const ll N = TEST_SCALE == 1 ? 200000 : 3000000;
        std::vector<int> phi((size_t)N + 1);
        std::vector<signed char> mu((size_t)N + 1, 1);
        for (ll i = 0; i <= N; ++i) phi[i] = (int)i;
        std::vector<char> comp((size_t)N + 1, 0);
        for (ll p = 2; p <= N; ++p) {
            if (comp[p]) continue;
            for (ll m = p; m <= N; m += p) {
                if (m > p) comp[m] = 1;
                phi[m] -= phi[m] / (int)p;
                mu[m] = (signed char)-mu[m];
            }
            for (ll m = p * p; m <= N; m += p * p) mu[m] = 0;
        }
        ll sp = 0, sm = 0;
        std::vector<ll> pp((size_t)N + 1), pm((size_t)N + 1);
        for (ll n = 1; n <= N; ++n) sp += phi[n], sm += mu[n], pp[n] = sp, pm[n] = sm;
        for (const ll K : {0LL, QuotientTable::balanced_limit(N), N / 7 + 1, N}) {
            const QuotientTable qt(N, K);
            const std::vector<ll> A = totient_prefix_table<ll>(qt), B = mobius_prefix_table<ll>(qt);
            for (ll k = 0; k < qt.size(); ++k) DIRP_CHECK(A[k] == pp[qt.value(k)] && B[k] == pm[qt.value(k)]);
            g_cases += qt.size() * 2;
        }
    }
    {
        const QuotientTable qt(1000000, QuotientTable::balanced_limit(1000000));
        DIRP_CHECK(totient_prefix_table<ll>(qt).back() == 303963552392LL);  // Σ_{n ≤ 10^6} φ(n)
        DIRP_CHECK(mobius_prefix_table<ll>(qt).back() == 212);              // メルテンス関数 M(10^6)
        g_cases += 2;
    }
    // 大きい N でディリクレ積: φ * 1 = id、μ * 1 = ε、1 * 1 = 約数の個数の和（Σ ⌊N/i⌋ で別に求める）
    {
        const ll N = TEST_SCALE == 1 ? 300000 : 20000000;
        const QuotientTable qt(N, QuotientTable::balanced_limit(N));
        const std::vector<ll> one = make_prefix_table<ll>(qt, [](ll v) { return v; });
        const std::vector<ll> idt = make_prefix_table<ll>(qt, [](ll v) { return dirp_internal::triangular<ll>(v); });
        const std::vector<ll> phi = totient_prefix_table<ll>(qt), mu = mobius_prefix_table<ll>(qt);
        const std::vector<ll> a = dirichlet_prefix_mul(qt, phi, one), b = dirichlet_prefix_mul(qt, mu, one);
        const std::vector<ll> inv1 = dirichlet_prefix_inverse(qt, one);
        const std::vector<ll> dd = dirichlet_prefix_mul(qt, one, one);
        for (ll k = 0; k < qt.size(); ++k) {
            const ll v = qt.value(k);
            DIRP_CHECK(a[k] == idt[k] && b[k] == (v >= 1 ? 1 : 0) && inv1[k] == mu[k]);
            ll s = 0;
            for (ll l = 1, r; l <= v; l = r + 1) r = v / (v / l), s += (v / l) * (r - l + 1);
            DIRP_CHECK(dd[k] == s);  // Σ_{n ≤ v} d(n) = Σ_{i ≤ v} ⌊v/i⌋
        }
        g_cases += qt.size() * 4;
    }
    std::cout << "[math_dirichlet_prefix] random_test: OK (" << g_cases << " cases)\n";
}

static void benchmark() {
    if (TEST_SCALE == 1) std::cout << "[math_dirichlet_prefix] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {
        const ll N = TEST_SCALE == 1 ? 1000000LL : 10000000000LL;
        auto t0 = std::chrono::steady_clock::now();
        const QuotientTable qt(N, QuotientTable::balanced_limit(N));
        const std::vector<__int128> A = totient_prefix_table<__int128>(qt);
        const long long ta = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        const std::vector<ll> B = mobius_prefix_table<ll>(qt);
        std::cout << "[math_dirichlet_prefix] benchmark: N = " << N << " で Σφ（__int128）" << ta << " ms / Σμ（long long）"
                  << elapsed_ms(t0) << " ms  (表の点 " << qt.size() << " 個。Σμ = " << B.back() << ", Σφ mod 1000 = " << (long long)(A.back() % 1000) << ")\n";
    }
    {
        const ll N = TEST_SCALE == 1 ? 1000000LL : 1000000000LL;
        auto t0 = std::chrono::steady_clock::now();
        const QuotientTable qt(N);  // K = √N（篩わない版）
        const std::vector<ll> B = mobius_prefix_table<ll>(qt);
        std::cout << "[math_dirichlet_prefix] benchmark: N = " << N << " で K = √N の Σμ（O(N^{3/4})）" << elapsed_ms(t0) << " ms  (Σμ = " << B.back() << ")\n";
    }
    {
        const ll N = TEST_SCALE == 1 ? 1000000LL : 1000000000LL;
        auto t0 = std::chrono::steady_clock::now();
        const QuotientTable qt(N, QuotientTable::balanced_limit(N));
        const std::vector<ll> one = make_prefix_table<ll>(qt, [](ll v) { return v; });
        const std::vector<ll> d = dirichlet_prefix_mul(qt, one, one);
        const std::vector<ll> inv = dirichlet_prefix_inverse(qt, one);
        std::cout << "[math_dirichlet_prefix] benchmark: N = " << N << " で 1 * 1 と 1 の逆元 " << elapsed_ms(t0) << " ms  (Σd(n) mod 1000 = " << d.back() % 1000
                  << ", Σμ = " << inv.back() << ")\n";
    }
}

}  // namespace dirp_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dirp_demo {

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
#define SHOW(expr, comment) dirp_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    dirp_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    using dirp_mod::M;
    banner("⌊N/i⌋ の累積和（math_dirichlet_prefix） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  QuotientTable qt(N[, K]): size / value / index / index_div / small_limit / large_count / balanced_limit(N)\n"
              << "  make_prefix_table<T>(qt, fn) / point_values(qt, F)\n"
              << "  dirichlet_prefix_mul(qt, F, G) / dirichlet_prefix_inverse(qt, F) / dirichlet_prefix_divide(qt, G, H, F_small)\n"
              << "  du_jiao_sieve<T>(qt, g_prefix, h_prefix, f_small) / totient_prefix_table<T>(qt) / mobius_prefix_table<T>(qt)\n";

    api("【1】 QuotientTable qt(N) / qt(N, K)", "QuotientTable", "点の番号付け。0〜K は全部、それより大きい点は ⌊N/i⌋（K を省くと K = ⌊√N⌋）", "O(1)");
    RUN(QuotientTable qt(20));
    SHOW(qt.size(), "点の個数（0〜4 と 5, 6, 10, 20）");
    SHOW(qt.small_limit(), "K = ⌊√20⌋");
    SHOW(qt.large_count(), "大きい側の点の個数 N/(K+1)");
    RUN(std::vector<long long> vs; for (long long k = 0; k < qt.size(); ++k) vs.push_back(qt.value(k)));
    SHOW(vs, "value(k)：k 番目の点（小さい順）");
    SHOW(qt.index(10), "index(v)：点 v の番号（v は 0〜K か ⌊N/i⌋ のとき）");
    SHOW(qt.index_div(3), "index_div(i) = index(N / i)。N/3 = 6 の番号");
    SHOW(QuotientTable::balanced_limit(10000000000LL), "N = 10^10 で前半を篩う長さ（0.4 N^{2/3}）");
    RUN(QuotientTable qt2(20, 8));
    SHOW(qt2.size(), "K = 8 にすると 0〜8 と 10, 20");

    api("【2】 make_prefix_table<T>(qt, fn) / point_values(qt, F)", "vector<T>", "累積和を返す関数から表を作る / 表から f(0〜K) を取り出す", "O(点の数)");
    RUN(auto one = make_prefix_table<long long>(qt, [](long long v) { return v; }));
    SHOW(one[qt.index(20)], "f = 1 の累積和 Σ_{n ≤ 20} 1");
    SHOW(point_values(qt, one), "f(0〜K)");

    api("【3】 dirichlet_prefix_mul(qt, F, G)", "vector<T>", "f * g の累積和の表（f = g = 1 なら約数の個数 d(n)）", "O(K log K + N / √K)");
    RUN(auto dd = dirichlet_prefix_mul(qt, one, one));
    SHOW(dd[qt.index(20)], "Σ_{n ≤ 20} d(n)");
    SHOW(dd[qt.index(6)], "Σ_{n ≤ 6} d(n) = 1+2+2+3+2+4");

    api("【4】 dirichlet_prefix_inverse(qt, F)", "vector<T>", "f の逆元の累積和。1 の逆元は μ なので Σμ になる", "O(K log K + N / √K)");
    RUN(auto mu = dirichlet_prefix_inverse(qt, one));
    SHOW(mu[qt.index(20)], "Σ_{n ≤ 20} μ(n)（メルテンス関数 M(20)）");

    api("【5】 totient_prefix_table<T>(qt) / mobius_prefix_table<T>(qt)", "vector<T>", "Σφ・Σμ の表。T = long long・__int128・mod など", "O(K + N / √K)");
    {
        const long long N = 10000000000LL;
        RUN(QuotientTable big(N, QuotientTable::balanced_limit(N)));
        RUN(auto phi = totient_prefix_table<__int128>(big));
        RUN(auto mer = mobius_prefix_table<long long>(big));
        SHOW((long long)(phi[big.index(N)] % 1000000007), "Σ_{n ≤ 10^10} φ(n) mod 10^9+7（値は 3×10^19 で long long に入らない）");
        SHOW(mer[big.index(N)], "M(10^10)");
        SHOW(mer[big.index(N / 1000)], "M(10^7) = 1037");
        RUN(auto phim = totient_prefix_table<M>(big));
        SHOW(phim[big.index(N)], "同じものを mod 998244353 の型で（本体は + − × ÷ と T(long long) があればよい）");
    }

    api("【6】 dirichlet_prefix_divide(qt, G, H, F_small) / du_jiao_sieve<T>(qt, g_prefix, h_prefix, f_small)", "vector<T>",
        "杜教篩：g の累積和と f * g の累積和から f の累積和。例: φ * 1 = id（g = 1, H(v) = v(v+1)/2）", "O(N / √K)（f_small あり）");
    {
        RUN(auto G = make_prefix_table<long long>(qt, [](long long v) { return v; }));
        RUN(auto H = make_prefix_table<long long>(qt, [](long long v) { return v * (v + 1) / 2; }));
        RUN(std::vector<long long> phi_small = {0, 1, 2, 4, 6});  // 0〜K の φ の累積和（K = 4：φ(1〜4) = 1, 1, 2, 2）
        RUN(auto F = dirichlet_prefix_divide(qt, G, H, phi_small));
        SHOW(F[qt.index(20)], "Σ_{n ≤ 20} φ(n)");
        RUN(auto F2 = du_jiao_sieve<long long>(qt, [](long long v) { return v; }, [](long long v) { return v * (v + 1) / 2; }));
        SHOW(F2[qt.index(20)], "前半（f_small）を渡さない版も同じ（前半は O(K^{1.5}) で求める）");
        SHOW(F2 == F, "");
    }
    note("乗法的関数 f の杜教篩は、f * g が簡単な表になる g（1 や id など）を探し、前半（v ≤ K）を線形篩で求めて f_small に渡す");
}

}  // namespace dirp_demo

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
    dirp_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dirp_test::benchmark();    // 速度計測
    dirp_demo::demo();         // 使い方デモ
    return 0;
}
