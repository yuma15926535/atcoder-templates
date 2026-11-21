// =============================================================================
//  FPS を使った数え上げ（ベルヌーイ数・べき乗和・等比×べき乗の和・スターリング数・分割数・部分和の個数。mod 998244353）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  mod 998244353 の NTT と FPS（逆元・log・exp）を本体に持ち、その上で次の数え上げを O(n log n) 前後で行う。
//  引数・返り値の値はすべて long long（返り値は 0 以上 mod 未満。入力の負の値は mod で割った余りとして扱う）
//    例: 「Σ_{i<N} i^K（N は 10^18、K は 10^5 くらい）」「n 個を k 個の空でない集まりに分ける数（k = 0..n）」
//        「a_i のうちいくつか選んで和が s になる選び方（s = 0..S）」「分割数 p(n)（n ≤ 10^5〜10^6）」
//
//  機能一覧（n・d・k・S は int。返り値の長さは書いたとおり）                                計算量
//    bernoulli_numbers(n)               B_0..B_n（B_1 = −1/2。長さ n + 1）                        O(n log n)
//    bernoulli_numbers_quadratic(n)     同じものを漸化式で（n が小さいとき・検算用）                O(n^2)
//    power_sum_polynomial(d)            Σ_{i<n} i^d を n の多項式で表した係数（長さ d + 2。n^0 から）  O(d log d)
//    power_sum(n, d)                    Σ_{i<n} i^d（0^0 = 1。n ≤ 10^18 の long long）              O(d log d)
//    geometric_power_sum(r, n, d)       Σ_{i<n} r^i i^d（有限和。r = 1 も可。n ≤ 10^18）            O(d log d + log n)
//    geometric_power_sums_infinite(r, d)    F_k = Σ_{i≥0} r^i i^k（k = 0..d。長さ d + 1。r = 1 は空の配列）  O(d log d)
//    geometric_power_sum_infinite(r, d) Σ_{i≥0} r^i i^d（r ≠ 1。mod 上で 1/(1 − r) 系の値。r = 1 は −1）
//    stirling2_row(n)                   S(n, k) k = 0..n（第 2 種。n 個を k 個の空でない集合に）     O(n log n)
//    stirling2_column(k, N)             S(n, k) n = 0..N（長さ N + 1）                              O(N log N)
//    stirling1_unsigned_row(n)          c(n, k) k = 0..n（第 1 種の符号なし = k 個の巡回置換に）     O(n log n)
//    stirling1_row(n) / stirling1_column(k, N)    符号つき s(n, k) = (−1)^(n−k) c(n, k) の行 / 列
//    stirling1_unsigned_column(k, N)    c(n, k) n = 0..N
//    partition_numbers(n)               p(0..n)（分割数。長さ n + 1）                              O(n log n)
//    subset_sum_counts(a, S)            a の要素を各 1 個まで使い、和が s になる選び方の個数 s = 0..S（a_i ≥ 0。値が同じでも別の要素。a_i = 0 は 2 倍）  O(N + S log S)
//    multiset_sum_counts(a, S)          a の各要素を何個でも使い、和が s になる個数 s = 0..S（a_i ≥ 1。硬貨の払い方の数え上げ）            O(N + S log S)
//    convolve_998244353(a, b)           畳み込み（長さ |a| + |b| − 1）                              O(n log n)
//    fps_inv_998244353(f, n) / fps_log_998244353(f, n) / fps_exp_998244353(f, n)    最初の n 項の 1/f（f[0] ≠ 0）/ log f（f[0] = 1）/ exp f（f[0] = 0）
//
//  注意: d・n・k・S は mod より十分小さいこと（階乗の逆元を使う）。a_i が条件を満たさないときは標準エラーに出して abort する。
//        r は mod 上の値として扱う（r = 0 のとき 0^0 = 1）。power_sum は B_1 = −1/2 の公式なので「i = 0..n−1」の和
//  速さの目安: n = 2×10^5 で ベルヌーイ数・べき乗和 約 0.12 秒、スターリング数の行 約 0.05〜0.1 秒・列 約 0.25 秒、分割数 約 0.45 秒、
//              部分和の個数（N 個・S = 2×10^5）約 0.4 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    fpsc_test::random_test()  … 定義どおりの DP・漸化式・O(n^2) 版との突き合わせ
//    fpsc_test::benchmark()    … 速度計測
//    fpsc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace fpsc_internal {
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

// 階乗・逆階乗・逆数の表（必要になった分だけ伸ばす）
struct Tables {
    std::vector<u32> fact, ifact, inv;
    Tables() : fact(2, 1), ifact(2, 1), inv(2, 1) { inv[0] = 0; }
    void grow(int n) {
        const int cur = (int)fact.size() - 1;
        if (n <= cur) return;
        const int nn = std::max(n, cur * 2);
        fact.resize(nn + 1), ifact.resize(nn + 1), inv.resize(nn + 1);
        for (int i = cur + 1; i <= nn; ++i) fact[i] = mmul(fact[i - 1], (u32)i);
        ifact[nn] = minv(fact[nn]);
        for (int i = nn; i > cur; --i) ifact[i - 1] = mmul(ifact[i], (u32)i);
        for (int i = cur + 1; i <= nn; ++i) inv[i] = mmul(ifact[i], fact[i - 1]);
    }
};
inline Tables& tb(int n) {
    static Tables t;
    t.grow(n);
    return t;
}

// NTT（周波数間引き + 時間間引きで bit 反転なし）
struct Roots {
    std::vector<u32> rt, irt;  // rt[h + j] = ω_{2h}^j
    Roots() : rt(2, 1), irt(2, 1) {}
    void prepare(int n) {
        const int k = (int)rt.size();
        if (k >= n) return;
        rt.resize(n), irt.resize(n);
        for (int h = k; h < n; h <<= 1) {
            const u32 z = mpow(3, (MOD - 1) / (2 * (u32)h)), iz = minv(z);
            u32 w = 1, iw = 1;
            for (int j = 0; j < h; ++j) {
                rt[h + j] = w, irt[h + j] = iw;
                w = mmul(w, z), iw = mmul(iw, iz);
            }
        }
    }
};
inline Roots& roots(int n) {
    static Roots r;
    r.prepare(n);
    return r;
}
inline void ntt(u32* a, int n) {
    const u32* rt = roots(n).rt.data();
    for (int len = n >> 1; len >= 1; len >>= 1)
        for (int i = 0; i < n; i += 2 * len)
            for (int j = 0; j < len; ++j) {
                const u32 u = a[i + j], v = a[i + j + len];
                a[i + j] = madd(u, v);
                a[i + j + len] = mmul(msub(u, v), rt[len + j]);
            }
}
inline void intt(u32* a, int n) {
    const u32* irt = roots(n).irt.data();
    for (int len = 1; len < n; len <<= 1)
        for (int i = 0; i < n; i += 2 * len)
            for (int j = 0; j < len; ++j) {
                const u32 u = a[i + j], v = mmul(a[i + j + len], irt[len + j]);
                a[i + j] = madd(u, v);
                a[i + j + len] = msub(u, v);
            }
    const u32 ni = minv((u32)n);
    for (int i = 0; i < n; ++i) a[i] = mmul(a[i], ni);
}
inline int ceil_pow2(int n) {
    int s = 1;
    while (s < n) s <<= 1;
    return s;
}
// a * b の最初の need 項（need < 0 なら全部）
inline Poly conv(const Poly& a, const Poly& b, int need = -1) {
    if (a.empty() || b.empty()) return Poly();
    int na = (int)a.size(), nb = (int)b.size();
    const int full = na + nb - 1;
    const int m = need < 0 ? full : std::min(full, need);
    if (m <= 0) return Poly();
    na = std::min(na, m), nb = std::min(nb, m);
    if (std::min(na, nb) <= 24) {
        Poly c(m, 0);
        for (int i = 0; i < na; ++i)
            for (int j = 0; j < nb && i + j < m; ++j) c[i + j] = (u32)((c[i + j] + (u64)a[i] * b[j]) % MOD);
        return c;
    }
    const int sz = ceil_pow2(na + nb - 1);
    Poly fa(sz, 0), fb(sz, 0);
    std::copy(a.begin(), a.begin() + na, fa.begin());
    std::copy(b.begin(), b.begin() + nb, fb.begin());
    ntt(fa.data(), sz), ntt(fb.data(), sz);
    for (int i = 0; i < sz; ++i) fa[i] = mmul(fa[i], fb[i]);
    intt(fa.data(), sz);
    fa.resize(m);
    return fa;
}
// 1/f の最初の n 項（f[0] ≠ 0）
inline Poly poly_inv(const Poly& f, int n) {
    Poly g(1, minv(f[0]));
    for (int m = 1; m < n; m <<= 1) {
        const int sz = 4 * m;
        Poly A(sz, 0), G(sz, 0);
        for (int i = 0; i < 2 * m && i < (int)f.size(); ++i) A[i] = f[i];
        std::copy(g.begin(), g.end(), G.begin());
        ntt(A.data(), sz), ntt(G.data(), sz);
        for (int i = 0; i < sz; ++i) A[i] = mmul(G[i], msub(2, mmul(A[i], G[i])));
        intt(A.data(), sz);
        A.resize(2 * m);
        g.swap(A);
    }
    g.resize(n);
    return g;
}
// log f の最初の n 項（f[0] = 1）
inline Poly poly_log(const Poly& f, int n) {
    Tables& t = tb(n + 1);
    Poly df(n > 1 ? n - 1 : 0, 0);
    for (int i = 1; i < n && i < (int)f.size(); ++i) df[i - 1] = mmul(f[i], (u32)i);
    Poly q = conv(df, poly_inv(f, n), n - 1);
    Poly r(n, 0);
    for (int i = 0; i < (int)q.size(); ++i) r[i + 1] = mmul(q[i], t.inv[i + 1]);
    return r;
}
// exp f の最初の n 項（f[0] = 0）
inline Poly poly_exp(const Poly& f, int n) {
    Poly g(1, 1);
    for (int m = 1; m < n; m <<= 1) {
        const int m2 = 2 * m;
        Poly lg = poly_log(g, m2);
        Poly t(m2, 0);
        for (int i = 0; i < m2; ++i) t[i] = msub(i < (int)f.size() ? f[i] : 0, lg[i]);
        t[0] = madd(t[0], 1);
        g = conv(g, t, m2);
    }
    g.resize(n);
    return g;
}
// h^k の最初の n 項（h[0] = 1、k は mod 未満の非負整数）
inline Poly poly_pow1(const Poly& h, u64 k, int n) {
    Poly l = poly_log(h, n);
    const u32 kk = (u32)(k % MOD);
    for (auto& v : l) v = mmul(v, kk);
    return poly_exp(l, n);
}
// f(x + c)（f は n 項）
inline Poly taylor_shift(const Poly& f, u32 c) {
    const int n = (int)f.size();
    Tables& t = tb(n);
    Poly a(n), b(n);
    for (int i = 0; i < n; ++i) a[n - 1 - i] = mmul(f[i], t.fact[i]);
    u32 p = 1;
    for (int i = 0; i < n; ++i) b[i] = mmul(p, t.ifact[i]), p = mmul(p, c);
    Poly r = conv(a, b, n);
    Poly g(n);
    for (int j = 0; j < n; ++j) g[j] = mmul(t.ifact[j], r[n - 1 - j]);
    return g;
}
// x (x+1) ... (x+n−1) の係数（x^k の係数が符号なし第 1 種スターリング数 c(n, k)）
inline Poly rising_factorial(int n) {
    if (n == 0) return Poly(1, 1);
    if (n & 1) {
        Poly f = rising_factorial(n - 1);
        Poly g(f.size() + 1, 0);
        const u32 c = (u32)(n - 1);
        for (size_t i = 0; i < f.size(); ++i) {
            g[i + 1] = madd(g[i + 1], f[i]);
            g[i] = madd(g[i], mmul(f[i], c));
        }
        return g;
    }
    Poly f = rising_factorial(n / 2);
    Poly g = taylor_shift(f, (u32)(n / 2));
    return conv(f, g);
}
// j^n（j = 0..m）。線形篩
inline Poly pow_table(u64 n, int m) {
    Poly pw(m + 1, 0);
    pw[0] = (n == 0);
    if (m >= 1) pw[1] = 1;
    std::vector<int> primes;
    std::vector<char> comp(m + 1, 0);
    for (int i = 2; i <= m; ++i) {
        if (!comp[i]) primes.push_back(i), pw[i] = mpow((u32)i, n);
        for (int p : primes) {
            if ((long long)i * p > m) break;
            comp[i * p] = 1;
            pw[i * p] = mmul(pw[i], pw[p]);
            if (i % p == 0) break;
        }
    }
    return pw;
}
inline Poly bernoulli(int n) {
    Tables& t = tb(n + 2);
    Poly h(n + 1);
    for (int i = 0; i <= n; ++i) h[i] = t.ifact[i + 1];
    Poly g = poly_inv(h, n + 1);
    for (int i = 0; i <= n; ++i) g[i] = mmul(g[i], t.fact[i]);
    return g;
}
inline Poly geo_infinite(u32 r, int d) {  // F_0..F_d（r ≠ 1）
    Tables& t = tb(d + 1);
    Poly A(d + 1);
    A[0] = msub(1, r);
    const u32 mr = msub(0, r);
    for (int i = 1; i <= d; ++i) A[i] = mmul(mr, t.ifact[i]);
    Poly g = poly_inv(A, d + 1);
    for (int i = 0; i <= d; ++i) g[i] = mmul(g[i], t.fact[i]);
    return g;
}
inline std::vector<long long> to_ll(const Poly& p) { return std::vector<long long>(p.begin(), p.end()); }
inline Poly from_ll(const std::vector<long long>& v) {
    Poly p(v.size());
    for (size_t i = 0; i < v.size(); ++i) p[i] = mod_ll(v[i]);
    return p;
}
}  // namespace fpsc_internal

inline std::vector<long long> convolve_998244353(const std::vector<long long>& a, const std::vector<long long>& b) {
    return fpsc_internal::to_ll(fpsc_internal::conv(fpsc_internal::from_ll(a), fpsc_internal::from_ll(b)));
}
inline std::vector<long long> fps_inv_998244353(const std::vector<long long>& f, int n) {
    if (f.empty() || f[0] % (long long)fpsc_internal::MOD == 0) fpsc_internal::fail("fps_inv_998244353", "f[0] must be nonzero");
    return fpsc_internal::to_ll(fpsc_internal::poly_inv(fpsc_internal::from_ll(f), n));
}
inline std::vector<long long> fps_log_998244353(const std::vector<long long>& f, int n) {
    if (f.empty() || fpsc_internal::mod_ll(f[0]) != 1) fpsc_internal::fail("fps_log_998244353", "f[0] must be 1");
    return fpsc_internal::to_ll(fpsc_internal::poly_log(fpsc_internal::from_ll(f), n));
}
inline std::vector<long long> fps_exp_998244353(const std::vector<long long>& f, int n) {
    if (!f.empty() && fpsc_internal::mod_ll(f[0]) != 0) fpsc_internal::fail("fps_exp_998244353", "f[0] must be 0");
    return fpsc_internal::to_ll(fpsc_internal::poly_exp(fpsc_internal::from_ll(f), n));
}

inline std::vector<long long> bernoulli_numbers(int n) {
    if (n < 0) return std::vector<long long>();
    return fpsc_internal::to_ll(fpsc_internal::bernoulli(n));
}
inline std::vector<long long> bernoulli_numbers_quadratic(int n) {
    using namespace fpsc_internal;
    if (n < 0) return std::vector<long long>();
    Tables& t = tb(n + 2);
    Poly b(n + 1, 0);
    b[0] = 1;
    for (int m = 1; m <= n; ++m) {
        u64 s = 0;
        for (int j = 0; j < m; ++j) s = (s + (u64)mmul(t.ifact[j], b[j]) * t.ifact[m + 1 - j]) % MOD;
        s = s * t.fact[m + 1] % MOD;
        b[m] = msub(0, mmul((u32)s, t.inv[m + 1]));
    }
    return to_ll(b);
}
inline std::vector<long long> power_sum_polynomial(int d) {
    using namespace fpsc_internal;
    if (d < 0) fail("power_sum_polynomial", "d must be >= 0");
    Poly B = bernoulli(d);
    Tables& t = tb(d + 2);
    Poly c(d + 2, 0);
    for (int j = 0; j <= d; ++j) {
        const u32 binom = mmul(t.fact[d + 1], mmul(t.ifact[j], t.ifact[d + 1 - j]));
        c[d + 1 - j] = mmul(mmul(binom, B[j]), t.inv[d + 1]);
    }
    return to_ll(c);
}
inline long long power_sum(long long n, int d) {
    using namespace fpsc_internal;
    if (n < 0 || d < 0) fail("power_sum", "n, d must be >= 0");
    const std::vector<long long> c = power_sum_polynomial(d);
    const u32 x = (u32)(n % (long long)MOD);
    u32 res = 0;
    for (int k = d + 1; k >= 0; --k) res = madd(mmul(res, x), (u32)c[k]);
    return res;
}
inline std::vector<long long> geometric_power_sums_infinite(long long r, int d) {
    using namespace fpsc_internal;
    if (d < 0) return std::vector<long long>();
    const u32 rr = mod_ll(r);
    if (rr == 1) return std::vector<long long>();
    return to_ll(geo_infinite(rr, d));
}
inline long long geometric_power_sum_infinite(long long r, int d) {
    const std::vector<long long> f = geometric_power_sums_infinite(r, d);
    return f.empty() ? -1 : f[d];
}
inline long long geometric_power_sum(long long r, long long n, int d) {
    using namespace fpsc_internal;
    if (n < 0 || d < 0) fail("geometric_power_sum", "n, d must be >= 0");
    const u32 rr = mod_ll(r);
    if (rr == 1) return power_sum(n, d);
    Poly F = geo_infinite(rr, d);
    Tables& t = tb(d + 1);
    const u32 x = (u32)(n % (long long)MOD);
    std::vector<u32> xp(d + 1, 1);
    for (int i = 1; i <= d; ++i) xp[i] = mmul(xp[i - 1], x);
    u32 s = 0;
    for (int k = 0; k <= d; ++k) {
        const u32 binom = mmul(t.fact[d], mmul(t.ifact[k], t.ifact[d - k]));
        s = madd(s, mmul(mmul(binom, xp[d - k]), F[k]));
    }
    return msub(F[d], mmul(mpow(rr, (u64)n), s));
}

inline std::vector<long long> stirling2_row(int n) {
    using namespace fpsc_internal;
    if (n < 0) return std::vector<long long>();
    Tables& t = tb(n + 1);
    Poly a = pow_table((u64)n, n), b(n + 1);
    for (int i = 0; i <= n; ++i) {
        a[i] = mmul(a[i], t.ifact[i]);
        b[i] = (i & 1) ? msub(0, t.ifact[i]) : t.ifact[i];
    }
    return to_ll(conv(a, b, n + 1));
}
inline std::vector<long long> stirling1_unsigned_row(int n) {
    if (n < 0) return std::vector<long long>();
    return fpsc_internal::to_ll(fpsc_internal::rising_factorial(n));
}
inline std::vector<long long> stirling1_row(int n) {
    std::vector<long long> c = stirling1_unsigned_row(n);
    for (int k = 0; k < (int)c.size(); ++k)
        if ((n - k) & 1) c[k] = c[k] ? (long long)fpsc_internal::MOD - c[k] : 0;
    return c;
}
inline std::vector<long long> stirling2_column(int k, int N) {
    using namespace fpsc_internal;
    if (k < 0 || N < 0) return std::vector<long long>();
    std::vector<long long> res(N + 1, 0);
    if (k > N) return res;
    const int m = N - k + 1;
    Tables& t = tb(N + 2);
    Poly h(m);
    for (int i = 0; i < m; ++i) h[i] = t.ifact[i + 1];  // (e^x − 1) / x
    Poly p = poly_pow1(h, (u64)k, m);
    for (int n = k; n <= N; ++n) res[n] = mmul(mmul(t.fact[n], t.ifact[k]), p[n - k]);
    return res;
}
inline std::vector<long long> stirling1_unsigned_column(int k, int N) {
    using namespace fpsc_internal;
    if (k < 0 || N < 0) return std::vector<long long>();
    std::vector<long long> res(N + 1, 0);
    if (k > N) return res;
    const int m = N - k + 1;
    Tables& t = tb(N + 2);
    Poly h(m);
    for (int i = 0; i < m; ++i) h[i] = t.inv[i + 1];  // −log(1 − x) / x
    Poly p = poly_pow1(h, (u64)k, m);
    for (int n = k; n <= N; ++n) res[n] = mmul(mmul(t.fact[n], t.ifact[k]), p[n - k]);
    return res;
}
inline std::vector<long long> stirling1_column(int k, int N) {
    std::vector<long long> c = stirling1_unsigned_column(k, N);
    for (int n = 0; n < (int)c.size(); ++n)
        if ((n - k) & 1) c[n] = c[n] ? (long long)fpsc_internal::MOD - c[n] : 0;
    return c;
}

inline std::vector<long long> partition_numbers(int n) {
    using namespace fpsc_internal;
    if (n < 0) return std::vector<long long>();
    Tables& t = tb(n + 1);
    std::vector<u64> sg(n + 1, 0);  // 約数和
    for (int d = 1; d <= n; ++d)
        for (int m = d; m <= n; m += d) sg[m] += (u64)d;
    Poly g(n + 1, 0);
    for (int m = 1; m <= n; ++m) g[m] = mmul((u32)(sg[m] % MOD), t.inv[m]);
    return to_ll(poly_exp(g, n + 1));
}

inline std::vector<long long> subset_sum_counts(const std::vector<long long>& a, int S) {
    using namespace fpsc_internal;
    if (S < 0) return std::vector<long long>();
    Tables& t = tb(S + 1);
    std::vector<u32> cnt(S + 1, 0);
    long long zeros = 0;
    for (long long x : a) {
        if (x < 0) fail("subset_sum_counts", "a[i] must be >= 0");
        if (x == 0) ++zeros;
        else if (x <= S) cnt[x] = madd(cnt[x], 1);
    }
    Poly g(S + 1, 0);
    for (int x = 1; x <= S; ++x) {
        if (!cnt[x]) continue;
        for (int j = 1, y = x; y <= S; ++j, y += x) {
            const u32 v = mmul(cnt[x], t.inv[j]);
            g[y] = (j & 1) ? madd(g[y], v) : msub(g[y], v);  // log(1 + x^a) = Σ (−1)^{j−1} x^{aj} / j
        }
    }
    Poly e = poly_exp(g, S + 1);
    const u32 z = mpow(2, (u64)zeros);
    for (auto& v : e) v = mmul(v, z);
    return to_ll(e);
}
inline std::vector<long long> multiset_sum_counts(const std::vector<long long>& a, int S) {
    using namespace fpsc_internal;
    if (S < 0) return std::vector<long long>();
    Tables& t = tb(S + 1);
    std::vector<u32> cnt(S + 1, 0);
    for (long long x : a) {
        if (x < 1) fail("multiset_sum_counts", "a[i] must be >= 1");
        if (x <= S) cnt[x] = madd(cnt[x], 1);
    }
    Poly g(S + 1, 0);
    for (int x = 1; x <= S; ++x) {
        if (!cnt[x]) continue;
        for (int j = 1, y = x; y <= S; ++j, y += x) g[y] = madd(g[y], mmul(cnt[x], t.inv[j]));  // −log(1 − x^a) = Σ x^{aj} / j
    }
    return to_ll(poly_exp(g, S + 1));
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace fpsc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define FPSC_CHECK(...)                                                                                  \
    do {                                                                                                 \
        if (!(__VA_ARGS__)) {                                                                            \
            std::cerr << "[math_fps_counting] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                \
        }                                                                                                \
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
static ll mm(ll a, ll b) { return (ll)((__int128)a * b % P); }
static ll pw(ll a, ll e) {
    ll r = 1;
    a %= P;
    if (a < 0) a += P;
    while (e) {
        if (e & 1) r = mm(r, a);
        a = mm(a, a);
        e >>= 1;
    }
    return r;
}
static ll inv(ll a) { return pw(a, P - 2); }
static ll md(ll a) { return ((a % P) + P) % P; }

// ---- 愚直解 ----
static VL naive_conv(const VL& a, const VL& b) {
    if (a.empty() || b.empty()) return VL();
    VL c(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) c[i + j] = (c[i + j] + mm(a[i], b[j])) % P;
    return c;
}
static VL naive_inv(const VL& f, int n) {  // g_n = −(Σ_{k≥1} f_k g_{n−k}) / f_0
    VL g(n, 0);
    const ll i0 = inv(f[0]);
    for (int i = 0; i < n; ++i) {
        ll s = (i == 0) ? 1 : 0;
        for (int k = 1; k <= i && k < (int)f.size(); ++k) s = (s - mm(f[k], g[i - k]) + P) % P;
        g[i] = mm(s, i0);
    }
    return g;
}
static VL naive_exp(const VL& f, int n) {  // n g_n = Σ k f_k g_{n−k}
    VL g(n, 0);
    g[0] = 1;
    for (int i = 1; i < n; ++i) {
        ll s = 0;
        for (int k = 1; k <= i && k < (int)f.size(); ++k) s = (s + mm(mm(k, f[k]), g[i - k])) % P;
        g[i] = mm(s, inv(i));
    }
    return g;
}
static VL naive_log(const VL& f, int n) {  // f' = g' f（f_0 = 1）
    VL g(n, 0);
    for (int i = 1; i < n; ++i) {
        ll s = (i < (int)f.size()) ? mm(i, f[i]) : 0;
        for (int k = 1; k < i; ++k)
            if (i - k < (int)f.size()) s = (s - mm(mm(k, g[k]), f[i - k]) + P) % P;
        g[i] = mm(s, inv(i));
    }
    return g;
}
static VL rand_poly(std::mt19937_64& rng, int n) {
    VL f(n);
    for (auto& v : f) v = (rnd(rng, 0, 9) == 0) ? P - 1 - rnd(rng, 0, 2) : rnd(rng, 0, P - 1);
    return f;
}
static ll lagrange_naive(const VL& y, ll x) {  // y[i] = f(i)、f(x)。x は mod 上の値（x ≤ d なら直接）
    const int d = (int)y.size() - 1;
    x = md(x);
    ll res = 0;
    for (int i = 0; i <= d; ++i) {
        ll num = 1, den = 1;
        for (int j = 0; j <= d; ++j)
            if (j != i) num = mm(num, md(x - j)), den = mm(den, md(i - j));
        res = (res + mm(y[i], mm(num, inv(den)))) % P;
    }
    return res;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll cases = 0;

    // --- NTT・畳み込み・inv・log・exp ---
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int na = (int)rnd(rng, 1, 90), nb = (int)rnd(rng, 1, 90);
        VL a = rand_poly(rng, na), b = rand_poly(rng, nb);
        FPSC_CHECK(convolve_998244353(a, b) == naive_conv(a, b));
        const int n = (int)rnd(rng, 1, 70);
        VL f = rand_poly(rng, (int)rnd(rng, 1, 80));
        if (f[0] == 0) f[0] = 1;
        FPSC_CHECK(fps_inv_998244353(f, n) == naive_inv(f, n));
        f[0] = 1;
        FPSC_CHECK(fps_log_998244353(f, n) == naive_log(f, n));
        f[0] = 0;
        FPSC_CHECK(fps_exp_998244353(f, n) == naive_exp(f, n));
        VL g = fps_exp_998244353(f, n);
        g[0] = 1;
        VL lg = fps_log_998244353(g, n);
        lg.resize(n, 0);
        VL f2 = f;
        f2.resize(n, 0);
        FPSC_CHECK(lg == f2);
        cases += 6;
    }
    {  // 長い畳み込み（NTT の大きいサイズ）を愚直と
        VL a = rand_poly(rng, 700), b = rand_poly(rng, 900);
        FPSC_CHECK(convolve_998244353(a, b) == naive_conv(a, b));
        VL f = rand_poly(rng, 600);
        f[0] = 1;
        FPSC_CHECK(fps_inv_998244353(f, 600) == naive_inv(f, 600));
        FPSC_CHECK(fps_log_998244353(f, 600) == naive_log(f, 600));
        f[0] = 0;
        FPSC_CHECK(fps_exp_998244353(f, 600) == naive_exp(f, 600));
        cases += 4;
    }

    // --- ベルヌーイ数 ---
    for (int n = 0; n <= 60; ++n) {
        const VL b = bernoulli_numbers(n), q = bernoulli_numbers_quadratic(n);
        FPSC_CHECK((int)b.size() == n + 1 && b == q);
        ++cases;
    }
    {
        const VL b = bernoulli_numbers(40);
        FPSC_CHECK(b[0] == 1 && b[1] == md(-inv(2)) && mm(b[2], 6) == 1 && mm(b[4], md(-30)) == 1 && mm(b[6], 42) == 1);
        for (int i = 3; i <= 39; i += 2) FPSC_CHECK(b[i] == 0);
        FPSC_CHECK(bernoulli_numbers(-1).empty() && bernoulli_numbers_quadratic(-1).empty());
        cases += 3;
    }
    {
        const VL b = bernoulli_numbers(300), q = bernoulli_numbers_quadratic(300);
        FPSC_CHECK(b == q);
        ++cases;
    }

    // --- べき乗和 ---
    for (int d = 0; d <= 14; ++d) {
        VL y(d + 2, 0);  // y[i] = Σ_{j<i} j^d
        for (int i = 1; i <= d + 1; ++i) y[i] = (y[i - 1] + pw(i - 1, d)) % P;
        for (int n = 0; n <= 40; ++n) {
            ll s = 0;
            for (int j = 0; j < n; ++j) s = (s + pw(j, d)) % P;
            FPSC_CHECK(power_sum(n, d) == s);
            ++cases;
        }
        for (int t = 0; t < 6; ++t) {
            const ll n = (t < 2) ? rnd(rng, 0, (ll)1e18) : rnd(rng, 0, 1000000000);
            FPSC_CHECK(power_sum(n, d) == lagrange_naive(y, n % P));
            ++cases;
        }
        FPSC_CHECK((int)power_sum_polynomial(d).size() == d + 2);
    }
    FPSC_CHECK(power_sum((ll)1e18, 0) == (ll)1e18 % P);
    FPSC_CHECK(power_sum(5, 100) == [&] { ll s = 0; for (int j = 0; j < 5; ++j) s = (s + (j == 0 ? 0 : pw(j, 100))) % P; return s; }());
    cases += 2;

    // --- 等比 × べき乗の和 ---
    {
        const ll rs[] = {0, 1, 2, 3, P - 1, -1, -5, P + 2, 123456789, inv(2), inv(3)};
        for (ll r : rs) {
            for (int d = 0; d <= 9; ++d) {
                for (int n = 0; n <= 25; ++n) {
                    ll s = 0;
                    for (int i = 0; i < n; ++i) s = (s + mm(pw(r, i), (i == 0 && d == 0) ? 1 : pw(i, d))) % P;
                    FPSC_CHECK(geometric_power_sum(r, n, d) == s);
                    ++cases;
                }
                for (int t = 0; t < 3; ++t) {  // 巨大な n では階差 S(n+1) − S(n) = r^n n^d が合うか
                    const ll n = rnd(rng, 1, (ll)1e18 - 1);
                    const ll diff = md(geometric_power_sum(r, n + 1, d) - geometric_power_sum(r, n, d));
                    FPSC_CHECK(diff == mm(pw(r, n), pw(n, d)));
                    ++cases;
                }
            }
            if (md(r) != 1) {  // 無限和は (1 − r) F_d = 0^d + r Σ_{k<d} C(d,k) F_k
                const VL F = geometric_power_sums_infinite(r, 12);
                FPSC_CHECK(F.size() == 13);
                for (int d = 0; d <= 12; ++d) {
                    ll s = (d == 0) ? 1 : 0, c = 1;
                    for (int k = 0; k < d; ++k) {
                        s = (s + mm(md(r), mm(c, F[k]))) % P;
                        c = mm(c, mm(d - k, inv(k + 1)));
                    }
                    FPSC_CHECK(mm(md(1 - r), F[d]) == s);
                    FPSC_CHECK(geometric_power_sum_infinite(r, d) == F[d]);
                    ++cases;
                }
            } else {
                FPSC_CHECK(geometric_power_sums_infinite(r, 5).empty() && geometric_power_sum_infinite(r, 5) == -1);
                ++cases;
            }
        }
        const VL h = geometric_power_sums_infinite(inv(2), 3);  // Σ i^k / 2^i = 2, 2, 6, 26
        FPSC_CHECK(h[0] == 2 && h[1] == 2 && h[2] == 6 && h[3] == 26);
        const VL z = geometric_power_sums_infinite(0, 4);
        FPSC_CHECK(z[0] == 1 && z[1] == 0 && z[4] == 0);
        const VL m1 = geometric_power_sums_infinite(-1, 1);  // 1/2, −1/4
        FPSC_CHECK(mm(m1[0], 2) == 1 && mm(m1[1], 4) == md(-1));
        cases += 3;
    }

    // --- スターリング数 ---
    {
        const int M = 70;
        std::vector<VL> S2(M + 1, VL(M + 2, 0)), C1(M + 1, VL(M + 2, 0));
        S2[0][0] = 1, C1[0][0] = 1;
        for (int n = 1; n <= M; ++n)
            for (int k = 1; k <= n; ++k) {
                S2[n][k] = (S2[n - 1][k - 1] + mm(k, S2[n - 1][k])) % P;
                C1[n][k] = (C1[n - 1][k - 1] + mm(n - 1, C1[n - 1][k])) % P;
            }
        for (int n = 0; n <= M; ++n) {
            VL r2(S2[n].begin(), S2[n].begin() + n + 1), r1(C1[n].begin(), C1[n].begin() + n + 1), r1s = r1;
            for (int k = 0; k <= n; ++k)
                if ((n - k) & 1) r1s[k] = md(-r1[k]);
            FPSC_CHECK(stirling2_row(n) == r2);
            FPSC_CHECK(stirling1_unsigned_row(n) == r1);
            FPSC_CHECK(stirling1_row(n) == r1s);
            cases += 3;
        }
        for (int k = 0; k <= M; ++k) {
            const int N = (k == 0 || rnd(rng, 0, 3) == 0) ? M : (int)rnd(rng, 0, M);
            VL c2(N + 1, 0), c1(N + 1, 0), c1s(N + 1, 0);
            for (int n = 0; n <= N; ++n) {
                c2[n] = S2[n][k], c1[n] = C1[n][k], c1s[n] = ((n - k) & 1) ? md(-C1[n][k]) : C1[n][k];
            }
            FPSC_CHECK(stirling2_column(k, N) == c2);
            FPSC_CHECK(stirling1_unsigned_column(k, N) == c1);
            FPSC_CHECK(stirling1_column(k, N) == c1s);
            cases += 3;
        }
        FPSC_CHECK(stirling2_column(5, 3) == VL(4, 0) && stirling1_column(2, 1) == VL(2, 0));
        FPSC_CHECK(stirling2_row(-1).empty() && stirling1_row(-1).empty() && stirling2_column(-1, 3).empty());
        // 大きめ: 行・列の和の性質（Σ_k S(n,k) = Bell, Σ_k c(n,k) = n!, Σ_k s(n,k) = [n ≤ 1]）
        const int n = 300;
        const VL u = stirling1_unsigned_row(n), s1 = stirling1_row(n);
        ll sum_u = 0, sum_s = 0;
        for (int k = 0; k <= n; ++k) sum_u = (sum_u + u[k]) % P, sum_s = (sum_s + s1[k]) % P;
        ll f = 1;
        for (int i = 1; i <= n; ++i) f = mm(f, i);
        FPSC_CHECK(sum_u == f && sum_s == 0);
        const VL r2 = stirling2_row(n), col2 = stirling2_column(37, n);
        FPSC_CHECK(r2[37] == col2[n] && r2[n] == 1 && r2[1] == 1 && r2[n - 1] == (ll)n * (n - 1) / 2 % P);
        const VL col1 = stirling1_unsigned_column(37, n);
        FPSC_CHECK(col1[n] == u[37]);
        cases += 5;
    }

    // --- 分割数 ---
    {
        const int n = 300;
        VL dp(n + 1, 0);
        dp[0] = 1;
        for (int k = 1; k <= n; ++k)
            for (int i = k; i <= n; ++i) dp[i] = (dp[i] + dp[i - k]) % P;
        FPSC_CHECK(partition_numbers(n) == dp);
        for (int m = 0; m <= 12; ++m) FPSC_CHECK(partition_numbers(m) == VL(dp.begin(), dp.begin() + m + 1));
        FPSC_CHECK(partition_numbers(100)[100] == 190569292 && partition_numbers(-1).empty());
        cases += 15;
    }

    // --- 部分和・多重集合の個数 ---
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int N = (int)rnd(rng, 0, 9), S = (int)rnd(rng, 0, 30), mx = (int)rnd(rng, 1, 14);
        VL a(N);
        for (auto& v : a) v = rnd(rng, 0, mx);
        if (rnd(rng, 0, 7) == 0 && N > 0) a[0] = (ll)4e18 + rnd(rng, 0, 1000);  // S より大きい値は無視される
        VL dp(S + 1, 0), dm(S + 1, 0);
        dp[0] = 1, dm[0] = 1;
        for (ll x : a) {
            if (x == 0) {
                for (auto& v : dp) v = v * 2 % P;
            } else if (x <= S) {
                for (int s = S; s >= x; --s) dp[s] = (dp[s] + dp[s - x]) % P;
            }
        }
        FPSC_CHECK(subset_sum_counts(a, S) == dp);
        for (auto& v : a)
            if (v == 0) v = 1;
        for (ll x : a)
            if (x <= S)
                for (int s = (int)x; s <= S; ++s) dm[s] = (dm[s] + dm[s - x]) % P;
        FPSC_CHECK(multiset_sum_counts(a, S) == dm);
        cases += 2;
    }
    {  // 大きめ（同じ値がたくさん）
        const int N = 120, S = 400;
        VL a(N);
        for (auto& v : a) v = rnd(rng, 1, 60);
        VL dp(S + 1, 0), dm(S + 1, 0);
        dp[0] = dm[0] = 1;
        for (ll x : a) {
            for (int s = S; s >= x; --s) dp[s] = (dp[s] + dp[s - x]) % P;
            for (int s = (int)x; s <= S; ++s) dm[s] = (dm[s] + dm[s - x]) % P;
        }
        FPSC_CHECK(subset_sum_counts(a, S) == dp && multiset_sum_counts(a, S) == dm);
        FPSC_CHECK(subset_sum_counts(VL(), 5) == VL({1, 0, 0, 0, 0, 0}) && subset_sum_counts(a, -1).empty());
        cases += 3;
    }
    std::cout << "[math_fps_counting] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_fps_counting] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 2000 : 200000;
    ll chk = 0;
    auto run = [&](const char* name, auto&& f) {
        const auto t0 = std::chrono::steady_clock::now();
        chk += f() % 1000;
        std::cout << "[math_fps_counting] benchmark: " << name << " N = " << N << "  " << elapsed_ms(t0) << " ms\n";
    };
    run("bernoulli_numbers          ", [&] { return bernoulli_numbers(N)[N - 1]; });
    run("power_sum(10^18, d)        ", [&] { return power_sum((ll)1e18, N); });
    run("geometric_power_sum        ", [&] { return geometric_power_sum(3, (ll)1e18, N); });
    run("stirling2_row              ", [&] { return stirling2_row(N)[N / 2]; });
    run("stirling1_row              ", [&] { return stirling1_row(N)[N / 2]; });
    run("stirling2_column (k = N/2) ", [&] { return stirling2_column(N / 2, N)[N]; });
    run("stirling1_column (k = N/2) ", [&] { return stirling1_column(N / 2, N)[N]; });
    run("partition_numbers          ", [&] { return partition_numbers(N)[N]; });
    VL a(N);
    for (auto& v : a) v = rnd(rng, 1, N);
    run("subset_sum_counts (N 個, S = N)  ", [&] { return subset_sum_counts(a, N)[N]; });
    run("multiset_sum_counts (N 個, S = N)", [&] { return multiset_sum_counts(a, N)[N]; });
    std::cout << "[math_fps_counting] benchmark: (check " << chk % 1000 << ")\n";
}

}  // namespace fpsc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace fpsc_demo {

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
#define SHOW(expr, comment) fpsc_demo::show(#expr, (expr), comment)
#define RUN(...)                   \
    fpsc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    using VL = std::vector<long long>;
    banner("FPS を使った数え上げ（math_fps_counting） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧（値は mod 998244353 の long long）\n"
              << "  bernoulli_numbers / bernoulli_numbers_quadratic / power_sum_polynomial / power_sum\n"
              << "  geometric_power_sum / geometric_power_sums_infinite / geometric_power_sum_infinite\n"
              << "  stirling2_row / stirling2_column / stirling1_unsigned_row / stirling1_row / stirling1_unsigned_column / stirling1_column\n"
              << "  partition_numbers / subset_sum_counts / multiset_sum_counts\n"
              << "  convolve_998244353 / fps_inv_998244353 / fps_log_998244353 / fps_exp_998244353\n";

    api("【1】 bernoulli_numbers(n) / bernoulli_numbers_quadratic(n)", "vector<long long>", "B_0..B_n（B_1 = −1/2）。mod 上の値（B_2 = 1/6 など）", "O(n log n) / O(n^2)");
    SHOW(bernoulli_numbers(4), "B_2 = 1/6, B_4 = −1/30 を mod で表したもの");
    SHOW(bernoulli_numbers_quadratic(4), "漸化式で求めても同じ");

    api("【2】 power_sum(n, d) / power_sum_polynomial(d)", "long long / vector<long long>", "Σ_{i<n} i^d（n は 10^18 まで）/ その n の多項式の係数（n^0 から。長さ d + 2）", "O(d log d)");
    SHOW(power_sum(10, 2), "0 + 1 + 4 + … + 81 = 285");
    SHOW(power_sum(1000000000000000000LL, 3), "n = 10^18 でも d が小さければ一瞬");
    SHOW(power_sum_polynomial(2), "n^3/3 − n^2/2 + n/6 の係数（mod）");

    api("【3】 geometric_power_sum(r, n, d)", "long long", "Σ_{i<n} r^i i^d（有限和。r = 1 も可。n ≤ 10^18）", "O(d log d + log n)");
    SHOW(geometric_power_sum(2, 5, 1), "0·1 + 1·2 + 2·4 + 3·8 + 4·16 = 98");
    SHOW(geometric_power_sum(3, 1000000000000000000LL, 5), "巨大な n でも");

    api("【4】 geometric_power_sums_infinite(r, d) / geometric_power_sum_infinite(r, d)", "vector<long long> / long long", "Σ_{i≥0} r^i i^k（k = 0..d）/ k = d だけ。r = 1 は空の配列 / −1", "O(d log d)");
    SHOW(geometric_power_sums_infinite(499122177, 3), "r = 1/2 のとき 2, 2, 6, 26");
    SHOW(geometric_power_sum_infinite(499122177, 2), "Σ i^2 / 2^i = 6");
    SHOW(geometric_power_sum_infinite(1, 2), "r = 1 は発散するので −1");

    api("【5】 stirling2_row(n) / stirling2_column(k, N)", "vector<long long>", "第 2 種 S(n, k)：k = 0..n の行 / n = 0..N の列", "O(n log n)");
    SHOW(stirling2_row(5), "S(5, k) = 0, 1, 15, 25, 10, 1");
    SHOW(stirling2_column(2, 6), "S(n, 2) = 2^(n−1) − 1");

    api("【6】 stirling1_unsigned_row(n) / stirling1_row(n)", "vector<long long>", "第 1 種：k 個の巡回置換に分ける数 c(n, k) / 符号つき s(n, k) = (−1)^(n−k) c(n, k)（mod 上）", "O(n log n)");
    SHOW(stirling1_unsigned_row(4), "c(4, k) = 0, 6, 11, 6, 1");
    SHOW(stirling1_row(3), "s(3, k) = 0, 2, −3, 1（−3 は mod 上で 998244350）");

    api("【7】 stirling1_unsigned_column(k, N) / stirling1_column(k, N)", "vector<long long>", "k 固定で n = 0..N の c(n, k) / 符号つき s(n, k)", "O(N log N)");
    SHOW(stirling1_unsigned_column(2, 5), "c(n, 2) = 0, 0, 1, 3, 11, 50");
    SHOW(stirling1_column(2, 4), "符号つき");

    api("【8】 partition_numbers(n)", "vector<long long>", "分割数 p(0..n)（n を正の整数の和に分ける、順序なし）", "O(n log n)");
    SHOW(partition_numbers(10), "1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42");

    api("【9】 subset_sum_counts(a, S)", "vector<long long>", "a の要素を各 1 個まで使い、和が s になる選び方の個数 s = 0..S（a_i = 0 は 2 倍。値が同じでも別の要素）", "O(N + S log S)");
    SHOW(subset_sum_counts(VL{1, 2, 3, 3}, 9), "{1,2,3,3} の部分集合の和の分布");

    api("【10】 multiset_sum_counts(a, S)", "vector<long long>", "a の各要素を何個でも使って和が s になる個数 s = 0..S（硬貨の払い方の数。a_i ≥ 1）", "O(N + S log S)");
    SHOW(multiset_sum_counts(VL{1, 5, 10}, 20), "1・5・10 円で s 円を払う方法");

    api("【11】 convolve_998244353 / fps_inv / fps_log / fps_exp", "vector<long long>", "畳み込み / 1/f / log f（f[0] = 1）/ exp f（f[0] = 0）の最初の n 項", "O(n log n)");
    SHOW(convolve_998244353(VL{1, 1}, VL{1, 1}), "(1 + x)^2");
    SHOW(fps_inv_998244353(VL{1, -1}, 5), "1 / (1 − x) = 1 + x + x^2 + …");
    SHOW(fps_exp_998244353(VL{0, 1}, 5), "e^x の係数 1/k!（mod）");
    SHOW(fps_log_998244353(VL{1, 1}, 4), "log(1 + x) = x − x^2/2 + x^3/3");
}

}  // namespace fpsc_demo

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
    fpsc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    fpsc_test::benchmark();    // 速度計測
    fpsc_demo::demo();         // 使い方デモ
    return 0;
}
