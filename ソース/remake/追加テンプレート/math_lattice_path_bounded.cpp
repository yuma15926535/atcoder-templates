// =============================================================================
//  上下に境界がある格子路・数列の数え上げ（A_i ≤ a_i < B_i の単調非減少列の個数、2 本の斜め線にはさまれる道、互いに素な傾きの線の下の道）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  単調非減少列 a_0 ≤ a_1 ≤ … ≤ a_{N−1} で A_i ≤ a_i < B_i（A, B はどちらも単調非減少）を満たすものの個数（mod 998244353）。
//  値の窓 [A_i, B_i) の幅 W を持つベクトルを 1 列ずつ「累積和 → 窓で切る」と更新する（O(N W)）。窓が同じ列が k 個続く部分は、
//  k 回の累積和を二項係数との畳み込み 1 回（NTT）でまとめる。
//    例: 「各 a_i が区間 [A_i, B_i) に入る広義単調増加列の数」「(0,0) から (x,y) へ、途中ずっと lo ≤ y − x ≤ hi の道」
//
//  機能一覧（答えは mod 998244353）                                                              計算量
//    count_increasing_between(A, B)        A_i ≤ a_i < B_i の単調非減少列の個数（A_i ≥ B_i があれば 0）  O(N W)。窓が同じ列の連なりは O(W log W) にまとまる
//    count_increasing_between_dp(A, B)     同じものを 1 列ずつの DP だけで（比較・検算用）                O(N W)
//    lattice_paths_count(x, y)             (0,0) → (x,y) の道の数 C(x + y, x)                            O(1)（表は必要な分だけ作る）
//    lattice_paths_between_diagonals(x, y, lo, hi)   途中ずっと lo ≤ y − x ≤ hi（lo ≤ 0 ≤ hi）の道の数  O((x + y) / (hi − lo + 2) + 1)
//    lattice_paths_below_diagonal(x, y, k) 途中ずっと y − x ≤ k（k ≥ 0）の道の数                          O(1)
//    lattice_paths_under_line_coprime(n, m)  (0,0) → (n,m)（gcd(n, m) = 1）の道で、端点以外では直線 y = m x / n より真に下を通るものの数
//                                         = C(n + m, n) / (n + m)（巡回補題）。gcd ≠ 1 のときは −1    O(1)
//
//  注意: 窓の幅 W = max B − min A（と N）は配列に持てる大きさ（10^7 くらいまで）。A, B が単調非減少でないと abort する。
//        分割統治で O(N log^2 N) にする版は作れていない（窓が毎列変わると O(N W)）。座標が 10^5 程度なら実用になる。
//  速さの目安: 窓が毎列変わる N = W = 2000 で 約 0.04 秒、窓が 1 つだけ（N = W = 2×10^5）で 約 0.12 秒、
//              lattice_paths_between_diagonals は x + y = 2×10^6・幅 1550 で 1 回 約 0.15 ms
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    latb_test::random_test()  … 全列挙・格子点 DP・1 歩ずつ数える DP との突き合わせ
//    latb_test::benchmark()    … 速度計測
//    latb_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace latb_internal {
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

struct Fact {
    std::vector<u32> f, fi;
    Fact() : f(2, 1), fi(2, 1) {}
    void grow(long long n) {
        if (n > 80000000LL) fail("latb", "table too large");
        const int cur = (int)f.size() - 1;
        if (n <= cur) return;
        const int nn = (int)std::max<long long>(n, (long long)cur * 2);
        f.resize(nn + 1), fi.resize(nn + 1);
        for (int i = cur + 1; i <= nn; ++i) f[i] = mmul(f[i - 1], (u32)i);
        fi[nn] = minv(f[nn]);
        for (int i = nn; i > cur; --i) fi[i - 1] = mmul(fi[i], (u32)i);
    }
};
inline Fact& fact(long long n) {
    static Fact t;
    t.grow(n);
    return t;
}
inline u32 binom(long long n, long long k) {
    if (k < 0 || n < 0 || k > n) return 0;
    Fact& t = fact(n);
    return mmul(t.f[n], mmul(t.fi[k], t.fi[n - k]));
}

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
// a * b の最初の m 項
inline Poly conv_trunc(const Poly& a, const Poly& b, int m) {
    if (a.empty() || b.empty() || m <= 0) return Poly(std::max(m, 0), 0);
    const int na = std::min((int)a.size(), m), nb = std::min((int)b.size(), m);
    Poly c(m, 0);
    if (std::min(na, nb) <= 16) {
        for (int i = 0; i < na; ++i)
            for (int j = 0; j < nb && i + j < m; ++j) c[i + j] = (u32)((c[i + j] + (u64)a[i] * b[j]) % MOD);
        return c;
    }
    int sz = 1;
    while (sz < na + nb - 1) sz <<= 1;
    Poly fa(sz, 0), fb(sz, 0);
    std::copy(a.begin(), a.begin() + na, fa.begin());
    std::copy(b.begin(), b.begin() + nb, fb.begin());
    ntt(fa.data(), sz), ntt(fb.data(), sz);
    for (int i = 0; i < sz; ++i) fa[i] = mmul(fa[i], fb[i]);
    intt(fa.data(), sz);
    for (int i = 0; i < m && i < sz; ++i) c[i] = fa[i];
    return c;
}
inline void check_monotone(const std::vector<long long>& A, const std::vector<long long>& B, const char* func) {
    if (A.size() != B.size()) fail(func, "A and B must have the same length");
    for (size_t i = 1; i < A.size(); ++i)
        if (A[i] < A[i - 1] || B[i] < B[i - 1]) fail(func, "A and B must be non-decreasing");
}
// 1 列ぶん: 窓 [lo, lo + f.size()) のベクトル f を「累積和 → [A, B) に切る」。新しい窓は [A, B)
inline Poly step(const Poly& f, long long lo, long long A, long long B) {
    Poly g(B > A ? (size_t)(B - A) : 0, 0);
    u32 s = 0;
    long long v = lo;  // f の窓の先頭から累積和をとる。A より下は捨てる
    const long long end = lo + (long long)f.size();
    for (long long x = std::min(v, A); x < B; ++x) {
        if (x >= lo && x < end) s = madd(s, f[x - lo]);
        if (x >= A) g[x - A] = s;
    }
    return g;
}
}  // namespace latb_internal

inline long long count_increasing_between_dp(const std::vector<long long>& A, const std::vector<long long>& B) {
    using namespace latb_internal;
    check_monotone(A, B, "count_increasing_between_dp");
    const int n = (int)A.size();
    for (int i = 0; i < n; ++i)
        if (A[i] >= B[i]) return 0;
    if (n == 0) return 1;
    if (B[n - 1] - A[0] > 200000000LL) fail("count_increasing_between_dp", "value range too large");
    Poly f(1, 1);
    long long lo = A[0];
    f.assign((size_t)(B[0] - A[0]), 1);
    for (int i = 1; i < n; ++i) {
        f = step(f, lo, A[i], B[i]);
        lo = A[i];
    }
    u32 s = 0;
    for (u32 v : f) s = madd(s, v);
    return s;
}
inline long long count_increasing_between(const std::vector<long long>& A, const std::vector<long long>& B) {
    using namespace latb_internal;
    check_monotone(A, B, "count_increasing_between");
    const int n = (int)A.size();
    for (int i = 0; i < n; ++i)
        if (A[i] >= B[i]) return 0;
    if (n == 0) return 1;
    if (B[n - 1] - A[0] > 200000000LL) fail("count_increasing_between", "value range too large");
    Poly f((size_t)(B[0] - A[0]), 1);
    long long lo = A[0];
    int i = 1;
    while (i < n) {
        f = step(f, lo, A[i], B[i]);
        lo = A[i];
        int j = i + 1;
        while (j < n && A[j] == A[i] && B[j] == B[i]) ++j;
        const int k = j - i - 1;  // 同じ窓があと k 列続く → 累積和 k 回 = 係数 C(k − 1 + t, t) との畳み込み
        if (k > 0) {
            const int w = (int)f.size();
            Poly row(w);
            for (int t = 0; t < w; ++t) row[t] = binom((long long)k - 1 + t, t);
            f = conv_trunc(f, row, w);
        }
        i = j;
    }
    u32 s = 0;
    for (u32 v : f) s = madd(s, v);
    return s;
}

inline long long lattice_paths_count(long long x, long long y) {
    if (x < 0 || y < 0) return 0;
    return latb_internal::binom(x + y, x);
}
inline long long lattice_paths_between_diagonals(long long x, long long y, long long lo, long long hi) {
    using namespace latb_internal;
    if (x < 0 || y < 0) return 0;
    if (lo > 0 || hi < 0) fail("lattice_paths_between_diagonals", "need lo <= 0 <= hi");
    const long long d = y - x, n = x + y;
    if (d < lo || d > hi) return 0;
    const long long w = hi - lo + 2;  // 吸収する線は lo − 1 と hi + 1
    auto walks = [&](long long e) -> u32 {  // n 歩で終点が e になる ±1 の並びの数
        if (e < -n || e > n || ((n + e) & 1)) return 0;
        return binom(n, (n + e) / 2);
    };
    u32 res = 0;
    for (long long k = 0;; ++k) {
        bool any = false;
        for (int sg = (k == 0 ? 1 : -1); sg <= 1; sg += 2) {
            const long long s = sg * k;
            const long long e1 = d + 2 * s * w, e2 = 2 * (hi + 1) - d + 2 * s * w;
            if (std::abs(e1) <= n + 2 * w || std::abs(e2) <= n + 2 * w) any = true;
            res = madd(res, walks(e1));
            res = msub(res, walks(e2));
        }
        if (!any) break;
    }
    return res;
}
inline long long lattice_paths_below_diagonal(long long x, long long y, long long k) {
    using namespace latb_internal;
    if (x < 0 || y < 0 || k < 0) return 0;
    if (y - x > k) return 0;
    return msub(binom(x + y, x), binom(x + y, y - k - 1));  // 直線 y = x + k + 1 に触れる道は、鏡に映すと終点 (y − k − 1, x + k + 1) への道
}
inline long long lattice_paths_under_line_coprime(long long n, long long m) {
    using namespace latb_internal;
    if (n <= 0 || m <= 0 || std::gcd(n, m) != 1) return -1;
    return mmul(binom(n + m, n), minv((u32)((n + m) % MOD)));
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace latb_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define LATB_CHECK(...)                                                                                      \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[math_lattice_path_bounded] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                    \
        }                                                                                                    \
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

// 全列挙（小さい入力のみ）
static ll brute_rec(const VL& A, const VL& B, int i, ll prev) {
    if (i == (int)A.size()) return 1;
    ll s = 0;
    for (ll v = std::max(prev, A[i]); v < B[i]; ++v) s += brute_rec(A, B, i + 1, v);
    return s;
}
// 列ごと・値ごとの素直な DP（f[i][v] = a_i = v の個数）
static ll column_dp(const VL& A, const VL& B) {
    const int n = (int)A.size();
    if (n == 0) return 1;
    ll lo = *std::min_element(A.begin(), A.end()), hi = *std::max_element(B.begin(), B.end());
    if (hi <= lo) return 0;
    const int H = (int)(hi - lo);
    std::vector<ll> f(H, 0);
    for (int v = 0; v < H; ++v) f[v] = (lo + v >= A[0] && lo + v < B[0]) ? 1 : 0;
    for (int i = 1; i < n; ++i) {
        std::vector<ll> g(H, 0);
        for (int v = 0; v < H; ++v) {
            if (lo + v < A[i] || lo + v >= B[i]) continue;
            for (int u = 0; u <= v; ++u) g[v] += f[u];
            g[v] %= P;
        }
        f = g;
    }
    ll s = 0;
    for (ll x : f) s += x;
    return s % P;
}
// 1 歩ずつ数える格子路 DP: 点 (x, y) で y − x が [lo, hi] に入るものだけ通る
static ll walk_dp(int X, int Y, ll lo, ll hi) {
    std::vector<std::vector<ll>> g(X + 1, std::vector<ll>(Y + 1, 0));
    for (int x = 0; x <= X; ++x)
        for (int y = 0; y <= Y; ++y) {
            if (y - x < lo || y - x > hi) continue;
            if (x == 0 && y == 0) { g[x][y] = 1; continue; }
            g[x][y] = ((x ? g[x - 1][y] : 0) + (y ? g[x][y - 1] : 0)) % P;
        }
    return g[X][Y];
}
static ll under_line_dp(int n, int m) {
    std::vector<std::vector<ll>> g(n + 1, std::vector<ll>(m + 1, 0));
    for (int x = 0; x <= n; ++x)
        for (int y = 0; y <= m; ++y) {
            const bool end = (x == n && y == m), start = (x == 0 && y == 0);
            if (!start && !end && (ll)y * n >= (ll)m * x) continue;  // 端点以外は真に下
            if (start) { g[x][y] = 1; continue; }
            g[x][y] = ((x ? g[x - 1][y] : 0) + (y ? g[x][y - 1] : 0)) % P;
        }
    return g[n][m];
}
static void gen(std::mt19937_64& rng, int n, int maxv, bool runs, VL& A, VL& B) {
    A.assign(n, 0), B.assign(n, 0);
    ll a = rnd(rng, -3, 3), b = a + rnd(rng, 1, 4);
    for (int i = 0; i < n; ++i) {
        if (!(runs && i > 0 && rnd(rng, 0, 2) > 0)) {
            a += rnd(rng, 0, 2);
            b += rnd(rng, 0, 3);
            if (rnd(rng, 0, 9) == 0) a = std::max(a, std::min(b + 1, a + maxv));  // たまに A ≥ B にして 0 を確かめる
        }
        A[i] = a, B[i] = b;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    ll cases = 0;
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        VL A, B;
        const int n = (int)rnd(rng, 0, 6);
        gen(rng, n, 3, it % 2 == 0, A, B);
        const ll want = brute_rec(A, B, 0, A.empty() ? 0 : A[0]) % P;
        LATB_CHECK(count_increasing_between_dp(A, B) == want);
        LATB_CHECK(count_increasing_between(A, B) == want);
        LATB_CHECK(column_dp(A, B) == want);
        cases += 3;
    }
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        VL A, B;
        const int n = (int)rnd(rng, 1, 60);
        gen(rng, n, 3, it % 3 != 0, A, B);
        for (int i = 0; i < n; ++i) B[i] += rnd(rng, 0, 1) * 0;  // 形はそのまま
        if (it % 4 == 0) {  // 窓が長く続く（畳み込みの経路）
            VL A2, B2;
            for (int i = 0; i < n; ++i) A2.push_back(i < n / 2 ? 0 : 5), B2.push_back(i < n / 3 ? 30 : 60);
            A = A2, B = B2;
        }
        const ll want = column_dp(A, B);
        LATB_CHECK(count_increasing_between_dp(A, B) == want);
        LATB_CHECK(count_increasing_between(A, B) == want);
        cases += 2;
    }
    {  // 窓が長く続く大きめ（NTT の経路を確かめる）
        VL A(300, 0), B(300, 50);
        for (int i = 150; i < 300; ++i) A[i] = 10, B[i] = 80;
        LATB_CHECK(count_increasing_between(A, B) == column_dp(A, B));
        LATB_CHECK(count_increasing_between(A, B) == count_increasing_between_dp(A, B));
        // 窓が 1 つ（N 個、値は [0, w)）: C(w + N − 1, N)
        VL A3(40, 0), B3(40, 100);
        LATB_CHECK(count_increasing_between(A3, B3) == lattice_paths_count(100 - 1, 40));
        LATB_CHECK(count_increasing_between(VL(), VL()) == 1);
        cases += 4;
    }
    for (int X = 0; X <= 14; ++X)
        for (int Y = 0; Y <= 14; ++Y) {
            for (ll lo = -6; lo <= 0; ++lo)
                for (ll hi = 0; hi <= 6; ++hi) {
                    LATB_CHECK(lattice_paths_between_diagonals(X, Y, lo, hi) == walk_dp(X, Y, lo, hi));
                    ++cases;
                }
            for (ll k = 0; k <= 8; ++k) {
                LATB_CHECK(lattice_paths_below_diagonal(X, Y, k) == walk_dp(X, Y, -1000, k));
                ++cases;
            }
            LATB_CHECK(lattice_paths_count(X, Y) == walk_dp(X, Y, -1000, 1000));
        }
    for (int n = 1; n <= 12; ++n)
        for (int m = 1; m <= 12; ++m) {
            const ll got = lattice_paths_under_line_coprime(n, m);
            if (std::gcd(n, m) == 1) LATB_CHECK(got == under_line_dp(n, m));
            else LATB_CHECK(got == -1);
            ++cases;
        }
    {  // 大きい座標: 2 線にはさまれる道を、幅の広い場合と狭い場合で DP と
        LATB_CHECK(lattice_paths_between_diagonals(200, 190, -3, 15) == walk_dp(200, 190, -3, 15));
        LATB_CHECK(lattice_paths_between_diagonals(120, 140, -1, 25) == walk_dp(120, 140, -1, 25));
        cases += 2;
    }
    std::cout << "[math_lattice_path_bounded] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_lattice_path_bounded] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 300 : 2000;
    VL A(N), B(N);
    for (int i = 0; i < N; ++i) A[i] = i, B[i] = i + N;  // 窓が毎列変わる
    auto t0 = std::chrono::steady_clock::now();
    ll r1 = count_increasing_between(A, B);
    std::cout << "[math_lattice_path_bounded] benchmark: count_increasing_between（窓が毎列変わる）N = W = " << N << "  " << elapsed_ms(t0) << " ms\n";
    const int M = TEST_SCALE == 1 ? 2000 : 200000, W = TEST_SCALE == 1 ? 2000 : 200000;
    VL A2(M, 0), B2(M, W);
    t0 = std::chrono::steady_clock::now();
    ll r2 = count_increasing_between(A2, B2);
    std::cout << "[math_lattice_path_bounded] benchmark: count_increasing_between（窓が 1 つ）N = " << M << ", W = " << W << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    ll r3 = 0;
    for (int i = 0; i < 1000; ++i) r3 += lattice_paths_between_diagonals(1000000, 999000 + i, -50, 1500);
    std::cout << "[math_lattice_path_bounded] benchmark: lattice_paths_between_diagonals x 1000（x + y = 2×10^6、幅 1550） " << elapsed_ms(t0) << " ms  (check " << (r1 + r2 + r3) % 1000 << ")\n";
}

}  // namespace latb_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace latb_demo {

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
#define SHOW(expr, comment) latb_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    latb_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    using VL = std::vector<long long>;
    banner("上下に境界がある格子路（math_lattice_path_bounded） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧（答えは mod 998244353）\n"
              << "  count_increasing_between / count_increasing_between_dp / lattice_paths_count\n"
              << "  lattice_paths_between_diagonals / lattice_paths_below_diagonal / lattice_paths_under_line_coprime\n";

    api("【1】 count_increasing_between(A, B) / count_increasing_between_dp(A, B)", "long long", "A_i ≤ a_i < B_i の単調非減少列 a の個数（A, B は単調非減少）。_dp は 1 列ずつの DP だけ", "O(N W)（窓が同じ列の連なりは畳み込み）");
    SHOW(count_increasing_between(VL{0, 0, 1}, VL{2, 3, 3}), "a_0 ∈ {0,1}, a_1 ∈ {0,1,2}, a_2 ∈ {1,2}、a_0 ≤ a_1 ≤ a_2");
    SHOW(count_increasing_between_dp(VL{0, 0, 1}, VL{2, 3, 3}), "同じ値");
    SHOW(count_increasing_between(VL(5, 0), VL(5, 10)), "窓が 1 つ: C(10 − 1 + 5, 5) = 2002");

    api("【2】 lattice_paths_count(x, y)", "long long", "(0,0) → (x,y) の道の数 C(x + y, x)", "O(1)");
    SHOW(lattice_paths_count(3, 2), "C(5, 2) = 10");

    api("【3】 lattice_paths_between_diagonals(x, y, lo, hi)", "long long", "途中ずっと lo ≤ y − x ≤ hi（lo ≤ 0 ≤ hi）の道の数（鏡像法）", "O((x + y) / (hi − lo + 2) + 1)");
    SHOW(lattice_paths_between_diagonals(3, 3, -1, 1), "y − x が −1〜1 の間だけを通る");
    SHOW(lattice_paths_between_diagonals(1000000, 999990, -5, 20), "座標が大きくても幅が広ければ速い");

    api("【4】 lattice_paths_below_diagonal(x, y, k)", "long long", "途中ずっと y − x ≤ k（k ≥ 0）の道の数。k = 0 でカタラン数の仲間", "O(1)");
    SHOW(lattice_paths_below_diagonal(3, 3, 0), "カタラン数 C_3 = 5");

    api("【5】 lattice_paths_under_line_coprime(n, m)", "long long", "(0,0) → (n,m)（互いに素）で端点以外は直線 y = m x / n より真に下を通る道の数 C(n + m, n) / (n + m)。互いに素でなければ −1", "O(1)");
    SHOW(lattice_paths_under_line_coprime(3, 2), "C(5, 2) / 5 = 2");
    SHOW(lattice_paths_under_line_coprime(4, 2), "gcd ≠ 1 なので −1");
}

}  // namespace latb_demo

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
    latb_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    latb_test::benchmark();    // 速度計測
    latb_demo::demo();         // 使い方デモ
    return 0;
}
