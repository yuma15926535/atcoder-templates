// =============================================================================
//  特殊な数の表（mod p：Lah 数・ナラヤナ数・カタラン数・オイラー数・Entringer 数・ジグザグ数、実数：log nCr）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  SpecialNumbers sn(p, N) で fact・inv_fact を N まで前計算し、mod p（素数・p > N）での値を返す。mod は実行時の値でよい（998244353 でも 10^9+7 でも）。
//  値はすべて 0 以上 p 未満の long long。N は使う引数の最大値（下の「必要な N」を参照）
//    例: カタラン数・カタラン数の k 乗（[x^n] C(x)^k）での経路の数え上げ、昇降を指定した順列の数（オイラー数）、交代順列の数（ジグザグ数）
//
//  機能一覧（添字は 0 始まり。範囲外の引数は 0 を返す）                                        計算量・必要な N
//    SpecialNumbers sn(p, N)           p は素数で p > N                                              O(N + log p)
//    sn.comb(n, k)                     nCr mod p（n ≤ N。k < 0・k > n は 0）                           O(1)
//    sn.inv(i)                         i の逆元（1 ≤ i ≤ N）                                            O(1)
//    sn.inv_table(n)                   vector：inv[0] = 0, inv[i] = 1/i（1 ≤ i ≤ n ≤ N）                O(n)
//    sn.catalan(n)                     カタラン数 C_n = C(2n, n) / (n + 1)                              O(1)   2n ≤ N
//    sn.catalan_table(n)               vector：C_0, ..., C_n                                          O(n)   2n ≤ N
//    sn.catalan_pow(n, k)              [x^n] C(x)^k = k / (2n + k) · C(2n + k, n)（k = 0 は n = 0 のとき 1）  O(1)   2n + k ≤ N
//    sn.narayana(n, k)                 ナラヤナ数 N(n, k) = C(n, k) C(n, k − 1) / n（1 ≤ k ≤ n。N(0, 0) = 1）   O(1)   n ≤ N
//    sn.narayana_row(n)                vector：N(n, 0), ..., N(n, n)                                  O(n)
//    sn.lah(n, k)                      Lah 数 L(n, k) = C(n − 1, k − 1) · n! / k!（L(0, 0) = 1）          O(1)   n ≤ N
//    sn.lah_table(n)                   (n+1)×(n+1) の表 L[i][j]                                        O(n²)
//    sn.eulerian(n, k)                 オイラー数（昇降数）A(n, k)：昇りがちょうど k 個の順列の数（0 ≤ k < n。A(0, 0) = 1）  O(k log n)  n + 1 ≤ N
//    sn.eulerian_row(n)                vector：A(n, 0), ..., A(n, n − 1)（n = 0 は {1}）                  O(n²)
//    sn.eulerian_table(n)              行 m = 0..n の eulerian_row(m) の表                              O(n²)
//    sn.entringer(n, k)                Entringer 数 E(n, k)：{1..n+1} の順列で a_1 = k+1 の下上順列（a_1 > a_2 < a_3 > ...）の数   O(n²)
//    sn.entringer_table(n)             行 m = 0..n、列 k = 0..m の表                                    O(n²)
//    sn.zigzag(n) / sn.zigzag_numbers(n)  ジグザグ数（交代順列の数）Z_n = E(n, n)：1, 1, 1, 2, 5, 16, 61, ...  / Z_0..Z_n   O(n²)
//    log_comb_real(n, k)               log(nCr)（実数。lgamma。k < 0 または k > n は −∞）                O(1)
//    comb_double(n, k)                 nCr を double で（k が小さければ積、大きければ exp(lgamma)）        O(min(k, n − k)) 〜 O(1)
//
//  注意
//    - p は素数で p > N。N 以下の n で階乗が 0 にならない前提。必要な N を満たさない引数のときは 0 を返す（エラーにならない）
//    - 表は O(n²) 時間。lah_table・eulerian_table・entringer_table は n² 個の long long のメモリ（n = 5000 で 200MB なので注意。行だけ・値だけなら省メモリ）
//    - eulerian(n, k) の昇りと降りは対称（A(n, k) = A(n, n − 1 − k)）。zigzag_numbers は 1 行ぶんのメモリだけ使う
//    - comb_double の精度は相対 10^-12 程度（exp(lgamma) のとき n が大きいほど悪くなる）。n ≤ 10^18 まで。答えが double を超えると inf
//  速さの目安: 前計算 N = 2×10^6 で約 0.04 秒、catalan_pow・lah・narayana を 10^6 回ずつ 約 0.1 秒、eulerian_row(4000) 約 0.1 秒、zigzag_numbers(4000) 約 0.02 秒、lah_table(2000) 約 0.08 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    spec_test::random_test()  … 定義どおりの数え上げ（全順列・Dyck 路・集合の分割・多項式の冪）と突き合わせ
//    spec_test::benchmark()    … 速度計測
//    spec_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct SpecialNumbers {
    long long p;  // mod（素数）
    int N;        // 階乗を持っている最大の数
    std::vector<long long> fact, ifact;

    SpecialNumbers(long long mod, int n_max) : p(mod), N(n_max), fact(n_max + 1), ifact(n_max + 1) {
        fact[0] = 1 % p;
        for (int i = 1; i <= N; ++i) fact[i] = mul(fact[i - 1], i % p);
        ifact[N] = pw(fact[N], p - 2);
        for (int i = N; i >= 1; --i) ifact[i - 1] = mul(ifact[i], i % p);
    }

    long long comb(long long n, long long k) const {
        if (k < 0 || n < k || n > N) return 0;
        return mul(fact[n], mul(ifact[k], ifact[n - k]));
    }
    long long inv(long long i) const { return (i < 1 || i > N) ? 0 : mul(fact[i - 1], ifact[i]); }
    std::vector<long long> inv_table(int n) const {
        std::vector<long long> t(std::max(n, 0) + 1, 0);
        for (int i = 1; i <= n && i <= N; ++i) t[i] = mul(fact[i - 1], ifact[i]);
        return t;
    }

    long long catalan(long long n) const { return n < 0 ? 0 : sub(comb(2 * n, n), comb(2 * n, n + 1)); }
    std::vector<long long> catalan_table(int n) const {
        std::vector<long long> t;
        for (int i = 0; i <= n; ++i) t.push_back(catalan(i));
        return t;
    }
    // [x^n] C(x)^k = k / (2n + k) · C(2n + k, n)
    long long catalan_pow(long long n, long long k) const {
        if (n < 0 || k < 0) return 0;
        if (k == 0) return n == 0 ? 1 % p : 0;
        const long long m = 2 * n + k;
        if (m > N) return 0;
        return mul(mul(k % p, inv(m)), comb(m, n));
    }

    long long narayana(long long n, long long k) const {
        if (n == 0) return k == 0 ? 1 % p : 0;
        if (n < 0 || k < 1 || k > n || n > N) return 0;
        return mul(inv(n), mul(comb(n, k), comb(n, k - 1)));
    }
    std::vector<long long> narayana_row(int n) const {
        std::vector<long long> r(std::max(n, 0) + 1);
        for (int k = 0; k <= n; ++k) r[k] = narayana(n, k);
        return r;
    }

    long long lah(long long n, long long k) const {
        if (n == 0) return k == 0 ? 1 % p : 0;
        if (n < 0 || k < 1 || k > n || n > N) return 0;
        return mul(comb(n - 1, k - 1), mul(fact[n], ifact[k]));
    }
    std::vector<std::vector<long long>> lah_table(int n) const {
        std::vector<std::vector<long long>> t(n + 1, std::vector<long long>(n + 1, 0));
        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= i; ++j) t[i][j] = lah(i, j);
        return t;
    }

    // オイラー数 A(n, k) = Σ_{j=0}^{k} (−1)^j C(n+1, j) (k+1−j)^n
    long long eulerian(long long n, long long k) const {
        if (n == 0) return k == 0 ? 1 % p : 0;
        if (n < 0 || k < 0 || k >= n || n + 1 > N) return 0;
        long long s = 0;
        for (long long j = 0; j <= k; ++j) {
            const long long t = mul(comb(n + 1, j), pw((k + 1 - j) % p, n));
            s = (j & 1) ? sub(s, t) : add(s, t);
        }
        return s;
    }
    // A(m, k) = (k + 1) A(m − 1, k) + (m − k) A(m − 1, k − 1)
    std::vector<long long> eulerian_row(int n) const {
        std::vector<long long> a = {1 % p};  // A(1, *)
        if (n <= 0) return {1 % p};
        for (int m = 2; m <= n; ++m) {
            std::vector<long long> b(m, 0);
            for (int k = 0; k < m; ++k) {
                long long v = 0;
                if (k < m - 1) v = mul(k + 1, a[k]);
                if (k >= 1) v = add(v, mul(m - k, a[k - 1]));
                b[k] = v;
            }
            a.swap(b);
        }
        return a;
    }
    std::vector<std::vector<long long>> eulerian_table(int n) const {
        std::vector<std::vector<long long>> t;
        std::vector<long long> a = {1 % p};
        t.push_back(a);  // m = 0
        for (int m = 1; m <= n; ++m) {
            std::vector<long long> b(m, 0);
            if (m == 1) b[0] = 1 % p;
            else
                for (int k = 0; k < m; ++k) {
                    long long v = 0;
                    if (k < m - 1) v = mul(k + 1, a[k]);
                    if (k >= 1) v = add(v, mul(m - k, a[k - 1]));
                    b[k] = v;
                }
            t.push_back(b);
            a = b;
        }
        return t;
    }

    // Entringer 数 E(m, k)：E(0, 0) = 1、E(m, 0) = 0（m ≥ 1）、E(m, k) = E(m, k − 1) + E(m − 1, m − k)
    std::vector<std::vector<long long>> entringer_table(int n) const {
        std::vector<std::vector<long long>> t(n + 1);
        for (int m = 0; m <= n; ++m) {
            t[m].assign(m + 1, 0);
            t[m][0] = m == 0 ? 1 % p : 0;
            for (int k = 1; k <= m; ++k) t[m][k] = add(t[m][k - 1], t[m - 1][m - k]);
        }
        return t;
    }
    long long entringer(long long n, long long k) const {
        if (n < 0 || k < 0 || k > n) return 0;
        std::vector<long long> prev, cur;
        for (long long m = 0; m <= n; ++m) {
            cur.assign(m + 1, 0);
            cur[0] = m == 0 ? 1 % p : 0;
            for (long long j = 1; j <= m; ++j) cur[j] = add(cur[j - 1], prev[m - j]);
            prev.swap(cur);
        }
        return prev[k];
    }
    std::vector<long long> zigzag_numbers(int n) const {
        std::vector<long long> z;
        std::vector<long long> prev, cur;
        for (int m = 0; m <= n; ++m) {
            cur.assign(m + 1, 0);
            cur[0] = m == 0 ? 1 % p : 0;
            for (int j = 1; j <= m; ++j) cur[j] = add(cur[j - 1], prev[m - j]);
            z.push_back(cur[m]);
            prev.swap(cur);
        }
        return z;
    }
    long long zigzag(long long n) const { return n < 0 ? 0 : entringer(n, n); }

   private:
    long long mul(long long a, long long b) const {
        if (p <= 0xFFFFFFFFLL) return (long long)((unsigned long long)a * (unsigned long long)b % (unsigned long long)p);
        return (long long)((unsigned __int128)(unsigned long long)a * (unsigned long long)b % (unsigned long long)p);
    }
    long long add(long long a, long long b) const {
        a += b;
        return a >= p ? a - p : a;
    }
    long long sub(long long a, long long b) const { return a >= b ? a - b : a - b + p; }
    long long pw(long long b, long long e) const {
        long long r = 1 % p;
        for (b %= p; e > 0; e >>= 1, b = mul(b, b))
            if (e & 1) r = mul(r, b);
        return r;
    }
};

// log(nCr)（実数）。k < 0 または k > n は −∞
inline double log_comb_real(long long n, long long k) {
    if (k < 0 || k > n) return -std::numeric_limits<double>::infinity();
    return std::lgamma((double)n + 1) - std::lgamma((double)k + 1) - std::lgamma((double)(n - k) + 1);
}
// nCr を double で（k < 0 または k > n は 0）
inline double comb_double(long long n, long long k) {
    if (k < 0 || k > n) return 0.0;
    k = std::min(k, n - k);
    if (k <= 40) {
        double r = 1.0;
        for (long long i = 1; i <= k; ++i) r = r * (double)(n - k + i) / (double)i;
        return r;
    }
    return std::exp(log_comb_real(n, k));
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace spec_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define SP_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[math_special_numbers] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
static ll cases = 0;

// ---- 愚直（正確な値。小さい n のみ。long long に収まる） ----
static ll fact_exact(int n) {
    ll r = 1;
    for (int i = 2; i <= n; ++i) r *= i;
    return r;
}
// 全順列を数える: 昇りの数ごとのオイラー数
static std::vector<ll> brute_eulerian(int n) {
    std::vector<ll> r(std::max(n, 1), 0);
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    do {
        int asc = 0;
        for (int i = 0; i + 1 < n; ++i) asc += p[i] < p[i + 1];
        ++r[asc];
    } while (std::next_permutation(p.begin(), p.end()));
    return r;
}
// {1..n+1} の順列で先頭が k+1 の下上順列（a1 > a2 < a3 > ...）
static std::vector<ll> brute_entringer(int n) {
    std::vector<ll> r(n + 1, 0);
    std::vector<int> p(n + 1);
    std::iota(p.begin(), p.end(), 0);
    do {
        bool ok = true;
        for (int i = 0; i + 1 <= n && ok; ++i) ok = (i % 2 == 0) ? p[i] > p[i + 1] : p[i] < p[i + 1];
        if (ok) ++r[p[0]];
    } while (std::next_permutation(p.begin(), p.end()));
    return r;
}
// n 個の順列で上下上下...（a1 < a2 > a3 < ...）の数
static ll brute_zigzag(int n) {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    ll c = 0;
    do {
        bool ok = true;
        for (int i = 0; i + 1 < n && ok; ++i) ok = (i % 2 == 0) ? p[i] < p[i + 1] : p[i] > p[i + 1];
        c += ok;
    } while (std::next_permutation(p.begin(), p.end()));
    return c;
}
// 集合 {1..n} を k 個の空でない順序付きリストに分ける数 = Σ（集合の分割）Π |B|!
static void rgs_rec(int n, int i, std::vector<int>& a, int used, std::vector<ll>& res) {
    if (i == n) {
        std::vector<int> sz(used, 0);
        for (int x : a) ++sz[x];
        ll w = 1;
        for (int s : sz) w *= fact_exact(s);
        res[used] += w;
        return;
    }
    for (int b = 0; b <= used; ++b) {
        a[i] = b;
        rgs_rec(n, i + 1, a, std::max(used, b + 1), res);
    }
}
static std::vector<ll> brute_lah(int n) {
    std::vector<ll> res(n + 2, 0);
    std::vector<int> a(n);
    rgs_rec(n, 0, a, 0, res);
    res.resize(n + 1);
    if (n == 0) res[0] = 1;
    return res;
}
// Dyck 路（長さ 2n）の数を山（UD）の数ごとに
static std::vector<ll> brute_dyck_peaks(int n) {
    std::vector<ll> r(n + 1, 0);
    for (int mask = 0; mask < (1 << (2 * n)); ++mask) {
        int h = 0, peaks = 0;
        bool ok = true;
        for (int i = 0; i < 2 * n && ok; ++i) {
            const bool up = (mask >> i) & 1;
            h += up ? 1 : -1;
            if (h < 0) ok = false;
            if (up && i + 1 < 2 * n && !((mask >> (i + 1)) & 1)) ++peaks;
        }
        if (ok && h == 0) ++r[peaks];
    }
    return r;
}

// 多項式 C(x)（カタラン数の母関数）の k 乗の x^n の係数（正確な値。__int128）
static std::vector<std::vector<__int128>> catalan_powers(int maxn, int maxk) {
    std::vector<__int128> c(maxn + 1, 0);
    c[0] = 1;
    for (int n = 1; n <= maxn; ++n)  // C = 1 + x C²
        for (int i = 0; i < n; ++i) c[n] += c[i] * c[n - 1 - i];
    std::vector<std::vector<__int128>> res(maxk + 1, std::vector<__int128>(maxn + 1, 0));
    res[0][0] = 1;
    for (int k = 1; k <= maxk; ++k)
        for (int i = 0; i <= maxn; ++i)
            for (int j = 0; i + j <= maxn; ++j) res[k][i + j] += res[k - 1][i] * c[j];
    return res;
}

static void test_mod(std::mt19937_64& rng, ll p, int N, int small_n) {
    const SpecialNumbers sn(p, N);
    // comb・inv
    {
        std::vector<std::vector<ll>> pas(60, std::vector<ll>(60, 0));
        for (int i = 0; i < 60; ++i) {
            pas[i][0] = 1 % p;
            for (int j = 1; j <= i; ++j) pas[i][j] = (pas[i - 1][j - 1] + (j <= i - 1 ? pas[i - 1][j] : 0)) % p;
        }
        for (int i = 0; i < 60 && i <= N; ++i)
            for (int j = -1; j <= i + 1; ++j) {
                SP_CHECK(sn.comb(i, j) == (j < 0 || j > i ? 0 : pas[i][j]));
                ++cases;
            }
        SP_CHECK(sn.comb(N + 1, 0) == 0);
        const auto it = sn.inv_table(N);
        SP_CHECK((int)it.size() == N + 1 && it[0] == 0);
        for (int i = 1; i <= N; ++i) {
            ll x = 1;  // i の逆元を探す
            if (p <= 100000)
                while (x * i % p != 1 % p) ++x;
            SP_CHECK(sn.inv(i) == it[i]);
            if (p <= 100000) SP_CHECK(it[i] == x % p);
            else SP_CHECK((__int128)it[i] * i % p == 1);
            ++cases;
        }
        SP_CHECK(sn.inv(0) == 0 && sn.inv(N + 1) == 0);
        SP_CHECK(sn.inv_table(0).size() == 1);
    }
    // 全順列などの数え上げと突き合わせ
    for (int n = 0; n <= small_n; ++n) {
        if (n + 1 > N) break;
        // オイラー数
        const auto be = brute_eulerian(n);
        const auto row = sn.eulerian_row(n);
        SP_CHECK(row.size() == be.size());
        for (size_t k = 0; k < be.size(); ++k) {
            SP_CHECK(row[k] == be[k] % p);
            SP_CHECK(sn.eulerian(n, k) == be[k] % p);
            ++cases;
        }
        SP_CHECK(sn.eulerian(n, -1) == 0 && sn.eulerian(n, std::max(n, 1)) == 0 && sn.eulerian(n, n + 3) == 0);
        const auto et = sn.eulerian_table(n);
        SP_CHECK((int)et.size() == n + 1 && et[n] == row);
        for (int m = 0; m <= n; ++m) SP_CHECK(et[m] == sn.eulerian_row(m));
        // Entringer・ジグザグ
        const auto ben = brute_entringer(n);
        const auto ent = sn.entringer_table(n);
        for (int k = 0; k <= n; ++k) {
            SP_CHECK(ent[n][k] == ben[k] % p);
            SP_CHECK(sn.entringer(n, k) == ben[k] % p);
            ++cases;
        }
        SP_CHECK(sn.entringer(n, n + 1) == 0 && sn.entringer(n, -1) == 0);
        SP_CHECK(sn.zigzag(n) == brute_zigzag(n) % p);
        SP_CHECK(sn.zigzag_numbers(n).back() == brute_zigzag(n) % p);
        ++cases;
        // Lah 数
        const auto bl = brute_lah(n);
        const auto lt = sn.lah_table(n);
        for (int k = 0; k <= n; ++k) {
            SP_CHECK(sn.lah(n, k) == bl[k] % p);
            SP_CHECK(lt[n][k] == bl[k] % p);
            ++cases;
        }
        SP_CHECK(sn.lah(n, n + 1) == 0 && sn.lah(n, -1) == 0);
        // ナラヤナ数・カタラン数（Dyck 路）
        if (n <= 8 && 2 * n <= N) {
            const auto bd = brute_dyck_peaks(n);
            const auto nr = sn.narayana_row(n);
            ll total = 0;
            for (int k = 0; k <= n; ++k) {
                SP_CHECK(sn.narayana(n, k) == bd[k] % p);
                SP_CHECK(nr[k] == bd[k] % p);
                total += bd[k];
                ++cases;
            }
            SP_CHECK(sn.catalan(n) == total % p);
            SP_CHECK(sn.catalan_table(n).back() == total % p);
            if (n == 0) SP_CHECK(sn.narayana(0, 0) == 1 % p);
        }
    }
    // カタラン数の k 乗の係数
    {
        const int MN = std::min(14, (N - 8) / 2);
        const auto cp = catalan_powers(MN, 8);
        for (int k = 0; k <= 8; ++k)
            for (int n = 0; n <= MN; ++n) {
                SP_CHECK(sn.catalan_pow(n, k) == (ll)(cp[k][n] % p));
                if (k == 1) SP_CHECK(sn.catalan(n) == (ll)(cp[1][n] % p));
                ++cases;
            }
    }
    // 大きめの n：ジグザグ数の漸化式 2 Z(n+1) = Σ C(n,k) Z(k) Z(n−k)、オイラー数の行の和 = n!・左右対称・1 値の公式との一致
    {
        const int M = std::min(N - 1, 150);
        const auto z = sn.zigzag_numbers(M);
        for (int n = 1; n < M; ++n) {
            ll s = 0;
            for (int k = 0; k <= n; ++k) s = (s + (__int128)sn.comb(n, k) * z[k] % p * z[n - k]) % p;
            SP_CHECK((2 * z[n + 1]) % p == s);
            ++cases;
        }
        const auto ent = sn.entringer_table(std::min(M - 1, 40));
        for (size_t m = 1; m < ent.size(); ++m) {
            // 行 m の E(m, ·) の和 = Z(m+1)
            ll s = 0;
            for (ll v : ent[m]) s = (s + v) % p;
            SP_CHECK(s == z[m + 1]);
            ++cases;
        }
        for (int n = 1; n <= std::min(M, 60); n += (n < 12 ? 1 : 7)) {
            const auto row = sn.eulerian_row(n);
            ll s = 0;
            for (int k = 0; k < n; ++k) {
                s = (s + row[k]) % p;
                SP_CHECK(row[k] == row[n - 1 - k]);
                SP_CHECK(row[k] == sn.eulerian(n, k));
            }
            SP_CHECK(s == sn.fact[n]);
            ++cases;
        }
        for (int n = 1; n <= std::min(N / 2, 100); n += 3) {
            ll s = 0;
            for (int k = 1; k <= n; ++k) s = (s + sn.narayana(n, k)) % p;
            SP_CHECK(s == sn.catalan(n));
            ++cases;
        }
    }
    (void)rng;
}

static void test_real() {
    // パスカルの三角形（long double）と比べる
    const int M = 200;
    std::vector<std::vector<long double>> pas(M + 1, std::vector<long double>(M + 1, 0));
    for (int i = 0; i <= M; ++i) {
        pas[i][0] = 1;
        for (int j = 1; j <= i; ++j) pas[i][j] = pas[i - 1][j - 1] + (j <= i - 1 ? pas[i - 1][j] : 0);
    }
    for (int n = 0; n <= M; ++n)
        for (int k = 0; k <= n; ++k) {
            const double c = comb_double(n, k);
            SP_CHECK(std::fabs((long double)c - pas[n][k]) <= 1e-10L * pas[n][k]);
            const double lg = log_comb_real(n, k);
            SP_CHECK(std::fabs((long double)lg - std::log(pas[n][k])) <= 1e-10L * std::max(1.0L, std::log(pas[n][k])));
            ++cases;
        }
    SP_CHECK(comb_double(5, -1) == 0.0 && comb_double(5, 6) == 0.0);
    SP_CHECK(std::isinf(log_comb_real(5, 6)) && log_comb_real(5, 6) < 0);
    SP_CHECK(std::isinf(log_comb_real(5, -1)) && log_comb_real(5, -1) < 0);
    SP_CHECK(comb_double(1000000, 2) == 499999500000.0);
    SP_CHECK(comb_double(1000000000000000000LL, 1) == 1e18);
    SP_CHECK(comb_double(0, 0) == 1.0 && std::fabs(log_comb_real(0, 0)) < 1e-12);
    // 大きい n: log(C(n, n/2)) ≈ n log 2 − 0.5 log(π n / 2)
    for (long long n : {1000000LL, 100000000LL}) {
        const double approx = n * std::log(2.0) - 0.5 * std::log(3.14159265358979323846 * n / 2.0);
        SP_CHECK(std::fabs(log_comb_real(n, n / 2) - approx) < 1e-4);
        ++cases;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    test_mod(rng, 998244353, 400, TEST_SCALE == 1 ? 6 : 8);
    test_mod(rng, 1000000007, 300, TEST_SCALE == 1 ? 7 : 8);
    test_mod(rng, 101, 100, 6);
    test_mod(rng, 1000003, 120, 5);
    test_mod(rng, 4611686018427387847LL, 200, 5);  // 約 2^62 の素数（__int128 での掛け算の経路）
    test_mod(rng, 13, 12, 3);
    test_real();
    std::cout << "[math_special_numbers] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_special_numbers] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 2000000;
    auto t0 = std::chrono::steady_clock::now();
    const SpecialNumbers sn(998244353, N);
    const ll t_init = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    ll chk = 0;
    const int Q = TEST_SCALE == 1 ? 20000 : 1000000;
    for (int i = 0; i < Q; ++i) {
        const ll n = rnd(rng, 0, N / 4), k = rnd(rng, 0, N / 4);
        chk += sn.catalan_pow(n, k) + sn.lah(n + 1, k) + sn.narayana(n, k);
    }
    const ll t_q = elapsed_ms(t0);
    const int T = TEST_SCALE == 1 ? 300 : 4000;
    t0 = std::chrono::steady_clock::now();
    const auto er = sn.eulerian_row(T);
    const ll t_er = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto zz = sn.zigzag_numbers(T);
    const ll t_zz = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto lt = sn.lah_table(T / 2);
    const ll t_lah = elapsed_ms(t0);
    std::cout << "[math_special_numbers] benchmark: 前計算 N = " << N << " " << t_init << " ms / catalan_pow・lah・narayana を " << Q << " 回ずつ " << t_q
              << " ms / eulerian_row(" << T << ") " << t_er << " ms / zigzag_numbers(" << T << ") " << t_zz << " ms / lah_table(" << T / 2 << ") " << t_lah << " ms  (check "
              << (chk + er[0] + zz[T] + lt[T / 2][1]) % 1000 << ")\n";
}

}  // namespace spec_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace spec_demo {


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
#define SHOW(expr, comment) spec_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    spec_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("特殊な数の表（math_special_numbers） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧（SpecialNumbers sn(p, N)：p は素数で p > N）\n"
              << "  sn.comb / sn.inv / sn.inv_table / sn.catalan / sn.catalan_table / sn.catalan_pow / sn.narayana / sn.narayana_row\n"
              << "  sn.lah / sn.lah_table / sn.eulerian / sn.eulerian_row / sn.eulerian_table\n"
              << "  sn.entringer / sn.entringer_table / sn.zigzag / sn.zigzag_numbers / log_comb_real / comb_double\n";

    api("【1】 SpecialNumbers sn(p, N) / sn.comb(n, k) / sn.inv(i) / sn.inv_table(n)", "—", "mod p（素数）と N まで前計算。nCr・1/i（mod p）", "O(N) / O(1) / O(1) / O(n)");
    RUN(SpecialNumbers sn(998244353, 100));
    SHOW(sn.comb(10, 3), "10C3");
    SHOW(sn.inv(3), "3 の逆元（mod 998244353）");
    SHOW(sn.inv_table(5), "inv[0] = 0 から inv[5]");

    api("【2】 sn.catalan(n) / sn.catalan_table(n)", "long long / vector", "カタラン数 C_n = C(2n, n) / (n + 1)（2n ≤ N）", "O(1) / O(n)");
    SHOW(sn.catalan(10), "C_10 = 16796");
    SHOW(sn.catalan_table(8), "1, 1, 2, 5, 14, 42, 132, 429, 1430");

    api("【3】 sn.catalan_pow(n, k)", "long long", "[x^n] C(x)^k = k / (2n + k) · C(2n + k, n)。2n + k ≤ N", "O(1)");
    SHOW(sn.catalan_pow(3, 2), "C(x)^2 の x^3 の係数 = C_4 = 14");
    SHOW(sn.catalan_pow(4, 3), "[x^4] C(x)^3 = 3/11 · C(11, 4) = 90");

    api("【4】 sn.narayana(n, k) / sn.narayana_row(n)", "long long / vector", "ナラヤナ数 N(n, k)：長さ 2n の Dyck 路で山が k 個の数（1 ≤ k ≤ n）", "O(1) / O(n)");
    SHOW(sn.narayana(4, 2), "N(4, 2) = 6");
    SHOW(sn.narayana_row(4), "N(4, 0..4) = 0, 1, 6, 6, 1（和は C_4 = 14）");

    api("【5】 sn.lah(n, k) / sn.lah_table(n)", "long long / 2 次元 vector", "Lah 数 L(n, k)：n 個を k 個の空でない順序付きリストに分ける数 = C(n−1, k−1)·n!/k!", "O(1) / O(n²)");
    SHOW(sn.lah(4, 2), "L(4, 2) = 36");
    SHOW(sn.lah_table(3)[3], "L(3, 0..3) = 0, 6, 6, 1");

    api("【6】 sn.eulerian(n, k) / sn.eulerian_row(n) / sn.eulerian_table(n)", "long long / vector / 2 次元 vector", "オイラー数 A(n, k)：昇りがちょうど k 個の順列の数（0 ≤ k < n）。1 値は O(k log n)・行は O(n²)", "O(k log n) / O(n²) / O(n²)");
    SHOW(sn.eulerian(4, 1), "A(4, 1) = 11");
    SHOW(sn.eulerian_row(4), "1, 11, 11, 1（和は 4! = 24）");
    SHOW(sn.eulerian_table(3), "行 0..3");

    api("【7】 sn.entringer(n, k) / sn.entringer_table(n)", "long long / 2 次元 vector", "Entringer 数 E(n, k)：{1..n+1} の順列で a_1 = k+1 の下上順列の数", "O(n²)");
    SHOW(sn.entringer(4, 3), "E(4, 3) = 5");
    SHOW(sn.entringer_table(3), "行 0..3。E(3, 3) = 2");

    api("【8】 sn.zigzag(n) / sn.zigzag_numbers(n)", "long long / vector", "ジグザグ数 Z_n（交代順列の数）= E(n, n)。1 行ぶんのメモリで O(n²)", "O(n²)");
    SHOW(sn.zigzag(6), "Z_6 = 61");
    SHOW(sn.zigzag_numbers(8), "1, 1, 1, 2, 5, 16, 61, 272, 1385");

    api("【9】 log_comb_real(n, k) / comb_double(n, k)", "double", "log(nCr)（lgamma）/ nCr を double で（k が小さければ積で正確に）", "O(1) / O(min(k, n−k))");
    SHOW(comb_double(50, 25), "50C25 ≈ 1.264e14");
    SHOW(log_comb_real(1000000, 500000), "巨大な nCr も log なら扱える（≈ 693140.0）");
    SHOW(comb_double(5, 7), "範囲外は 0");
}

}  // namespace spec_demo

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
    spec_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    spec_test::benchmark();    // 速度計測
    spec_demo::demo();         // 使い方デモ
    return 0;
}
