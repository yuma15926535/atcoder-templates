// =============================================================================
//  mod の一次式の最小値（min (a i + b) mod m、(a x + b) mod m が区間に入る最小の x）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  (a·i + b) mod m の列（i = 0, 1, 2, ...）について、最小値・最大値とそれを取る最小の i、および値が区間 [L, R) に入る最小の i を
//  O(log m) で求める。ユークリッドの互除法と同じ形の再帰（i の個数 n が 10^18 でもよい）
//    例: 周期のある配列の最小値、「a 歩ずつ進んで m で回る盤面で最初に区間に入る時刻」、a x ≡ c (mod m) の最小の解（L = c, R = c + 1）
//
//  機能一覧（a, b, m, n, L, R は long long。a・b は負でも m 以上でもよい。m ≥ 1）                    計算量
//    mod_linear_min(a, b, m, n)           pair{最小値, それを取る最小の i}：min_{0 ≤ i < n} (a i + b) mod m   O(log m)   n ≤ 0 は {-1, -1}
//    mod_linear_max(a, b, m, n)           pair{最大値, それを取る最小の i}：max_{0 ≤ i < n} (a i + b) mod m   O(log m)   n ≤ 0 は {-1, -1}
//    mod_linear_first(a, b, m, L, R)      L ≤ (a x + b) mod m < R となる最小の x ≥ 0（無ければ -1）           O(log m)
//                                         （L < 0 は 0、R > m は m に切り詰める。L ≥ R なら -1）
//
//  注意
//    - m は 4×10^18 程度まで（途中は __int128）。n は 10^18 でも LLONG_MAX でもよい
//    - mod_linear_first は x の上限がなく、解があれば必ず x < m / gcd(a, m)。解が無い（-1）のは gcd(a, m) の倍数のずれの値が区間に 1 つも入らないとき
//    - 再帰の深さは O(log m)（約 60 以下）。a = 0 のときは b mod m だけの列として扱う
//    - 「最小の i」は同じ最小値を取る i のうち一番小さいもの
//  速さの目安: m ≈ 10^18 で mod_linear_min を 2×10^5 回 約 0.35 秒（1 回約 2 マイクロ秒）、mod_linear_first を 2×10^5 回 約 0.12 秒、m = 998244353 の mod_linear_max を 2×10^5 回 約 0.15 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    mlm_test::random_test()  … 全部の i を試す愚直解と突き合わせ（小さい m は全探索、大きい m は n を小さくして全探索・gcd での判定）
//    mlm_test::benchmark()    … 速度計測
//    mlm_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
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
namespace mlm_internal {
using i128 = __int128;
inline long long norm_mod(i128 x, long long m) {
    long long r = (long long)(x % m);
    return r < 0 ? r + m : r;
}
// 0 ≤ a < m、0 ≤ l ≤ r < m で、l ≤ (a x) mod m ≤ r となる最小の x ≥ 0（無ければ -1）
inline long long first_in_range(long long a, long long m, long long l, long long r) {
    if (l == 0) return 0;
    if (a == 0) return -1;
    const long long k = (l + a - 1) / a;  // l 以上の最小の a の倍数は a k
    if ((i128)a * k <= r) return k;
    // [l, r] に a の倍数が無い。a x − m y ∈ [l, r] ⇔ (m y) mod a ∈ [a − r % a, a − l % a]。最小の y が最小の x を与える
    const long long y = first_in_range(m % a, a, a - r % a, a - l % a);
    if (y < 0) return -1;
    return (long long)(((i128)l + (i128)m * y + a - 1) / a);
}
// min_{0 ≤ i < n} (a i + b) mod m の値（0 ≤ a, b < m、n ≥ 1）
inline long long min_value(long long a, long long b, long long m, long long n) {
    long long ans = m;
    for (;;) {
        if (n >= 2 && 2 * a > m) {  // i を n − 1 − i に反転して a を m − a（≤ m / 2）にする。値の集合は同じ
            a = m - a;
            b = norm_mod((i128)b - (i128)a * (n - 1), m);
        }
        ans = std::min(ans, b);
        if (a == 0 || n <= 1) break;
        // 値は a x + b − m y。y ごとに最小の x での値 (b − m y) mod a を見る（1 ≤ y ≤ Y）
        const long long Y = (long long)(((i128)a * (n - 1) + b) / m);
        if (Y == 0) break;
        const long long na = (a - m % a) % a;  // (−m) mod a
        const long long nb = (b % a + na) % a;
        n = Y, m = a, a = na, b = nb;
    }
    return ans;
}
}  // namespace mlm_internal

// L ≤ (a x + b) mod m < R となる最小の x ≥ 0（無ければ -1）
inline long long mod_linear_first(long long a, long long b, long long m, long long L, long long R) {
    using namespace mlm_internal;
    L = std::max(L, 0LL), R = std::min(R, m);
    if (L >= R) return -1;
    a = norm_mod(a, m), b = norm_mod(b, m);
    const long long lo = norm_mod((i128)L - b, m);  // (a x) mod m ∈ [lo, lo + R − L) (mod m)
    if ((i128)lo + (R - L) > m) return 0;           // 区間が mod m で 0 をまたぐ → x = 0 でよい
    return first_in_range(a, m, lo, lo + (R - L) - 1);
}
// {min_{0 ≤ i < n} (a i + b) mod m, それを取る最小の i}。n ≤ 0 は {-1, -1}
inline std::pair<long long, long long> mod_linear_min(long long a, long long b, long long m, long long n) {
    using namespace mlm_internal;
    if (n <= 0) return {-1, -1};
    a = norm_mod(a, m), b = norm_mod(b, m);
    const long long v = min_value(a, b, m, n);
    return {v, mod_linear_first(a, b, m, v, v + 1)};
}
// {max_{0 ≤ i < n} (a i + b) mod m, それを取る最小の i}。n ≤ 0 は {-1, -1}（m − 1 − 値 が (−a) i + (m − 1 − b) の値になることを使う）
inline std::pair<long long, long long> mod_linear_max(long long a, long long b, long long m, long long n) {
    using namespace mlm_internal;
    if (n <= 0) return {-1, -1};
    const auto r = mod_linear_min(norm_mod(-(i128)a, m), norm_mod((i128)m - 1 - norm_mod(b, m), m), m, n);
    return {m - 1 - r.first, r.second};
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace mlm_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define ML_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[math_mod_linear_min] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

static ll mod_of(i128 x, ll m) {
    ll r = (ll)(x % m);
    return r < 0 ? r + m : r;
}
// 愚直: 全部の i を試す
static std::pair<ll, ll> brute_min(ll a, ll b, ll m, ll n) {
    if (n <= 0) return {-1, -1};
    ll best = -1, bi = -1;
    for (ll i = 0; i < n; ++i) {
        const ll v = mod_of((i128)a * i + b, m);
        if (best < 0 || v < best) best = v, bi = i;
    }
    return {best, bi};
}
static std::pair<ll, ll> brute_max(ll a, ll b, ll m, ll n) {
    if (n <= 0) return {-1, -1};
    ll best = -1, bi = -1;
    for (ll i = 0; i < n; ++i) {
        const ll v = mod_of((i128)a * i + b, m);
        if (v > best) best = v, bi = i;
    }
    return {best, bi};
}
// 愚直: x = 0, 1, ..., limit − 1 を試す（見つからなければ -1）
static ll brute_first(ll a, ll b, ll m, ll L, ll R, ll limit) {
    for (ll x = 0; x < limit; ++x) {
        const ll v = mod_of((i128)a * x + b, m);
        if (L <= v && v < R) return x;
    }
    return -1;
}

static void check_all(ll a, ll b, ll m, ll n) {
    ML_CHECK(mod_linear_min(a, b, m, n) == brute_min(a, b, m, n));
    ML_CHECK(mod_linear_max(a, b, m, n) == brute_max(a, b, m, n));
    ++cases;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    // 小さい m: 全探索と全部突き合わせる（a, b は負・m 以上も）
    for (ll m = 1; m <= 40; ++m)
        for (ll a = -m - 2; a <= 2 * m + 2; ++a)
            for (ll b = 0; b < m; b += (m > 12 ? 3 : 1)) {
                for (ll n : {0LL, 1LL, 2LL, 3LL, 5LL, m - 1, m, m + 1, 2 * m}) check_all(a, b - (b & 1) * m, m, n);
                for (ll L = -1; L <= m + 1; L += (m > 12 ? 5 : 1))
                    for (ll R = L - 1; R <= m + 1; R += (m > 12 ? 5 : 2)) {
                        const ll want = brute_first(a, b, m, L, R, m + 1);
                        ML_CHECK(mod_linear_first(a, b, m, L, R) == want);
                        ++cases;
                    }
            }
    // 中くらいの m: ランダム（n は 1〜2m）
    for (int it = 0; it < 4000 * TEST_SCALE; ++it) {
        const ll m = rnd(rng, 1, 3000);
        ll a = rnd(rng, -3 * m, 3 * m), b = rnd(rng, -3 * m, 3 * m);
        const int kind = (int)rnd(rng, 0, 5);
        if (kind == 0) a = m - 1;
        if (kind == 1) a = 1;
        if (kind == 2) a = m / 2 + rnd(rng, -1, 1);
        if (kind == 3) a = rnd(rng, 1, 5) * rnd(rng, 1, std::max<ll>(1, m / 5));  // m と大きい gcd になりやすい形
        check_all(a, b, m, rnd(rng, 0, 2 * m));
        const ll L = rnd(rng, -2, m + 2), R = rnd(rng, L - 2, m + 2);
        ML_CHECK(mod_linear_first(a, b, m, L, R) == brute_first(a, b, m, L, R, m + 1));
        ++cases;
    }
    // m が合成数で a が m の約数・倍数の形（gcd が大きい）
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const ll g = rnd(rng, 1, 30), t = rnd(rng, 1, 40), m = g * t;
        const ll a = g * rnd(rng, -3 * t, 3 * t), b = rnd(rng, -2 * m, 2 * m);
        check_all(a, b, m, rnd(rng, 0, 2 * t + 2));
        const ll L = rnd(rng, 0, m), R = rnd(rng, L, m + 1);
        ML_CHECK(mod_linear_first(a, b, m, L, R) == brute_first(a, b, m, L, R, m + 1));
        ++cases;
    }
    // 大きい m（10^18 級・4×10^18）: i は n ≤ 2000 の全探索。first は区間を満たすか・x の手前に解がないか・無解の判定（gcd）
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const ll m = (it % 7 == 0) ? rnd(rng, 3000000000000000000LL, 4000000000000000000LL) : rnd(rng, 1, 1000000000000000000LL);
        ll a = rnd(rng, -m, 2 * m > 0 ? m : 1), b = rnd(rng, -m, m);
        const int kind = it % 6;
        if (kind == 0) a = m - 1;
        if (kind == 1) a = rnd(rng, 1, 10);
        if (kind == 2) a = m - rnd(rng, 1, 10);
        if (kind == 3) a = m / 2 + rnd(rng, -2, 2);
        if (kind == 4) a = (m / rnd(rng, 1, 1000)) * rnd(rng, 1, 5);
        const ll n = rnd(rng, 1, 2000);
        check_all(a, b, m, n);
        // first
        const ll an = mod_of(a, m), bn = mod_of(b, m);
        const ll g = std::gcd(an, m);  // a = 0 なら g = m
        const ll L = rnd(rng, 0, m - 1), R = (it % 3 == 0) ? std::min(m, L + rnd(rng, 1, 5)) : rnd(rng, L + 1, m);
        const ll x = mod_linear_first(a, b, m, L, R);
        // 解の有無: L 以上で b と g を法として合同な最小の値が R 未満か
        const ll v0 = L + mod_of((i128)bn - L, g);
        const bool exists = v0 < R;
        ML_CHECK((x >= 0) == exists);
        if (x >= 0) {
            const ll v = mod_of((i128)a * x + b, m);
            ML_CHECK(L <= v && v < R);
            if (x <= 3000) ML_CHECK(brute_first(a, b, m, L, R, x) == -1);
            ML_CHECK(x < m / g || (g == m && x == 0));
        }
        ++cases;
    }
    // n が大きい（周期をまたぐ）: 最小値は b mod gcd(a, m)、最大値は m − g + (b mod g)、最小の i は first で求めたもの
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const ll m = rnd(rng, 1, it % 2 ? 4000000000000000000LL : 1000000000000LL);
        const ll a = rnd(rng, -m, m), b = rnd(rng, -m, m);
        const ll an = mod_of(a, m), bn = mod_of(b, m), g = std::gcd(an, m);
        const ll period = m / g;
        for (ll n : {period, period + 1, std::max<ll>(m, 1), (ll)LLONG_MAX, rnd(rng, period, LLONG_MAX)}) {
            const auto mn = mod_linear_min(a, b, m, n);
            const auto mx = mod_linear_max(a, b, m, n);
            ML_CHECK(mn.first == bn % g);
            ML_CHECK(mx.first == m - g + bn % g);
            ML_CHECK(mod_of((i128)a * mn.second + b, m) == mn.first && mod_of((i128)a * mx.second + b, m) == mx.first);
            ML_CHECK(mn.second < period && mx.second < period);
            // 最小の i であること: 同じ値は mod_linear_first で見つかる最小の x のはず
            ML_CHECK(mn.second == mod_linear_first(a, b, m, mn.first, mn.first + 1));
            ML_CHECK(mx.second == mod_linear_first(a, b, m, mx.first, mx.first + 1));
            ++cases;
        }
    }
    // 中間の n（大きい m・大きい n）: n を半分にして単調性（n が増えると最小は減る・最大は増える）を確認
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const ll m = rnd(rng, 2, 1000000000000000000LL);
        const ll a = rnd(rng, 0, m - 1), b = rnd(rng, 0, m - 1);
        ll n = rnd(rng, 1, 1000000000000000000LL);
        const auto r1 = mod_linear_min(a, b, m, n), r2 = mod_linear_min(a, b, m, n / 2 + 1);
        ML_CHECK(r1.first <= r2.first);
        ML_CHECK(r1.second < n && mod_of((i128)a * r1.second + b, m) == r1.first);
        // r1.first より小さい値は n 個の中に無い: first で最小の x を求めると n 以上
        if (r1.first > 0) {
            const ll x = mod_linear_first(a, b, m, 0, r1.first);
            ML_CHECK(x < 0 || x >= n);
        }
        // 最小の i：同じ値は i より小さいところに無い
        ML_CHECK(mod_linear_first(a, b, m, r1.first, r1.first + 1) == r1.second);
        ++cases;
    }
    std::cout << "[math_mod_linear_min] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_mod_linear_min] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int Q = TEST_SCALE == 1 ? 2000 : 200000;
    ll chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) {
        const ll m = rnd(rng, 500000000000000000LL, 1000000000000000000LL);
        const auto r = mod_linear_min(rnd(rng, 0, m - 1), rnd(rng, 0, m - 1), m, rnd(rng, 1, 1000000000000000000LL));
        chk += r.first % 1000 + r.second % 1000;
    }
    const ll t1 = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) {
        const ll m = rnd(rng, 500000000000000000LL, 1000000000000000000LL);
        const ll L = rnd(rng, 0, m - 2);
        chk += mod_linear_first(rnd(rng, 0, m - 1), rnd(rng, 0, m - 1), m, L, L + rnd(rng, 1, 1000)) % 1000;
    }
    const ll t2 = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) chk += mod_linear_max(rnd(rng, 0, 998244352), rnd(rng, 0, 998244352), 998244353, rnd(rng, 1, 200000)).first % 1000;
    const ll t3 = elapsed_ms(t0);
    std::cout << "[math_mod_linear_min] benchmark: m ≈ 10^18 で mod_linear_min を " << Q << " 回 " << t1 << " ms / mod_linear_first を " << Q << " 回 " << t2
              << " ms / m = 998244353 で mod_linear_max を " << Q << " 回 " << t3 << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace mlm_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace mlm_demo {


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
#define SHOW(expr, comment) mlm_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    mlm_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("mod の一次式の最小値（math_mod_linear_min） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  mod_linear_min(a, b, m, n) / mod_linear_max(a, b, m, n) / mod_linear_first(a, b, m, L, R)\n";

    api("【1】 mod_linear_min(a, b, m, n)", "pair<long long, long long>", "{min_{0≤i<n} (a i + b) mod m, それを取る最小の i}。n ≤ 0 は {-1, -1}。a・b は負でも m 以上でもよい", "O(log m)");
    SHOW(mod_linear_min(3, 2, 10, 4), "i = 0..3 の値は 2, 5, 8, 1 → 最小 1 は i = 3");
    SHOW(mod_linear_min(3, 2, 10, 100), "n が周期以上なら b mod gcd(a, m) = 0 まで下がる（i = 6 で 20 mod 10）");
    SHOW(mod_linear_min(123456789, 987654321, 1000000000000000000LL, 1000000000000000000LL), "m = 10^18・n = 10^18 でも一瞬");
    SHOW(mod_linear_min(-7, 5, 13, 20), "a が負でもよい");
    SHOW(mod_linear_min(1, 0, 5, 0), "n = 0 は {-1, -1}");

    api("【2】 mod_linear_max(a, b, m, n)", "pair<long long, long long>", "{max_{0≤i<n} (a i + b) mod m, それを取る最小の i}", "O(log m)");
    SHOW(mod_linear_max(3, 2, 10, 4), "値 2, 5, 8, 1 → 最大 8 は i = 2");
    SHOW(mod_linear_max(5, 0, 10, 1000000000000000000LL), "gcd = 5 なので最大は 5（i = 1）");

    api("【3】 mod_linear_first(a, b, m, L, R)", "long long", "L ≤ (a x + b) mod m < R となる最小の x ≥ 0。無ければ -1", "O(log m)");
    SHOW(mod_linear_first(3, 2, 10, 0, 2), "x = 0..: 2, 5, 8, 1 → x = 3 で初めて [0, 2) に入る");
    SHOW(mod_linear_first(4, 0, 10, 1, 2), "4 x mod 10 は偶数だけなので 1 には届かない → -1");
    SHOW(mod_linear_first(7, 0, 1000000007LL, 1, 2), "7 x ≡ 1 (mod 10^9+7) の最小の解（7 の逆元）");
    SHOW(mod_linear_first(0, 3, 10, 3, 4), "a = 0 でも b mod m が区間内なら 0");
}

}  // namespace mlm_demo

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
    mlm_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    mlm_test::benchmark();    // 速度計測
    mlm_demo::demo();         // 使い方デモ
    return 0;
}
