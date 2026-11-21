// =============================================================================
//  Nim の変種（Wythoff のゲーム・階段 Nim・Moore の Nim_k・Fibonacci Nim・Lasker の Nim・取れる数が集合 S の石取り）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  「動けなくなった方が負け」の 2 人ゲーム（最後に取った方が勝ち）。普通の Nim 以外の石取りの勝敗・勝つ手・Grundy 数を式で出す
//    例: 2 つの山から「片方から好きなだけ」か「両方から同じ数」を取る（Wythoff）、階段の石を 1 段下へ落とす（階段 Nim）、
//        1 手で k 山まで取れる（Moore）、先手が全部は取れず次は直前の 2 倍まで（Fibonacci Nim）、取る or 2 つに分ける（Lasker）
//
//  機能一覧                                                                          計算量
//    wythoff_is_losing(a, b)              Wythoff の (a, b) が負け局面（手番の人が負ける）か。a, b ≤ 4×10^18   O(1)
//    wythoff_pair(k)                      k 番目の負け局面 (⌊kφ⌋, ⌊kφ²⌋)（φ = 黄金比。k ≤ 3×10^18）            O(1)
//    wythoff_partner(x)                   x を含む負け局面のもう一方の値（x ≤ 4×10^18。無ければ −1）         O(1)
//    wythoff_losing_positions(limit)      大きい方が limit 以下の負け局面 (a, b)（a ≤ b）を小さい順に全部      O(個数)
//    wythoff_move(a, b)                   勝ち局面から負け局面へ行く手 → 手の後の (a', b')（負け局面なら nullopt） O(1)
//    staircase_nim_first_wins(a)          階段 Nim（a[i] = 段 i の石。段 0 は地面。1 手 = 段 i ≥ 1 の石を好きなだけ段 i−1 へ）の先手必勝か  O(N)
//    staircase_nim_move(a)                勝つ手 {段 i, 動かす個数}（負け局面なら nullopt）                    O(N)
//    subtraction_grundy_table(S, N)       1 回に取れる数が集合 S のときの Grundy 数 g(0)〜g(N)                O(N |S|)
//    moore_nim_first_wins(piles, k)       Moore の Nim_k（1 手で 1〜k 個の山から好きなだけ取る）の先手必勝か   O(N log max)
//    fibonacci_nim_first_wins(n)          Fibonacci Nim（n 個。先手の 1 手目は 1〜n−1 個、以降は直前に取った数の 2 倍まで）の先手必勝か  O(log n)
//    fibonacci_nim_move(n, m)             残り n 個・今回は m 個まで取れるときの勝つ取り数（負けなら 0）。先手の 1 手目は m = n − 1  O(log n)
//    lasker_nim_grundy(x)                 Lasker の Nim（1 手 = 山から好きなだけ取る、または山を 2 つの空でない山に分ける）の x 個の山の Grundy 数  O(1)
//    lasker_nim_first_wins(piles)         Lasker の Nim の先手必勝か（Grundy 数の XOR ≠ 0）                   O(N)
//
//  注意: Wythoff は (0, 0) が負け局面。wythoff_pair(0) = (0, 0)。a, b は 0 以上
//        階段 Nim の勝敗は奇数段の石の XOR だけで決まる（偶数段の石は相手に戻されるだけ）
//        Moore の Nim_k は k = 1 で普通の Nim。勝つ手は返さない（勝敗だけ）
//        Fibonacci Nim の n = 0 は先手負け。n = 1 も先手負け（取れる数が 0 個）。n は 4×10^18 以下
//        Grundy 数を使う 2 つ以上のゲームの和は XOR で合成する
//  速さの目安: wythoff_is_losing と wythoff_move（a, b ≤ 10^18）を 2×10^5 回ずつ 約 0.03 秒。
//              Grundy 表（N = 2×10^5・|S| = 10）と山 2×10^5 個の Lasker・Moore・階段 Nim の判定と Fibonacci Nim 10^5 回で約 0.03〜0.07 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    nimv_test::random_test()  … 局面の全探索（メモ化）との突き合わせ
//    nimv_test::benchmark()    … 速度計測
//    nimv_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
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
namespace nimv_internal {
using u128 = unsigned __int128;
inline long long isqrt_u128(u128 n) {  // ⌊√n⌋（n < 2^126 くらいまで）
    long long r = (long long)std::sqrt((long double)n);
    while ((u128)r * (u128)r > n) --r;
    while ((u128)(r + 1) * (u128)(r + 1) <= n) ++r;
    return r;
}
inline long long wythoff_a(long long k) {  // ⌊kφ⌋ = ⌊(k + √(5k²)) / 2⌋（整数だけで計算）
    const unsigned long long s = (unsigned long long)k + (unsigned long long)isqrt_u128((u128)5 * (u128)k * (u128)k);
    return (long long)(s / 2);
}
inline long long fib_smallest_term(long long n) {  // n ≥ 1 の Zeckendorf 表示の最小の項
    long long f[96];
    int c = 2;
    f[0] = 1, f[1] = 2;
    while (true) {
        const long long nx = f[c - 1] + f[c - 2];
        if (nx > n) break;
        f[c++] = nx;
    }
    long long last = 0;
    for (int i = c - 1; i >= 0; --i)
        if (f[i] <= n) n -= f[i], last = f[i];
    return last;
}
}  // namespace nimv_internal

// ---- Wythoff のゲーム ----
inline bool wythoff_is_losing(long long a, long long b) {  // (a, b) が負け局面か（a, b ≥ 0、4×10^18 以下）
    if (a > b) std::swap(a, b);
    return a == nimv_internal::wythoff_a(b - a);
}
inline std::pair<long long, long long> wythoff_pair(long long k) {  // k 番目（0 始まり）の負け局面 (a_k, b_k = a_k + k)。k ≤ 3×10^18
    const long long a = nimv_internal::wythoff_a(k);
    return {a, a + k};
}
inline long long wythoff_partner(long long x) {  // x を含む負け局面のもう一方の値。x ≤ 4×10^18
    const long double phi = 1.6180339887498948482L;
    for (int t = 0; t < 2; ++t) {
        const long long c = (long long)((long double)x / (t == 0 ? phi : phi * phi));
        for (long long k = std::max(0LL, c - 3); k <= c + 3; ++k) {
            const long long a = nimv_internal::wythoff_a(k);
            if (t == 0 && a == x) return a + k;
            if (t == 1 && a + k == x) return a;
        }
    }
    return -1;
}
inline std::vector<std::pair<long long, long long>> wythoff_losing_positions(long long limit) {  // b ≤ limit の負け局面 (a, b)（a ≤ b）を小さい順に
    std::vector<std::pair<long long, long long>> res;
    for (long long k = 0;; ++k) {
        const auto p = wythoff_pair(k);
        if (p.second > limit) break;
        res.push_back(p);
    }
    return res;
}
inline std::optional<std::pair<long long, long long>> wythoff_move(long long a, long long b) {  // 負け局面へ行く手の後の (a', b')。負け局面なら nullopt
    if (wythoff_is_losing(a, b)) return std::nullopt;
    {  // 両方から同じ数 t を取る
        const long long m = std::min(a, b), ak = nimv_internal::wythoff_a(a > b ? a - b : b - a);
        if (ak < m) return std::make_pair(a - (m - ak), b - (m - ak));
    }
    const long long q = wythoff_partner(b);  // a の山を減らして (q, b) にする
    if (q >= 0 && q < a) return std::make_pair(q, b);
    const long long p = wythoff_partner(a);  // b の山を減らして (a, p) にする
    if (p >= 0 && p < b) return std::make_pair(a, p);
    return std::nullopt;  // 理論上ここには来ない
}

// ---- 階段 Nim（a[i] = 段 i の石の数。段 0 は地面。手 = 段 i ≥ 1 の石を好きなだけ段 i−1 へ落とす）----
inline long long staircase_nim_xor(const std::vector<long long>& a) {  // 奇数段の XOR
    long long x = 0;
    for (size_t i = 1; i < a.size(); i += 2) x ^= a[i];
    return x;
}
inline bool staircase_nim_first_wins(const std::vector<long long>& a) { return staircase_nim_xor(a) != 0; }
inline std::optional<std::pair<int, long long>> staircase_nim_move(const std::vector<long long>& a) {  // {段 i, 動かす個数}。負け局面なら nullopt
    const long long x = staircase_nim_xor(a);
    if (x == 0) return std::nullopt;
    for (size_t i = 1; i < a.size(); i += 2)
        if ((a[i] ^ x) < a[i]) return std::make_pair((int)i, a[i] - (a[i] ^ x));
    return std::nullopt;
}

// ---- 取れる数が集合 S の石取りの Grundy 数 g(0)〜g(N) ----
inline std::vector<int> subtraction_grundy_table(const std::vector<int>& S, int N) {
    std::vector<int> s;
    for (int v : S)
        if (v >= 1) s.push_back(v);
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    std::vector<int> g(N + 1, 0), seen(s.size() + 2, -1);
    for (int i = 0; i <= N; ++i) {
        for (int v : s) {
            if (v > i) break;
            if (g[i - v] < (int)seen.size()) seen[g[i - v]] = i;
        }
        int m = 0;
        while (seen[m] == i) ++m;
        g[i] = m;
    }
    return g;
}

// ---- Moore の Nim_k（1 手で 1〜k 個の山から好きなだけ取る）：どの桁も「その桁が 1 の山の数」が (k+1) の倍数なら負け ----
inline bool moore_nim_first_wins(const std::vector<long long>& piles, int k) {
    for (int b = 0; b < 63; ++b) {
        long long c = 0;
        for (long long p : piles) c += (p >> b) & 1;
        if (c % (k + 1) != 0) return true;
    }
    return false;
}

// ---- Fibonacci Nim ----
inline long long fibonacci_nim_move(long long n, long long m) {  // 残り n 個・今回は m 個まで。勝つ取り数（負けなら 0）。n ≤ 4×10^18
    if (n <= 0 || m <= 0) return 0;
    const long long z = nimv_internal::fib_smallest_term(n);  // 勝ち ⇔ Zeckendorf 表示の最小の項 ≤ m
    return z <= m ? z : 0;
}
inline bool fibonacci_nim_first_wins(long long n) { return fibonacci_nim_move(n, n - 1) != 0; }

// ---- Lasker の Nim（取る・または山を 2 つに分ける）----
inline long long lasker_nim_grundy(long long x) {
    if (x == 0) return 0;
    const int r = (int)(x % 4);
    return r == 3 ? x + 1 : (r == 0 ? x - 1 : x);
}
inline bool lasker_nim_first_wins(const std::vector<long long>& piles) {
    long long x = 0;
    for (long long p : piles) x ^= lasker_nim_grundy(p);
    return x != 0;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace nimv_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define NV_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[game_nim_variants] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";   \
            std::exit(1);                                                                                   \
        }                                                                                                   \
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
using u128 = unsigned __int128;

static bool legal_wythoff(ll a, ll b, ll a2, ll b2) {
    const ll da = a - a2, db = b - b2;
    if (a2 < 0 || b2 < 0 || da < 0 || db < 0) return false;
    return (da > 0 && db == 0) || (da == 0 && db > 0) || (da == db && da > 0);
}

static std::map<std::vector<int>, bool> stair_memo;
static bool stair_win(const std::vector<int>& s) {  // 愚直：全部の手を試す
    auto it = stair_memo.find(s);
    if (it != stair_memo.end()) return it->second;
    bool w = false;
    for (size_t i = 1; i < s.size() && !w; ++i)
        for (int t = 1; t <= s[i] && !w; ++t) {
            std::vector<int> n = s;
            n[i] -= t, n[i - 1] += t;
            if (!stair_win(n)) w = true;
        }
    return stair_memo[s] = w;
}

static std::map<std::vector<int>, bool> moore_memo;
static bool moore_win(std::vector<int> s, int k) {  // 愚直：k 山まで減らす全部の手
    std::sort(s.begin(), s.end());
    s.push_back(-k);  // k ごとに別のメモにするための印
    auto it = moore_memo.find(s);
    if (it != moore_memo.end()) return it->second;
    const std::vector<int> key = s;
    s.pop_back();
    bool w = false;
    const int n = (int)s.size();
    // 山 i 以降を決める。cnt = これまでに減らした山の数
    std::vector<int> cur = s;
    struct Rec {
        std::vector<int>& cur;
        const std::vector<int>& orig;
        int n, k;
        bool& w;
        void go(int i, int cnt) {
            if (w) return;
            if (i == n) {
                if (cnt > 0 && !moore_win(cur, k)) w = true;
                return;
            }
            go(i + 1, cnt);
            if (cnt < k)
                for (int t = 1; t <= orig[i]; ++t) {
                    cur[i] = orig[i] - t;
                    go(i + 1, cnt + 1);
                }
            cur[i] = orig[i];
        }
    } rec{cur, s, n, k, w};
    rec.go(0, 0);
    return moore_memo[key] = w;
}

static std::map<std::pair<int, int>, bool> fib_memo;
static bool fib_win(int n, int m) {  // 愚直：残り n・今回 m 個まで
    if (n == 0) return false;
    const auto key = std::make_pair(n, m);
    auto it = fib_memo.find(key);
    if (it != fib_memo.end()) return it->second;
    bool w = false;
    for (int t = 1; t <= std::min(n, m) && !w; ++t)
        if (!fib_win(n - t, 2 * t)) w = true;
    return fib_memo[key] = w;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // ---- Wythoff：全局面の勝敗表（小さい局面）との突き合わせ ----
    {
        const int M = 80 + 40 * (TEST_SCALE > 1);
        std::vector<std::vector<char>> win(M, std::vector<char>(M, 0));
        for (int a = 0; a < M; ++a)
            for (int b = 0; b < M; ++b) {
                bool w = false;
                for (int t = 1; t <= a && !w; ++t) w = !win[a - t][b];
                for (int t = 1; t <= b && !w; ++t) w = !win[a][b - t];
                for (int t = 1; t <= std::min(a, b) && !w; ++t) w = !win[a - t][b - t];
                win[a][b] = w;
            }
        std::vector<std::pair<ll, ll>> brute;
        std::vector<ll> partner(M, -1);
        for (int a = 0; a < M; ++a)
            for (int b = a; b < M; ++b)
                if (!win[a][b]) brute.push_back({a, b}), partner[a] = b, partner[b] = a;
        for (int a = 0; a < M; ++a)
            for (int b = 0; b < M; ++b) {
                NV_CHECK(wythoff_is_losing(a, b) == !win[a][b]);
                const auto mv = wythoff_move(a, b);
                if (!win[a][b]) {
                    NV_CHECK(!mv);
                } else {
                    NV_CHECK(mv.has_value());
                    NV_CHECK(legal_wythoff(a, b, mv->first, mv->second));
                    NV_CHECK(!win[mv->first][mv->second]);
                }
                cases += 2;
            }
        std::vector<std::pair<ll, ll>> brute_lim;
        for (auto& p : brute)
            if (p.second < M) brute_lim.push_back(p);
        NV_CHECK(wythoff_losing_positions(M - 1) == brute_lim);
        for (int x = 0; x < M; ++x)
            if (partner[x] >= 0) NV_CHECK(wythoff_partner(x) == partner[x]);
        for (size_t i = 0; i < brute.size(); ++i) NV_CHECK(wythoff_pair((ll)i) == brute[i]);
        cases += 3;
    }
    // ---- Wythoff：大きい値（a_k が定義 ⌊kφ⌋ を満たすかを整数の不等式で確かめる）----
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {
        const ll k = it < 50 ? 1000000000000000000LL / (it + 1) : (it < 100 ? 3000000000000000000LL - it : rnd(rng, 1, it % 2 ? 1000000000000000000LL : 1000000LL));
        const auto [a, b] = wythoff_pair(k);
        NV_CHECK(b - a == k);
        // (2a − k)^2 < 5k^2 < (2a + 2 − k)^2
        const u128 t2 = (u128)a * 2 - (u128)k, lo = t2 * t2, hi = (t2 + 2) * (t2 + 2), m = (u128)5 * (u128)k * (u128)k;
        NV_CHECK(lo < m && m < hi);
        NV_CHECK(wythoff_is_losing(a, b) && wythoff_is_losing(b, a));
        NV_CHECK(!wythoff_is_losing(a + 1, b) && !wythoff_is_losing(a, b + 1) && !wythoff_is_losing(a, b - 1 < 0 ? 0 : b - 1) );
        if (a <= 4000000000000000000LL) NV_CHECK(wythoff_partner(a) == b);
        if (b <= 4000000000000000000LL) NV_CHECK(wythoff_partner(b) == a);
        const ll x = rnd(rng, 0, 4000000000000000000LL), y = rnd(rng, 0, it % 3 ? 4000000000000000000LL : x + 5 > 4000000000000000000LL ? x : x + 5);
        const auto mv = wythoff_move(x, y);
        if (wythoff_is_losing(x, y)) {
            NV_CHECK(!mv);
        } else {
            NV_CHECK(mv.has_value());
            NV_CHECK(legal_wythoff(x, y, mv->first, mv->second));
            NV_CHECK(wythoff_is_losing(mv->first, mv->second));
        }
        // 負け局面の近くから動かした局面は必ず勝ち局面で、手が返る
        const ll d = rnd(rng, 1, 5);
        if (b <= 4000000000000000000LL && a + d <= 4000000000000000000LL) {
            const auto mv2 = wythoff_move(a + d, b);
            NV_CHECK(mv2.has_value() && legal_wythoff(a + d, b, mv2->first, mv2->second) && wythoff_is_losing(mv2->first, mv2->second));
        }
        cases += 6;
    }
    // ---- 階段 Nim ----
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 5), mx = (int)rnd(rng, 0, 3);
        std::vector<int> s(n);
        std::vector<ll> a(n);
        for (int i = 0; i < n; ++i) s[i] = (int)rnd(rng, 0, mx), a[i] = s[i];
        const bool w = stair_win(s);
        NV_CHECK(staircase_nim_first_wins(a) == w);
        const auto mv = staircase_nim_move(a);
        NV_CHECK(mv.has_value() == w);
        if (mv) {
            const auto [i, t] = *mv;
            NV_CHECK(i >= 1 && i < n && t >= 1 && t <= s[i]);
            s[i] -= (int)t, s[i - 1] += (int)t;
            NV_CHECK(!stair_win(s));
        }
        cases += 3;
    }
    NV_CHECK(!staircase_nim_first_wins({}) && !staircase_nim_move({}));
    // ---- 取れる数が集合 S ----
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        std::vector<int> S;
        const int sz = (int)rnd(rng, 0, 5);
        for (int i = 0; i < sz; ++i) S.push_back((int)rnd(rng, 0, 9));
        const int N = (int)rnd(rng, 0, 80);
        const auto g = subtraction_grundy_table(S, N);
        NV_CHECK((int)g.size() == N + 1);
        std::vector<int> bg(N + 1, 0);
        for (int x = 0; x <= N; ++x) {
            std::vector<char> has(200, 0);
            for (int s : S)
                if (s >= 1 && s <= x) has[bg[x - s]] = 1;
            int m = 0;
            while (has[m]) ++m;
            bg[x] = m;
        }
        NV_CHECK(g == bg);
        ++cases;
    }
    // ---- Moore の Nim_k ----
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 4), k = (int)rnd(rng, 1, 5), mx = (int)rnd(rng, 0, 5);
        std::vector<int> s(n);
        std::vector<ll> a(n);
        for (int i = 0; i < n; ++i) s[i] = (int)rnd(rng, 0, mx), a[i] = s[i];
        NV_CHECK(moore_nim_first_wins(a, k) == moore_win(s, k));
        ++cases;
    }
    // ---- Fibonacci Nim ----
    {
        const int N = 70;
        for (int n = 0; n <= N; ++n) {
            for (int m = 0; m <= N + 5; ++m) {
                const ll t = fibonacci_nim_move(n, m);
                const bool w = m >= 1 && fib_win(n, m);
                NV_CHECK((t != 0) == w);
                if (t) {
                    NV_CHECK(t >= 1 && t <= std::min(n, m));
                    NV_CHECK(!fib_win(n - (int)t, 2 * (int)t));
                }
                ++cases;
            }
            NV_CHECK(fibonacci_nim_first_wins(n) == (n >= 1 && fib_win(n, n - 1)));
        }
        // 大きい n：Fibonacci 数なら負け、そうでなければ勝ち（手も確かめる）
        std::vector<ll> fib = {1, 2};
        while (fib.back() + fib[fib.size() - 2] <= 4000000000000000000LL) fib.push_back(fib.back() + fib[fib.size() - 2]);
        for (ll f : fib) {
            NV_CHECK(!fibonacci_nim_first_wins(f));
            if (f >= 2) NV_CHECK(fibonacci_nim_first_wins(f + 1) == (std::find(fib.begin(), fib.end(), f + 1) == fib.end()));
            cases += 2;
        }
        for (int it = 0; it < 2000 * TEST_SCALE; ++it) {
            const ll n = rnd(rng, 1, it % 2 ? 4000000000000000000LL : 100000LL);
            const bool isf = std::find(fib.begin(), fib.end(), n) != fib.end();
            NV_CHECK(fibonacci_nim_first_wins(n) == !isf);
            if (!isf) {
                const ll t = fibonacci_nim_move(n, n - 1);
                NV_CHECK(t >= 1 && t <= n - 1);
                NV_CHECK(!fibonacci_nim_first_wins(n - t) || fibonacci_nim_move(n - t, 2 * t) == 0);  // 残りは相手が負け
            }
            ++cases;
        }
    }
    // ---- Lasker の Nim ----
    {
        const int N = 300;
        std::vector<int> g(N + 1, 0);
        for (int x = 1; x <= N; ++x) {
            std::vector<char> has(2 * N + 5, 0);
            for (int y = 0; y < x; ++y) has[g[y]] = 1;
            for (int a = 1; a < x; ++a) has[g[a] ^ g[x - a]] = 1;
            int m = 0;
            while (has[m]) ++m;
            g[x] = m;
        }
        for (int x = 0; x <= N; ++x) {
            NV_CHECK(lasker_nim_grundy(x) == g[x]);
            ++cases;
        }
        for (int it = 0; it < 300 * TEST_SCALE; ++it) {
            const int n = (int)rnd(rng, 0, 5);
            std::vector<ll> p(n);
            int x = 0;
            for (auto& v : p) v = rnd(rng, 0, N), x ^= g[v];
            NV_CHECK(lasker_nim_first_wins(p) == (x != 0));
            ++cases;
        }
    }
    std::cout << "[game_nim_variants] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[game_nim_variants] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    ll chk = 0;
    {
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; ++i) {
            const ll a = rnd(rng, 0, 1000000000000000000LL), b = rnd(rng, 0, 1000000000000000000LL);
            chk += wythoff_is_losing(a, b);
            const auto mv = wythoff_move(a, b);
            if (mv) chk += mv->first & 1;
        }
        std::cout << "[game_nim_variants] benchmark: wythoff_is_losing と wythoff_move（a, b ≤ 10^18）を " << N << " 回ずつ " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
    {
        const int M = TEST_SCALE == 1 ? 20000 : 200000;
        const auto t0 = std::chrono::steady_clock::now();
        const auto g = subtraction_grundy_table({1, 3, 4, 7, 11, 20, 33, 50, 71, 100}, M);
        std::vector<ll> piles(N), st(N);
        for (auto& v : piles) v = rnd(rng, 0, 1000000000000000000LL);
        for (auto& v : st) v = rnd(rng, 0, 1000000000LL);
        chk += g[M] + lasker_nim_first_wins(piles) + moore_nim_first_wins(piles, 3) + staircase_nim_first_wins(st);
        for (int i = 0; i < 100000; ++i) chk += fibonacci_nim_first_wins(rnd(rng, 1, 4000000000000000000LL));
        std::cout << "[game_nim_variants] benchmark: Grundy 表（N = " << M << "・|S| = 10）と、山 " << N << " 個の Lasker・Moore・階段 Nim と Fibonacci Nim 10^5 回 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
}

}  // namespace nimv_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace nimv_demo {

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
#define SHOW(expr, comment) nimv_demo::show(#expr, (expr), comment)
#define RUN(...)                 \
    nimv_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Nim の変種（game_nim_variants） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  wythoff_is_losing / wythoff_pair / wythoff_partner / wythoff_losing_positions / wythoff_move\n"
              << "  staircase_nim_first_wins / staircase_nim_move / subtraction_grundy_table / moore_nim_first_wins\n"
              << "  fibonacci_nim_first_wins / fibonacci_nim_move / lasker_nim_grundy / lasker_nim_first_wins\n";

    api("【1】 wythoff_is_losing(a, b) / wythoff_pair(k)", "bool / pair", "Wythoff（片方から好きなだけ、または両方から同じ数）で (a, b) が負け局面か / k 番目の負け局面", "O(1)");
    SHOW(wythoff_is_losing(3, 5), "(3, 5) は負け局面");
    SHOW(wythoff_is_losing(4, 7), "(4, 7) も負け局面");
    SHOW(wythoff_is_losing(4, 6), "勝ち局面");
    SHOW(wythoff_is_losing(1618033988749894848LL, 2618033988749894848LL), "10^18 番目の負け局面も整数だけで判定");
    SHOW(wythoff_pair(2), "2 番目の負け局面");
    SHOW(wythoff_pair(1000000000000000000LL), "10^18 番目");

    api("【2】 wythoff_partner(x) / wythoff_losing_positions(limit)", "long long / vector<pair>", "x と対になる負け局面の相手 / b ≤ limit の負け局面を全部", "O(1) / O(個数)");
    SHOW(wythoff_partner(8), "(8, 13) の相手は 13");
    SHOW(wythoff_partner(0), "(0, 0)");
    SHOW(wythoff_losing_positions(30), "");

    api("【3】 wythoff_move(a, b)", "optional<pair>", "勝ち局面から負け局面へ行く手の後の (a', b')。負け局面なら nullopt", "O(1)");
    SHOW(wythoff_move(4, 6), "両方から 1 個ずつ取って (3, 5)");
    SHOW(wythoff_move(10, 2), "10 の山を 1 まで減らして負け局面 (1, 2) へ");
    SHOW(wythoff_move(3, 5), "負け局面なので手なし");

    api("【4】 staircase_nim_first_wins(a) / staircase_nim_move(a)", "bool / optional<pair<int, ll>>", "階段 Nim（a[i] = 段 i の石。段 0 は地面）の先手必勝か / 勝つ手 {段, 個数}", "O(N)");
    RUN(std::vector<long long> a = {0, 3, 5, 2, 6});
    SHOW(staircase_nim_first_wins(a), "奇数段は 3 と 2 → 3 xor 2 = 1 ≠ 0");
    SHOW(staircase_nim_move(a), "段 1 から 1 個、地面へ落とす（3 → 2 で XOR が 0）");
    RUN(std::vector<long long> a2 = {0, 4, 9, 4});
    SHOW(staircase_nim_first_wins(a2), "奇数段は 4 と 4 → 負け");

    api("【5】 subtraction_grundy_table(S, N)", "vector<int>", "1 回に S の個数だけ取れる石取りの Grundy 数 g(0)〜g(N)", "O(N |S|)");
    RUN(std::vector<int> S1 = {1, 3, 4}, S2 = {2, 5});
    SHOW(subtraction_grundy_table(S1, 12), "S = {1, 3, 4}（周期 7）");
    SHOW(subtraction_grundy_table(S2, 12), "S = {2, 5}");

    api("【6】 moore_nim_first_wins(piles, k)", "bool", "Moore の Nim_k（1 手で 1〜k 個の山から好きなだけ）の先手必勝か", "O(N log max)");
    RUN(std::vector<long long> m1 = {1, 2, 3}, m2 = {1, 1, 1});
    SHOW(moore_nim_first_wins(m1, 1), "k = 1 は普通の Nim。1 xor 2 xor 3 = 0 で負け");
    SHOW(moore_nim_first_wins(m1, 2), "k = 2：桁ごとの 1 の数が (2, 2) → 3 の倍数でなく勝ち");
    SHOW(moore_nim_first_wins(m2, 2), "桁 0 に 1 が 3 個 → 負け");

    api("【7】 fibonacci_nim_first_wins(n) / fibonacci_nim_move(n, m)", "bool / long long", "Fibonacci Nim の先手必勝か / 残り n 個・今回 m 個までのとき勝つ取り数（負けなら 0）", "O(log n)");
    SHOW(fibonacci_nim_first_wins(13), "13 は Fibonacci 数 → 先手負け");
    SHOW(fibonacci_nim_first_wins(20), "20 = 13 + 5 + 2");
    SHOW(fibonacci_nim_move(20, 19), "先手の 1 手目は m = n − 1。最小の項 2 個を取る");
    SHOW(fibonacci_nim_move(18, 4), "18 = 13 + 5 → 最小の項 5 は 4 を超える → 負け（0）");

    api("【8】 lasker_nim_grundy(x) / lasker_nim_first_wins(piles)", "long long / bool", "Lasker の Nim（取る、または山を 2 つに分ける）の Grundy 数 / 先手必勝か", "O(1) / O(N)");
    SHOW(lasker_nim_grundy(3), "g(3) = 4");
    SHOW(lasker_nim_grundy(4), "g(4) = 3");
    SHOW(lasker_nim_grundy(1000000000000000000LL), "10^18 は 4 の倍数なので 10^18 − 1");
    RUN(std::vector<long long> l = {3, 4, 7});
    SHOW(lasker_nim_first_wins(l), "4 xor 3 xor 8 ≠ 0");
}

}  // namespace nimv_demo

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
    nimv_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    nimv_test::benchmark();    // 速度計測
    nimv_demo::demo();         // 使い方デモ
    return 0;
}
