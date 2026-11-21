// =============================================================================
//  Josephus 問題（n 人の輪から k 人目ごとに除く。最後に残る人・除かれる順番）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  人は 0 始まり（0 .. n−1）。先頭の人から数えて k 人目を除き、除いた次の人から数え直す、を繰り返す。
//  除かれる人の番号も、最後に残る人の番号も 0 始まり（1 始まりで欲しいときは +1）
//    例: 「輪から k 人目ごとに抜いていく」問題、n が巨大で最後の 1 人だけ欲しい問題
//
//  機能一覧（n, k, m は long long。n ≥ 1, k ≥ 1）                                         計算量
//    josephus_last_linear(n, k)            最後に残る人（J(s) = (J(s−1) + k) mod s の漸化式）           O(n)
//    josephus_last_fast(n, k)              最後に残る人（n が巨大・k が小さいとき。k = 1, 2 は公式）     O(min(n, k log n))
//    josephus_removal_prefix(n, k, m)      最初の m 人が除かれる順番（m ≤ n）                        O(n + m log n)
//    josephus_removal_order(n, k)          除かれる順番の全部（= prefix(n, k, n)）                      O(n log n)
//    josephus_removed_at(n, k, m)          m 番目（0 始まり。m < n）に除かれる人                     O(n + m log n)
//
//  注意: 除かれる順番は Fenwick 木（BIT）で「残っている人の中で r 番目」を探す。n は 2×10^9 未満。
//        josephus_last_fast は k が n に比べて大きいと O(n) 相当（k ≥ n なら O(n)）。
//        k = 1 の答えは n − 1、k = 2 の答えは 2 (n − 2^⌊log2 n⌋)。
//  速さの目安: n = 2×10^6 の josephus_last_linear と josephus_last_fast（k = 7）は数 ms。
//              n = 10^18 の josephus_last_fast（k = 2, 3, 1000）は各 0 ms 台。
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    josephus_test::random_test()  … 1 人ずつ列から消していく愚直解と突き合わせ
//    josephus_test::benchmark()    … 速度計測
//    josephus_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
// 最後に残る人（0 始まり）。J(1) = 0, J(s) = (J(s−1) + k) mod s
inline long long josephus_last_linear(long long n, long long k) {
    long long x = 0;
    for (long long s = 2; s <= n; ++s) x = (x + k % s) % s;
    return x;
}

// 最後に残る人（0 始まり）。x_s + k ≤ s のあいだは折り返さないので x += k をまとめて進め、折り返すときだけ 1 歩計算する
inline long long josephus_last_fast(long long n, long long k) {
    if (k == 1) return n - 1;
    if (k == 2) {  // n = 2^m + L のとき答えは 2L
        const unsigned long long p = 1ULL << (63 - __builtin_clzll((unsigned long long)n));
        return 2 * (n - (long long)p);
    }
    long long x = 0, s = 1;  // サイズ s のときの答え x
    while (s < n) {
        const long long d = s - x;  // 次の 1 歩が折り返さない条件は k ≤ d
        if (d >= k) {
            long long t = (d - k) / (k - 1) + 1;  // 折り返さずに進める歩数
            if (t > n - s) t = n - s;
            x += t * k;
            s += t;
        } else {
            ++s;
            x = (x + k % s) % s;
        }
    }
    return x;
}

// 除かれる順番の最初の m 人（m ≤ n）。残っている人を Fenwick 木で持ち、r 番目（0 始まり）の人を探す
inline std::vector<long long> josephus_removal_prefix(long long n, long long k, long long m) {
    const int N = (int)n;
    std::vector<int> bit(N + 1, 0);
    for (int i = 1; i <= N; ++i) {  // O(n) で 1..n をすべて残った状態にする
        bit[i] += 1;
        const int j = i + (i & -i);
        if (j <= N) bit[j] += bit[i];
    }
    int top = 1;
    while (top * 2 <= N) top *= 2;
    std::vector<long long> out;
    out.reserve((size_t)m);
    long long cnt = n, cur = 0;  // cur: 次に数え始める残り人の順位（0 始まり）
    for (long long step = 0; step < m; ++step) {
        const long long r = (cur + (k - 1) % cnt) % cnt;  // 今回除く人の順位
        int pos = 0;
        long long rem = r + 1;
        for (int pw = top; pw > 0; pw >>= 1) {
            if (pos + pw <= N && bit[pos + pw] < rem) {
                pos += pw;
                rem -= bit[pos];
            }
        }
        const int p = pos + 1;  // 1 始まりの位置
        out.push_back(p - 1);
        for (int i = p; i <= N; i += i & -i) bit[i]--;
        --cnt;
        cur = cnt > 0 ? r % cnt : 0;  // 除いた次の人が新しい先頭
    }
    return out;
}

// 除かれる順番の全部
inline std::vector<long long> josephus_removal_order(long long n, long long k) {
    return josephus_removal_prefix(n, k, n);
}

// m 番目（0 始まり）に除かれる人
inline long long josephus_removed_at(long long n, long long k, long long m) {
    return josephus_removal_prefix(n, k, m + 1).back();
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace josephus_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

[[maybe_unused]] static long long g_checks = 0;  // 実行した検査の数

#define JO_CHECK(...)                                                                          \
    do {                                                                                       \
        ++g_checks;                                                                            \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[math_josephus] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

// 愚直解: 人の列を実際に erase しながら順番に除いていく
static std::vector<ll> brute_removal(ll n, ll k) {
    std::vector<ll> v(n), out;
    for (ll i = 0; i < n; ++i) v[i] = i;
    ll cur = 0;
    while (!v.empty()) {
        const ll sz = (ll)v.size();
        const ll r = (cur + k - 1) % sz;
        out.push_back(v[r]);
        v.erase(v.begin() + r);
        cur = v.empty() ? 0 : r % (ll)v.size();
    }
    return out;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    // 小さい n, k を全部
    for (ll n = 1; n <= 60; ++n) {
        for (ll k = 1; k <= 70; ++k) {
            const auto ord = brute_removal(n, k);
            JO_CHECK(josephus_last_linear(n, k) == ord.back());
            JO_CHECK(josephus_last_fast(n, k) == ord.back());
            JO_CHECK(josephus_removal_order(n, k) == ord);
            JO_CHECK(josephus_removal_prefix(n, k, n / 2) == std::vector<ll>(ord.begin(), ord.begin() + n / 2));
            for (ll m = 0; m < n; ++m) JO_CHECK(josephus_removed_at(n, k, m) == ord[m]);
        }
    }
    // やや大きい n, k（愚直解は O(n^2) なので n ≤ 400）
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const ll n = rnd(rng, 1, 400);
        const ll k = rnd(rng, 1, 1000);
        const auto ord = brute_removal(n, k);
        JO_CHECK(josephus_last_linear(n, k) == ord.back());
        JO_CHECK(josephus_last_fast(n, k) == ord.back());
        JO_CHECK(josephus_removal_order(n, k) == ord);
        const ll m = rnd(rng, 0, n - 1);
        JO_CHECK(josephus_removed_at(n, k, m) == ord[m]);
    }
    // 大きい n と大きい k: 線形版（O(n)）と突き合わせる
    for (int it = 0; it < 200 * TEST_SCALE; ++it) {
        const ll n = rnd(rng, 1, 20000);
        const ll k = (it % 3 == 0) ? rnd(rng, 1, 30) : rnd(rng, 1, 1000000000000000000LL);
        JO_CHECK(josephus_last_fast(n, k) == josephus_last_linear(n, k));
    }
    for (ll n = 1; n <= 3000; ++n) JO_CHECK(josephus_last_fast(n, 2) == josephus_last_linear(n, 2));
    std::cout << "[math_josephus] random_test: OK (" << g_checks << " cases)\n";
}

static void benchmark() {
    if (TEST_SCALE == 1) std::cout << "[math_josephus] benchmark: (デバッグビルドなので規模を小さくした。速度は Release ビルドで確認する)\n";
    const ll N = TEST_SCALE == 1 ? 20000 : 2000000;
    auto t0 = std::chrono::steady_clock::now();
    const ll last = josephus_last_linear(N, 7);
    std::cout << "[math_josephus] benchmark: josephus_last_linear(n=" << N << ", k=7) = " << last << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    JO_CHECK(josephus_last_fast(N, 7) == last);
    std::cout << "[math_josephus] benchmark: josephus_last_fast(n=" << N << ", k=7) 同じ答え  " << elapsed_ms(t0) << " ms\n";
    for (ll k : {2LL, 3LL, 1000LL}) {
        t0 = std::chrono::steady_clock::now();
        const ll v = josephus_last_fast(1000000000000000000LL, k);
        std::cout << "[math_josephus] benchmark: josephus_last_fast(n=10^18, k=" << k << ") = " << v << "  " << elapsed_ms(t0) << " ms\n";
    }
    const ll M = TEST_SCALE == 1 ? 2000 : 200000;
    t0 = std::chrono::steady_clock::now();
    const auto ord = josephus_removal_order(M, 7);
    JO_CHECK((ll)ord.size() == M);
    std::cout << "[math_josephus] benchmark: josephus_removal_order(n=" << M << ", k=7) " << elapsed_ms(t0) << " ms\n";
}

}  // namespace josephus_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace josephus_demo {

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
#define SHOW(expr, comment) josephus_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    josephus_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Josephus 問題（math_josephus） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  josephus_last_linear / josephus_last_fast / josephus_removal_prefix\n"
              << "  josephus_removal_order / josephus_removed_at\n";

    api("【1】 josephus_last_linear(n, k)", "long long（0 始まり）", "最後に残る人。J(s) = (J(s−1) + k) mod s", "O(n)");
    SHOW(josephus_last_linear(7, 3), "1 始まりで 4 番目なので 0 始まりは 3");
    SHOW(josephus_last_linear(1, 5), "1 人だけなら 0");

    api("【2】 josephus_last_fast(n, k)", "long long（0 始まり）", "最後に残る人。n が巨大でも速い。k = 1 は n − 1、k = 2 は公式", "O(min(n, k log n))");
    SHOW(josephus_last_fast(7, 3), "linear と同じ答え");
    SHOW(josephus_last_fast(7, 2), "n = 4 + 3 なので 2 · 3 = 6");
    SHOW(josephus_last_fast(1000000000000000000LL, 3), "n = 10^18 でも一瞬で求まる");

    api("【3】 josephus_removal_prefix(n, k, m)", "vector<long long>", "最初の m 人が除かれる順番（0 始まり）。Fenwick 木で r 番目を探す", "O(n + m log n)");
    SHOW(josephus_removal_prefix(7, 3, 3), "最初の 3 人");

    api("【4】 josephus_removal_order(n, k)", "vector<long long>", "除かれる順番の全部", "O(n log n)");
    RUN(auto ord = josephus_removal_order(7, 3));
    SHOW(ord, "1 始まりで 3, 6, 2, 7, 5, 1 の順（最後の 1 人が答え）");

    api("【5】 josephus_removed_at(n, k, m)", "long long（0 始まり）", "m 番目（0 始まり）に除かれる人", "O(n + m log n)");
    SHOW(josephus_removed_at(7, 3, 0), "最初に除かれる人");
    SHOW(josephus_removed_at(7, 3, 5), "最後に除かれる人（残った 1 人の手前）");
}

}  // namespace josephus_demo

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
    josephus_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    josephus_test::benchmark();    // 速度計測
    josephus_demo::demo();         // 使い方デモ
    return 0;
}
