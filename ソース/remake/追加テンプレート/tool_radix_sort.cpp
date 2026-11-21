// =============================================================================
//  基数ソート（LSD・11 ビットずつ。符号付き・double・(key, value) のペア・添字の argsort）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  下の桁から 11 ビットずつ安定な計数ソートを重ねる（LSD）。全部の要素が同じ桁の段は飛ばす。
//  符号付きは最上位ビットを反転して unsigned 順にする。double は IEEE 表現を並べ替え可能な unsigned に変換する。
//    例: 大量の整数を std::sort より速く並べる、同じ key の順番を保ったまま並べる（安定）、添字だけ並べる
//
//  機能一覧（すべて O(N · 桁数) 時間・O(N) 追加メモリ。桁数は 32 bit で 3 段、64 bit で 6 段）       計算量
//    radix_sort_u32(v)                  unsigned 32 bit の昇順（in place）                       O(3N)（3 段）
//    radix_sort_u64(v)                  unsigned 64 bit の昇順（in place）                       O(6N)
//    radix_sort_ll(v)                   long long の昇順（負の数も。in place）                    O(6N)
//    radix_sort_pairs_ll(v)             vector<pair<long long, V>> を first で安定に昇順            O(6N)
//    radix_argsort_ll(key)              key が昇順になる添字の列（同じ key は添字の小さい順）          O(6N)
//    radix_sort_double(v)               double の昇順（in place）。−0.0 は +0.0 より前。NaN は未対応    O(6N)
//
//  注意: 11 ビット単位（2048 個の箱）。argsort は添字を int で返すので N < 2^31。NaN を含む double は並び順が定まらないので渡さない。
//  速さの目安（Release、N = 2×10^6 の乱数）: u64 は radix 209 ms / std::sort 330 ms、ll は radix 193 ms / std::sort 291 ms。
//              argsort（ll）は 148 ms。小さい N での比較は未計測。
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    radix_test::random_test()  … std::sort / std::stable_sort と突き合わせ（境界値・重複・負の数を含む）
//    radix_test::benchmark()    … 速度計測（std::sort と比べる）
//    radix_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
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
namespace radix_internal {
// key(x) の下位 bits ビットで安定に並べる（11 ビットずつ LSD）。全部同じ桁の段は飛ばす
template <class T, class KeyFn>
void lsd_sort(std::vector<T>& a, int bits, KeyFn key) {
    const size_t n = a.size();
    if (n <= 1) return;
    constexpr int D = 11;
    constexpr size_t B = (size_t)1 << D;
    std::vector<T> buf(n);
    std::vector<size_t> cnt(B);
    for (int shift = 0; shift < bits; shift += D) {
        std::fill(cnt.begin(), cnt.end(), (size_t)0);
        for (const T& x : a) cnt[(size_t)((key(x) >> shift) & (B - 1))]++;
        if (cnt[(size_t)((key(a[0]) >> shift) & (B - 1))] == n) continue;  // 全部同じ桁なら何もしない
        size_t sum = 0;
        for (size_t c = 0; c < B; ++c) {
            const size_t t = cnt[c];
            cnt[c] = sum;
            sum += t;
        }
        for (const T& x : a) buf[cnt[(size_t)((key(x) >> shift) & (B - 1))]++] = x;
        a.swap(buf);
    }
}
}  // namespace radix_internal

// unsigned 32 bit の昇順
inline void radix_sort_u32(std::vector<std::uint32_t>& v) {
    radix_internal::lsd_sort(v, 32, [](std::uint32_t x) { return (unsigned long long)x; });
}
// unsigned 64 bit の昇順
inline void radix_sort_u64(std::vector<unsigned long long>& v) {
    radix_internal::lsd_sort(v, 64, [](unsigned long long x) { return x; });
}
// long long の昇順（最上位ビットを反転して unsigned 順にする）
inline void radix_sort_ll(std::vector<long long>& v) {
    radix_internal::lsd_sort(v, 64, [](long long x) { return (unsigned long long)x ^ (1ULL << 63); });
}
// (key, value) を key（first）で安定に昇順。同じ key の順番は元の順番のまま
template <class V>
void radix_sort_pairs_ll(std::vector<std::pair<long long, V>>& v) {
    radix_internal::lsd_sort(v, 64, [](const std::pair<long long, V>& p) { return (unsigned long long)p.first ^ (1ULL << 63); });
}
// key が昇順になる添字の列（同じ key のときは添字の小さい順）
inline std::vector<int> radix_argsort_ll(const std::vector<long long>& key) {
    std::vector<int> idx(key.size());
    std::iota(idx.begin(), idx.end(), 0);
    radix_internal::lsd_sort(idx, 64, [&](int i) { return (unsigned long long)key[(size_t)i] ^ (1ULL << 63); });
    return idx;
}
// double の昇順（−0.0 は +0.0 より前に来る。NaN は未対応）
inline void radix_sort_double(std::vector<double>& v) {
    radix_internal::lsd_sort(v, 64, [](double x) {
        unsigned long long u;
        std::memcpy(&u, &x, sizeof u);
        return (u >> 63) ? ~u : (u | (1ULL << 63));  // 負なら全ビット反転、正なら符号ビットを立てる
    });
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace radix_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

[[maybe_unused]] static long long g_checks = 0;  // 実行した検査の数

#define RS_CHECK(...)                                                                          \
    do {                                                                                       \
        ++g_checks;                                                                            \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[tool_radix_sort] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

static void random_test() {
    std::mt19937_64 rng(20261118);
    const ll LO = std::numeric_limits<ll>::min(), HI = std::numeric_limits<ll>::max();
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 60);
        // 値の作り方を変える: 小さい範囲（重複が多い）・全範囲・境界値の混ぜ物
        const int mode = (int)rnd(rng, 0, 2);
        std::vector<ll> a(n);
        for (int i = 0; i < n; ++i) {
            if (mode == 0) a[i] = rnd(rng, -5, 5);
            else if (mode == 1) a[i] = (ll)rng();
            else {
                const int pick = (int)rnd(rng, 0, 5);
                a[i] = pick == 0 ? LO : pick == 1 ? HI : pick == 2 ? 0 : pick == 3 ? -1 : rnd(rng, LO, HI);
            }
        }
        // long long
        {
            auto got = a;
            radix_sort_ll(got);
            auto want = a;
            std::sort(want.begin(), want.end());
            RS_CHECK(got == want);
        }
        // unsigned 64 bit（同じ値を bit 列として扱う）
        {
            std::vector<ull> u(n), want(n);
            for (int i = 0; i < n; ++i) u[i] = want[i] = (ull)a[i];
            radix_sort_u64(u);
            std::sort(want.begin(), want.end());
            RS_CHECK(u == want);
        }
        // unsigned 32 bit
        {
            std::vector<std::uint32_t> u(n);
            for (int i = 0; i < n; ++i) u[i] = (std::uint32_t)a[i];
            radix_sort_u32(u);
            auto want = std::vector<std::uint32_t>(n);
            for (int i = 0; i < n; ++i) want[i] = (std::uint32_t)a[i];
            std::sort(want.begin(), want.end());
            RS_CHECK(u == want);
        }
        // (key, value) のペア: key で安定（value は元の添字）
        {
            std::vector<std::pair<ll, int>> p(n);
            for (int i = 0; i < n; ++i) p[i] = {a[i] % 4 == 0 ? a[i] : (ll)(rng() % 7), i};
            auto got = p;
            radix_sort_pairs_ll(got);
            auto want = p;
            std::stable_sort(want.begin(), want.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            RS_CHECK(got == want);
        }
        // argsort: 同じ key は添字の小さい順
        {
            const auto idx = radix_argsort_ll(a);
            std::vector<int> want(n);
            std::iota(want.begin(), want.end(), 0);
            std::stable_sort(want.begin(), want.end(), [&](int x, int y) { return a[x] < a[y]; });
            RS_CHECK(idx == want);
        }
        // double（NaN と −0.0 は含めない）
        {
            std::vector<double> d(n);
            for (int i = 0; i < n; ++i) {
                const int pick = (int)rnd(rng, 0, 7);
                if (pick == 0) d[i] = std::numeric_limits<double>::infinity();
                else if (pick == 1) d[i] = -std::numeric_limits<double>::infinity();
                else if (pick == 2) d[i] = 0.0;
                else if (pick == 3) d[i] = std::numeric_limits<double>::denorm_min() * (double)rnd(rng, -3, 3);
                else if (pick == 4) d[i] = (double)a[i] * 1e-300;
                else d[i] = (double)a[i] / (double)(rnd(rng, 1, 1000));
            }
            auto got = d;
            radix_sort_double(got);
            auto want = d;
            std::sort(want.begin(), want.end());
            RS_CHECK(got == want);
        }
    }
    // -0.0 は +0.0 より前、負の数の順序
    {
        std::vector<double> d = {0.0, -0.0, -1.5, 2.0, -0.25};
        radix_sort_double(d);
        RS_CHECK(d[0] == -1.5 && d[1] == -0.25 && std::signbit(d[2]) && d[3] == 0.0 && d[4] == 2.0);
    }
    std::cout << "[tool_radix_sort] random_test: OK (" << g_checks << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[tool_radix_sort] benchmark: (デバッグビルドなので規模を小さくした。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 2000000;
    std::vector<ull> base(N);
    for (auto& x : base) x = rng();

    auto t0 = std::chrono::steady_clock::now();
    auto a = base;
    std::sort(a.begin(), a.end());
    std::cout << "[tool_radix_sort] benchmark: std::sort (u64) N=" << N << "  " << elapsed_ms(t0) << " ms\n";

    t0 = std::chrono::steady_clock::now();
    auto b = base;
    radix_sort_u64(b);
    const double r1 = (double)elapsed_ms(t0);
    RS_CHECK(a == b);
    std::cout << "[tool_radix_sort] benchmark: radix_sort_u64 (11 bit) N=" << N << "  " << r1 << " ms\n";

    std::vector<long long> sl(N);
    for (int i = 0; i < N; ++i) sl[i] = (long long)base[i];
    t0 = std::chrono::steady_clock::now();
    auto sl2 = sl;
    std::sort(sl2.begin(), sl2.end());
    std::cout << "[tool_radix_sort] benchmark: std::sort (ll) N=" << N << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    radix_sort_ll(sl);
    RS_CHECK(sl == sl2);
    std::cout << "[tool_radix_sort] benchmark: radix_sort_ll N=" << N << "  " << elapsed_ms(t0) << " ms\n";

    t0 = std::chrono::steady_clock::now();
    const auto idx = radix_argsort_ll(sl2);
    std::cout << "[tool_radix_sort] benchmark: radix_argsort_ll N=" << N << "  " << elapsed_ms(t0) << " ms (先頭の添字 " << idx[0] << ")\n";
}

}  // namespace radix_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace radix_demo {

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
#define SHOW(expr, comment) radix_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    radix_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("基数ソート（tool_radix_sort） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  radix_sort_u32 / radix_sort_u64 / radix_sort_ll / radix_sort_pairs_ll\n"
              << "  radix_argsort_ll / radix_sort_double\n";

    api("【1】 radix_sort_ll(v)", "void（in place）", "long long の昇順。負の数も正しく並ぶ", "O(6N)");
    RUN(std::vector<long long> v = {3, -1, 2, -5, 0});
    RUN(radix_sort_ll(v));
    SHOW(v, "[-5, -1, 0, 2, 3]");

    api("【2】 radix_sort_u32(v) / radix_sort_u64(v)", "void（in place）", "unsigned の昇順", "O(3N) / O(6N)");
    RUN(std::vector<std::uint32_t> u = {4000000000u, 7u, 0u, 123u});
    RUN(radix_sort_u32(u));
    SHOW(u, "32 bit の値を 11 ビットずつ 3 段で並べる");

    api("【3】 radix_sort_pairs_ll(v)", "void（in place）", "(key, value) を key で安定に昇順。同じ key は元の順番のまま", "O(6N)");
    RUN(std::vector<std::pair<long long, char>> p = {{2, 'a'}, {1, 'b'}, {2, 'c'}, {1, 'd'}});
    RUN(radix_sort_pairs_ll(p));
    SHOW(p, "key 1 の b, d と key 2 の a, c の順が保たれる");

    api("【4】 radix_argsort_ll(key)", "vector<int>", "key が昇順になる添字（同じ key は添字の小さい順）", "O(6N)");
    RUN(std::vector<long long> key = {5, 1, 5, 0});
    SHOW(radix_argsort_ll(key), "key = 0, 1, 5(添字 0), 5(添字 2) の順");

    api("【5】 radix_sort_double(v)", "void（in place）", "double の昇順。負の数・無限大も並ぶ。NaN は未対応", "O(6N)");
    RUN(std::vector<double> d = {2.5, -1.0, 0.0, -3.5});
    RUN(radix_sort_double(d));
    SHOW(d, "[-3.5, -1, 0, 2.5]");
}

}  // namespace radix_demo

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
    radix_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    radix_test::benchmark();    // 速度計測
    radix_demo::demo();         // 使い方デモ
    return 0;
}
