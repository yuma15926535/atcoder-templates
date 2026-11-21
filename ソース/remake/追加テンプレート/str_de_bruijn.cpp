// =============================================================================
//  de Bruijn 列（全部の長さ n の列を 1 回ずつ含む列・Lyndon 語の列挙）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  k 種類の文字（0..k−1）の長さ n の列は k^n 通りある。その全部を、巡回（末尾の後ろに先頭がつながる）して
//  ちょうど 1 回ずつ部分列として含む列が de Bruijn 列 B(k, n)（長さ k^n）。
//  FKM 法（Lyndon 語の連結）で、辞書順最小のものを作る。
//    例: 「長さ n の文字列を全部試すパスワード・入力の並び」「全部の状態を 1 回ずつ通る列」「Lyndon 語の列挙」
//
//  機能一覧（文字は 0..k−1 の整数。文字列版は alphabet の各文字）                                  計算量
//    de_bruijn_sequence(k, n)                  B(k, n)（辞書順最小の巡回 de Bruijn 列。長さ k^n）    O(k^n)
//    de_bruijn_linear(k, n)                    巡回列の先頭 n−1 文字を後ろに足した列（長さ k^n + n − 1）  O(k^n)
//    de_bruijn_string(alphabet, n)             文字列版の巡回列（文字は alphabet の各文字）           O(k^n)
//    de_bruijn_linear_string(alphabet, n)      文字列版の非巡回列                                     O(k^n)
//    lyndon_words_for_each(k, n, f)            長さ 1..n の Lyndon 語を辞書順に f(const vector<int>&) で渡す  O(出力の長さの合計)（ならし）
//    lyndon_words(k, n)                        長さ 1..n の Lyndon 語の列（辞書順）                   O(出力の長さの合計)
//
//  注意: k ≥ 1、n ≥ 1 が必要（外れたら空の列を返す）。k^n が大きいと出力がメモリに入らない（k^n ≤ 10^7 程度）。
//        de_bruijn_sequence の戻り値は vector<int>（値は 0..k−1）。文字列版は alphabet.size() を k とする。
//        再帰の深さは n + 1（n は 60 程度まで）。
//  速さの目安: k = 2, n = 20（長さ 1048576）と k = 10, n = 6（長さ 10^6）の生成で 約 25 ms（benchmark で実測・Release）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    debruijn_test::random_test()  … 小さい k, n で全探索（辞書順最小の列）と比べ、乱数の k, n で全部の窓が 1 回ずつ出るかを確かめる
//    debruijn_test::benchmark()    … 速度計測
//    debruijn_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace debruijn_internal {
// FKM 法の再帰。a[1..n] を埋め、周期が p の Lyndon 語の連結を out に入れる
inline void fkm_rec(int t, int p, int k, int n, std::vector<int>& a, std::vector<int>& out) {
    if (t > n) {
        if (n % p == 0)
            for (int i = 1; i <= p; ++i) out.push_back(a[i]);
    } else {
        a[t] = a[t - p];
        fkm_rec(t + 1, p, k, n, a, out);
        for (int j = a[t - p] + 1; j < k; ++j) {
            a[t] = j;
            fkm_rec(t + 1, t, k, n, a, out);
        }
    }
}
}  // namespace debruijn_internal

// B(k, n): 辞書順最小の巡回 de Bruijn 列（長さ k^n、値は 0..k−1）
inline std::vector<int> de_bruijn_sequence(int k, int n) {
    if (k < 1 || n < 1) return {};
    std::size_t len = 1;
    for (int i = 0; i < n; ++i) len *= (std::size_t)k;
    std::vector<int> a(n + 1, 0), out;
    out.reserve(len);
    debruijn_internal::fkm_rec(1, 1, k, n, a, out);
    return out;
}

// 非巡回の版: 巡回列の後ろに先頭 n−1 文字を足す（長さ k^n + n − 1。全部の長さ n の列が部分列として現れる）
inline std::vector<int> de_bruijn_linear(int k, int n) {
    std::vector<int> s = de_bruijn_sequence(k, n);
    const std::size_t L = s.size();
    for (int i = 0; i + 1 < n && L > 0; ++i) s.push_back(s[i % L]);
    return s;
}

// 文字列版: alphabet の i 番目の文字を整数 i に対応させる
inline std::string de_bruijn_string(const std::string& alphabet, int n) {
    std::string res;
    for (int v : de_bruijn_sequence((int)alphabet.size(), n)) res.push_back(alphabet[v]);
    return res;
}
inline std::string de_bruijn_linear_string(const std::string& alphabet, int n) {
    std::string res;
    for (int v : de_bruijn_linear((int)alphabet.size(), n)) res.push_back(alphabet[v]);
    return res;
}

// 長さ 1..n の Lyndon 語（自分より真の回転がすべて大きい語）を辞書順に f で渡す（FKM 法）
template <class F>
inline void lyndon_words_for_each(int k, int n, F f) {
    if (k < 1 || n < 1) return;
    std::vector<int> w = {-1};
    while (!w.empty()) {
        w.back()++;
        const int m = (int)w.size();
        f(static_cast<const std::vector<int>&>(w));
        while ((int)w.size() < n) w.push_back(w[w.size() - m]);
        while (!w.empty() && w.back() == k - 1) w.pop_back();
    }
}
inline std::vector<std::vector<int>> lyndon_words(int k, int n) {
    std::vector<std::vector<int>> res;
    lyndon_words_for_each(k, n, [&](const std::vector<int>& w) { res.push_back(w); });
    return res;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace debruijn_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DB_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[str_de_bruijn] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

[[maybe_unused]] static long long ipow(long long b, int e) {
    long long r = 1;
    for (int i = 0; i < e; ++i) r *= b;
    return r;
}

// 巡回列 s（長さ k^n）が de Bruijn 列か: 巡回の長さ n の窓が全部異なる（窓の数 = 長さ = k^n）
[[maybe_unused]] static bool is_cyclic_de_bruijn(const std::vector<int>& s, int k, int n) {
    const long long L = (long long)s.size();
    if (L != ipow(k, n)) return false;
    std::vector<char> seen(L, 0);
    for (long long i = 0; i < L; ++i) {
        long long code = 0;
        for (int j = 0; j < n; ++j) code = code * k + s[(i + j) % L];
        if (seen[code]) return false;
        seen[code] = 1;
    }
    return true;
}

// 非巡回の列 s が、長さ n の列を全部部分列として含むか（窓の種類が k^n 通り）
[[maybe_unused]] static bool has_all_windows_linear(const std::vector<int>& s, int k, int n) {
    std::set<long long> codes;
    for (std::size_t i = 0; i + n <= s.size(); ++i) {
        long long code = 0;
        for (int j = 0; j < n; ++j) code = code * k + s[i + j];
        codes.insert(code);
    }
    return (long long)codes.size() == ipow(k, n);
}

// 愚直な辞書順最小: 長さ k^n の列を数値の小さい順（= 辞書順）に全部試し、最初に条件を満たすものを返す
[[maybe_unused]] static std::vector<int> brute_lex_min_de_bruijn(int k, int n) {
    const int L = (int)ipow(k, n);
    for (long long x = 0; x < ipow(k, L); ++x) {
        std::vector<int> s(L);
        long long y = x;
        for (int i = L - 1; i >= 0; --i) {
            s[i] = (int)(y % k);
            y /= k;
        }
        if (is_cyclic_de_bruijn(s, k, n)) return s;
    }
    return {};
}

// 愚直な Lyndon 判定: 自分より真の回転がすべて大きい
[[maybe_unused]] static bool is_lyndon_brute(const std::vector<int>& w) {
    const std::size_t m = w.size();
    for (std::size_t i = 1; i < m; ++i) {
        std::vector<int> rot(w.begin() + i, w.end());
        rot.insert(rot.end(), w.begin(), w.begin() + i);
        if (!(w < rot)) return false;
    }
    return true;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // [1] 小さい k, n: 辞書順最小の de Bruijn 列を全探索と比べる
    const std::pair<int, int> small[] = {{1, 1}, {1, 3}, {2, 1}, {2, 2}, {2, 3}, {2, 4}, {3, 1}, {3, 2}, {4, 1}};
    for (const auto& [k, n] : small) {
        const auto s = de_bruijn_sequence(k, n);
        DB_CHECK(s == brute_lex_min_de_bruijn(k, n));
        DB_CHECK(is_cyclic_de_bruijn(s, k, n));
        ++cases;
    }

    // [2] 乱数の k, n: 巡回列は全部の窓が 1 回ずつ、非巡回列は全部の窓を含む
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        int k = (int)rnd(rng, 1, 6);
        int n = (int)rnd(rng, 1, 6);
        while (ipow(k, n) > 5000) n--;  // 大きすぎる組は小さくする
        if (n < 1) n = 1;
        const auto s = de_bruijn_sequence(k, n);
        DB_CHECK(is_cyclic_de_bruijn(s, k, n));
        const auto lin = de_bruijn_linear(k, n);
        DB_CHECK((long long)lin.size() == ipow(k, n) + n - 1);
        DB_CHECK(has_all_windows_linear(lin, k, n));
        // 非巡回列は巡回列の先頭に、巡回列の先頭から続く
        for (std::size_t i = 0; i < s.size(); ++i) DB_CHECK(lin[i] == s[i]);
        cases += 3;
    }

    // [3] 文字列版: 文字の対応
    {
        const std::string alpha = "xyz";
        const auto s = de_bruijn_sequence(3, 2);
        const std::string t = de_bruijn_string(alpha, 2);
        DB_CHECK(t.size() == s.size());
        for (std::size_t i = 0; i < s.size(); ++i) DB_CHECK(t[i] == alpha[s[i]]);
        DB_CHECK(de_bruijn_linear_string(alpha, 2).size() == 9 + 1);
        cases += 2;
    }

    // [4] Lyndon 語: 全部の文字列を列挙して Lyndon 判定したものと、FKM の出力を比べる（辞書順・重複なし）
    for (int k = 1; k <= 4; ++k)
        for (int n = 1; n <= (k <= 2 ? 6 : (k == 3 ? 5 : 3)); ++n) {
            std::vector<std::vector<int>> brute;
            for (int len = 1; len <= n; ++len) {
                const long long total = ipow(k, len);
                for (long long x = 0; x < total; ++x) {
                    std::vector<int> w(len);
                    long long y = x;
                    for (int i = len - 1; i >= 0; --i) {
                        w[i] = (int)(y % k);
                        y /= k;
                    }
                    if (is_lyndon_brute(w)) brute.push_back(w);
                }
            }
            std::sort(brute.begin(), brute.end());  // 全探索は長さ順なので辞書順にそろえる
            const auto got = lyndon_words(k, n);    // FKM の出力は辞書順のはず
            DB_CHECK(got == brute);
            ++cases;
        }
    // f で渡す版も同じ列を渡す
    {
        std::vector<std::vector<int>> via;
        lyndon_words_for_each(2, 4, [&](const std::vector<int>& w) { via.push_back(w); });
        DB_CHECK(via == lyndon_words(2, 4));
        ++cases;
    }

    std::cout << "[str_de_bruijn] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    if (TEST_SCALE == 1) std::cout << "[str_de_bruijn] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int k1 = 2, n1 = TEST_SCALE == 1 ? 12 : 20;
    const int k2 = 10, n2 = TEST_SCALE == 1 ? 3 : 6;
    const auto t0 = std::chrono::steady_clock::now();
    const auto s1 = de_bruijn_sequence(k1, n1);
    const auto s2 = de_bruijn_sequence(k2, n2);
    const long long ms = elapsed_ms(t0);
    DB_CHECK(is_cyclic_de_bruijn(s1, k1, n1));
    DB_CHECK(is_cyclic_de_bruijn(s2, k2, n2));
    std::cout << "[str_de_bruijn] benchmark: B(" << k1 << ", " << n1 << ") と B(" << k2 << ", " << n2 << ") を生成（検査は含まない）"
              << ms << " ms（長さ " << s1.size() << " と " << s2.size() << "）\n";
}

}  // namespace debruijn_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace debruijn_demo {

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
#define SHOW(expr, comment) debruijn_demo::show(#expr, (expr), comment)
#define RUN(...)                     \
    debruijn_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("de Bruijn 列（str_de_bruijn） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  de_bruijn_sequence / de_bruijn_linear / de_bruijn_string / de_bruijn_linear_string\n"
              << "  lyndon_words_for_each / lyndon_words\n";

    api("【1】 de_bruijn_sequence(k, n)", "vector<int>", "辞書順最小の巡回 de Bruijn 列（長さ k^n、値は 0..k−1）。FKM 法", "O(k^n)");
    RUN(auto s = de_bruijn_sequence(2, 3));
    SHOW(s, "長さ 2^3 = 8 の列。巡回すると 000・001・…・111 の 8 通りが 1 回ずつ現れる");

    api("【2】 de_bruijn_linear(k, n)", "vector<int>", "巡回列の先頭 n−1 文字を後ろに足した列（長さ k^n + n − 1）", "O(k^n)");
    RUN(auto lin = de_bruijn_linear(2, 3));
    SHOW(lin, "非巡回でも長さ 3 の列 8 通りが部分列として現れる");

    api("【3】 de_bruijn_string(alphabet, n) / de_bruijn_linear_string(alphabet, n)", "string", "文字列版。alphabet の各文字を 0..k−1 に対応させる", "O(k^n)");
    SHOW(de_bruijn_string("abc", 2), "文字 a b c で長さ 2 の巡回列（9 文字）");
    SHOW(de_bruijn_linear_string("01", 4), "文字 0 1 で長さ 4 の非巡回列（16 + 3 文字）");

    api("【4】 lyndon_words_for_each(k, n, f) / lyndon_words(k, n)", "void / vector<vector<int>>", "長さ 1..n の Lyndon 語を辞書順に列挙（自分より真の回転がすべて大きい語）", "出力の長さの合計（ならし）");
    RUN(auto lw = lyndon_words(2, 3));
    SHOW(lw, "0, 001, 01, 011, 1 の 5 個");
    SHOW(lw.size(), "個数");
    note("f で渡す版: lyndon_words_for_each(k, n, [](const vector<int>& w) { ... });");
}

}  // namespace debruijn_demo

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
    debruijn_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    debruijn_test::benchmark();    // 速度計測
    debruijn_demo::demo();         // 使い方デモ
    return 0;
}
