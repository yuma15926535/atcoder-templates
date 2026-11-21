// =============================================================================
//  過半数要素・頻出要素（Boyer–Moore 投票 / Misra–Gries。列を 1 個ずつ入れる版も）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  過半数要素: 長さ N の列で N/2 より多く現れる値。Boyer–Moore の投票で候補を 1 つ作り、数えて確かめる。
//  頻出要素:   N/k より多く現れる値。Misra–Gries は k − 1 個のカウンタで候補を作り、数えて確かめる。
//  どちらも「候補 → 確認」の 2 段で、確認を省くと候補が本物か保証されない点に注意。
//
//  機能一覧（値は任意の型 T。== が使えれば可）                                              計算量
//    majority_boyer_moore(a)             過半数要素（無ければ nullopt）                          O(N) 時間・O(1) 余分な記憶
//    is_strict_majority(a, x)            x が N/2 より多く出るか（候補の確認）                      O(N)
//    MajorityStream<T> ms                列を 1 個ずつ入れる版（投票の状態だけ持つ）
//    ms.add(x)                           1 個入れる                                             O(1)
//    ms.candidate()                      今の候補（過半数があれば、それが答え。無ければ nullopt）       O(1)
//    MisraGries<T> mg(k)                 N/k より多い要素の候補を、列を 1 個ずつ入れながら持つ（k − 1 個まで）
//    mg.add(x) / mg.candidates()         1 個入れる / 今の候補一覧（順不同）                          O(k) / O(k)
//    frequent_elements_misra_gries(a, k) N/k より多く出る要素（重複なし。確認まで含む）               O(N k)
//
//  注意: 過半数の候補は「本当に過半数がある列」でだけ正しい。ms.candidate() は確認が必要。
//        N/k より多い要素の候補は、MisraGries のカウンタ数 k − 1 を超えて保持しない。
//  速さの目安: N = 2×10^6 の majority_boyer_moore は数 ms、frequent_elements_misra_gries（k = 10）は数十 ms（Release）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    seq_test::random_test()  … 数え上げ（map）の愚直解と突き合わせ
//    seq_test::benchmark()    … 速度計測
//    seq_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdlib>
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
// 過半数要素（N/2 より多く現れる値）。無ければ nullopt
template <class T>
std::optional<T> majority_boyer_moore(const std::vector<T>& a) {
    T cand{};
    long long cnt = 0;
    for (const T& x : a) {  // 投票: 同じなら +1、違うなら −1、0 になったら次の値を候補にする
        if (cnt == 0) {
            cand = x;
            cnt = 1;
        } else if (x == cand) {
            ++cnt;
        } else {
            --cnt;
        }
    }
    if (cnt == 0 || !(2LL * std::count(a.begin(), a.end(), cand) > (long long)a.size())) return std::nullopt;
    return cand;
}

// x が N/2 より多く現れるか
template <class T>
bool is_strict_majority(const std::vector<T>& a, const T& x) {
    return 2LL * std::count(a.begin(), a.end(), x) > (long long)a.size();
}

// 列を 1 個ずつ入れる Boyer–Moore。候補は過半数があるときだけ正しい（確認は別に）
template <class T>
class MajorityStream {
   public:
    void add(const T& x) {
        if (cnt_ == 0) {
            cand_ = x;
            cnt_ = 1;
        } else if (x == cand_) {
            ++cnt_;
        } else {
            --cnt_;
        }
    }
    std::optional<T> candidate() const {
        if (cnt_ == 0) return std::nullopt;
        return cand_;
    }

   private:
    T cand_{};
    long long cnt_ = 0;
};

// Misra–Gries。最大 k − 1 個の（値, カウンタ）を持つ。1 個入れるたびに O(k)
template <class T>
class MisraGries {
   public:
    explicit MisraGries(int k) : k_(k) {}
    void add(const T& x) {
        for (auto& p : cs_) {
            if (p.first == x) {
                ++p.second;
                return;
            }
        }
        if ((int)cs_.size() < k_ - 1) {
            cs_.push_back({x, 1});
            return;
        }
        // カウンタが満杯: 全部 1 減らし、0 になったものを消す（x は数えない）
        size_t w = 0;
        for (size_t i = 0; i < cs_.size(); ++i) {
            if (--cs_[i].second > 0) cs_[w++] = cs_[i];
        }
        cs_.resize(w);
    }
    std::vector<T> candidates() const {
        std::vector<T> out;
        out.reserve(cs_.size());
        for (const auto& p : cs_) out.push_back(p.first);
        return out;
    }

   private:
    int k_;
    std::vector<std::pair<T, long long>> cs_;
};

// N/k より多く出る要素（重複なし）。Misra–Gries の候補を数えて確かめる
template <class T>
std::vector<T> frequent_elements_misra_gries(const std::vector<T>& a, int k) {
    MisraGries<T> mg(k);
    for (const T& x : a) mg.add(x);
    std::vector<T> out;
    for (const T& c : mg.candidates()) {
        const long long cnt = std::count(a.begin(), a.end(), c);
        if (cnt * k > (long long)a.size()) out.push_back(c);
    }
    return out;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace seq_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

[[maybe_unused]] static long long g_checks = 0;  // 実行した検査の数

#define SQ_CHECK(...)                                                                          \
    do {                                                                                       \
        ++g_checks;                                                                            \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[seq_majority] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

// 愚直: 数え上げ（map）で各値の出現回数を数える
template <class T>
static std::map<T, ll> brute_counts(const std::vector<T>& a) {
    std::map<T, ll> m;
    for (const T& x : a) ++m[x];
    return m;
}
// 愚直: 過半数（N/2 より多い値）を数え上げから決める
template <class T>
static std::optional<T> brute_majority(const std::vector<T>& a) {
    for (const auto& [v, c] : brute_counts(a))
        if (2 * c > (ll)a.size()) return v;
    return std::nullopt;
}
// 愚直: N/k より多く出る値を数え上げから決める（順不同）
template <class T>
static std::vector<T> brute_frequent(const std::vector<T>& a, int k) {
    std::vector<T> out;
    for (const auto& [v, c] : brute_counts(a))
        if (c * k > (ll)a.size()) out.push_back(v);
    return out;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    // 空・1 要素・全部同じ・負の値・最大値付近を含む小さい列
    const std::vector<std::vector<ll>> fixed = {
        {}, {5}, {5, 5}, {1, 2}, {-3, -3, -3}, {LLONG_MAX, LLONG_MAX, 0}, {LLONG_MIN, 1, LLONG_MIN, 2, LLONG_MIN}};
    for (const auto& a : fixed) {
        SQ_CHECK(majority_boyer_moore(a) == brute_majority(a));
        for (ll x : a) SQ_CHECK(is_strict_majority(a, x) == (2 * brute_counts(a).at(x) > (ll)a.size()));
        for (int k = 1; k <= 6; ++k) {
            auto got = frequent_elements_misra_gries(a, k);
            auto want = brute_frequent(a, k);
            std::sort(got.begin(), got.end());
            std::sort(want.begin(), want.end());
            SQ_CHECK(got == want);
        }
    }
    // 乱数の列（値の範囲を変えて、過半数がある場合と無い場合の両方を出す）
    for (int it = 0; it < 4000 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 30);
        const ll range = rnd(rng, 1, 6);
        std::vector<ll> a(n);
        const int mode = (int)rnd(rng, 0, 2);
        for (int i = 0; i < n; ++i) a[i] = (mode == 0) ? rnd(rng, 0, range) : (rng() % 3 == 0 ? rnd(rng, -2, 2) : 7);
        // 投票の答え
        const auto want = brute_majority(a);
        SQ_CHECK(majority_boyer_moore(a) == want);
        // 候補の確認: 過半数があれば候補がそれと一致
        MajorityStream<ll> ms;
        for (ll x : a) ms.add(x);
        if (want) SQ_CHECK(ms.candidate() == want);
        if (ms.candidate()) SQ_CHECK(is_strict_majority(a, *ms.candidate()) == (want.has_value() && *want == *ms.candidate()));
        // Misra–Gries: k を変えて、N/k より多い要素の集合
        for (int k = 1; k <= 6; ++k) {
            MisraGries<ll> mg(k);
            for (ll x : a) mg.add(x);
            SQ_CHECK((int)mg.candidates().size() <= std::max(0, k - 1));
            auto got = frequent_elements_misra_gries(a, k);
            auto wantf = brute_frequent(a, k);
            std::sort(got.begin(), got.end());
            std::sort(wantf.begin(), wantf.end());
            SQ_CHECK(got == wantf);
        }
        // 文字列の列でも同じ（テンプレート引数の確認）
        std::vector<std::string> s;
        for (ll x : a) s.push_back(std::to_string(x));
        SQ_CHECK(majority_boyer_moore(s) == brute_majority(s));
    }
    std::cout << "[seq_majority] random_test: OK (" << g_checks << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[seq_majority] benchmark: (デバッグビルドなので規模を小さくした。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 2000000;
    // 過半数あり: 値 7 が半分より多い列
    std::vector<int> a(N);
    for (int i = 0; i < N; ++i) a[i] = (i < N / 2 + 1) ? 7 : (int)(rng() % 1000);
    std::shuffle(a.begin(), a.end(), rng);
    auto t0 = std::chrono::steady_clock::now();
    const auto m = majority_boyer_moore(a);
    std::cout << "[seq_majority] benchmark: majority_boyer_moore N=" << N << " 結果 " << (m ? *m : -1) << "  " << elapsed_ms(t0) << " ms\n";

    // 頻出要素（k = 10）: 値 0..49 の一様乱数
    std::vector<int> b(N);
    for (int i = 0; i < N; ++i) b[i] = (int)(rng() % 50);
    t0 = std::chrono::steady_clock::now();
    const auto f = frequent_elements_misra_gries(b, 10);
    std::cout << "[seq_majority] benchmark: frequent_elements_misra_gries N=" << N << " k=10 候補数 " << f.size() << "  " << elapsed_ms(t0) << " ms\n";

    // 1 個ずつ入れる版
    t0 = std::chrono::steady_clock::now();
    MajorityStream<int> ms;
    for (int x : a) ms.add(x);
    const auto c = ms.candidate();
    SQ_CHECK(c && *c == 7);
    std::cout << "[seq_majority] benchmark: MajorityStream 1 個ずつ N=" << N << "  " << elapsed_ms(t0) << " ms\n";
}

}  // namespace seq_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace seq_demo {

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
#define SHOW(expr, comment) seq_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    seq_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("過半数・頻出要素（seq_majority） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  majority_boyer_moore / is_strict_majority / MajorityStream<T> (add, candidate)\n"
              << "  MisraGries<T> (add, candidates) / frequent_elements_misra_gries\n";

    api("【1】 majority_boyer_moore(a)", "optional<T>", "N/2 より多く現れる値。無ければ nullopt（投票の候補を作って数えて確かめる）", "O(N)");
    RUN(std::vector<int> a1 = {2, 2, 1, 1, 1, 2, 2});
    SHOW(majority_boyer_moore(a1), "2 が 4 回（7 の半分より多い）");
    RUN(std::vector<int> a2 = {1, 2, 3});
    SHOW(majority_boyer_moore(a2), "過半数は無い");

    api("【2】 is_strict_majority(a, x)", "bool", "x が N/2 より多く出るか（候補の確認に使う）", "O(N)");
    SHOW(is_strict_majority(a1, 1), "1 は 3 回（7 の半分 3.5 より少ない）");

    api("【3】 MajorityStream<T>：add(x) / candidate()", "void / optional<T>", "列を 1 個ずつ入れる。過半数があれば candidate() がそれ（無ければ別の値が出るので確認が要る）", "O(1) / O(1)");
    RUN(MajorityStream<int> ms);
    for (int x : a1) ms.add(x);
    SHOW(ms.candidate(), "過半数の 2 が候補になる");

    api("【4】 MisraGries<T> mg(k)：add(x) / candidates()", "void / vector<T>", "N/k より多い要素の候補を最大 k − 1 個だけ持つ", "O(k) / O(k)");
    RUN(MisraGries<int> mg(3));
    for (int x : std::vector<int>{1, 1, 2, 3, 1, 4, 1, 5, 1}) mg.add(x);
    SHOW(mg.candidates(), "候補（順不同）。1 は 9 個中 5 個で N/3 = 3 より多い");

    api("【5】 frequent_elements_misra_gries(a, k)", "vector<T>", "N/k より多く出る要素（重複なし。候補を数えて確かめる）", "O(N k)");
    RUN(std::vector<int> a3 = {1, 1, 2, 3, 1, 4, 1, 5, 1});
    SHOW(frequent_elements_misra_gries(a3, 3), "N/3 = 3 より多く出るのは 1 だけ");
    SHOW(frequent_elements_misra_gries(a3, 2), "N/2 = 4.5 より多く出るのは 1 だけ");
    SHOW(frequent_elements_misra_gries(a3, 10), "N/10 = 0.9 より多いものは全部（重複なし）");
}

}  // namespace seq_demo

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
    seq_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    seq_test::benchmark();    // 速度計測
    seq_demo::demo();         // 使い方デモ
    return 0;
}
