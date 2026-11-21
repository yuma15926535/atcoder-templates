// =============================================================================
//  マージソート木（静的な列の区間で、x 未満の個数・和、[lo, hi) に入る個数、k 番目に小さい値）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  更新のない列 a に対して、区間 [l, r) の値についての順序の質問に答える。
//  長さ 2^j に区切った各ブロックをソートした配列と、その累積和を段ごとに持つ（段 j は a を 2^j ごとにソートしたもの）。
//  区間 [l, r) を長さ 2^j の整列したブロック O(log N) 個に分け、各ブロックで二分探索する。
//    例: 「区間 [l, r) のうち x 以下の個数」「区間のうち lo 以上 hi 未満の要素の和」「区間の k 番目（中央値）」（オンラインで答えたいとき）
//
//  機能一覧（添字は 0 始まり・区間は [l, r)・値は long long。0 ≤ l ≤ r ≤ n）                       計算量
//    MergeSortTree t(a)                  vector<long long> a から作る                              O(N log N)
//    t.count_less(l, r, x)               [l, r) の値のうち x 未満の個数                              O(log^2 N)
//    t.count_leq(l, r, x)                x 以下の個数
//    t.count_range(l, r, lo, hi)         lo ≤ 値 < hi の個数（lo ≥ hi なら 0）
//    t.sum_less(l, r, x)                 x 未満の値の和                                             O(log^2 N)
//    t.sum_leq(l, r, x)                  x 以下の値の和
//    t.sum_range(l, r, lo, hi)           lo ≤ 値 < hi の値の和（lo ≥ hi なら 0）
//    t.kth(l, r, k)                      [l, r) の値のうち小さい方から k 番目（k は 0 始まり。範囲外なら NONE）  O(log^3 N)
//    t.size()                            n
//
//  注意: NONE = LLONG_MAX（「該当なし」）。和は long long のまま足す（あふれない範囲で使う）。
//        メモリは N × (log2 N + 1) × 16 バイトほど（N = 2×10^5 で約 60 MB）。点更新はできない（ds_dynamic_kth を使う）。
//        kth は値の二分探索 × count_leq なので重い。たくさん聞くなら ds_dynamic_kth のほうが速い。
//  速さの目安: N = 2×10^5 で、構築 約 0.1 秒、count_less と sum_less を 2×10^5 回ずつ 約 0.7 秒、kth を 2×10^4 回 約 0.36 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    mst_test::random_test()  … 区間を走査・ソートする愚直解との突き合わせ
//    mst_test::benchmark()    … 速度計測
//    mst_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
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
struct MergeSortTree {
    static constexpr long long NONE = LLONG_MAX;
    MergeSortTree() : MergeSortTree(std::vector<long long>()) {}
    explicit MergeSortTree(const std::vector<long long>& a) : n_((int)a.size()) {
        int levels = 1;
        while ((1 << levels) <= n_) ++levels;  // 段 0 .. levels−1（ブロック長 2^j ≤ n）
        val_.assign(levels, std::vector<long long>());
        pre_.assign(levels, std::vector<long long>());
        val_[0] = a;
        for (int j = 1; j < levels; ++j) {  // 段 j−1 の隣り合う 2 ブロックをマージ
            val_[j].resize(n_);
            const int w = 1 << j, h = w >> 1;
            for (int b = 0; b < n_; b += w) {
                const int m = std::min(b + h, n_), e = std::min(b + w, n_);
                std::merge(val_[j - 1].begin() + b, val_[j - 1].begin() + m, val_[j - 1].begin() + m, val_[j - 1].begin() + e, val_[j].begin() + b);
            }
        }
        for (int j = 0; j < levels; ++j) {
            pre_[j].assign(n_ + 1, 0);
            for (int i = 0; i < n_; ++i) pre_[j][i + 1] = pre_[j][i] + val_[j][i];
        }
        vs_ = a;
        std::sort(vs_.begin(), vs_.end());
        vs_.erase(std::unique(vs_.begin(), vs_.end()), vs_.end());
    }
    int size() const { return n_; }
    long long count_less(int l, int r, long long x) const { return less_impl(l, r, x, false).first; }
    long long count_leq(int l, int r, long long x) const { return less_impl(l, r, x, true).first; }
    long long sum_less(int l, int r, long long x) const { return less_impl(l, r, x, false).second; }
    long long sum_leq(int l, int r, long long x) const { return less_impl(l, r, x, true).second; }
    long long count_range(int l, int r, long long lo, long long hi) const { return lo >= hi ? 0 : count_less(l, r, hi) - count_less(l, r, lo); }
    long long sum_range(int l, int r, long long lo, long long hi) const { return lo >= hi ? 0 : sum_less(l, r, hi) - sum_less(l, r, lo); }
    long long kth(int l, int r, long long k) const {  // 小さい方から k 番目（0 始まり）
        if (k < 0 || k >= r - l) return NONE;
        int lo = 0, hi = (int)vs_.size() - 1;  // count_leq(vs_[t]) > k となる最小の t
        while (lo < hi) {
            const int mid = (lo + hi) >> 1;
            if (count_leq(l, r, vs_[mid]) > k) hi = mid;
            else lo = mid + 1;
        }
        return vs_[lo];
    }

   private:
    int n_;
    std::vector<std::vector<long long>> val_;  // 段 j: 長さ 2^j のブロックごとにソートした a
    std::vector<std::vector<long long>> pre_;  // 段 j の累積和（先頭に 0）
    std::vector<long long> vs_;                // a の値の昇順（重複なし）
    // [l, r) を整列した長さ 2^j のブロックに分け、x 未満（leq なら x 以下）の {個数, 和}
    std::pair<long long, long long> less_impl(int l, int r, long long x, bool leq) const {
        long long c = 0, s = 0;
        while (l < r) {
            const int j = std::min(l ? __builtin_ctz(l) : 31, 31 - __builtin_clz(r - l));
            const auto b = val_[j].begin() + l, e = b + (1 << j);
            const int t = (int)((leq ? std::upper_bound(b, e, x) : std::lower_bound(b, e, x)) - b);
            c += t, s += pre_[j][l + t] - pre_[j][l];
            l += 1 << j;
        }
        return {c, s};
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace mst_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define MST_CHECK(...)                                                                          \
    do {                                                                                        \
        if (!(__VA_ARGS__)) {                                                                   \
            std::cerr << "[ds_merge_sort_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                       \
        }                                                                                       \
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

static void check_queries(const MergeSortTree& t, const std::vector<ll>& a, int l, int r, ll x, ll y, ll& cases) {
    std::vector<ll> v(a.begin() + l, a.begin() + r);
    std::sort(v.begin(), v.end());
    ll cl = 0, sl = 0, cq = 0, sq = 0, cr = 0, sr = 0;
    for (ll e : v) {
        if (e < x) ++cl, sl += e;
        if (e <= x) ++cq, sq += e;
        if (x <= e && e < y) ++cr, sr += e;
    }
    MST_CHECK(t.count_less(l, r, x) == cl);
    MST_CHECK(t.sum_less(l, r, x) == sl);
    MST_CHECK(t.count_leq(l, r, x) == cq);
    MST_CHECK(t.sum_leq(l, r, x) == sq);
    MST_CHECK(t.count_range(l, r, x, y) == cr);
    MST_CHECK(t.sum_range(l, r, x, y) == sr);
    const int c = (int)v.size();
    for (int k = -1; k <= c; ++k) MST_CHECK(t.kth(l, r, k) == (k < 0 || k >= c ? MergeSortTree::NONE : v[k]));
    cases += 7 + c;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const ll ranges[4][2] = {{0, 0}, {-3, 3}, {-1000000000, 1000000000}, {-100000000000000000LL, 100000000000000000LL}};
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int ri = it % 4;
        const ll lo = ranges[ri][0], hi = ranges[ri][1];
        const int n = (int)rnd(rng, 0, ri == 3 ? 12 : (it % 9 == 0 ? 4 : 45));  // 2 の冪・端数の長さを一通り
        std::vector<ll> a(n);
        for (auto& v : a) v = rnd(rng, lo, hi);
        MergeSortTree t(a);
        MST_CHECK(t.size() == n);
        for (int q = 0; q < 30; ++q) {
            int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
            if (l > r) std::swap(l, r);
            check_queries(t, a, l, r, rnd(rng, lo - 2, hi + 2), rnd(rng, lo - 2, hi + 2), cases);
        }
        check_queries(t, a, 0, n, rnd(rng, lo - 2, hi + 2), rnd(rng, lo - 2, hi + 2), cases);
    }
    // 長さ 0..70 の全部の長さで、全区間を確認（値は小さい範囲）
    for (int n = 0; n <= 70 / (TEST_SCALE == 1 ? 2 : 1); ++n) {
        std::vector<ll> a(n);
        for (auto& v : a) v = rnd(rng, -4, 4);
        MergeSortTree t(a);
        for (int l = 0; l <= n; l += 1 + (n > 40))
            for (int r = l; r <= n; r += 1 + (n > 40)) check_queries(t, a, l, r, rnd(rng, -5, 5), rnd(rng, -5, 5), cases);
    }
    std::cout << "[ds_merge_sort_tree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_merge_sort_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 10000 : 200000;
    std::vector<ll> a(N);
    for (auto& x : a) x = rnd(rng, 0, 1000000000);
    auto t0 = std::chrono::steady_clock::now();
    MergeSortTree t(a);
    const ll t_build = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    ll chk = 0;
    for (int q = 0; q < N; ++q) {
        int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N);
        if (l > r) std::swap(l, r);
        const ll x = rnd(rng, 0, 1000000000);
        chk += t.count_less(l, r, x) + t.sum_less(l, r, x) % 1000;
    }
    const ll t_cnt = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const int Qk = N / 10;
    for (int q = 0; q < Qk; ++q) {
        int l = (int)rnd(rng, 0, N - 1), r = (int)rnd(rng, 0, N - 1);
        if (l > r) std::swap(l, r);
        ++r;
        chk += t.kth(l, r, (r - l) / 2) % 1000;
    }
    std::cout << "[ds_merge_sort_tree] benchmark: 構築 " << t_build << " ms、count_less と sum_less を " << N << " 回ずつ " << t_cnt << " ms、kth を " << Qk << " 回 "
              << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace mst_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace mst_demo {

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
#define SHOW(expr, comment) mst_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    mst_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("マージソート木（ds_merge_sort_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  MergeSortTree t(a): count_less / count_leq / count_range / sum_less / sum_leq / sum_range / kth / size\n"
              << "  静的な列（更新なし）。NONE = LLONG_MAX が「該当なし」\n";

    api("【1】 count_less(l, r, x) / count_leq(l, r, x) / count_range(l, r, lo, hi)", "long long", "[l, r) の値のうち x 未満 / x 以下 / lo ≤ 値 < hi の個数", "O(log^2 N)");
    RUN(MergeSortTree t(std::vector<long long>{5, 1, 4, 1, 5, 9, 2, 6, 5, 3}));
    SHOW(t.count_less(0, 10, 5), "5 未満（1, 4, 1, 2, 3）");
    SHOW(t.count_leq(0, 10, 5), "5 以下（5 が 3 個増える）");
    SHOW(t.count_range(2, 8, 2, 6), "[2, 8) = 4, 1, 5, 9, 2, 6 のうち 2 ≤ 値 < 6 は 4, 5, 2");
    SHOW(t.count_less(3, 3, 100), "空区間は 0");

    api("【2】 sum_less(l, r, x) / sum_leq(l, r, x) / sum_range(l, r, lo, hi)", "long long", "同じ条件に当てはまる値の和", "O(log^2 N)");
    SHOW(t.sum_less(0, 10, 5), "1 + 4 + 1 + 2 + 3");
    SHOW(t.sum_leq(0, 10, 5), "上に 5 × 3 を足す");
    SHOW(t.sum_range(2, 8, 2, 6), "4 + 5 + 2");

    api("【3】 kth(l, r, k) / size()", "long long / int", "[l, r) の値のうち小さい方から k 番目（0 始まり。範囲外は NONE）/ 要素数", "O(log^3 N) / O(1)");
    SHOW(t.kth(0, 10, 0), "全体の最小");
    SHOW(t.kth(0, 10, 4), "全体を昇順にした 5 番目（1,1,2,3,4,5,5,5,6,9）");
    SHOW(t.kth(2, 7, 2), "[2, 7) = 4, 1, 5, 9, 2 の昇順 1,2,4,5,9 の 3 番目");
    SHOW(t.kth(0, 10, 10) == MergeSortTree::NONE, "k が個数以上なら NONE");
    SHOW(t.size(), "要素数");
}

}  // namespace mst_demo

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
    mst_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    mst_test::benchmark();    // 速度計測
    mst_demo::demo();         // 使い方デモ
    return 0;
}
