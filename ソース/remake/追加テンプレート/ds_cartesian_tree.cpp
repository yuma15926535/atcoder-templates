// =============================================================================
//  Cartesian Tree（列の最小値・最大値を根にする二分木を O(N) で作る・各要素が根になる部分区間の数）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  列 a[0..N−1] の最小値（または最大値）を根にし、左右の区間を再帰的に子にした二分木。
//  頂点 i の部分木は区間 [range_l[i], range_r[i]) に対応し、i はその区間で最小（最大）の要素になる。
//  同じ値のときは「左を上（根に近い）」か「右を上」かを選べる。どの区間も根は 1 つに決まる。
//    例: 「区間の最小値の総和（部分配列の最小の和）」「各 i が最小になる区間の数」「ヒストグラムの最大長方形」の土台
//
//  機能一覧（T は整数型。頂点は 0 始まり）                                                       計算量
//    CartesianTree<T> ct(a, take_max, equal_left_on_top)   構築（take_max = true で最大値の木。既定は最小値の木）  O(N)
//    ct.root                              根の頂点（N = 0 なら −1）                                 O(1)
//    ct.parent[i] / ct.left[i] / ct.right[i]   親・左の子・右の子（なければ −1）                    O(1)
//    ct.range_l[i] / ct.range_r[i]        頂点 i の部分木が表す区間 [l, r)（i はその区間の最小・最大）  O(1)
//    ct.root_count[i]                     i が根になる部分区間 [l, r) の個数 (i − l + 1)(r − i)      O(1)
//    ct.sum_extreme                       全部の部分区間の最小（最大）の和 = Σ a[i]·root_count[i]（__int128）  O(1)
//
//  注意: 同じ値の扱いは 4 通り（最小/最大 × 左を上/右を上）。equal_left_on_top = true なら、同じ値は左が根側。
//        root_count の和は N(N+1)/2 で、全部の部分区間がちょうど 1 回ずつ「根」に数えられる。
//        sum_extreme は値 × 個数の和で、N が大きく値も大きいと long long を超えるので __int128 で持つ。
//        T は整数型（long long など）。空の列も扱える（root = −1）。
//  速さの目安: N = 2×10^5 の構築 約 30 ms（benchmark で実測・Release）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    cartesian_test::random_test()  … 全部の部分区間を愚直に数え、再帰で作った木と比べる（4 通りの同値規則すべて）
//    cartesian_test::benchmark()    … 速度計測
//    cartesian_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
template <class T>
struct CartesianTree {
    int n = 0;
    int root = -1;                       // 根（N = 0 なら −1）
    std::vector<int> parent, left, right;  // 親・左の子・右の子（なければ −1）
    std::vector<int> range_l, range_r;     // 頂点 i の部分木が表す区間 [l, r)（i がその区間の最小・最大）
    std::vector<long long> root_count;     // i が根になる部分区間の個数
    __int128 sum_extreme = 0;              // 全部の部分区間の最小（最大）の和

    // take_max = false: 最小値の木、true: 最大値の木。equal_left_on_top = true: 同じ値は左を上（根側）にする
    CartesianTree(const std::vector<T>& a, bool take_max = false, bool equal_left_on_top = true)
        : n((int)a.size()),
          parent(n, -1),
          left(n, -1),
          right(n, -1),
          range_l(n, 0),
          range_r(n, 0),
          root_count(n, 0) {
        // 上の要素 top を取り除き、新しい要素 cur を上に置くか（スタックの単調性を決める）
        auto pop_cond = [&](const T& top_v, const T& cur) {
            if (take_max) return equal_left_on_top ? top_v < cur : top_v <= cur;
            return equal_left_on_top ? top_v > cur : top_v >= cur;
        };
        std::vector<int> st;
        for (int i = 0; i < n; ++i) {
            int last = -1;
            while (!st.empty() && pop_cond(a[st.back()], a[i])) {
                last = st.back();
                st.pop_back();
            }
            left[i] = last;
            if (last >= 0) parent[last] = i;
            if (!st.empty()) {
                right[st.back()] = i;
                parent[i] = st.back();
            }
            st.push_back(i);
        }
        if (n == 0) return;
        root = st.front();
        // 前順で並べ、逆順（子が先）に部分木の区間を決める
        std::vector<int> order, stk{root};
        order.reserve(n);
        while (!stk.empty()) {
            const int v = stk.back();
            stk.pop_back();
            order.push_back(v);
            if (left[v] >= 0) stk.push_back(left[v]);
            if (right[v] >= 0) stk.push_back(right[v]);
        }
        for (int idx = n - 1; idx >= 0; --idx) {
            const int v = order[idx];
            range_l[v] = left[v] < 0 ? v : range_l[left[v]];
            range_r[v] = right[v] < 0 ? v + 1 : range_r[right[v]];
            root_count[v] = (long long)(v - range_l[v] + 1) * (range_r[v] - v);
            sum_extreme += (__int128)a[v] * root_count[v];
        }
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace cartesian_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define CT_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[ds_cartesian_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
[[maybe_unused]] static std::string i128_str(__int128 v) {
    if (v == 0) return "0";
    const bool neg = v < 0;
    unsigned __int128 u = neg ? (unsigned __int128)(-(v + 1)) + 1 : (unsigned __int128)v;
    std::string s;
    while (u > 0) {
        s.push_back((char)('0' + (int)(u % 10)));
        u /= 10;
    }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

// 愚直: 区間 [x, y) の根（最小・最大の値のうち、同値なら左または右を選ぶ）
template <class T>
int brute_root(const std::vector<T>& a, int x, int y, bool take_max, bool equal_left) {
    int p = x;
    for (int i = x + 1; i < y; ++i) {
        const bool better = take_max ? a[i] > a[p] : a[i] < a[p];
        const bool tie = a[i] == a[p];
        if (better || (tie && !equal_left)) p = i;
    }
    return p;
}

// 愚直: 区間 [lo, hi) を再帰で分け、木の親・左右の子・区間を決める
template <class T>
int brute_build(const std::vector<T>& a, int lo, int hi, int par, bool take_max, bool equal_left, std::vector<int>& P,
                std::vector<int>& L, std::vector<int>& R, std::vector<int>& RL, std::vector<int>& RR) {
    if (lo >= hi) return -1;
    const int p = brute_root(a, lo, hi, take_max, equal_left);
    P[p] = par;
    RL[p] = lo;
    RR[p] = hi;
    L[p] = brute_build(a, lo, p, p, take_max, equal_left, P, L, R, RL, RR);
    R[p] = brute_build(a, p + 1, hi, p, take_max, equal_left, P, L, R, RL, RR);
    return p;
}

template <class T>
void check_against_brute(const std::vector<T>& a, bool take_max, bool equal_left, long long& cases) {
    const int n = (int)a.size();
    const CartesianTree<T> ct(a, take_max, equal_left);
    CT_CHECK(ct.n == n);
    std::vector<int> P(n, -1), L(n, -1), R(n, -1), RL(n, 0), RR(n, 0);
    const int root = brute_build(a, 0, n, -1, take_max, equal_left, P, L, R, RL, RR);
    CT_CHECK(ct.root == root);
    CT_CHECK(ct.parent == P);
    CT_CHECK(ct.left == L);
    CT_CHECK(ct.right == R);
    CT_CHECK(ct.range_l == RL);
    CT_CHECK(ct.range_r == RR);
    // 小さい n: 全部の部分区間を数えて、根になる回数と和を比べる
    if (n <= 30) {
        std::vector<long long> cnt(n, 0);
        __int128 sum = 0;
        for (int x = 0; x < n; ++x)
            for (int y = x + 1; y <= n; ++y) {
                const int p = brute_root(a, x, y, take_max, equal_left);
                cnt[p]++;
                sum += (__int128)a[p];
            }
        CT_CHECK(cnt == ct.root_count);
        CT_CHECK(ct.sum_extreme == sum);
        cases += (long long)n * (n + 1) / 2;
    }
    cases += 4 + n;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // [1] 境界: 空・1 要素・全部同じ値
    for (bool mx : {false, true})
        for (bool el : {false, true}) {
            check_against_brute(std::vector<int>{}, mx, el, cases);
            check_against_brute(std::vector<long long>{-7}, mx, el, cases);
            check_against_brute(std::vector<int>(9, 5), mx, el, cases);
        }

    // [2] 乱数: 値の範囲を狭くして同値を多くする。4 通りの同値規則すべて、int と long long
    for (int it = 0; it < 250 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 25);
        std::vector<int> a(n);
        for (int& v : a) v = (int)rnd(rng, -3, 3);
        std::vector<long long> b(n);
        for (auto& v : b) v = rnd(rng, -1000000000LL, 1000000000LL);  // 大きい値も
        for (bool mx : {false, true})
            for (bool el : {false, true}) {
                check_against_brute(a, mx, el, cases);
                check_against_brute(b, mx, el, cases);
            }
    }

    // [3] 中くらいの n: 木の構造だけを再帰の木と比べる（部分区間の全探索は重いので省く）
    for (int it = 0; it < 20 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 100, 400);
        std::vector<int> a(n);
        for (int& v : a) v = (int)rnd(rng, 0, 20);
        check_against_brute(a, it % 2 == 0, it % 3 == 0, cases);
    }

    std::cout << "[ds_cartesian_tree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_cartesian_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    std::vector<long long> a(N);
    for (auto& v : a) v = rnd(rng, -1000000000LL, 1000000000LL);
    const auto t0 = std::chrono::steady_clock::now();
    const CartesianTree<long long> ct(a, false, true);
    const long long ms = elapsed_ms(t0);
    long long total = 0;
    for (long long c : ct.root_count) total += c;
    CT_CHECK(total == (long long)N * (N + 1) / 2);
    std::cout << "[ds_cartesian_tree] benchmark: N = " << N << " の最小値の木を構築 " << ms << " ms（部分区間の数の和 = N(N+1)/2 を確認済み）\n";
}

}  // namespace cartesian_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace cartesian_demo {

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
#define SHOW(expr, comment) cartesian_demo::show(#expr, (expr), comment)
#define RUN(...)                      \
    cartesian_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Cartesian Tree（ds_cartesian_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  CartesianTree<T> ct(a, take_max, equal_left_on_top)\n"
              << "  root / parent / left / right / range_l / range_r / root_count / sum_extreme\n";

    api("【1】 CartesianTree<int> ct(a)（最小値の木・同値は左が上）", "構造体", "列の最小値を根にした二分木。部分木の区間と、根になる部分区間の数", "O(N)");
    RUN(std::vector<int> a = {3, 1, 4, 1, 5, 9, 2, 6});
    RUN(CartesianTree<int> ct(a));
    SHOW(ct.root, "根（最小の 1 のうち左側の index 1）");
    SHOW(ct.parent, "親（根は −1）");
    SHOW(ct.left, "左の子");
    SHOW(ct.right, "右の子");

    api("【2】 ct.range_l[i] / ct.range_r[i]", "int", "頂点 i の部分木が表す区間 [l, r)。i はその区間の最小", "O(1)");
    SHOW(ct.range_l, "各頂点の区間の左端");
    SHOW(ct.range_r, "各頂点の区間の右端（開区間）");

    api("【3】 ct.root_count[i]", "long long", "i が根になる部分区間 [l, r) の個数 = (i − l + 1)(r − i)", "O(1)");
    SHOW(ct.root_count, "総和は N(N+1)/2 = 36");

    api("【4】 ct.sum_extreme", "__int128", "全部の部分区間の最小の和（= Σ a[i]·root_count[i]）", "O(1)");
    note("sum_extreme = " + cartesian_test::i128_str(ct.sum_extreme) + "  （全部の部分区間の最小の和）");

    api("【5】 最大値の木と同値の規則", "構造体", "take_max = true で最大値の木。equal_left_on_top = false で同値は右が上", "O(N)");
    RUN(CartesianTree<int> mx(a, true, false));
    SHOW(mx.root, "最大は 9 の index 5");
    note("sum_extreme（最大の和） = " + cartesian_test::i128_str(mx.sum_extreme));
}

}  // namespace cartesian_demo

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
    cartesian_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    cartesian_test::benchmark();    // 速度計測
    cartesian_demo::demo();         // 使い方デモ
    return 0;
}
