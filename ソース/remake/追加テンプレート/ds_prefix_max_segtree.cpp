// =============================================================================
//  記録更新セグメント木（点更新あり。区間を左から見て、それまでの最大を真に超える要素の個数・和）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  列 a に対して、区間 [l, r) を左から順に見て、初期値 h0 から始めて「それまでの最大（h0 を含む）より真に大きい」要素
//  （= 記録更新）の個数と値の和を求める。各ノードに「右の子の中の、左の子の最大を初期値としたときの記録更新の個数と和」を持たせる（楼蘭の問題で有名な形）。
//    例: 「見えるビルの数」（ビルの高さの列で、左から見て自分より手前に高いビルがなければ見える。h0 = 0 や −∞ から始める）
//
//  機能一覧（添字は 0 始まり・区間は [l, r)・値は long long）                                    計算量
//    PrefixMaxSegTree t(a)              vector<long long> a から作る                              O(N)
//    PrefixMaxSegTree t(n)              長さ n で全部 0                                            O(N)
//    t.set(i, x)                        a[i] = x                                                  O(log^2 N)
//    t.get(i)                           a[i]                                                      O(1)
//    t.count(l, r, h0 = NEG)            [l, r) を左から見て h0 より大きい記録更新の個数              O(log^2 N)
//    t.sum(l, r, h0 = NEG)              その記録更新の値の和                                       O(log^2 N)
//    t.query(l, r, h0 = NEG)            {個数, 和}（上の 2 つを一度に）                              O(log^2 N)
//    t.count_all(h0) / sum_all(h0) / query_all(h0)   全体 [0, n) についての同じ値                   O(log N)
//    t.prod(l, r) / max_all()           区間 [l, r) の最大値 / 全体の最大値（空なら NEG）             O(log N) / O(1)
//    t.size()                           要素数
//
//  注意: NEG = LLONG_MIN（番兵。要素の値は NEG より大きいこと。h0 = NEG なら「最初の要素から数える」）。
//        記録更新は「それまでの最大より真に大きい」ので、同じ値が続く場合は最初の 1 つだけ数える。
//        和は long long のまま足す（あふれない範囲で使う）。l == r の空区間は {0, 0}。0 ≤ l ≤ r ≤ n。
//  速さの目安: N = 2×10^5 で構築と、set と query を 2×10^5 回ずつ 約 0.23 秒（構築は 6 ms）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    pmax_test::random_test()  … 区間を左から走査する愚直解との突き合わせ
//    pmax_test::benchmark()    … 速度計測
//    pmax_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
struct PrefixMaxSegTree {
    static constexpr long long NEG = LLONG_MIN;
    PrefixMaxSegTree() : PrefixMaxSegTree(std::vector<long long>()) {}
    explicit PrefixMaxSegTree(int n) : PrefixMaxSegTree(std::vector<long long>(n, 0)) {}
    explicit PrefixMaxSegTree(const std::vector<long long>& a) : n_((int)a.size()) {
        size_ = 1;
        while (size_ < n_) size_ <<= 1;
        mx_.assign(2 * size_, NEG);
        cnt_.assign(size_, 0);
        sum_.assign(size_, 0);
        for (int i = 0; i < n_; ++i) mx_[size_ + i] = a[i];
        for (int k = size_ - 1; k >= 1; --k) pull(k);
    }
    int size() const { return n_; }
    long long get(int i) const { return mx_[size_ + i]; }
    void set(int i, long long x) {
        i += size_;
        mx_[i] = x;
        for (i >>= 1; i >= 1; i >>= 1) pull(i);
    }
    std::pair<long long, long long> query(int l, int r, long long h0 = NEG) const {
        int ln[32], rn[32], lc = 0, rc = 0;  // 左から見る順に並べる
        for (l += size_, r += size_; l < r; l >>= 1, r >>= 1) {
            if (l & 1) ln[lc++] = l++;
            if (r & 1) rn[rc++] = --r;
        }
        long long c = 0, s = 0, h = h0;
        for (int t = 0; t < lc + rc; ++t) {
            const int k = t < lc ? ln[t] : rn[rc - 1 - (t - lc)];
            const auto [dc, ds] = calc(k, h);
            c += dc, s += ds;
            h = std::max(h, mx_[k]);
        }
        return {c, s};
    }
    long long count(int l, int r, long long h0 = NEG) const { return query(l, r, h0).first; }
    long long sum(int l, int r, long long h0 = NEG) const { return query(l, r, h0).second; }
    std::pair<long long, long long> query_all(long long h0 = NEG) const { return calc(1, h0); }
    long long count_all(long long h0 = NEG) const { return calc(1, h0).first; }
    long long sum_all(long long h0 = NEG) const { return calc(1, h0).second; }
    long long prod(int l, int r) const {  // 区間最大。空なら NEG
        long long res = NEG;
        for (l += size_, r += size_; l < r; l >>= 1, r >>= 1) {
            if (l & 1) res = std::max(res, mx_[l++]);
            if (r & 1) res = std::max(res, mx_[--r]);
        }
        return res;
    }
    long long max_all() const { return mx_[1]; }

   private:
    int n_, size_;
    std::vector<long long> mx_;   // ノードの最大値（葉の余りは NEG）
    std::vector<int> cnt_;        // 内部ノード k: 右の子で、左の子の最大を初期値としたときの記録更新の個数
    std::vector<long long> sum_;  // 同じく和
    // ノード k を左から見て、初期値 h より大きい記録更新の {個数, 和}
    std::pair<long long, long long> calc(int k, long long h) const {
        if (mx_[k] <= h) return {0, 0};
        long long c = 0, s = 0;
        while (k < size_) {
            if (mx_[2 * k] <= h) {
                k = 2 * k + 1;  // 左には記録更新なし
            } else {
                c += cnt_[k], s += sum_[k];  // 右は「左の最大」を初期値として数え済み
                k = 2 * k;
            }
        }
        return {c + 1, s + mx_[k]};
    }
    void pull(int k) {
        mx_[k] = std::max(mx_[2 * k], mx_[2 * k + 1]);
        const auto [c, s] = calc(2 * k + 1, mx_[2 * k]);
        cnt_[k] = (int)c, sum_[k] = s;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace pmax_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define PMAX_CHECK(...)                                                                          \
    do {                                                                                         \
        if (!(__VA_ARGS__)) {                                                                    \
            std::cerr << "[ds_prefix_max_segtree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                        \
        }                                                                                        \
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

// 愚直: [l, r) を左から走査
static std::pair<ll, ll> naive(const std::vector<ll>& a, int l, int r, ll h0) {
    ll c = 0, s = 0, h = h0;
    for (int i = l; i < r; ++i)
        if (a[i] > h) ++c, s += a[i], h = a[i];
    return {c, s};
}

static void check_all(const PrefixMaxSegTree& t, const std::vector<ll>& a, std::mt19937_64& rng, ll lo, ll hi, ll& cases) {
    const int n = (int)a.size();
    PMAX_CHECK(t.size() == n);
    for (int i = 0; i < n; ++i) PMAX_CHECK(t.get(i) == a[i]);
    ll mx = PrefixMaxSegTree::NEG;
    for (ll x : a) mx = std::max(mx, x);
    PMAX_CHECK(t.max_all() == mx);
    for (int q = 0; q < 12; ++q) {
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        ll h0 = rnd(rng, lo - 2, hi + 2);
        const int mode = (int)rnd(rng, 0, 5);
        if (mode == 0) h0 = PrefixMaxSegTree::NEG;
        if (mode == 1) h0 = LLONG_MAX;
        const auto e = naive(a, l, r, h0);
        PMAX_CHECK(t.query(l, r, h0) == e);
        PMAX_CHECK(t.count(l, r, h0) == e.first);
        PMAX_CHECK(t.sum(l, r, h0) == e.second);
        const auto f = naive(a, 0, n, h0);
        PMAX_CHECK(t.query_all(h0) == f);
        PMAX_CHECK(t.count_all(h0) == f.first);
        PMAX_CHECK(t.sum_all(h0) == f.second);
        ll m = PrefixMaxSegTree::NEG;
        for (int i = l; i < r; ++i) m = std::max(m, a[i]);
        PMAX_CHECK(t.prod(l, r) == m);
        PMAX_CHECK(t.count(l, r) == naive(a, l, r, PrefixMaxSegTree::NEG).first);
        cases += 5;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // 値の範囲を変えて（全部同じ・少ない種類・負・広い）、構築・set・各クエリを愚直と比べる
    const ll ranges[5][2] = {{0, 0}, {0, 2}, {-5, 5}, {-1000000000, 1000000000}, {1, 30}};
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const ll lo = ranges[it % 5][0], hi = ranges[it % 5][1];
        const int n = (int)rnd(rng, 0, 40);
        std::vector<ll> a(n);
        for (auto& x : a) x = rnd(rng, lo, hi);
        PrefixMaxSegTree t(a);
        check_all(t, a, rng, lo, hi, cases);
        for (int q = 0; q < 10 && n > 0; ++q) {
            const int i = (int)rnd(rng, 0, n - 1);
            a[i] = rnd(rng, lo, hi);
            t.set(i, a[i]);
            check_all(t, a, rng, lo, hi, cases);
        }
    }
    // 長さ指定の構築（全部 0）
    for (int n = 0; n <= 20; ++n) {
        PrefixMaxSegTree t(n);
        std::vector<ll> a(n, 0);
        check_all(t, a, rng, -1, 1, cases);
    }
    // 大きい値（和があふれない範囲で ±10^18、要素数 6 以下）
    for (int it = 0; it < 200 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 6);
        std::vector<ll> a(n);
        for (auto& x : a) x = rnd(rng, -1000000000000000000LL, 1000000000000000000LL);
        PrefixMaxSegTree t(a);
        check_all(t, a, rng, -1000000000000000000LL, 1000000000000000000LL, cases);
    }
    std::cout << "[ds_prefix_max_segtree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_prefix_max_segtree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<ll> a(N);
    for (auto& x : a) x = rnd(rng, 0, 1000000000);
    PrefixMaxSegTree t(a);
    const ll t_build = elapsed_ms(t0);
    ll chk = 0;
    for (int q = 0; q < N; ++q) {
        t.set((int)rnd(rng, 0, N - 1), rnd(rng, 0, 1000000000));
        int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N);
        if (l > r) std::swap(l, r);
        chk += t.count(l, r, rnd(rng, 0, 1000000000));
    }
    std::cout << "[ds_prefix_max_segtree] benchmark: 構築 " << t_build << " ms、set と count を " << N << " 回ずつ 計 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace pmax_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace pmax_demo {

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
#define SHOW(expr, comment) pmax_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    pmax_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("記録更新セグメント木（ds_prefix_max_segtree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  PrefixMaxSegTree t(a) / t(n): set / get / count / sum / query / count_all / sum_all / query_all / prod / max_all / size\n"
              << "  記録更新 = 左から見て、それまでの最大（初期値 h0 を含む）より真に大きい要素\n";

    api("【1】 count(l, r, h0) / sum(l, r, h0) / query(l, r, h0)", "long long / long long / pair", "[l, r) を左から見て h0 より大きい記録更新の個数 / 値の和 / {個数, 和}", "O(log^2 N)");
    RUN(PrefixMaxSegTree t(std::vector<long long>{3, 1, 4, 1, 5, 9, 2, 6, 5, 3}));
    SHOW(t.count(0, 10), "3, 4, 5, 9 の 4 個（h0 を省略 = 最初の要素から）");
    SHOW(t.sum(0, 10), "3 + 4 + 5 + 9");
    SHOW(t.query(0, 10), "{個数, 和}");
    SHOW(t.count(0, 10, 4), "h0 = 4 より大きい記録更新は 5, 9");
    SHOW(t.count(1, 4, 0), "[1, 4) = 1, 4, 1 → 1, 4");
    SHOW(t.count(3, 3), "空区間は 0");

    api("【2】 set(i, x) / get(i)", "void / long long", "a[i] を x に変える / a[i]", "O(log^2 N) / O(1)");
    RUN(t.set(5, 0));
    SHOW(t.get(5), "9 を 0 に");
    SHOW(t.query(0, 10), "9 が消えて 6 が記録更新に");

    api("【3】 count_all(h0) / sum_all(h0) / query_all(h0)", "long long / long long / pair", "全体 [0, n) についての同じ値", "O(log N)");
    SHOW(t.count_all(), "全体の記録更新の個数");
    SHOW(t.sum_all(2), "h0 = 2 より大きい記録更新（3, 4, 5, 6）の和");
    SHOW(t.query_all(5), "h0 = 5 → 6 だけ");

    api("【4】 prod(l, r) / max_all() / size()", "long long / long long / int", "区間最大（空なら NEG = LLONG_MIN）/ 全体最大 / 要素数", "O(log N) / O(1) / O(1)");
    SHOW(t.prod(0, 4), "max(3, 1, 4, 1)");
    SHOW(t.prod(2, 2) == PrefixMaxSegTree::NEG, "空区間は NEG");
    SHOW(t.max_all(), "全体の最大");
    SHOW(t.size(), "要素数");
    RUN(PrefixMaxSegTree z(4));
    SHOW(z.count_all(), "長さ 4 で全部 0 → 先頭の 0 だけ記録更新");
    SHOW(z.count_all(0), "h0 = 0 なら真に大きいものがないので 0");
}

}  // namespace pmax_demo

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
    pmax_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    pmax_test::benchmark();    // 速度計測
    pmax_demo::demo();         // 使い方デモ
    return 0;
}
