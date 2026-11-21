// =============================================================================
//  Linear RMQ（前処理 O(N)・クエリ O(1) の区間最小・最大：64 個ずつのブロック＋ブロック間の Sparse Table＋ブロック内のビットマスク）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  配列を 64 個ずつのブロックに分け、ブロック内は「各位置までの単調スタック」を 64 ビットのビットマスクで持ち、
//  ブロックの最小どうしだけ Sparse Table（要素数 N / 64 なので小さい）に載せる。通常の Sparse Table（O(N log N) 時間・メモリ）より
//  前処理とメモリが軽く、クエリは O(1) のまま。最小値が複数あるときは位置が最も左のものを返す
//    例: 区間の最小（最大）の位置を何度も聞く問題、Cartesian Tree・LCA（Euler Tour + RMQ）・Suffix Array の LCP の最小
//
//  機能一覧（区間は半開区間 [l, r)、0 ≤ l < r ≤ N。T は値の型、Cmp は比較関数）                       計算量
//    LinearRmqMin<T> rmq(a) / LinearRmqMax<T> rmq(a)   a から作る（Min は最小、Max は最大）                  O(N)
//    LinearRmq<T, Cmp> rmq(a)                          Cmp(x, y) が真のとき x の方が「良い」（既定 std::less → 最小）  O(N)
//    rmq.query_index(l, r)                             [l, r) で最良の値の位置（同値なら最も左）                    O(1)
//    rmq.query(l, r)                                   [l, r) の最良の値（Min なら最小値）                          O(1)
//    rmq.size() / rmq[i]                               要素数 / 元の配列の i 番目                                  O(1)
//
//  注意: l < r（空の区間は不可。違反すると止まる）。T は int / long long / double / pair など < で比べられるもの
//        a のコピーを内部で持つ。メモリは 8 バイト × N（ビットマスク）＋ T × N ＋ 小さな表
//  速さの目安: N = 2×10^5・クエリ 2×10^6 回で 構築 約 4 ms + クエリ 約 45〜55 ms（普通の Sparse Table は 構築 約 8 ms + クエリ 約 25 ms）。N = 5×10^6 では 構築 約 90 ms + クエリ 約 100〜120 ms（Sparse Table は 構築 約 300 ms + クエリ 約 40 ms で、表が約 400 MB になる）。
//        クエリ単体は Sparse Table の方が約 1.5〜2.5 倍速いので、N が小さい・クエリがとても多いなら Sparse Table、N が大きい・構築とメモリを軽くしたいならこちら
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    rmq_test::random_test()  … 全部の (l, r) を愚直解と突き合わせる
//    rmq_test::benchmark()    … 速度計測（普通の Sparse Table と比較）
//    rmq_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
template <class T, class Cmp = std::less<T>>
struct LinearRmq {
    LinearRmq() : n_(0) {}
    explicit LinearRmq(const std::vector<T>& a, Cmp cmp = Cmp()) : a_(a), cmp_(cmp) {
        n_ = (int)a_.size();
        mask_.assign(n_, 0ULL);
        const int nb = (n_ + 63) >> 6;
        std::vector<int> bi(nb);  // ブロックごとの最良の位置
        for (int b = 0; b < nb; ++b) {
            const int s = b << 6, e = std::min(n_, s + 64);
            unsigned long long cur = 0;  // s..i のうち「それより右に厳密に良い値がない」位置の集合
            for (int i = s; i < e; ++i) {
                while (cur && cmp_(a_[i], a_[s + 63 - __builtin_clzll(cur)])) cur ^= 1ULL << (63 - __builtin_clzll(cur));
                cur |= 1ULL << (i - s);
                mask_[i] = cur;
            }
            bi[b] = s + __builtin_ctzll(cur);
        }
        sp_.push_back(bi);
        for (int k = 1; (1 << k) <= nb; ++k) {
            const auto& p = sp_[k - 1];
            std::vector<int> c(nb - (1 << k) + 1);
            for (int i = 0; i < (int)c.size(); ++i) c[i] = better(p[i], p[i + (1 << (k - 1))]);
            sp_.push_back(std::move(c));
        }
    }
    int query_index(int l, int r) const {
        if (!(0 <= l && l < r && r <= n_)) fail();
        const int bl = l >> 6, br = (r - 1) >> 6;
        if (bl == br) return in_block(l, r - 1);
        int res = in_block(l, (bl << 6) + 63);
        if (bl + 1 < br) {
            const int len = br - bl - 1, k = 31 - __builtin_clz(len);
            res = better(res, better(sp_[k][bl + 1], sp_[k][br - (1 << k)]));
        }
        return better(res, in_block(br << 6, r - 1));
    }
    T query(int l, int r) const { return a_[query_index(l, r)]; }
    int size() const { return n_; }
    const T& operator[](int i) const { return a_[i]; }

   private:
    int n_;
    std::vector<T> a_;
    Cmp cmp_;
    std::vector<unsigned long long> mask_;  // mask_[i] = i のブロック内で、i までの単調スタック（ビット j = ブロック先頭から j 番目）
    std::vector<std::vector<int>> sp_;      // ブロックごとの最良の位置の Sparse Table
    [[noreturn]] static void fail() {
        std::cerr << "LinearRmq: 区間が不正（0 <= l < r <= N が必要）\n";
        std::abort();
    }
    // 位置 x（左）と y（右）のうち良い方。同値なら左
    int better(int x, int y) const { return cmp_(a_[y], a_[x]) ? y : x; }
    // 同じブロック内の閉区間 [l, i] の最良の位置
    int in_block(int l, int i) const { return (i & ~63) + __builtin_ctzll(mask_[i] & (~0ULL << (l & 63))); }
};
template <class T>
using LinearRmqMin = LinearRmq<T, std::less<T>>;
template <class T>
using LinearRmqMax = LinearRmq<T, std::greater<T>>;
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace rmq_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define RMQ_CHECK(...)                                                                                \
    do {                                                                                              \
        if (!(__VA_ARGS__)) {                                                                         \
            std::cerr << "[ds_linear_rmq] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                             \
        }                                                                                             \
    } while (0)

using ll = long long;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 愚直解: 最も左の最良の位置
template <class T, class Cmp>
static int naive_index(const std::vector<T>& a, int l, int r, Cmp cmp) {
    int best = l;
    for (int i = l + 1; i < r; ++i)
        if (cmp(a[i], a[best])) best = i;
    return best;
}

template <class T, class Cmp>
static long long check_all(const std::vector<T>& a, Cmp cmp, bool all_pairs, std::mt19937_64& rng) {
    long long cases = 0;
    LinearRmq<T, Cmp> rmq(a, cmp);
    const int n = (int)a.size();
    RMQ_CHECK(rmq.size() == n);
    if (all_pairs) {
        for (int l = 0; l < n; ++l)
            for (int r = l + 1; r <= n; ++r) {
                const int e = naive_index(a, l, r, cmp);
                RMQ_CHECK(rmq.query_index(l, r) == e);
                RMQ_CHECK(!cmp(rmq.query(l, r), a[e]) && !cmp(a[e], rmq.query(l, r)));
                ++cases;
            }
    } else {
        for (int t = 0; t < 3000; ++t) {
            int l = (int)rnd(rng, 0, n - 1), r = (int)rnd(rng, 0, n - 1);
            if (l > r) std::swap(l, r);
            ++r;
            if (t % 3 == 0) r = std::min(n, l + (int)rnd(rng, 1, 200));  // 短い区間
            RMQ_CHECK(rmq.query_index(l, r) == naive_index(a, l, r, cmp));
            ++cases;
        }
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    const int sizes[] = {1, 2, 3, 5, 31, 63, 64, 65, 66, 100, 127, 128, 129, 191, 192, 193, 250, 513, 700};
    for (int n : sizes) {
        for (int it = 0; it < 4 * (n > 200 ? 1 : TEST_SCALE); ++it) {
            const int mode = it % 4;  // 0: 小さい値域（同値が多い）/ 1: 広い値域 / 2: 単調増加 / 3: 単調減少 or 全部同じ
            std::vector<ll> a(n);
            for (int i = 0; i < n; ++i) {
                if (mode == 0) a[i] = rnd(rng, -3, 3);
                else if (mode == 1) a[i] = rnd(rng, LLONG_MIN, LLONG_MAX);
                else if (mode == 2) a[i] = i / 2;
                else a[i] = (it / 4) % 2 ? -i : 7;
            }
            cases += check_all(a, std::less<ll>(), true, rng);
            cases += check_all(a, std::greater<ll>(), true, rng);
            // 自前の比較関数（絶対値で比べる）
            auto by_abs = [](ll x, ll y) { return (x < 0 ? -(__int128)x : (__int128)x) < (y < 0 ? -(__int128)y : (__int128)y); };
            cases += check_all(a, by_abs, true, rng);
        }
    }
    // 大きめ（ランダムな区間）
    for (int n : {1000, 4097, 20000, 100003}) {
        for (int mode = 0; mode < 3; ++mode) {
            std::vector<int> a(n);
            for (int i = 0; i < n; ++i) a[i] = mode == 0 ? (int)rnd(rng, 0, 5) : mode == 1 ? (int)rnd(rng, -1000000000, 1000000000) : (int)(i % 97);
            cases += check_all(a, std::less<int>(), false, rng);
            cases += check_all(a, std::greater<int>(), false, rng);
        }
    }
    // pair（比べられる型）と double
    {
        std::vector<std::pair<int, int>> a(300);
        for (int i = 0; i < 300; ++i) a[i] = {(int)rnd(rng, 0, 4), (int)rnd(rng, 0, 4)};
        cases += check_all(a, std::less<std::pair<int, int>>(), true, rng);
        std::vector<double> d(300);
        for (int i = 0; i < 300; ++i) d[i] = (double)rnd(rng, -5, 5) / 2;
        cases += check_all(d, std::less<double>(), true, rng);
    }
    // 空の配列は作れる（size 0）
    {
        LinearRmqMin<int> e((std::vector<int>()));
        RMQ_CHECK(e.size() == 0);
        LinearRmqMax<int> d;
        RMQ_CHECK(d.size() == 0);
        ++cases;
    }
    std::cout << "[ds_linear_rmq] random_test: OK (" << cases << " cases)\n";
}

// 比較用: 普通の Sparse Table（値を持つ）
struct PlainSparse {
    std::vector<std::vector<int>> t;
    explicit PlainSparse(const std::vector<int>& a) {
        t.push_back(a);
        for (int k = 1; (1 << k) <= (int)a.size(); ++k) {
            std::vector<int> c(a.size() - (1 << k) + 1);
            for (size_t i = 0; i < c.size(); ++i) c[i] = std::min(t[k - 1][i], t[k - 1][i + (1 << (k - 1))]);
            t.push_back(std::move(c));
        }
    }
    int query(int l, int r) const {
        const int k = 31 - __builtin_clz(r - l);
        return std::min(t[k][l], t[k][r - (1 << k)]);
    }
};

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_linear_rmq] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    for (int N : {200000, 5000000}) {
        const int n = TEST_SCALE == 1 ? std::min(N, 20000) : N;
        const int Q = TEST_SCALE == 1 ? 20000 : 2000000;
        std::vector<int> a(n);
        for (auto& x : a) x = (int)rnd(rng, 0, 1000000000);
        std::vector<int> L(Q), R(Q);
        for (int i = 0; i < Q; ++i) {
            int l = (int)rnd(rng, 0, n - 1), r = (int)rnd(rng, 0, n - 1);
            if (l > r) std::swap(l, r);
            L[i] = l, R[i] = r + 1;
        }
        auto t0 = std::chrono::steady_clock::now();
        LinearRmqMin<int> rmq(a);
        const ll b1 = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        ll s1 = 0;
        for (int i = 0; i < Q; ++i) s1 += rmq.query(L[i], R[i]);
        const ll q1 = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        PlainSparse sp(a);
        const ll b2 = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        ll s2 = 0;
        for (int i = 0; i < Q; ++i) s2 += sp.query(L[i], R[i]);
        const ll q2 = elapsed_ms(t0);
        RMQ_CHECK(s1 == s2);
        std::cout << "[ds_linear_rmq] benchmark: N = " << n << ", Q = " << Q << "  LinearRmq 構築 " << b1 << " ms + クエリ " << q1
                  << " ms / 普通の Sparse Table 構築 " << b2 << " ms + クエリ " << q2 << " ms  (check " << s1 % 1000 << ")\n";
    }
}

}  // namespace rmq_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace rmq_demo {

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
#define SHOW(expr, comment) rmq_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    rmq_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Linear RMQ（ds_linear_rmq） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  LinearRmqMin<T> / LinearRmqMax<T> / LinearRmq<T, Cmp> rmq(a): query_index / query / size / operator[]\n";

    api("【1】 query(l, r) / query_index(l, r)", "T / int", "[l, r) の最小値 / その位置（同値なら最も左）", "O(1)");
    RUN(std::vector<int> a = {5, 2, 8, 2, 9, 1, 7});
    RUN(LinearRmqMin<int> rmq(a));
    SHOW(rmq.query(0, 5), "a[0..4] の最小");
    SHOW(rmq.query_index(0, 5), "2 が 2 か所ある → 左の位置 1");
    SHOW(rmq.query_index(2, 5), "8, 2, 9 → 位置 3");
    SHOW(rmq.query(0, 7), "全体");
    SHOW(rmq.query_index(6, 7), "長さ 1");

    api("【2】 LinearRmqMax / 比較関数を渡す LinearRmq<T, Cmp>", "—", "最大値を答える / Cmp(x, y) が真なら x の方が良い（std::greater なら最大）", "O(N) で構築");
    RUN(LinearRmqMax<int> mx(a));
    SHOW(mx.query(0, 7), "最大");
    SHOW(mx.query_index(0, 4), "a[0..3] の最大 8 の位置");
    RUN(LinearRmq<int, std::greater<int>> mx2(a));
    SHOW(mx2.query(2, 7), "LinearRmqMax<int> と同じ");

    api("【3】 size() / operator[]", "int / const T&", "要素数 / 元の配列の i 番目", "O(1)");
    SHOW(rmq.size(), "");
    SHOW(rmq[2], "");

    api("【4】 長い配列（64 個ずつのブロックをまたぐ）", "—", "ブロックの境界をまたぐ区間も同じ O(1)", "O(1)");
    {
        std::vector<long long> big(1000);
        for (int i = 0; i < 1000; ++i) big[i] = (long long)(i * 37 % 101) - 50;
        LinearRmqMin<long long> r(big);
        note("big[i] = (37 i mod 101) − 50（1000 個）");
        note("query_index(10, 990) = " + to_s(r.query_index(10, 990)) + ", 値 " + to_s(r.query(10, 990)));
    }
}

}  // namespace rmq_demo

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
    rmq_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    rmq_test::benchmark();    // 速度計測
    rmq_demo::demo();         // 使い方デモ
    return 0;
}
