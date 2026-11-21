// =============================================================================
//  トポロジカル順序（線形拡張）の個数・辞書順 k 番目・各頂点が i 番目に来る順序の数   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  「u は v より前」という制約（辺 u → v）が M 個あるとき、N 個の頂点の並べ方（順列）のうち制約を全部満たすものを数える。
//  bit DP: dp[S] = 集合 S を「先頭から S の頂点だけ」並べる方法の数。S に頂点 v を足せるのは v の前に来るべき頂点が全部 S にあるとき。
//  閉路（自己ループ含む）があると 1 つも並べられないので 0 になる。N ≤ 20 くらい（メモリ 2^N × 8 バイト）。
//    例: 「制約つきの順列の個数」「辞書順で k 番目の順列」「頂点 v が先頭から i 番目になる順列の数」
//
//  機能一覧（頂点は 0 〜 n−1。edges は {u, v}（u が v より前）の vector。多重辺はあってもよい）        計算量
//    count_topological_orders(n, edges)              個数（unsigned long long）。N ≤ 20 なら正確、N ≥ 21 は 2^64 で割った余り  O(2^N N)
//    count_topological_orders_mod(n, edges, mod)     個数を mod で割った余り（1 ≤ mod ≤ 2^63）                      O(2^N N)
//    kth_topological_order(n, edges, k)              辞書順（頂点番号の列として）で k 番目（0 始まり）の順序。         O(2^N N)
//                                                    k が個数以上・閉路があれば nullopt。N ≤ 20 のみ
//    topological_position_counts(n, edges)           cnt[v][i] = 頂点 v が先頭から i 番目（0 始まり）に来る順序の数。N ≤ 20 のみ  O(2^N N)
//
//  注意: N = 20 で 20! ≈ 2.4×10^18 が unsigned long long に収まる（N = 21 から正確に表せない）
//        N が 21 以上のときは count_topological_orders_mod を使う（メモリは N = 22 で 32 MB 程度）
//  速さの目安: N = 22・辺なしで count_topological_orders_mod 約 0.1 秒、N = 20 で kth_topological_order と position_counts は各 約 0.03 秒
//             （実測値は benchmark の出力を参照）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    cto_test::random_test()  … 全順列を調べる愚直解との突き合わせ
//    cto_test::benchmark()    … 速度計測
//    cto_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <functional>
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
namespace cto_internal {
// pre[v] = v より前に来るべき頂点の集合（ビット）
inline std::vector<unsigned> pre_masks(int n, const std::vector<std::pair<int, int>>& edges) {
    std::vector<unsigned> pre(n, 0u);
    for (const auto& e : edges) pre[e.second] |= 1u << e.first;
    return pre;
}
// f[S] = S を先頭から並べる方法の数（mod == 0 のときは 2^64 で割った余り）
inline std::vector<unsigned long long> forward_counts(int n, const std::vector<unsigned>& pre, unsigned long long mod) {
    const unsigned full = (n == 0) ? 0u : (unsigned)((1ull << n) - 1);
    std::vector<unsigned long long> f((size_t)1 << n, 0);
    f[0] = (mod == 1) ? 0 : 1;
    for (unsigned S = 0; S < full; ++S) {
        const unsigned long long x = f[S];
        if (!x) continue;
        for (unsigned rest = ~S & full; rest; rest &= rest - 1) {
            const int v = __builtin_ctz(rest);
            if (pre[v] & ~S) continue;
            unsigned long long& y = f[S | (1u << v)];
            y += x;
            if (mod && y >= mod) y -= mod;
        }
    }
    return f;
}
// g[S] = 先頭が S のとき、残りを並べ終える方法の数（2^64 で割った余り）
inline std::vector<unsigned long long> backward_counts(int n, const std::vector<unsigned>& pre) {
    const unsigned full = (n == 0) ? 0u : (unsigned)((1ull << n) - 1);
    std::vector<unsigned long long> g((size_t)1 << n, 0);
    g[full] = 1;
    for (unsigned S = full; S-- > 0;) {
        unsigned long long s = 0;
        for (unsigned rest = ~S & full; rest; rest &= rest - 1) {
            const int v = __builtin_ctz(rest);
            if (!(pre[v] & ~S)) s += g[S | (1u << v)];
        }
        g[S] = s;
    }
    return g;
}
}  // namespace cto_internal

inline unsigned long long count_topological_orders(int n, const std::vector<std::pair<int, int>>& edges) {
    const auto pre = cto_internal::pre_masks(n, edges);
    const auto f = cto_internal::forward_counts(n, pre, 0);
    return f[f.size() - 1];
}

inline unsigned long long count_topological_orders_mod(int n, const std::vector<std::pair<int, int>>& edges, unsigned long long mod) {
    const auto pre = cto_internal::pre_masks(n, edges);
    const auto f = cto_internal::forward_counts(n, pre, mod);
    return f[f.size() - 1];
}

inline std::optional<std::vector<int>> kth_topological_order(int n, const std::vector<std::pair<int, int>>& edges, unsigned long long k) {
    const auto pre = cto_internal::pre_masks(n, edges);
    const auto g = cto_internal::backward_counts(n, pre);
    if (k >= g[0]) return std::nullopt;  // 閉路があれば g[0] = 0
    std::vector<int> res;
    unsigned S = 0;
    for (int step = 0; step < n; ++step) {
        for (int v = 0; v < n; ++v) {
            if ((S >> v & 1u) || (pre[v] & ~S)) continue;
            const unsigned long long c = g[S | (1u << v)];
            if (k < c) {
                res.push_back(v);
                S |= 1u << v;
                break;
            }
            k -= c;
        }
    }
    return res;
}

inline std::vector<std::vector<unsigned long long>> topological_position_counts(int n, const std::vector<std::pair<int, int>>& edges) {
    const auto pre = cto_internal::pre_masks(n, edges);
    const auto f = cto_internal::forward_counts(n, pre, 0);
    const auto g = cto_internal::backward_counts(n, pre);
    const unsigned full = (n == 0) ? 0u : (unsigned)((1ull << n) - 1);
    std::vector<std::vector<unsigned long long>> cnt(n, std::vector<unsigned long long>(n, 0));
    for (unsigned S = 0; S < full; ++S) {
        if (!f[S]) continue;
        const int pos = __builtin_popcount(S);
        for (unsigned rest = ~S & full; rest; rest &= rest - 1) {
            const int v = __builtin_ctz(rest);
            if (!(pre[v] & ~S)) cnt[v][pos] += f[S] * g[S | (1u << v)];
        }
    }
    return cnt;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace cto_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define CTO_CHECK(...)                                                                                      \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[dp_count_topological] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                   \
        }                                                                                                   \
    } while (0)

using Edges = std::vector<std::pair<int, int>>;

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

typedef unsigned long long U64;

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const U64 mods[] = {1, 2, 3, 7, 998244353, 1000000007, 4000000000000000000ULL, 1ULL << 63};
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 7);
        const int m = (int)rnd(rng, 0, n * 2 + 1);
        const int kind = (int)rnd(rng, 0, 2);  // 0: DAG / 1: 一般（閉路あり得る・自己ループなし） / 2: 自己ループも
        std::vector<int> p(n);
        std::iota(p.begin(), p.end(), 0);
        std::shuffle(p.begin(), p.end(), rng);
        Edges es;
        for (int i = 0; i < m && n > 0; ++i) {
            int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            if (kind == 0) {
                if (a == b) continue;
                if (a > b) std::swap(a, b);
                es.push_back({p[a], p[b]});
            } else {
                if (kind == 1 && a == b) continue;
                es.push_back({a, b});
            }
        }
        // 愚直: 全順列から制約を満たすものを辞書順に集める
        std::vector<std::vector<int>> all;
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        do {
            std::vector<int> pos(n);
            for (int i = 0; i < n; ++i) pos[perm[i]] = i;
            bool ok = true;
            for (const auto& e : es)
                if (pos[e.first] >= pos[e.second]) ok = false;
            if (ok) all.push_back(perm);
        } while (std::next_permutation(perm.begin(), perm.end()));
        const U64 total = all.size();
        CTO_CHECK(count_topological_orders(n, es) == total);
        for (U64 mod : mods) CTO_CHECK(count_topological_orders_mod(n, es, mod) == total % mod);
        for (U64 k = 0; k < total; ++k) {
            const auto r = kth_topological_order(n, es, k);
            CTO_CHECK(r.has_value() && *r == all[k]);
        }
        CTO_CHECK(!kth_topological_order(n, es, total).has_value());
        CTO_CHECK(!kth_topological_order(n, es, total + 5).has_value());
        CTO_CHECK(!kth_topological_order(n, es, ~0ULL).has_value());
        std::vector<std::vector<U64>> cnt(n, std::vector<U64>(n, 0));
        for (const auto& q : all)
            for (int i = 0; i < n; ++i) ++cnt[q[i]][i];
        CTO_CHECK(topological_position_counts(n, es) == cnt);
        cases += 8 + (long long)total + 2;
    }
    // 辺なし: n! と一致（n = 20 まで正確、21 は mod で確認）
    {
        U64 fact = 1;
        for (int n = 1; n <= 20; ++n) {
            fact *= n;
            if (n >= 12 && TEST_SCALE == 1 && n != 14 && n != 16) continue;
            if (n > 17 && TEST_SCALE == 1) continue;
            CTO_CHECK(count_topological_orders(n, Edges{}) == fact);
            CTO_CHECK(count_topological_orders_mod(n, Edges{}, 1000000007ULL) == fact % 1000000007ULL);
            ++cases;
        }
        if (TEST_SCALE > 1) {
            const int n = 21;
            U64 f21 = 1;
            for (int i = 1; i <= n; ++i) f21 = (U64)((unsigned __int128)f21 * i % 998244353ULL);
            CTO_CHECK(count_topological_orders_mod(n, Edges{}, 998244353ULL) == f21);
            ++cases;
        }
        // 鎖（1 通りだけ）・閉路（0 通り）
        const int n = TEST_SCALE == 1 ? 14 : 20;
        Edges chain, cyc;
        for (int i = 0; i + 1 < n; ++i) chain.push_back({i, i + 1});
        cyc = chain;
        cyc.push_back({n - 1, 0});
        CTO_CHECK(count_topological_orders(n, chain) == 1);
        CTO_CHECK(count_topological_orders(n, cyc) == 0);
        const auto k0 = kth_topological_order(n, chain, 0);
        CTO_CHECK(k0.has_value() && (int)k0->size() == n && (*k0)[0] == 0 && (*k0)[n - 1] == n - 1);
        CTO_CHECK(!kth_topological_order(n, chain, 1).has_value());
        CTO_CHECK(!kth_topological_order(n, cyc, 0).has_value());
        // 辺なしの n = 14（または 20）で、k 番目は k 番目の順列
        const auto mid = kth_topological_order(n, Edges{}, 12345);
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        for (int i = 0; i < 12345; ++i) std::next_permutation(perm.begin(), perm.end());
        CTO_CHECK(mid.has_value() && *mid == perm);
        const auto pc = topological_position_counts(n, Edges{});
        U64 fact2 = 1;
        for (int i = 2; i < n; ++i) fact2 *= i;
        CTO_CHECK(pc[3][5] == fact2);  // (n−1)!
        cases += 8;
    }
    std::cout << "[dp_count_topological] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[dp_count_topological] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 16 : 22;
    Edges es;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
            if (rnd(rng, 0, 9) == 0) es.push_back({i, j});
    auto t0 = std::chrono::steady_clock::now();
    const U64 c = count_topological_orders_mod(N, es, 998244353);
    std::cout << "[dp_count_topological] benchmark: count_topological_orders_mod  N=" << N << " M=" << es.size() << "  " << elapsed_ms(t0) << " ms  (check "
              << c % 1000 << ")\n";
    t0 = std::chrono::steady_clock::now();
    const U64 c2 = count_topological_orders(N, Edges{});
    std::cout << "[dp_count_topological] benchmark: count_topological_orders（辺なし）  " << elapsed_ms(t0) << " ms  (check " << c2 % 1000 << ")\n";
    const int N2 = TEST_SCALE == 1 ? 14 : 20;
    Edges es2;
    for (int i = 0; i < N2; ++i)
        for (int j = i + 1; j < N2; ++j)
            if (rnd(rng, 0, 14) == 0) es2.push_back({i, j});
    t0 = std::chrono::steady_clock::now();
    const auto k = kth_topological_order(N2, es2, 0);
    std::cout << "[dp_count_topological] benchmark: kth_topological_order  N=" << N2 << " M=" << es2.size() << "  " << elapsed_ms(t0) << " ms  (check "
              << (k ? (*k)[0] : -1) << ")\n";
    t0 = std::chrono::steady_clock::now();
    const auto pc = topological_position_counts(N2, es2);
    std::cout << "[dp_count_topological] benchmark: topological_position_counts  " << elapsed_ms(t0) << " ms  (check " << pc[0][0] % 1000 << ")\n";
}

}  // namespace cto_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace cto_demo {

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
#define SHOW(expr, comment) cto_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    cto_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("トポロジカル順序の個数（dp_count_topological） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  count_topological_orders / count_topological_orders_mod / kth_topological_order / topological_position_counts\n";

    std::vector<std::pair<int, int>> es = {{0, 1}, {0, 2}, {1, 3}, {2, 3}};
    note("es = " + to_s(es) + "   （0 が先頭、3 が最後、1 と 2 はどちらが先でもよい）");

    api("【1】 count_topological_orders(n, edges)", "unsigned long long", "制約を満たす並べ方の個数（N ≤ 20 で正確。閉路があれば 0）", "O(2^N N)");
    SHOW(count_topological_orders(4, es), "0 1 2 3 と 0 2 1 3 の 2 通り");
    std::vector<std::pair<int, int>> none;
    SHOW(count_topological_orders(5, none), "制約なしは 5! = 120");
    std::vector<std::pair<int, int>> cyc = {{0, 1}, {1, 2}, {2, 0}};
    SHOW(count_topological_orders(3, cyc), "閉路があるので 0");

    api("【2】 count_topological_orders_mod(n, edges, mod)", "unsigned long long", "個数を mod で割った余り（1 ≤ mod ≤ 2^63）。N ≥ 21 のときはこちら", "O(2^N N)");
    SHOW(count_topological_orders_mod(5, none, 7), "120 mod 7");
    SHOW(count_topological_orders_mod(21, none, 998244353), "21! mod 998244353");

    api("【3】 kth_topological_order(n, edges, k)", "optional<vector<int>>", "辞書順（頂点番号の列として）で k 番目（0 始まり）の並べ方。範囲外・閉路なら nullopt（N ≤ 20）", "O(2^N N)");
    SHOW(kth_topological_order(4, es, 0), "辞書順で最小");
    SHOW(kth_topological_order(4, es, 1), "");
    SHOW(kth_topological_order(4, es, 2), "個数は 2 通りなので範囲外");
    SHOW(kth_topological_order(3, none, 3), "3 番目（0 始まり）の順列");

    api("【4】 topological_position_counts(n, edges)", "vector<vector<unsigned long long>>", "cnt[v][i] = 頂点 v が先頭から i 番目（0 始まり）に来る並べ方の数（N ≤ 20）", "O(2^N N)");
    SHOW(topological_position_counts(4, es), "頂点 0 は必ず 0 番目、頂点 1・2 は 1 番目か 2 番目が 1 通りずつ");
    SHOW(topological_position_counts(3, none), "制約なしならすべて 2");
}

}  // namespace cto_demo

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
    cto_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    cto_test::benchmark();    // 速度計測
    cto_demo::demo();         // 使い方デモ
    return 0;
}
