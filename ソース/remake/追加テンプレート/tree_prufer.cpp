// =============================================================================
//  Prüfer 列（木 ⇔ Prüfer 列の相互変換・ラベル付き木の数え上げ・一様ランダムな木）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点 0..N−1 の木（辺 N−1 本）と、長さ N−2 の数列（Prüfer 列。要素は 0..N−1）が 1 対 1 に対応する。
//  木を数列に直す・数列から木を作る、次数を指定した木の数を数える、一様ランダムな木を作る、に使う。
//    例: 「次数列を指定した木の数」「森（指定した頂点がそれぞれ別の木の根）の数」「ランダムな木の生成器」
//
//  機能一覧（頂点は 0 始まり。辺は std::pair<int, int>）                                       計算量
//    prufer_encode(edges, N)               木の辺リスト → Prüfer 列（N ≤ 2 なら空）                  O(N)
//    prufer_decode(code)                   Prüfer 列 → 木の辺リスト（頂点数 N = code.size() + 2、辺 N−1 本）  O(N)
//    prufer_tree_count(N, mod)             N 頂点のラベル付き木の数 N^{N−2} mod p（N = 0 なら 0）        O(log N)
//    prufer_count_with_degrees(deg, mod)   各頂点 i の次数が deg[i] の木の数 (N−2)! / Π(deg[i]−1)! mod p   O(N + N log p)
//    prufer_count_root_degree(N, k, mod)   頂点 0 の次数が k の木の数 C(N−2, k−1)(N−1)^{N−k−1} mod p      O(N + log N)
//    prufer_count_forest(N, k, mod)        指定した k 頂点がそれぞれ別の木の根になる森の数 k·N^{N−k−1} mod p  O(log N)
//    prufer_random_tree(N, rng)            一様ランダムなラベル付き木の辺リスト（rng は std::mt19937_64、N ≥ 2）  O(N)
//
//  注意: 頂点は 0 始まり（問題文が 1 始まりなら入力時に −1 する。問題文の「頂点 1」は頂点 0）。
//        mod 付きの数え上げは mod が素数で N < mod（階乗の逆元を使う）。prufer_tree_count は素数でなくてもよい。
//        prufer_encode は入力が木（連結・閉路なし・辺 N−1 本）であること。違うと結果は不正。
//        prufer_decode は code の要素が 0..N−1 であること。
//        mod の積は __int128 で計算する（mod は 10^18 程度まで）。
//  速さの目安: N = 2×10^5 の木 1 本の encode と decode で 約 20 ms（benchmark で実測・Release）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    prufer_test::random_test()  … N ≤ 7 は全部の木（全部の Prüfer 列）を列挙し、数え上げ公式と全探索を比べる。大きい N は乱数で比べる
//    prufer_test::benchmark()    … 速度計測
//    prufer_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace prufer_internal {
inline long long mulmod(long long a, long long b, long long m) { return (long long)((__int128)a * b % m); }
inline long long powmod(long long a, long long e, long long m) {
    long long r = 1 % m;
    a %= m;
    while (e > 0) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
}  // namespace prufer_internal

// 木の辺リスト → Prüfer 列（N ≤ 2 なら空）。葉のうち最小のものを外し、その隣を書く
// XOR で隣接頂点の和を持つので、各葉の隣を O(1) で取れる。最小の葉は単調に動かす
inline std::vector<int> prufer_encode(const std::vector<std::pair<int, int>>& edges, int n) {
    std::vector<int> code;
    if (n <= 2) return code;
    std::vector<int> deg(n, 0), xr(n, 0);
    for (const auto& [u, v] : edges) {
        deg[u]++;
        deg[v]++;
        xr[u] ^= v;
        xr[v] ^= u;
    }
    code.reserve(n - 2);
    int ptr = 0;
    while (deg[ptr] != 1) ++ptr;
    int leaf = ptr;
    for (int step = 0; step < n - 2; ++step) {
        const int nb = xr[leaf];  // 葉の唯一の隣
        code.push_back(nb);
        xr[nb] ^= leaf;
        deg[nb]--;
        if (deg[nb] == 1 && nb < ptr) {
            leaf = nb;  // 新しい葉が今の最小の葉より小さいので、すぐ次に外す
        } else {
            do {
                ++ptr;
            } while (deg[ptr] != 1);
            leaf = ptr;
        }
    }
    return code;
}

// Prüfer 列 → 木の辺リスト（頂点は 0..N−1、N = code.size() + 2、辺は N−1 本）
inline std::vector<std::pair<int, int>> prufer_decode(const std::vector<int>& code) {
    const int n = (int)code.size() + 2;
    std::vector<std::pair<int, int>> edges;
    edges.reserve(n - 1);
    std::vector<int> deg(n, 1);
    for (int c : code) deg[c]++;
    int ptr = 0;
    while (deg[ptr] != 1) ++ptr;
    int leaf = ptr;
    for (int c : code) {
        edges.emplace_back(leaf, c);
        deg[c]--;
        if (deg[c] == 1 && c < ptr) {
            leaf = c;
        } else {
            do {
                ++ptr;
            } while (deg[ptr] != 1);
            leaf = ptr;
        }
    }
    edges.emplace_back(leaf, n - 1);
    return edges;
}

// N 頂点のラベル付き木の数 N^{N−2} mod p（N = 0 なら 0、N = 1, 2 なら 1）
inline long long prufer_tree_count(int n, long long mod) {
    if (n <= 0) return 0;
    if (n <= 2) return 1 % mod;
    return prufer_internal::powmod(n, n - 2, mod);
}

// 各頂点 i の次数が deg[i] の木の数 (N−2)! / Π (deg[i] − 1)! mod p（mod は素数で N < mod。和が 2(N−1) でなければ 0）
inline long long prufer_count_with_degrees(const std::vector<int>& deg, long long mod) {
    const int n = (int)deg.size();
    if (n == 0) return 0;
    if (n == 1) return deg[0] == 0 ? 1 % mod : 0;
    long long sum = 0;
    for (int d : deg) {
        if (d < 1) return 0;
        sum += d;
    }
    if (sum != 2LL * (n - 1)) return 0;
    std::vector<long long> fact(n, 1);
    for (int i = 1; i < n; ++i) fact[i] = prufer_internal::mulmod(fact[i - 1], i, mod);
    long long res = fact[n - 2];
    for (int d : deg) res = prufer_internal::mulmod(res, prufer_internal::powmod(fact[d - 1], mod - 2, mod), mod);
    return res;
}

// 頂点 0 の次数が k の木の数 C(N−2, k−1)·(N−1)^{N−k−1} mod p（mod は素数で N < mod）
inline long long prufer_count_root_degree(int n, int k, long long mod) {
    if (n <= 0) return 0;
    if (n == 1) return k == 0 ? 1 % mod : 0;
    if (k < 1 || k > n - 1) return 0;
    std::vector<long long> fact(n, 1);
    for (int i = 1; i < n; ++i) fact[i] = prufer_internal::mulmod(fact[i - 1], i, mod);
    const long long inv_denominator = prufer_internal::powmod(
        prufer_internal::mulmod(fact[k - 1], fact[n - k - 1], mod), mod - 2, mod);
    const long long binom = prufer_internal::mulmod(fact[n - 2], inv_denominator, mod);  // C(N−2, k−1)
    return prufer_internal::mulmod(binom, prufer_internal::powmod(n - 1, n - k - 1, mod), mod);
}

// 指定した k 頂点がそれぞれ別の木の根になる、N 頂点の森（成分数 k）の数 k·N^{N−k−1} mod p（1 ≤ k ≤ N）
inline long long prufer_count_forest(int n, int k, long long mod) {
    if (n <= 0 || k < 1 || k > n) return 0;
    if (k == n) return 1 % mod;
    return prufer_internal::mulmod(k % mod, prufer_internal::powmod(n, n - k - 1, mod), mod);
}

// 一様ランダムなラベル付き木の辺リスト（N ≥ 2 は一様。Prüfer 列を一様に選んで decode する）
inline std::vector<std::pair<int, int>> prufer_random_tree(int n, std::mt19937_64& rng) {
    if (n <= 1) return {};
    std::vector<int> code(n - 2);
    for (int& c : code) c = (int)(rng() % (unsigned long long)n);
    return prufer_decode(code);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace prufer_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define PR_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[tree_prufer] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

using ll = long long;
[[maybe_unused]] static const ll MOD = 1000000007LL;

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 辺リストが n 頂点の木か（辺 n−1 本・範囲内・閉路なし）
[[maybe_unused]] static bool is_tree(const std::vector<std::pair<int, int>>& e, int n) {
    if ((int)e.size() != n - 1) return false;
    std::vector<int> p(n);
    for (int i = 0; i < n; ++i) p[i] = i;
    auto root_of = [&](int x) {
        while (p[x] != x) {
            p[x] = p[p[x]];
            x = p[x];
        }
        return x;
    };
    for (const auto& [u, v] : e) {
        if (u < 0 || v < 0 || u >= n || v >= n) return false;
        const int a = root_of(u), b = root_of(v);
        if (a == b) return false;
        p[a] = b;
    }
    return true;
}

// 愚直な Prüfer 列: 最小の葉を毎回線形探索して外す O(N^2)
[[maybe_unused]] static std::vector<int> naive_encode(const std::vector<std::pair<int, int>>& e, int n) {
    std::vector<std::vector<int>> adj(n, std::vector<int>(n, 0));
    std::vector<int> deg(n, 0);
    for (const auto& [u, v] : e) {
        adj[u][v] = adj[v][u] = 1;
        deg[u]++;
        deg[v]++;
    }
    std::vector<bool> alive(n, true);
    std::vector<int> code;
    for (int s = 0; s < n - 2; ++s) {
        int leaf = -1;
        for (int i = 0; i < n && leaf < 0; ++i)
            if (alive[i] && deg[i] == 1) leaf = i;
        int nb = -1;
        for (int j = 0; j < n && nb < 0; ++j)
            if (alive[j] && adj[leaf][j]) nb = j;
        code.push_back(nb);
        alive[leaf] = false;
        adj[leaf][nb] = adj[nb][leaf] = 0;
        deg[leaf] = 0;
        deg[nb]--;
    }
    return code;
}

// 辺を (小, 大) にして並べ替える（木の同一性の比較用）
[[maybe_unused]] static std::vector<std::pair<int, int>> normalized(std::vector<std::pair<int, int>> e) {
    for (auto& [u, v] : e)
        if (u > v) std::swap(u, v);
    std::sort(e.begin(), e.end());
    return e;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // [1] N ≤ 7: 全部の Prüfer 列（= 全部の木）を列挙する
    for (int n = 2; n <= 7; ++n) {
        ll total = 1;
        for (int i = 0; i < n - 2; ++i) total *= n;
        std::set<std::vector<std::pair<int, int>>> trees;
        std::map<std::vector<int>, ll> deg_count;  // 次数列 → その次数列の木の数（全探索）
        std::vector<int> code(n - 2);
        for (ll idx = 0; idx < total; ++idx) {
            ll x = idx;
            for (int i = 0; i < n - 2; ++i) {
                code[i] = (int)(x % n);
                x /= n;
            }
            const auto e = prufer_decode(code);
            PR_CHECK(is_tree(e, n));
            PR_CHECK(prufer_encode(e, n) == code);
            PR_CHECK(naive_encode(e, n) == code);
            trees.insert(normalized(e));
            std::vector<int> deg(n, 1);
            for (int c : code) deg[c]++;
            deg_count[deg]++;
            cases += 3;
        }
        PR_CHECK((ll)trees.size() == prufer_tree_count(n, MOD));  // 木は全部で N^{N−2} 通り、すべて異なる
        ++cases;
        // 次数列ごとの数: 全探索と公式
        for (const auto& [deg, cnt] : deg_count) {
            PR_CHECK(prufer_count_with_degrees(deg, MOD) == cnt % MOD);
            std::vector<int> bad = deg;
            bad[0]++;  // 和が合わないなら 0
            PR_CHECK(prufer_count_with_degrees(bad, MOD) == 0);
            cases += 2;
        }
        // 頂点 0 の次数 k の木の数: 全探索と公式（k = 0 と k = N は 0）
        for (int k = 0; k <= n; ++k) {
            ll brute = 0;
            for (const auto& [deg, cnt] : deg_count)
                if (deg[0] == k) brute += cnt;
            PR_CHECK(prufer_count_root_degree(n, k, MOD) == brute % MOD);
            ++cases;
        }
    }

    // [2] 森: N 頂点と追加の頂点 N からなる木で、頂点 N の隣接集合 R を数える（R が森の根の集合になる）
    for (int n = 1; n <= 5; ++n) {
        const int m = n + 1;
        ll total = 1;
        for (int i = 0; i < m - 2; ++i) total *= m;
        std::vector<ll> cnt(1 << n, 0);
        std::vector<int> code(m - 2);
        for (ll idx = 0; idx < total; ++idx) {
            ll x = idx;
            for (int i = 0; i < m - 2; ++i) {
                code[i] = (int)(x % m);
                x /= m;
            }
            int mask = 0;
            for (const auto& [u, v] : prufer_decode(code)) {
                if (u == n && v < n) mask |= 1 << v;
                if (v == n && u < n) mask |= 1 << u;
            }
            cnt[mask]++;
        }
        for (int mask = 1; mask < (1 << n); ++mask) {
            const int k = __builtin_popcount((unsigned)mask);
            PR_CHECK(cnt[mask] % MOD == prufer_count_forest(n, k, MOD));
            ++cases;
        }
    }

    // [3] 境界: 木の数・根の次数・森の数の端の値
    PR_CHECK(prufer_tree_count(0, MOD) == 0);
    PR_CHECK(prufer_tree_count(1, MOD) == 1);
    PR_CHECK(prufer_tree_count(2, MOD) == 1);
    PR_CHECK(prufer_count_root_degree(1, 0, MOD) == 1);
    PR_CHECK(prufer_count_root_degree(1, 1, MOD) == 0);
    PR_CHECK(prufer_count_root_degree(3, 1, MOD) == 2);  // 0 が葉の 3 頂点の木は 2 通り
    PR_CHECK(prufer_count_forest(3, 3, MOD) == 1);
    PR_CHECK(prufer_encode({{0, 1}}, 2).empty());
    PR_CHECK(prufer_decode({}).size() == 1);
    cases += 9;

    // [4] 大きい N の木の数（mod 付き）と、乱数の木の検査
    for (int n = 0; n <= 40; ++n) {
        ll naive = (n == 0) ? 0 : 1;
        for (int i = 0; i < n - 2; ++i) naive = naive * n % MOD;
        if (n <= 2) naive = (n == 0) ? 0 : 1;
        PR_CHECK(prufer_tree_count(n, MOD) == naive);
        ++cases;
    }
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 60);
        const auto e = prufer_random_tree(n, rng);
        PR_CHECK(is_tree(e, n));
        const auto code = prufer_encode(e, n);
        PR_CHECK((int)code.size() == n - 2);
        PR_CHECK(naive_encode(e, n) == code);
        PR_CHECK(normalized(prufer_decode(code)) == normalized(e));
        cases += 4;
    }

    // [5] 一様性: N = 4 の木は 16 通り。16000 回作って、どれも 1000 回前後になるか（±300 以内）
    {
        std::map<std::vector<std::pair<int, int>>, int> hist;
        for (int it = 0; it < 16000; ++it) hist[normalized(prufer_random_tree(4, rng))]++;
        PR_CHECK(hist.size() == 16);
        for (const auto& [t, c] : hist) PR_CHECK(c >= 700 && c <= 1300);
        cases += 16000;
    }

    std::cout << "[tree_prufer] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[tree_prufer] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    const auto e = prufer_random_tree(N, rng);
    const auto t0 = std::chrono::steady_clock::now();
    const auto code = prufer_encode(e, N);
    const auto back = prufer_decode(code);
    const long long ms = elapsed_ms(t0);
    PR_CHECK(normalized(back) == normalized(e));
    std::cout << "[tree_prufer] benchmark: N = " << N << " の木 1 本を encode + decode で " << ms << " ms\n";
}

}  // namespace prufer_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace prufer_demo {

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
#define SHOW(expr, comment) prufer_demo::show(#expr, (expr), comment)
#define RUN(...)                   \
    prufer_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

[[maybe_unused]] static const long long MOD = 1000000007LL;

static void demo() {
    banner("Prüfer 列（tree_prufer） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  prufer_encode / prufer_decode / prufer_tree_count / prufer_count_with_degrees\n"
              << "  prufer_count_root_degree / prufer_count_forest / prufer_random_tree\n";

    api("【1】 prufer_encode(edges, N)", "vector<int>", "木の辺リスト → Prüfer 列（長さ N−2）。最小の葉を外し、その隣を書く", "O(N)");
    RUN(std::vector<std::pair<int, int>> tree = {{0, 3}, {1, 3}, {2, 3}, {3, 4}, {4, 5}});
    note("頂点 0..5。辺は 0-3, 1-3, 2-3, 3-4, 4-5");
    RUN(std::vector<int> code = prufer_encode(tree, 6));
    SHOW(code, "長さ 6 − 2 = 4");

    api("【2】 prufer_decode(code)", "vector<pair<int,int>>", "Prüfer 列 → 木の辺リスト（頂点数は code の長さ + 2、辺は頂点数 − 1 本）", "O(N)");
    RUN(auto back = prufer_decode(code));
    SHOW(back, "上の木に戻る（辺の順番は違ってよい）");

    api("【3】 prufer_tree_count(N, mod)", "long long", "N 頂点のラベル付き木の数 N^(N−2) mod p", "O(log N)");
    SHOW(prufer_tree_count(5, MOD), "5^3 = 125");

    api("【4】 prufer_count_with_degrees(deg, mod)", "long long", "各頂点の次数を指定したときの木の数 (N−2)! / Π(次数−1)! mod p（次数の和は 2(N−1)）", "O(N + N log p)");
    RUN(std::vector<int> deg = {1, 3, 1, 2, 1});
    SHOW(prufer_count_with_degrees(deg, MOD), "3! / (0!·2!·0!·1!·0!) = 3");

    api("【5】 prufer_count_root_degree(N, k, mod)", "long long", "頂点 0 の次数が k の木の数 C(N−2, k−1)·(N−1)^(N−k−1) mod p", "O(N + log N)");
    note("問題文の「頂点 1」は、0 始まりでは頂点 0");
    SHOW(prufer_count_root_degree(5, 2, MOD), "C(3,1)·4^2 = 48");

    api("【6】 prufer_count_forest(N, k, mod)", "long long", "指定した k 頂点がそれぞれ別の木の根になる森の数 k·N^(N−k−1) mod p", "O(log N)");
    SHOW(prufer_count_forest(5, 2, MOD), "2·5^2 = 50");

    api("【7】 prufer_random_tree(N, rng)", "vector<pair<int,int>>", "一様ランダムなラベル付き木の辺リスト（N ≥ 2）", "O(N)");
    RUN(std::mt19937_64 rng(7));
    RUN(auto random_t = prufer_random_tree(6, rng));
    SHOW(random_t.size(), "頂点 6 個の木なので辺は 5 本");
}

}  // namespace prufer_demo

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
    prufer_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    prufer_test::benchmark();    // 速度計測
    prufer_demo::demo();         // 使い方デモ
    return 0;
}
