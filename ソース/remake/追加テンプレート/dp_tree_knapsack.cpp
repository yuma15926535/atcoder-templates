// =============================================================================
//  木のナップサック DP（根を含む連結部分・任意の連結部分・独立集合のうち、重さの和 ≤ W の価値の最大）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  木（N 頂点）の各頂点に重さ w[i]（0 以上の整数）と価値 val[i]（負でもよい）があるとき、選んだ頂点の
//  重さの和が x 以下になる範囲での価値の和の最大を、x = 0〜W の全部について配列で求める
//    例: 「根から伸びる連結な部分木を取るナップサック」「親を取らないと子を取れない」「隣り合う 2 頂点は両方取れない」
//
//  機能一覧（g は木の隣接リスト vector<vector<int>>、頂点は 0〜N−1。w は vector<int>、val は vector<long long>）   計算量
//   根を含む連結集合（根から伸びる部分。先行順で「取らないなら部分木ごと飛ばす」）
//    tree_knapsack_rooted_all(g, root, w, val, W)   dp[x] = 根を含む連結集合の価値の最大（重さ ≤ x）。入らないとき TREE_KNAPSACK_NG   O(NW)
//    tree_knapsack_rooted(g, root, w, val, W)       dp[W]（TREE_KNAPSACK_NG は「根すら入らない」）                                       O(NW)
//   任意の連結集合（空でないもの。重心分解 + 上の DP）
//    tree_knapsack_connected_all(g, w, val, W)      dp[x]。1 頂点も入らないとき TREE_KNAPSACK_NG                                       O(NW log N)
//    tree_knapsack_connected(g, w, val, W)          dp[W]
//   独立集合（隣り合う 2 頂点を両方は選ばない。空集合も可なので価値の最大は 0 以上）
//    tree_knapsack_independent_all(g, w, val, W)    dp[x]（配列を重さの和の上限で打ち切りながら合併する）                    O(N W^2)（最悪）
//    tree_knapsack_independent(g, w, val, W)        dp[W]
//    tree_knapsack_independent_unit_all(g, val, K)  w がすべて 1 のとき。dp[k] = k 個以下で取れる最大（k = 0〜K）          O(N min(N, K))
//    tree_knapsack_independent_unit(g, val, K)      dp[K]
//    TREE_KNAPSACK_NG                               「そんな選び方はない」を表す値（long long の最小値。足さない）
//
//  注意
//    g は木（連結）。再帰を使わないので N = 2×10^5 の道でも落ちない
//    根を含む・連結版のメモリは (N + 1)(W + 1) × 8 バイト（N W ≤ 2×10^7 くらいが目安）。W は 0 以上
//    重さが W より大きい頂点は選べない。重さ 0 の頂点は何個でも無料で選べる（連結・独立の条件は守る）
//    独立集合版は、頂点ごとの配列の長さを min(W, 部分木の重さの和) + 1 に抑える。w が大きいと O(N W^2) に近づくので W ≤ 数百向け
//    （w がすべて 1 なら部分木のサイズで抑えられて O(NW)。K = N でも O(N^2)）
//  速さの目安: 根を含む（N = 2×10^5、W = 50）約 0.1 秒、連結（N = 10^5、W = 50）約 0.15〜0.35 秒、独立集合（N = 2×10^5、W = 50、重さ 0〜10）約 0.14 秒、
//             独立集合の w がすべて 1（N = K = 5000）約 0.04 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    tks_test::random_test()  … 頂点集合を全部調べる愚直解（と、根を全部試す・素朴な木 DP）との突き合わせ
//    tks_test::benchmark()    … 速度計測
//    tks_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
constexpr long long TREE_KNAPSACK_NG = std::numeric_limits<long long>::min();  // 「選べない」（足さない）

namespace tks_internal {
using Graph = std::vector<std::vector<int>>;
struct Work {
    std::vector<int> ord, par, sz, st;  // 先行順・親・部分木のサイズ・DFS 用スタック
    std::vector<long long> tab;         // 先行順の表（(m + 1) 行 × (W + 1) 列）
};
// r から removed でない頂点だけをたどり、先行順 ord（部分木が連続する並び）・par・sz を作る
inline void build(const Graph& g, int r, const std::vector<char>& removed, Work& wk) {
    const int n = (int)g.size();
    if ((int)wk.par.size() < n) wk.par.resize(n), wk.sz.resize(n);
    wk.ord.clear(), wk.st.clear();
    wk.st.push_back(r), wk.par[r] = -1;
    while (!wk.st.empty()) {
        const int v = wk.st.back();
        wk.st.pop_back();
        wk.ord.push_back(v);
        wk.sz[v] = 1;
        for (const int c : g[v])
            if (c != wk.par[v] && !removed[c]) wk.par[c] = v, wk.st.push_back(c);
    }
    for (int i = (int)wk.ord.size() - 1; i >= 1; --i) wk.sz[wk.par[wk.ord[i]]] += wk.sz[wk.ord[i]];
}
// r を含む連結集合（removed を通らない）の最大価値を out[0..W] に入れる。先行順 DP：tab[i][x] = 先行順の i 番目以降だけを使う最大
inline void rooted_core(const Graph& g, int r, const std::vector<int>& w, const std::vector<long long>& val, int W,
                        const std::vector<char>& removed, Work& wk, std::vector<long long>& out) {
    build(g, r, removed, wk);
    const int m = (int)wk.ord.size();
    const size_t S = (size_t)W + 1;
    if (wk.tab.size() < (size_t)(m + 1) * S) wk.tab.resize((size_t)(m + 1) * S);
    long long* tab = wk.tab.data();
    std::fill(tab + (size_t)m * S, tab + (size_t)(m + 1) * S, 0LL);
    for (int i = m - 1; i >= 1; --i) {
        const int v = wk.ord[i];
        long long* cur = tab + (size_t)i * S;
        const long long* skip = tab + (size_t)(i + wk.sz[v]) * S;  // v を取らない → 部分木ごと飛ばす
        const long long* nxt = tab + (size_t)(i + 1) * S;          // v を取る → 次の頂点へ
        const int wt = w[v], lo = wt > W ? W + 1 : wt;
        const long long a = val[v];
        for (int x = 0; x < lo; ++x) cur[x] = skip[x];
        for (int x = lo; x <= W; ++x) cur[x] = std::max(skip[x], nxt[x - wt] + a);
    }
    out.assign(S, TREE_KNAPSACK_NG);
    const long long* row1 = tab + S;
    for (int x = w[r]; x <= W; ++x) out[x] = row1[x - w[r]] + val[r];
}
// c[x] = max_{i + j = x} a[i] + b[j]（x < min(|a| + |b| − 1, W + 1)）。a・b は「重さ ≤ x」の配列（先頭に TREE_KNAPSACK_NG が続いてよい）
inline void conv_le(const std::vector<long long>& a, const std::vector<long long>& b, int W, std::vector<long long>& c) {
    const int la = (int)a.size(), lb = (int)b.size();
    const int L = std::min(la + lb - 1, W + 1);
    c.assign(L, TREE_KNAPSACK_NG);
    int ia = 0, ib = 0;
    while (ia < la && a[ia] == TREE_KNAPSACK_NG) ++ia;
    while (ib < lb && b[ib] == TREE_KNAPSACK_NG) ++ib;
    for (int i = ia; i < la && i < L; ++i) {
        const long long ai = a[i];
        const int jmax = std::min(lb - 1, L - 1 - i);
        long long* cp = c.data() + i;
        for (int j = ib; j <= jmax; ++j) cp[j] = std::max(cp[j], ai + b[j]);
    }
}
}  // namespace tks_internal

// 根 root を含む連結集合の最大価値。dp[x] = 重さの和 ≤ x（入らないところは TREE_KNAPSACK_NG）。O(NW)
inline std::vector<long long> tree_knapsack_rooted_all(const std::vector<std::vector<int>>& g, int root, const std::vector<int>& w,
                                                       const std::vector<long long>& val, int W) {
    tks_internal::Work wk;
    std::vector<long long> out;
    tks_internal::rooted_core(g, root, w, val, W, std::vector<char>(g.size(), 0), wk, out);
    return out;
}
inline long long tree_knapsack_rooted(const std::vector<std::vector<int>>& g, int root, const std::vector<int>& w,
                                      const std::vector<long long>& val, int W) {
    return tree_knapsack_rooted_all(g, root, w, val, W)[W];
}

// 空でない連結集合の最大価値（重心分解）。O(NW log N)
inline std::vector<long long> tree_knapsack_connected_all(const std::vector<std::vector<int>>& g, const std::vector<int>& w,
                                                          const std::vector<long long>& val, int W) {
    const int n = (int)g.size();
    std::vector<long long> best((size_t)W + 1, TREE_KNAPSACK_NG), tmp;
    std::vector<char> removed(n, 0);
    tks_internal::Work wk;
    std::vector<int> todo{0};
    while (!todo.empty()) {
        const int r = todo.back();
        todo.pop_back();
        tks_internal::build(g, r, removed, wk);
        const int m = (int)wk.ord.size();
        int c = r;  // 重心：どの子の部分木も m / 2 以下になる頂点
        for (;;) {
            int nx = -1;
            for (const int y : g[c])
                if (y != wk.par[c] && !removed[y] && wk.sz[y] * 2 > m) nx = y;
            if (nx < 0) break;
            c = nx;
        }
        tks_internal::rooted_core(g, c, w, val, W, removed, wk, tmp);
        for (int x = 0; x <= W; ++x) best[x] = std::max(best[x], tmp[x]);
        removed[c] = 1;
        for (const int y : g[c])
            if (!removed[y]) todo.push_back(y);
    }
    return best;
}
inline long long tree_knapsack_connected(const std::vector<std::vector<int>>& g, const std::vector<int>& w,
                                         const std::vector<long long>& val, int W) {
    return tree_knapsack_connected_all(g, w, val, W)[W];
}

// 独立集合（隣り合う 2 頂点を両方は選ばない。空も可）の最大価値。O(N W^2)（w がすべて 1 なら O(NW)）
inline std::vector<long long> tree_knapsack_independent_all(const std::vector<std::vector<int>>& g, const std::vector<int>& w,
                                                            const std::vector<long long>& val, int W) {
    using tks_internal::conv_le;
    const int n = (int)g.size();
    tks_internal::Work wk;
    tks_internal::build(g, 0, std::vector<char>(n, 0), wk);
    std::vector<std::vector<long long>> A(n), B(n);  // A[v] = v を選ばない、B[v] = v を選ぶ（部分木の中。配列の長さ = min(W, 重さの和) + 1）
    auto init = [&](int v) {
        const int L = std::min(w[v], W) + 1;
        A[v].assign(L, 0);
        B[v].assign(L, TREE_KNAPSACK_NG);
        for (int x = w[v]; x < L; ++x) B[v][x] = val[v];
    };
    std::vector<long long> t1, t2, mx;
    for (int i = n - 1; i >= 1; --i) {
        const int v = wk.ord[i], p = wk.par[v];
        if (A[v].empty()) init(v);
        if (A[p].empty()) init(p);
        mx.resize(A[v].size());
        for (size_t x = 0; x < mx.size(); ++x) mx[x] = std::max(A[v][x], B[v][x]);
        conv_le(A[p], mx, W, t1);     // p を選ばない：子は選んでも選ばなくてもよい
        conv_le(B[p], A[v], W, t2);   // p を選ぶ：子は選ばない
        A[p].swap(t1), B[p].swap(t2);
        std::vector<long long>().swap(A[v]), std::vector<long long>().swap(B[v]);
    }
    if (A[0].empty()) init(0);
    std::vector<long long> res((size_t)W + 1);
    for (int x = 0; x <= W; ++x) {
        const int y = std::min<int>(x, (int)A[0].size() - 1);  // 配列より後ろは最後の値のまま
        res[x] = std::max(A[0][y], B[0][y]);
    }
    return res;
}
inline long long tree_knapsack_independent(const std::vector<std::vector<int>>& g, const std::vector<int>& w,
                                           const std::vector<long long>& val, int W) {
    return tree_knapsack_independent_all(g, w, val, W)[W];
}
// w がすべて 1 のとき。dp[k] = k 個以下の独立集合の価値の最大（k = 0〜K）
inline std::vector<long long> tree_knapsack_independent_unit_all(const std::vector<std::vector<int>>& g, const std::vector<long long>& val, int K) {
    return tree_knapsack_independent_all(g, std::vector<int>(g.size(), 1), val, K);
}
inline long long tree_knapsack_independent_unit(const std::vector<std::vector<int>>& g, const std::vector<long long>& val, int K) {
    return tree_knapsack_independent_unit_all(g, val, K)[K];
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace tks_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define TKS_CHECK(...)                                                                                  \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[dp_tree_knapsack] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                               \
        }                                                                                               \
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
using Graph = std::vector<std::vector<int>>;
const ll NG = TREE_KNAPSACK_NG;

// 頂点番号をシャッフルした木（type 0: ランダム、1: 道、2: スター、3: 深い（親が直前の近く））
static Graph make_tree(std::mt19937_64& rng, int n, int type) {
    std::vector<int> perm(n);
    for (int i = 0; i < n; ++i) perm[i] = i;
    std::shuffle(perm.begin(), perm.end(), rng);
    Graph g(n);
    for (int i = 1; i < n; ++i) {
        int p;
        if (type == 0) p = (int)rnd(rng, 0, i - 1);
        else if (type == 1) p = i - 1;
        else if (type == 2) p = 0;
        else p = (int)rnd(rng, std::max(0, i - 3), i - 1);
        g[perm[i]].push_back(perm[p]), g[perm[p]].push_back(perm[i]);
    }
    return g;
}

// 愚直解：頂点集合を全部調べる。mode 0 = root を含む連結、1 = 空でない連結、2 = 独立集合（空も可）
static std::vector<ll> brute(const Graph& g, int root, const std::vector<int>& w, const std::vector<ll>& val, int W, int mode) {
    const int n = (int)g.size();
    std::vector<unsigned> adj(n, 0);
    for (int v = 0; v < n; ++v)
        for (int c : g[v]) adj[v] |= 1u << c;
    std::vector<ll> best(W + 1, NG);
    for (unsigned mask = 0; mask < (1u << n); ++mask) {
        bool ok = true;
        if (mode == 2) {
            for (int v = 0; v < n && ok; ++v)
                if ((mask >> v & 1) && (adj[v] & mask)) ok = false;
        } else {
            if (mask == 0) ok = false;
            if (ok && mode == 0 && !(mask >> root & 1)) ok = false;
            if (ok) {  // 連結か（flood fill）
                unsigned cur = mask & (~mask + 1), prev = 0;
                while (cur != prev) {
                    prev = cur;
                    for (int v = 0; v < n; ++v)
                        if (cur >> v & 1) cur |= adj[v] & mask;
                }
                ok = (cur == mask);
            }
        }
        if (!ok) continue;
        ll ws = 0, vs = 0;
        for (int v = 0; v < n; ++v)
            if (mask >> v & 1) ws += w[v], vs += val[v];
        if (ws <= W) best[ws] = std::max(best[ws], vs);
    }
    for (int x = 1; x <= W; ++x) best[x] = std::max(best[x], best[x - 1]);
    return best;
}

// 素朴な独立集合の木 DP（配列を切らない・再帰）
static void naive_indep(const Graph& g, int v, int p, const std::vector<int>& w, const std::vector<ll>& val, int W, std::vector<ll>& A,
                        std::vector<ll>& B) {
    A.assign(W + 1, 0);
    B.assign(W + 1, NG);
    for (int x = w[v]; x <= W; ++x) B[x] = val[v];
    for (int c : g[v]) {
        if (c == p) continue;
        std::vector<ll> ca, cb;
        naive_indep(g, c, v, w, val, W, ca, cb);
        std::vector<ll> nA(W + 1, NG), nB(W + 1, NG);
        for (int i = 0; i <= W; ++i)
            for (int j = 0; i + j <= W; ++j) {
                if (A[i] != NG) nA[i + j] = std::max(nA[i + j], A[i] + std::max(ca[j], cb[j]));
                if (B[i] != NG) nB[i + j] = std::max(nB[i + j], B[i] + ca[j]);
            }
        for (int x = 1; x <= W; ++x) nA[x] = std::max(nA[x], nA[x - 1]), nB[x] = std::max(nB[x], nB[x - 1]);
        A.swap(nA), B.swap(nB);
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) 頂点集合を全部調べる愚直解と比べる
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 11);
        const Graph g = make_tree(rng, n, (int)rnd(rng, 0, 3));
        const int W = (int)rnd(rng, 0, 12);
        const bool big = rnd(rng, 0, 4) == 0;  // たまに大きな値・W より重い頂点
        std::vector<int> w(n);
        std::vector<ll> val(n);
        const int style = (int)rnd(rng, 0, 3);  // 0: 0〜4、1: 全部 0、2: 全部同じ、3: 0〜W+3
        const int same = (int)rnd(rng, 0, 3);
        for (int i = 0; i < n; ++i) {
            w[i] = style == 0 ? (int)rnd(rng, 0, 4) : style == 1 ? 0 : style == 2 ? same : (int)rnd(rng, 0, W + 3);
            val[i] = big ? rnd(rng, -1000000000000LL, 1000000000000LL) : rnd(rng, -5, 12);
        }
        const int root = (int)rnd(rng, 0, n - 1);
        const auto r0 = tree_knapsack_rooted_all(g, root, w, val, W);
        TKS_CHECK(r0 == brute(g, root, w, val, W, 0));
        TKS_CHECK(tree_knapsack_rooted(g, root, w, val, W) == r0[W]);
        const auto r1 = tree_knapsack_connected_all(g, w, val, W);
        TKS_CHECK(r1 == brute(g, 0, w, val, W, 1));
        TKS_CHECK(tree_knapsack_connected(g, w, val, W) == r1[W]);
        const auto r2 = tree_knapsack_independent_all(g, w, val, W);
        TKS_CHECK(r2 == brute(g, 0, w, val, W, 2));
        TKS_CHECK(tree_knapsack_independent(g, w, val, W) == r2[W]);
        const std::vector<int> ones(n, 1);
        const int K = (int)rnd(rng, 0, n + 2);
        const auto r3 = tree_knapsack_independent_unit_all(g, val, K);
        TKS_CHECK(r3 == brute(g, 0, ones, val, K, 2));
        TKS_CHECK(tree_knapsack_independent_unit(g, val, K) == r3[K]);
        cases += 4;
    }
    // (2) 中くらいの木：連結 = 根を全部試した最大、独立集合 = 素朴な木 DP
    for (int it = 0; it < 30 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 60);
        const Graph g = make_tree(rng, n, (int)rnd(rng, 0, 3));
        const int W = (int)rnd(rng, 0, 30);
        std::vector<int> w(n);
        std::vector<ll> val(n);
        const int hi = (int)rnd(rng, 0, 12);
        for (int i = 0; i < n; ++i) w[i] = (int)rnd(rng, 0, hi), val[i] = rnd(rng, -10, 30);
        std::vector<ll> best(W + 1, NG);
        for (int r = 0; r < n; ++r) {
            const auto t = tree_knapsack_rooted_all(g, r, w, val, W);
            for (int x = 0; x <= W; ++x) best[x] = std::max(best[x], t[x]);
        }
        TKS_CHECK(tree_knapsack_connected_all(g, w, val, W) == best);
        std::vector<ll> A, B;
        naive_indep(g, 0, -1, w, val, W, A, B);
        std::vector<ll> ex(W + 1);
        for (int x = 0; x <= W; ++x) ex[x] = std::max(A[x], B[x]);
        TKS_CHECK(tree_knapsack_independent_all(g, w, val, W) == ex);
        cases += 2;
    }
    // (3) 長い道（再帰しないこと）
    {
        const int n = 200000;
        Graph g(n);
        for (int i = 1; i < n; ++i) g[i].push_back(i - 1), g[i - 1].push_back(i);
        const std::vector<int> w(n, 1);
        const std::vector<ll> val(n, 1);
        TKS_CHECK(tree_knapsack_rooted(g, 0, w, val, 3) == 3);
        TKS_CHECK(tree_knapsack_independent_unit(g, val, 5) == 5);
        TKS_CHECK(tree_knapsack_independent(g, w, val, 7) == 7);
        TKS_CHECK(tree_knapsack_connected(g, w, val, 4) == 4);
        cases += 4;
    }
    std::cout << "[dp_tree_knapsack] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[dp_tree_knapsack] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 2000 : 200000, W = 50;
    const int N2 = TEST_SCALE == 1 ? 1000 : 100000;
    const int Nu = TEST_SCALE == 1 ? 500 : 5000;
    for (int type = 0; type < 2; ++type) {  // 0: ランダムな木、1: 道
        const Graph g = make_tree(rng, N, type == 0 ? 0 : 1);
        std::vector<int> w(N);
        std::vector<ll> val(N);
        for (int i = 0; i < N; ++i) w[i] = (int)rnd(rng, 0, 10), val[i] = rnd(rng, 1, 1000000000);
        const char* nm = type == 0 ? "ランダムな木" : "道";
        auto t0 = std::chrono::steady_clock::now();
        const ll a = tree_knapsack_rooted(g, 0, w, val, W);
        std::cout << "[dp_tree_knapsack] benchmark: rooted N = " << N << ", W = " << W << "（" << nm << "） " << elapsed_ms(t0) << " ms  (check " << a % 1000 << ")\n";
        t0 = std::chrono::steady_clock::now();
        const ll b = tree_knapsack_independent(g, w, val, W);
        std::cout << "[dp_tree_knapsack] benchmark: independent N = " << N << ", W = " << W << "（" << nm << "） " << elapsed_ms(t0) << " ms  (check " << b % 1000 << ")\n";
        const Graph g2 = make_tree(rng, N2, type == 0 ? 0 : 1);
        const std::vector<int> w2(w.begin(), w.begin() + N2);
        const std::vector<ll> v2(val.begin(), val.begin() + N2);
        t0 = std::chrono::steady_clock::now();
        const ll c = tree_knapsack_connected(g2, w2, v2, W);
        std::cout << "[dp_tree_knapsack] benchmark: connected N = " << N2 << ", W = " << W << "（" << nm << "） " << elapsed_ms(t0) << " ms  (check " << c % 1000 << ")\n";
        const Graph g3 = make_tree(rng, Nu, type == 0 ? 0 : 1);
        const std::vector<ll> v3(val.begin(), val.begin() + Nu);
        t0 = std::chrono::steady_clock::now();
        const ll d = tree_knapsack_independent_unit(g3, v3, Nu);
        std::cout << "[dp_tree_knapsack] benchmark: independent_unit N = K = " << Nu << "（" << nm << "） " << elapsed_ms(t0) << " ms  (check " << d % 1000 << ")\n";
    }
}

}  // namespace tks_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace tks_demo {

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
#define SHOW(expr, comment) tks_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    tks_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("木のナップサック DP（dp_tree_knapsack） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  tree_knapsack_rooted_all / tree_knapsack_rooted\n"
              << "  tree_knapsack_connected_all / tree_knapsack_connected\n"
              << "  tree_knapsack_independent_all / tree_knapsack_independent\n"
              << "  tree_knapsack_independent_unit_all / tree_knapsack_independent_unit      TREE_KNAPSACK_NG（選べない）\n";

    std::cout << "\n  使う木（頂点 0〜6）:  0 - 1, 0 - 2, 1 - 3, 1 - 4, 2 - 5, 2 - 6\n"
              << "  重さ w   = [2, 3, 1, 2, 1, 2, 3]\n"
              << "  価値 val = [3, 5, 2, 4, 1, 6, 7]\n";
    std::vector<std::vector<int>> g(7);
    for (auto [a, b] : std::vector<std::pair<int, int>>{{0, 1}, {0, 2}, {1, 3}, {1, 4}, {2, 5}, {2, 6}}) g[a].push_back(b), g[b].push_back(a);
    const std::vector<int> w = {2, 3, 1, 2, 1, 2, 3};
    const std::vector<long long> val = {3, 5, 2, 4, 1, 6, 7};

    api("【1】 tree_knapsack_rooted_all(g, root, w, val, W) / tree_knapsack_rooted(...)", "vector<long long> / long long",
        "根 root を含む連結集合で、重さの和 ≤ x の価値の最大（x = 0〜W の配列 / dp[W]）。根が入らないところは TREE_KNAPSACK_NG",
        "O(NW)");
    SHOW(tree_knapsack_rooted_all(g, 0, w, val, 8), "x = 0, 1 は根（重さ 2）も入らない");
    SHOW(tree_knapsack_rooted(g, 0, w, val, 8), "重さ 8 まで。根から伸びる連結な部分");
    SHOW(tree_knapsack_rooted(g, 2, w, val, 4), "頂点 2 を根にした場合（頂点 2 を必ず取る）");
    SHOW(tree_knapsack_rooted(g, 1, w, val, 1), "根の重さが 3 なので入らない");

    api("【2】 tree_knapsack_connected_all(g, w, val, W) / tree_knapsack_connected(...)", "vector<long long> / long long",
        "空でない連結集合で、重さの和 ≤ x の価値の最大（重心分解 + 根つき DP）。1 頂点も入らないところは TREE_KNAPSACK_NG",
        "O(NW log N)");
    SHOW(tree_knapsack_connected_all(g, w, val, 8), "どの頂点から始めてもよい");
    SHOW(tree_knapsack_connected(g, w, val, 3), "頂点 5 だけ（重さ 2、価値 6）などから選ぶ");
    SHOW(tree_knapsack_connected(g, w, val, 0), "重さ 0 では何も取れない");

    api("【3】 tree_knapsack_independent_all(g, w, val, W) / tree_knapsack_independent(...)", "vector<long long> / long long",
        "隣り合う 2 頂点を両方は選ばない選び方（空も可）で、重さの和 ≤ x の価値の最大", "O(N W^2)（W ≤ 数百向け）");
    SHOW(tree_knapsack_independent_all(g, w, val, 8), "x = 0 は空集合の 0");
    SHOW(tree_knapsack_independent(g, w, val, 5), "");
    note("w が大きいほど配列が長くなる。重さの和で配列の長さを抑えている");

    api("【4】 tree_knapsack_independent_unit_all(g, val, K) / tree_knapsack_independent_unit(...)", "vector<long long> / long long",
        "w がすべて 1 のとき。k 個以下の独立集合の価値の最大（k = 0〜K / dp[K]）", "O(N min(N, K))");
    SHOW(tree_knapsack_independent_unit_all(g, val, 4), "k 個まで選べるとき");
    SHOW(tree_knapsack_independent_unit(g, val, 7), "K が N 以上なら個数の制限なし");

    api("【5】 TREE_KNAPSACK_NG", "long long", "「そんな選び方はない」を表す値（long long の最小値）。足し算に使わない", "—");
    SHOW(tree_knapsack_rooted(g, 1, w, val, 1) == TREE_KNAPSACK_NG, "入らないかどうかは == で調べる");
}

}  // namespace tks_demo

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
    tks_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    tks_test::benchmark();    // 速度計測
    tks_demo::demo();         // 使い方デモ
    return 0;
}

