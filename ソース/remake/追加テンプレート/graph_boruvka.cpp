// =============================================================================
//  Borůvka 法の汎用枠（最小全域木。「各成分から出る最小の辺」を求める関数を渡す）と、xor の MST・完全グラフの MST   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  Borůvka 法：各連結成分から出ている辺のうち最小のものを全成分ぶん同時に求めて全部つなぐ、を繰り返す。1 回で成分の数が半分以下になるので
//  高々 log2 N 回。辺が陽に持てない（N^2 本ある）グラフで、「各成分から出る最小の辺」だけ速く求められるときに使う
//    例: 完全グラフで重み w(i, j) = a_i xor a_j の MST（2 進トライで各頂点の「別の成分の最小 xor の相手」を求める）
//
//  機能一覧（頂点は 0〜N−1。結果は BoruvkaResult r: r.weight（辺の重みの和）/ r.components（残った連結成分の数。1 なら全域木）/
//            r.edges（選ばれた辺の一覧 {w, u, v}。成分の数が 1 なら N−1 本））                         計算量
//    boruvka_mst(n, find_min)              汎用枠。find_min(comp, k, best) を 1 ラウンドに 1 回呼ぶ        ラウンド数 ≤ log2 N 回
//                                          comp[v] = v の成分の番号（0〜k−1）、best[c] = {重み, 成分 c の頂点, 相手の頂点}
//                                          （初期値は重み BORUVKA_INF。成分 c から出る別の成分への最小の辺を best[c] に入れる。なければそのまま）
//    xor_mst(a)                            頂点 i の値 a[i] ≥ 0 で w(i, j) = a[i] xor a[j] の完全グラフの MST      O(N log N log A)
//    mst_complete_prim(n, w)               w(i, j)（対称・関数）で与えた完全グラフの MST。Prim                O(N^2)
//    mst_complete_boruvka(n, w)            同じものを Borůvka で（比較用。Prim より遅いが、find_min の書き方の例）  O(N^2 log N)
//
//  注意: 重みは long long で BORUVKA_INF（= LLONG_MAX）未満、重みの和があふれないこと。同じ重みの辺があってもよい（結果の重みの和は正しい）。つながらないグラフでは
//        r.components > 1 で、全域森（成分ごとの最小全域木）を返す。xor_mst は値を並べ替えて圧縮したトライ（Patricia 木）を使うので、メモリ・1 ラウンドの時間は N に比例（A の bit 数にはほぼよらない）
//  速さの目安: xor_mst（N = 2×10^5、a < 2^30 / a < 2^50）約 0.3〜0.6 秒、完全グラフ（N = 3000）Prim 約 0.03〜0.06 秒 / Borůvka 約 0.05〜0.1 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    bor_test::random_test()  … 全部の辺を使う Kruskal との突き合わせ
//    bor_test::benchmark()    … 速度計測
//    bor_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
constexpr long long BORUVKA_INF = 9223372036854775807LL;  // 「辺がない」を表す重み（LLONG_MAX）
struct BoruvkaEdge {
    long long w;
    int u, v;
};
struct BoruvkaResult {
    long long weight = 0;
    int components = 0;
    std::vector<BoruvkaEdge> edges;
};

// 汎用枠。find_min(const std::vector<int>& comp, int k, std::vector<BoruvkaEdge>& best)
template <class F>
BoruvkaResult boruvka_mst(int n, F find_min) {
    BoruvkaResult res;
    res.components = n;
    std::vector<int> par(n), comp(n), label(n);
    std::iota(par.begin(), par.end(), 0);
    auto find = [&](int x) {
        while (par[x] != x) par[x] = par[par[x]], x = par[x];
        return x;
    };
    std::vector<BoruvkaEdge> best;
    while (res.components > 1) {
        std::fill(label.begin(), label.end(), -1);
        int k = 0;
        for (int v = 0; v < n; ++v) {
            const int r = find(v);
            if (label[r] < 0) label[r] = k++;
            comp[v] = label[r];
        }
        best.assign(k, BoruvkaEdge{BORUVKA_INF, -1, -1});
        find_min(comp, k, best);
        bool merged = false;
        for (int c = 0; c < k; ++c) {
            if (best[c].w >= BORUVKA_INF) continue;
            const int a = find(best[c].u), b = find(best[c].v);
            if (a == b) continue;
            par[a] = b;
            res.weight += best[c].w;
            res.edges.push_back(best[c]);
            --res.components;
            merged = true;
        }
        if (!merged) break;  // もうつながらない
    }
    return res;
}

// w(i, j) = a[i] xor a[j] の完全グラフの MST（a[i] ≥ 0）
inline BoruvkaResult xor_mst(const std::vector<long long>& a) {
    const int n = (int)a.size();
    long long mx = 0;
    for (const long long x : a) {
        if (x < 0) {
            std::cerr << "xor_mst: a[i] >= 0 が必要\n";
            std::abort();
        }
        mx = std::max(mx, x);
    }
    int B = 1;
    while (B < 63 && (mx >> B) > 0) ++B;
    // 値の小さい順に並べ、同じ値をまとめて、圧縮したトライ（Patricia 木）を作る。
    // 葉 u（0 ≤ u < m）= 異なる値 val[u]、内部の頂点 m + g（0 ≤ g < m − 1）= val[g] と val[g + 1] の最上位の違いの bit で左右に分かれる所
    std::vector<int> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int x, int y) { return a[x] < a[y]; });
    std::vector<long long> sa(n), val;
    std::vector<int> leaf(n);
    for (int i = 0; i < n; ++i) {
        sa[i] = a[ord[i]];
        if (val.empty() || val.back() != sa[i]) val.push_back(sa[i]);
        leaf[i] = (int)val.size() - 1;
    }
    const int m = (int)val.size();
    std::vector<int> hb(std::max(m - 1, 0)), lc(hb.size(), -1), rc(hb.size(), -1), st, topo;
    for (int g = 0; g + 1 < m; ++g) hb[g] = 63 - __builtin_clzll((unsigned long long)(val[g] ^ val[g + 1]));
    for (int g = 0; g + 1 < m; ++g) {  // hb を値とする Cartesian 木（最大が根）
        int last = -1;
        while (!st.empty() && hb[st.back()] < hb[g]) last = st.back(), st.pop_back();
        lc[g] = last;
        if (!st.empty()) rc[st.back()] = g;
        st.push_back(g);
    }
    const int root = m <= 1 ? 0 : m + st[0];
    std::array<std::vector<int>, 64> bucket;
    for (int g = 0; g + 1 < m; ++g) bucket[hb[g]].push_back(g);
    for (const auto& bk : bucket) topo.insert(topo.end(), bk.begin(), bk.end());  // 子は親より hb が小さい → 子が先
    std::vector<std::array<int, 2>> ch(hb.size());
    for (int g = 0; g + 1 < m; ++g) ch[g] = {lc[g] >= 0 ? m + lc[g] : g, rc[g] >= 0 ? m + rc[g] : g + 1};
    std::vector<int> v1(2 * (size_t)m), v2(2 * (size_t)m), sc(n);  // v1: 部分木の頂点の 1 つ、v2: v1 とは別の成分の頂点（なければ −1）。頂点は並べ替えた後の番号
    auto find_min = [&](const std::vector<int>& comp, int, std::vector<BoruvkaEdge>& best) {
        for (int i = 0; i < n; ++i) sc[i] = comp[ord[i]];
        std::fill(v1.begin(), v1.end(), -1);
        std::fill(v2.begin(), v2.end(), -1);
        auto merge = [&](int p, int x1, int x2) {  // 頂点 x1（と別成分の x2）を p に足す
            if (v1[p] < 0) {
                v1[p] = x1, v2[p] = x2;
            } else if (v2[p] < 0) {
                v2[p] = sc[x1] != sc[v1[p]] ? x1 : x2;
            }
        };
        for (int i = 0; i < n; ++i) merge(leaf[i], i, -1);
        for (const int g : topo)
            for (const int c : ch[g]) merge(m + g, v1[c], v2[c]);
        for (int i = 0; i < n; ++i) {
            const int c = sc[i];
            int cur = root;
            while (cur >= m) {
                const int g = cur - m;
                int nx = ch[g][sa[i] >> hb[g] & 1];
                if (v2[nx] < 0 && sc[v1[nx]] == c) nx = ch[g][~(int)(sa[i] >> hb[g]) & 1];  // 同じ側に別の成分がなければ反対側
                cur = nx;
            }
            const int u = sc[v1[cur]] != c ? v1[cur] : v2[cur];
            const long long w = sa[i] ^ sa[u];
            if (w < best[c].w) best[c] = BoruvkaEdge{w, ord[i], ord[u]};
        }
    };
    return boruvka_mst(n, find_min);
}

// w(i, j) の完全グラフの MST（Prim）
template <class W>
BoruvkaResult mst_complete_prim(int n, W w) {
    BoruvkaResult res;
    res.components = n > 0 ? 1 : 0;
    std::vector<long long> dist(n, BORUVKA_INF);
    std::vector<int> par(n, -1);
    std::vector<char> used(n, 0);
    if (n > 0) dist[0] = 0;
    for (int it = 0; it < n; ++it) {
        int u = -1;
        for (int v = 0; v < n; ++v)
            if (!used[v] && (u < 0 || dist[v] < dist[u])) u = v;
        used[u] = 1;
        if (par[u] >= 0) {
            res.weight += dist[u];
            res.edges.push_back(BoruvkaEdge{dist[u], par[u], u});
        }
        for (int v = 0; v < n; ++v)
            if (!used[v]) {
                const long long x = w(u, v);
                if (x < dist[v]) dist[v] = x, par[v] = u;
            }
    }
    return res;
}

// w(i, j) の完全グラフの MST（Borůvka。各ラウンドで全部の組を見る）
template <class W>
BoruvkaResult mst_complete_boruvka(int n, W w) {
    return boruvka_mst(n, [&](const std::vector<int>& comp, int, std::vector<BoruvkaEdge>& best) {
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                if (comp[i] == comp[j]) continue;
                const long long x = w(i, j);
                if (x < best[comp[i]].w) best[comp[i]] = BoruvkaEdge{x, i, j};
                if (x < best[comp[j]].w) best[comp[j]] = BoruvkaEdge{x, j, i};
            }
    });
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace bor_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define BOR_CHECK(...)                                                                                    \
    do {                                                                                                  \
        if (!(__VA_ARGS__)) {                                                                             \
            std::cerr << "[graph_boruvka] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                 \
        }                                                                                                 \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

struct Dsu {
    std::vector<int> p;
    explicit Dsu(int n) : p(n) { std::iota(p.begin(), p.end(), 0); }
    int find(int x) { return p[x] == x ? x : p[x] = find(p[x]); }
    bool unite(int a, int b) {
        a = find(a), b = find(b);
        if (a == b) return false;
        p[a] = b;
        return true;
    }
};

// 愚直解: 辺を全部並べて Kruskal → {重みの和, 成分の数}
static std::pair<long long, int> kruskal(int n, std::vector<BoruvkaEdge> es) {
    std::sort(es.begin(), es.end(), [](const BoruvkaEdge& a, const BoruvkaEdge& b) { return a.w < b.w; });
    Dsu d(n);
    long long sum = 0;
    int comps = n;
    for (const auto& e : es)
        if (d.unite(e.u, e.v)) sum += e.w, --comps;
    return {sum, comps};
}

// 結果の検査: 辺が森をなし、重みの和が合い、成分の数が合い、各辺の重みが与えた関数と一致する
template <class W>
static void verify(int n, const BoruvkaResult& r, long long want_w, int want_comps, W weight_of) {
    Dsu d(n);
    long long sum = 0;
    for (const auto& e : r.edges) {
        BOR_CHECK(0 <= e.u && e.u < n && 0 <= e.v && e.v < n && e.u != e.v);
        BOR_CHECK(d.unite(e.u, e.v));  // 閉路がない
        BOR_CHECK(weight_of(e.u, e.v) == e.w);
        sum += e.w;
    }
    BOR_CHECK(sum == r.weight && r.weight == want_w);
    BOR_CHECK(r.components == want_comps);
    BOR_CHECK((int)r.edges.size() == n - want_comps);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) 完全グラフ（重みの範囲が狭く同じ重みが多い / 負の重み）: Prim・Borůvka と Kruskal
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, it % 20 == 0 ? 30 : 9);
        const long long lo = it % 5 == 0 ? -5 : 0, hi = lo + (it % 3 == 0 ? 2 : 100);
        std::vector<std::vector<long long>> W(n, std::vector<long long>(n, 0));
        std::vector<BoruvkaEdge> es;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) W[i][j] = W[j][i] = rnd(rng, lo, hi), es.push_back(BoruvkaEdge{W[i][j], i, j});
        const auto want = kruskal(n, es);
        auto wf = [&](int i, int j) { return W[i][j]; };
        const int comps = n > 0 ? 1 : 0;
        verify(n, mst_complete_prim(n, wf), want.first, comps, wf);
        verify(n, mst_complete_boruvka(n, wf), want.first, comps, wf);
        cases += 2;
    }
    // (2) 汎用枠: 疎なグラフ（つながらないこともある・多重辺・同じ重み）を辺のリストから各成分の最小辺を求める関数で解く
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 12);
        const int m = (int)rnd(rng, 0, 2 * n);
        std::vector<BoruvkaEdge> es;
        for (int i = 0; i < m; ++i) {
            const int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            if (a != b) es.push_back(BoruvkaEdge{rnd(rng, it % 2 ? 0 : -3, it % 4 < 2 ? 3 : 1000), a, b});
        }
        const auto want = kruskal(n, es);
        const auto r = boruvka_mst(n, [&](const std::vector<int>& comp, int, std::vector<BoruvkaEdge>& best) {
            for (const auto& e : es) {
                if (comp[e.u] == comp[e.v]) continue;
                if (e.w < best[comp[e.u]].w) best[comp[e.u]] = BoruvkaEdge{e.w, e.u, e.v};
                if (e.w < best[comp[e.v]].w) best[comp[e.v]] = BoruvkaEdge{e.w, e.v, e.u};
            }
        });
        BOR_CHECK(r.weight == want.first && r.components == want.second && (int)r.edges.size() == n - want.second);
        Dsu d(n);
        long long sum = 0;
        for (const auto& e : r.edges) {
            BOR_CHECK(d.unite(e.u, e.v));
            sum += e.w;
        }
        BOR_CHECK(sum == r.weight);
        cases += 1;
    }
    // (3) xor_mst: 値の範囲が狭い（重複が多い）・広い・大きい値
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, it % 20 == 0 ? 40 : 10);
        const int kind = it % 4;
        const long long mx = kind == 0 ? 3 : kind == 1 ? 1000 : kind == 2 ? (1LL << 40) : (1LL << 50);
        std::vector<long long> a(n);
        for (auto& x : a) x = rnd(rng, 0, mx);
        std::vector<BoruvkaEdge> es;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) es.push_back(BoruvkaEdge{a[i] ^ a[j], i, j});
        const auto want = kruskal(n, es);
        verify(n, xor_mst(a), want.first, n > 0 ? 1 : 0, [&](int i, int j) { return a[i] ^ a[j]; });
        cases += 1;
    }
    for (const auto& a : std::vector<std::vector<long long>>{{}, {0}, {5}, {0, 0}, {7, 7, 7, 7}, {0, 1}, {1LL << 61, 0, (1LL << 62) - 1}}) {  // 境界
        const int n = (int)a.size();
        std::vector<BoruvkaEdge> es;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) es.push_back(BoruvkaEdge{a[i] ^ a[j], i, j});
        verify(n, xor_mst(a), kruskal(n, es).first, n > 0 ? 1 : 0, [&](int i, int j) { return a[i] ^ a[j]; });
        cases += 1;
    }
    // (4) 大きめの xor_mst を Prim（別の方法）と突き合わせる
    for (int it = 0; it < 4 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 300, 600);
        std::vector<long long> a(n);
        for (auto& x : a) x = rnd(rng, 0, it % 2 ? 100000 : (1LL << 30));
        const auto r = xor_mst(a);
        const auto p = mst_complete_prim(n, [&](int i, int j) { return a[i] ^ a[j]; });
        BOR_CHECK(r.weight == p.weight && r.components == 1 && (int)r.edges.size() == n - 1);
        cases += 1;
    }
    std::cout << "[graph_boruvka] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_boruvka] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {
        const int n = TEST_SCALE == 1 ? 20000 : 200000;
        std::vector<long long> a(n);
        for (auto& x : a) x = rnd(rng, 0, (1LL << 30) - 1);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = xor_mst(a);
        std::cout << "[graph_boruvka] benchmark: xor_mst N = " << n << " (a < 2^30) " << elapsed_ms(t0) << " ms  (weight " << r.weight % 1000 << ")\n";
    }
    {
        const int n = TEST_SCALE == 1 ? 20000 : 200000;
        std::vector<long long> a(n);
        for (auto& x : a) x = rnd(rng, 0, (1LL << 50) - 1);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = xor_mst(a);
        std::cout << "[graph_boruvka] benchmark: xor_mst N = " << n << " (a < 2^50) " << elapsed_ms(t0) << " ms  (weight " << r.weight % 1000 << ")\n";
    }
    {
        const int n = TEST_SCALE == 1 ? 500 : 3000;
        std::vector<long long> x(n), y(n);
        for (int i = 0; i < n; ++i) x[i] = rnd(rng, 0, 1000000), y[i] = rnd(rng, 0, 1000000);
        auto w = [&](int i, int j) { return std::abs(x[i] - x[j]) + std::abs(y[i] - y[j]); };
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = mst_complete_prim(n, w);
        const long long ms1 = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto r2 = mst_complete_boruvka(n, w);
        std::cout << "[graph_boruvka] benchmark: 完全グラフ（マンハッタン距離）N = " << n << "  Prim " << ms1 << " ms / Borůvka " << elapsed_ms(t1) << " ms  (weight "
                  << r.weight % 1000 << ", " << r2.weight % 1000 << ")\n";
    }
}

}  // namespace bor_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace bor_demo {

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
#define SHOW(expr, comment) bor_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    bor_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("Borůvka 法の汎用枠・xor の MST（graph_boruvka） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  boruvka_mst(n, find_min) / xor_mst(a) / mst_complete_prim(n, w) / mst_complete_boruvka(n, w)\n"
              << "  結果 BoruvkaResult: weight / components / edges（{w, u, v}）\n";

    api("【1】 xor_mst(a)", "BoruvkaResult", "w(i, j) = a[i] xor a[j] の完全グラフの最小全域木（2 進トライで各成分の最小 xor の相手を求める）", "O(N log N log A)");
    {
        const std::vector<long long> a = {1, 2, 3, 4, 5};
        const auto r = xor_mst(a);
        note("a = " + to_s(a));
        SHOW(r.weight, "選ばれた辺の重みの和");
        SHOW(r.edges.size(), "N − 1 本");
        SHOW(r.components, "全部つながる");
        std::string s;
        for (const auto& e : r.edges) s += "(" + to_s(e.u) + "," + to_s(e.v) + ":" + to_s(e.w) + ") ";
        note("選ばれた辺 (u,v:重み) = " + s);
    }

    api("【2】 mst_complete_prim(n, w) / mst_complete_boruvka(n, w)", "BoruvkaResult", "w(i, j)（対称）で与えた完全グラフの MST。Prim は O(N^2)、Borůvka 版は比較用", "O(N^2) / O(N^2 log N)");
    {
        const std::vector<long long> x = {0, 4, 9, 2, 7}, y = {0, 3, 1, 8, 5};
        auto w = [&](int i, int j) { return std::abs(x[i] - x[j]) + std::abs(y[i] - y[j]); };
        note("5 点のマンハッタン距離");
        SHOW(mst_complete_prim(5, w).weight, "Prim");
        SHOW(mst_complete_boruvka(5, w).weight, "Borůvka（同じ値になる）");
    }

    api("【3】 boruvka_mst(n, find_min)", "BoruvkaResult", "汎用枠。find_min(comp, k, best) が各成分 c から出る別の成分への最小の辺を best[c] = {w, u, v} に入れる", "ラウンド数 ≤ log2 N");
    {
        // 例: 辺のリストから（普通は Kruskal でよいが、「各成分の最小辺」の形の使い方を見せるため）
        const std::vector<BoruvkaEdge> es = {{4, 0, 1}, {1, 1, 2}, {3, 2, 3}, {2, 0, 3}, {10, 0, 2}};
        const auto r = boruvka_mst(4, [&](const std::vector<int>& comp, int, std::vector<BoruvkaEdge>& best) {
            for (const auto& e : es) {
                if (comp[e.u] == comp[e.v]) continue;
                if (e.w < best[comp[e.u]].w) best[comp[e.u]] = BoruvkaEdge{e.w, e.u, e.v};
                if (e.w < best[comp[e.v]].w) best[comp[e.v]] = BoruvkaEdge{e.w, e.v, e.u};
            }
        });
        note("4 点・辺 0-1(4) 1-2(1) 2-3(3) 0-3(2) 0-2(10)");
        SHOW(r.weight, "1 + 3 + 2");
        SHOW(r.components, "つながっていれば 1（つながらないと 2 以上で、森を返す）");
    }
}

}  // namespace bor_demo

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
    bor_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    bor_test::benchmark();    // 速度計測
    bor_demo::demo();         // 使い方デモ
    return 0;
}

