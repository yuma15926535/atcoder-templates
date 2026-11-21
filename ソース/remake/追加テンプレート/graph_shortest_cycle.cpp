// =============================================================================
//  最小閉路（無向・有向、重みなし・重み付き。閉路の頂点列つき。指定した頂点を通る最小閉路）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  辺の重みの合計が最小の閉路（同じ頂点を 2 度通らない閉路）を 1 つ求める。結果は MinCycle { weight, vs }
//  （vs[0] → vs[1] → ... → vs.back() → vs[0] の順の頂点列）。閉路がなければ nullopt。
//  自己ループは長さ 1 の閉路、無向グラフの多重辺は長さ 2 の閉路（同じ辺は 2 回使わない）として数える。
//    例: 「辺の本数が最小の閉路」（girth）、「頂点 s を通る最短の閉路」（辺の重みを 1 にして使う。ABC376 D）
//
//  機能一覧（頂点は 0 〜 n−1。重み付きの辺は std::tuple<int, int, long long>{u, v, w}、重みは 0 以上）   計算量
//    girth_undirected(n, edges)                 無向・重みなし（edges は {u, v}）。辺の本数が最小の閉路        O(N M)
//    min_cycle_undirected(n, wedges)            無向・重み付き（重み ≥ 0）の最小閉路                           O(N M log N)
//    min_cycle_directed(n, wedges)              有向・重み付き（重み ≥ 0）の最小閉路                           O(N M log N)
//    min_cycle_through_undirected(n, wedges, s) 頂点 s を通る最小閉路（無向）                                  O(M log N)
//    min_cycle_through_directed(n, wedges, s)   頂点 s を通る最小閉路（有向）                                  O(M log N)
//    結果 MinCycle c: c.weight（重みの合計。girth_undirected では辺の本数）/ c.vs（頂点列）
//
//  注意: 重みの合計が 4×10^18 を超えないこと。重みなしの有向グラフは重みをすべて 1 にして渡す
//        無向グラフでは「同じ辺を行って戻る」は閉路に数えない（辺 1 本だけの無向グラフに閉路はない）
//  速さの目安: N = 2000・M = 3000 のランダムな無向グラフは girth・重み付きとも 約 0.001 秒（枝刈りで早く終わる）。N = 2000 の輪（最悪に近い）で
//             重み付きの最小閉路 約 0.15 秒。N = 2×10^5・M = 4×10^5 の「頂点を通る最小閉路」は 無向 約 0.4 秒・有向 約 0.03 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    mcy_test::random_test()  … 小さいグラフの全閉路列挙との突き合わせ
//    mcy_test::benchmark()    … 速度計測
//    mcy_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdint>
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
#include <tuple>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct MinCycle {
    long long weight = 0;  // 辺の重みの合計
    std::vector<int> vs;   // 頂点列 vs[0] → vs[1] → ... → vs.back() → vs[0]
};

namespace mcy_internal {
constexpr long long INFW = 4000000000000000000LL;
using WEdges = std::vector<std::tuple<int, int, long long>>;

// CSR 隣接リスト（to・辺番号 id・重み w）。無向では自己ループを入れない
struct Adj {
    std::vector<int> st, to, id;
    std::vector<long long> w;
    Adj(int n, const WEdges& es, bool directed) : st(n + 1, 0) {
        for (const auto& e : es) {
            const int u = std::get<0>(e), v = std::get<1>(e);
            if (directed) {
                ++st[u + 1];
            } else if (u != v) {
                ++st[u + 1];
                ++st[v + 1];
            }
        }
        for (int i = 0; i < n; ++i) st[i + 1] += st[i];
        to.resize(st[n]);
        id.resize(st[n]);
        w.resize(st[n]);
        std::vector<int> pos(st.begin(), st.end() - 1);
        for (int i = 0; i < (int)es.size(); ++i) {
            const int u = std::get<0>(es[i]), v = std::get<1>(es[i]);
            const long long c = std::get<2>(es[i]);
            if (directed || u != v) {
                const int p = pos[u]++;
                to[p] = v, id[p] = i, w[p] = c;
            }
            if (!directed && u != v) {
                const int p = pos[v]++;
                to[p] = u, id[p] = i, w[p] = c;
            }
        }
    }
};

// ダイクストラの作業領域（使った頂点だけ戻して使い回す）
struct Work {
    std::vector<long long> d;
    std::vector<int> par, pe, br;
    std::vector<char> done;
    std::vector<int> touched;
    std::priority_queue<std::pair<long long, int>, std::vector<std::pair<long long, int>>, std::greater<std::pair<long long, int>>> pq;
    explicit Work(int n) : d(n, INFW), par(n, -1), pe(n, -1), br(n, -1), done(n, 0) {}
    void reset() {
        for (int v : touched) d[v] = INFW, par[v] = -1, pe[v] = -1, br[v] = -1, done[v] = 0;
        touched.clear();
        while (!pq.empty()) pq.pop();
    }
    void init(int s) {
        reset();
        d[s] = 0;
        touched.push_back(s);
        pq.push({0, s});
    }
};

// 有向: s を通る閉路のうち重みが best 未満のものがあれば best と vs を更新して true
inline bool search_directed(const Adj& g, int s, const std::vector<char>& dead, long long& best, std::vector<int>& vs, Work& W) {
    W.init(s);
    bool found = false;
    while (!W.pq.empty()) {
        const auto [du, u] = W.pq.top();
        W.pq.pop();
        if (du > W.d[u]) continue;
        if (du >= best) break;
        for (int e = g.st[u]; e < g.st[u + 1]; ++e) {
            const int v = g.to[e];
            if (dead[v]) continue;
            const long long nw = du + g.w[e];
            if (v == s) {  // s に戻る辺
                if (nw < best) {
                    best = nw;
                    found = true;
                    vs.clear();
                    for (int x = u; x != -1; x = W.par[x]) vs.push_back(x);
                    std::reverse(vs.begin(), vs.end());
                }
            } else if (nw < W.d[v]) {
                if (W.d[v] == INFW) W.touched.push_back(v);
                W.d[v] = nw;
                W.par[v] = u;
                W.pq.push({nw, v});
            }
        }
    }
    return found;
}

// 無向: s を通る閉路のうち重みが best 未満のものがあれば best と vs を更新して true。
// 最短路木で s の子ごとに枝（br）を分け、「違う枝をつなぐ木以外の辺」で閉路を作る（s 自身は特別な枝）
inline bool search_undirected(const Adj& g, int s, const std::vector<char>& dead, long long& best, std::vector<int>& vs, Work& W) {
    W.init(s);
    bool found = false;
    while (!W.pq.empty()) {
        const auto [du, u] = W.pq.top();
        W.pq.pop();
        if (du > W.d[u]) continue;
        if (du >= best) break;
        W.done[u] = 1;
        for (int e = g.st[u]; e < g.st[u + 1]; ++e) {
            const int v = g.to[e], ide = g.id[e];
            if (dead[v]) continue;
            if (W.done[v]) {
                if (ide == W.pe[u] || ide == W.pe[v] || W.br[u] == W.br[v]) continue;
                const long long cand = du + g.w[e] + W.d[v];
                if (cand < best) {
                    best = cand;
                    found = true;
                    vs.clear();
                    for (int x = u; x != -1; x = W.par[x]) vs.push_back(x);
                    std::reverse(vs.begin(), vs.end());  // s ... u
                    for (int x = v; x != -1 && x != s; x = W.par[x]) vs.push_back(x);  // v ... (s の子)
                }
            } else {
                const long long nw = du + g.w[e];
                if (nw < W.d[v]) {
                    if (W.d[v] == INFW) W.touched.push_back(v);
                    W.d[v] = nw;
                    W.par[v] = u;
                    W.pe[v] = ide;
                    W.br[v] = (u == s ? ide : W.br[u]);
                    W.pq.push({nw, v});
                }
            }
        }
    }
    return found;
}

inline std::optional<MinCycle> wrap(long long best, std::vector<int>& vs) {
    if (best >= INFW) return std::nullopt;
    MinCycle c;
    c.weight = best;
    c.vs = std::move(vs);
    return c;
}
}  // namespace mcy_internal

// 無向・重みなしの最小閉路（girth）。edges は {u, v}
inline std::optional<MinCycle> girth_undirected(int n, const std::vector<std::pair<int, int>>& edges) {
    for (const auto& e : edges)
        if (e.first == e.second) return MinCycle{1, {e.first}};
    std::vector<int> st(n + 1, 0);
    for (const auto& e : edges) ++st[e.first + 1], ++st[e.second + 1];
    for (int i = 0; i < n; ++i) st[i + 1] += st[i];
    std::vector<int> to(st[n]), id(st[n]);
    {
        std::vector<int> pos(st.begin(), st.end() - 1);
        for (int i = 0; i < (int)edges.size(); ++i) {
            const int u = edges[i].first, v = edges[i].second;
            to[pos[u]] = v, id[pos[u]++] = i;
            to[pos[v]] = u, id[pos[v]++] = i;
        }
    }
    int best = INT_MAX;
    std::vector<int> vs;
    std::vector<int> d(n, -1), par(n, -1), pe(n, -1), q;
    q.reserve(n);
    for (int s = 0; s < n; ++s) {
        q.clear();
        q.push_back(s);
        d[s] = 0;
        for (size_t h = 0; h < q.size(); ++h) {
            const int u = q[h];
            if (best != INT_MAX && 2 * d[u] >= best) break;  // これ以上は best を縮められない
            for (int k = st[u]; k < st[u + 1]; ++k) {
                const int v = to[k], ide = id[k];
                if (ide == pe[u]) continue;
                if (d[v] == -1) {
                    d[v] = d[u] + 1, par[v] = u, pe[v] = ide;
                    q.push_back(v);
                } else if (ide != pe[v] && d[u] + d[v] + 1 < best) {
                    best = d[u] + d[v] + 1;
                    // 木の上で u と v の共通の祖先までたどって閉路にする
                    std::vector<int> left, right;
                    int a = u, b = v;
                    while (d[a] > d[b]) left.push_back(a), a = par[a];
                    while (d[b] > d[a]) right.push_back(b), b = par[b];
                    while (a != b) left.push_back(a), right.push_back(b), a = par[a], b = par[b];
                    left.push_back(a);
                    std::reverse(left.begin(), left.end());  // 共通の祖先 ... u
                    vs = left;
                    vs.insert(vs.end(), right.begin(), right.end());  // v ... （祖先の子）
                }
            }
        }
        for (int x : q) d[x] = -1, par[x] = -1, pe[x] = -1;
    }
    if (best == INT_MAX) return std::nullopt;
    return MinCycle{(long long)vs.size(), vs};
}

// 無向・重み付き（重み ≥ 0）の最小閉路。wedges は {u, v, w}
inline std::optional<MinCycle> min_cycle_undirected(int n, const std::vector<std::tuple<int, int, long long>>& wedges) {
    long long best = mcy_internal::INFW;
    std::vector<int> vs;
    for (const auto& e : wedges)
        if (std::get<0>(e) == std::get<1>(e) && std::get<2>(e) < best) best = std::get<2>(e), vs = {std::get<0>(e)};
    const mcy_internal::Adj g(n, wedges, false);
    mcy_internal::Work W(n);
    std::vector<char> dead(n, 0);
    for (int s = 0; s < n; ++s) {  // s を通る閉路を調べ終えたら s を取り除く
        mcy_internal::search_undirected(g, s, dead, best, vs, W);
        dead[s] = 1;
    }
    return mcy_internal::wrap(best, vs);
}

// 有向・重み付き（重み ≥ 0）の最小閉路
inline std::optional<MinCycle> min_cycle_directed(int n, const std::vector<std::tuple<int, int, long long>>& wedges) {
    long long best = mcy_internal::INFW;
    std::vector<int> vs;
    const mcy_internal::Adj g(n, wedges, true);
    mcy_internal::Work W(n);
    std::vector<char> dead(n, 0);
    for (int s = 0; s < n; ++s) {
        mcy_internal::search_directed(g, s, dead, best, vs, W);
        dead[s] = 1;
    }
    return mcy_internal::wrap(best, vs);
}

// 頂点 s を通る最小閉路（無向）。vs[0] == s
inline std::optional<MinCycle> min_cycle_through_undirected(int n, const std::vector<std::tuple<int, int, long long>>& wedges, int s) {
    long long best = mcy_internal::INFW;
    std::vector<int> vs;
    for (const auto& e : wedges)
        if (std::get<0>(e) == s && std::get<1>(e) == s && std::get<2>(e) < best) best = std::get<2>(e), vs = {s};
    const mcy_internal::Adj g(n, wedges, false);
    mcy_internal::Work W(n);
    mcy_internal::search_undirected(g, s, std::vector<char>(n, 0), best, vs, W);
    return mcy_internal::wrap(best, vs);
}

// 頂点 s を通る最小閉路（有向）。vs[0] == s
inline std::optional<MinCycle> min_cycle_through_directed(int n, const std::vector<std::tuple<int, int, long long>>& wedges, int s) {
    long long best = mcy_internal::INFW;
    std::vector<int> vs;
    const mcy_internal::Adj g(n, wedges, true);
    mcy_internal::Work W(n);
    mcy_internal::search_directed(g, s, std::vector<char>(n, 0), best, vs, W);
    return mcy_internal::wrap(best, vs);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace mcy_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define MCY_CHECK(...)                                                                                       \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[graph_shortest_cycle] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                    \
        }                                                                                                    \
    } while (0)

using WEdges = std::vector<std::tuple<int, int, long long>>;

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 愚直解: 始点 s から単純な道を全部たどって、s に戻る閉路の重みの最小を求める（through < 0 なら全部の頂点を始点にする）
struct Naive {
    int n;
    bool directed;
    std::vector<std::vector<std::tuple<int, int, long long>>> adj;  // (行き先, 辺番号, 重み)
    long long best;
    int s;
    std::vector<char> on;
    Naive(int n_, const WEdges& es, bool directed_) : n(n_), directed(directed_), adj(n_), best(LLONG_MAX), s(0), on(n_, 0) {
        for (int i = 0; i < (int)es.size(); ++i) {
            const int u = std::get<0>(es[i]), v = std::get<1>(es[i]);
            const long long w = std::get<2>(es[i]);
            adj[u].push_back({v, i, w});
            if (!directed) adj[v].push_back({u, i, w});
        }
    }
    void dfs(int u, long long sum, int last) {
        for (const auto& t : adj[u]) {
            const int v = std::get<0>(t), id = std::get<1>(t);
            const long long w = std::get<2>(t);
            if (!directed && id == last) continue;
            if (v == s) {
                best = std::min(best, sum + w);
            } else if (!on[v]) {
                on[v] = 1;
                dfs(v, sum + w, id);
                on[v] = 0;
            }
        }
    }
    long long run(int through) {
        best = LLONG_MAX;
        for (s = 0; s < n; ++s) {
            if (through >= 0 && s != through) continue;
            on[s] = 1;
            dfs(s, 0, -1);
            on[s] = 0;
        }
        return best;
    }
};

// 返ってきた閉路が本当に閉路で、重みが辺から作れる最小の合計と一致するか
static void check_cycle(int n, const WEdges& es, bool directed, const MinCycle& c, int through) {
    const int k = (int)c.vs.size();
    MCY_CHECK(k >= 1);
    std::vector<char> used(n, 0);
    for (int v : c.vs) {
        MCY_CHECK(0 <= v && v < n && !used[v]);
        used[v] = 1;
    }
    if (through >= 0) MCY_CHECK(c.vs[0] == through);
    long long sum = 0;
    for (int i = 0; i < k; ++i) {
        const int a = c.vs[i], b = c.vs[(i + 1) % k];
        if (k == 2 && !directed) continue;  // 多重辺はあとでまとめて
        long long mn = LLONG_MAX;
        for (const auto& e : es) {
            const int u = std::get<0>(e), v = std::get<1>(e);
            if ((u == a && v == b) || (!directed && u == b && v == a)) mn = std::min(mn, std::get<2>(e));
        }
        MCY_CHECK(mn != LLONG_MAX);
        sum += mn;
    }
    if (k == 2 && !directed) {  // 辺 2 本（別の辺）の重みの和の最小
        std::vector<long long> ws;
        for (const auto& e : es) {
            const int u = std::get<0>(e), v = std::get<1>(e);
            if ((u == c.vs[0] && v == c.vs[1]) || (u == c.vs[1] && v == c.vs[0])) ws.push_back(std::get<2>(e));
        }
        MCY_CHECK(ws.size() >= 2);
        std::sort(ws.begin(), ws.end());
        sum = ws[0] + ws[1];
    }
    MCY_CHECK(sum == c.weight);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    auto gen = [&](int n, int m, long long maxw, bool loops) {
        WEdges es;
        if (n == 0) return es;
        for (int i = 0; i < m; ++i) {
            const int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            if (!loops && a == b) continue;
            es.push_back({a, b, rnd(rng, 0, maxw)});
        }
        return es;
    };
    auto expect_through = [&](const std::optional<MinCycle>& r, long long naive, bool directed, int n, const WEdges& es, int through) {
        MCY_CHECK(r.has_value() == (naive != LLONG_MAX));
        if (r) {
            MCY_CHECK(r->weight == naive);
            check_cycle(n, es, directed, *r, through);
        }
        ++cases;
    };
    for (int it = 0; it < 2500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 7);
        const int m = (int)rnd(rng, 0, 2 * n + 4);
        const long long maxw = std::vector<long long>{0, 1, 3, 10, 1000000000000LL}[rnd(rng, 0, 4)];
        const bool loops = rnd(rng, 0, 3) == 0;
        const WEdges es = gen(n, m, maxw, loops);
        for (int directed = 0; directed < 2; ++directed) {
            Naive nv(n, es, directed);
            const long long all = nv.run(-1);
            expect_through(directed ? min_cycle_directed(n, es) : min_cycle_undirected(n, es), all, directed, n, es, -1);
            for (int s = 0; s < n; ++s) {
                const long long t = Naive(n, es, directed).run(s);
                expect_through(directed ? min_cycle_through_directed(n, es, s) : min_cycle_through_undirected(n, es, s), t, directed, n, es, s);
            }
        }
        // 重みなしの girth（重み 1 の最小閉路・辺の本数）
        std::vector<std::pair<int, int>> pe;
        WEdges ones;
        for (const auto& e : es) pe.push_back({std::get<0>(e), std::get<1>(e)}), ones.push_back({std::get<0>(e), std::get<1>(e), 1});
        Naive nv(n, ones, false);
        expect_through(girth_undirected(n, pe), nv.run(-1), false, n, ones, -1);
        const auto g2 = min_cycle_undirected(n, ones);
        const auto g1 = girth_undirected(n, pe);
        MCY_CHECK(g1.has_value() == g2.has_value());
        if (g1) MCY_CHECK(g1->weight == g2->weight);
        ++cases;
    }
    // 少し大きいグラフ: 有向は Floyd–Warshall、無向の重み付きは girth（重み 1）と比べる
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 25);
        const int m = (int)rnd(rng, 0, 3 * n);
        const WEdges es = gen(n, m, 20, true);
        const long long INFD = (long long)1e15;
        std::vector<std::vector<long long>> D(n, std::vector<long long>(n, INFD));
        for (int i = 0; i < n; ++i) D[i][i] = 0;
        for (const auto& e : es) D[std::get<0>(e)][std::get<1>(e)] = std::min(D[std::get<0>(e)][std::get<1>(e)], std::get<2>(e));
        for (int k = 0; k < n; ++k)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) D[i][j] = std::min(D[i][j], D[i][k] + D[k][j]);
        long long all = INFD;
        std::vector<long long> thr(n, INFD);
        for (const auto& e : es) {
            const int u = std::get<0>(e), v = std::get<1>(e);
            const long long c = std::get<2>(e) + D[v][u];  // 辺 u → v を使って u に戻る
            all = std::min(all, c);
            thr[u] = std::min(thr[u], c);
            thr[v] = std::min(thr[v], c);
        }
        const auto r = min_cycle_directed(n, es);
        MCY_CHECK(r.has_value() == (all < INFD));
        if (r) {
            MCY_CHECK(r->weight == all);
            check_cycle(n, es, true, *r, -1);
        }
        for (int s = 0; s < n; ++s) {
            const auto t = min_cycle_through_directed(n, es, s);
            MCY_CHECK(t.has_value() == (thr[s] < INFD));
            if (t) {
                MCY_CHECK(t->weight == thr[s]);
                check_cycle(n, es, true, *t, s);
            }
        }
        std::vector<std::pair<int, int>> pe;
        WEdges ones;
        for (const auto& e : es)
            if (std::get<0>(e) != std::get<1>(e)) pe.push_back({std::get<0>(e), std::get<1>(e)}), ones.push_back({std::get<0>(e), std::get<1>(e), 1});
        const auto a = girth_undirected(n, pe), b = min_cycle_undirected(n, ones);
        MCY_CHECK(a.has_value() == b.has_value());
        if (a) {
            MCY_CHECK(a->weight == b->weight);
            check_cycle(n, ones, false, *a, -1);
            check_cycle(n, ones, false, *b, -1);
        }
        cases += n + 3;
    }
    // 特別なケース
    {
        MCY_CHECK(!girth_undirected(0, {}).has_value());
        MCY_CHECK(!girth_undirected(1, {}).has_value());
        MCY_CHECK(!min_cycle_directed(3, WEdges{{0, 1, 5}, {1, 2, 5}}).has_value());
        MCY_CHECK(!min_cycle_undirected(2, WEdges{{0, 1, 5}}).has_value());  // 辺 1 本は閉路ではない
        const auto r = min_cycle_undirected(2, WEdges{{0, 1, 5}, {1, 0, 7}});
        MCY_CHECK(r && r->weight == 12 && r->vs.size() == 2);
        const auto z = min_cycle_directed(3, WEdges{{0, 1, 0}, {1, 2, 0}, {2, 0, 0}});
        MCY_CHECK(z && z->weight == 0 && z->vs.size() == 3);
        cases += 6;
    }
    std::cout << "[graph_shortest_cycle] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_shortest_cycle] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    auto gen = [&](int n, int m, long long maxw) {
        WEdges es;
        for (int i = 0; i < m; ++i) {
            const int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            if (a != b) es.push_back({a, b, rnd(rng, 1, maxw)});
        }
        return es;
    };
    {
        const int N = TEST_SCALE == 1 ? 300 : 2000, M = TEST_SCALE == 1 ? 450 : 3000;
        const WEdges es = gen(N, M, 1000000000);
        std::vector<std::pair<int, int>> pe;
        for (const auto& e : es) pe.push_back({std::get<0>(e), std::get<1>(e)});
        auto t0 = std::chrono::steady_clock::now();
        const auto a = girth_undirected(N, pe);
        std::cout << "[graph_shortest_cycle] benchmark: girth_undirected  N=" << N << " M=" << M << "  " << elapsed_ms(t0) << " ms  (check "
                  << (a ? a->weight : -1) << ")\n";
        t0 = std::chrono::steady_clock::now();
        const auto b = min_cycle_undirected(N, es);
        std::cout << "[graph_shortest_cycle] benchmark: min_cycle_undirected  " << elapsed_ms(t0) << " ms  (check " << (b ? b->weight % 1000 : -1) << ")\n";
        t0 = std::chrono::steady_clock::now();
        const auto c = min_cycle_directed(N, es);
        std::cout << "[graph_shortest_cycle] benchmark: min_cycle_directed  " << elapsed_ms(t0) << " ms  (check " << (c ? c->weight % 1000 : -1) << ")\n";
    }
    {
        // 閉路が長い（小さい閉路がない）最悪に近いグラフ: N 頂点の長い輪に近道の辺を少しだけ足す
        const int N = TEST_SCALE == 1 ? 300 : 2000;
        WEdges es;
        for (int i = 0; i < N; ++i) es.push_back({i, (i + 1) % N, rnd(rng, 1, 1000000)});
        auto t0 = std::chrono::steady_clock::now();
        const auto b = min_cycle_undirected(N, es);
        std::cout << "[graph_shortest_cycle] benchmark: min_cycle_undirected  N=" << N << " の輪  " << elapsed_ms(t0) << " ms  (check "
                  << (b ? b->weight % 1000 : -1) << ")\n";
        t0 = std::chrono::steady_clock::now();
        const auto c = min_cycle_directed(N, es);
        std::cout << "[graph_shortest_cycle] benchmark: min_cycle_directed  N=" << N << " の輪  " << elapsed_ms(t0) << " ms  (check "
                  << (c ? c->weight % 1000 : -1) << ")\n";
    }
    {
        const int N = TEST_SCALE == 1 ? 20000 : 200000, M = 2 * N;
        const WEdges es = gen(N, M, 1000000000);
        auto t0 = std::chrono::steady_clock::now();
        const auto a = min_cycle_through_undirected(N, es, 0);
        std::cout << "[graph_shortest_cycle] benchmark: min_cycle_through_undirected  N=" << N << " M=" << M << "  " << elapsed_ms(t0) << " ms  (check "
                  << (a ? a->weight % 1000 : -1) << ")\n";
        t0 = std::chrono::steady_clock::now();
        const auto b = min_cycle_through_directed(N, es, 0);
        std::cout << "[graph_shortest_cycle] benchmark: min_cycle_through_directed  " << elapsed_ms(t0) << " ms  (check " << (b ? b->weight % 1000 : -1) << ")\n";
    }
}

}  // namespace mcy_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace mcy_demo {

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
#define SHOW(expr, comment) mcy_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    mcy_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

// 結果を「重み と 頂点列」の文字列にする（デモ用）
static std::string cyc(const std::optional<MinCycle>& c) {
    return c ? "weight " + to_s(c->weight) + ", vs " + to_s(c->vs) : std::string("nullopt（閉路なし）");
}

static void demo() {
    banner("最小閉路（graph_shortest_cycle） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  girth_undirected(n, edges)                 無向・重みなし\n"
              << "  min_cycle_undirected(n, wedges)            無向・重み付き\n"
              << "  min_cycle_directed(n, wedges)              有向・重み付き\n"
              << "  min_cycle_through_undirected(n, wedges, s) / min_cycle_through_directed(n, wedges, s)   頂点 s を通る\n"
              << "  結果 MinCycle: weight / vs（閉路がなければ nullopt）\n";

    api("【1】 girth_undirected(n, edges)", "optional<MinCycle>", "無向・重みなしで辺の本数が最小の閉路（weight = 辺の本数）。閉路がなければ nullopt", "O(N M)");
    std::vector<std::pair<int, int>> g = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}, {1, 3}, {5, 6}};
    note("g = " + to_s(g) + "   （五角形 0-1-2-3-4 に弦 1-3 があり、5-6 は別の連結成分）");
    SHOW(cyc(girth_undirected(7, g)), "三角形 1-2-3 ができる");
    std::vector<std::pair<int, int>> tree = {{0, 1}, {1, 2}, {1, 3}};
    SHOW(cyc(girth_undirected(4, tree)), "木には閉路がない");

    api("【2】 min_cycle_undirected(n, wedges)", "optional<MinCycle>", "無向・重み付き（重み ≥ 0）で重みの合計が最小の閉路", "O(N M log N)");
    std::vector<std::tuple<int, int, long long>> w = {{0, 1, 4}, {1, 2, 1}, {2, 3, 1}, {3, 0, 1}, {0, 2, 10}, {2, 4, 2}, {4, 0, 2}};
    note("w = {u, v, 重み} の列（0-1 が重い 4 角形と、0-2-4 の三角形）");
    SHOW(cyc(min_cycle_undirected(5, w)), "0-2-4 は 10 + 2 + 2、0-1-2-3 は 4 + 1 + 1 + 1 = 7、0-1-2-4 は 4 + 1 + 2 + 2 = 9 ...");

    api("【3】 min_cycle_directed(n, wedges)", "optional<MinCycle>", "有向・重み付き（重み ≥ 0）で重みの合計が最小の閉路。自己ループは長さ 1 の閉路", "O(N M log N)");
    std::vector<std::tuple<int, int, long long>> d = {{0, 1, 3}, {1, 2, 1}, {2, 0, 1}, {2, 3, 1}, {3, 1, 5}};
    note("d = 0 → 1 → 2 → 0（合計 5）と 1 → 2 → 3 → 1（合計 7）");
    SHOW(cyc(min_cycle_directed(4, d)), "");
    std::vector<std::tuple<int, int, long long>> dag = {{0, 1, 1}, {1, 2, 1}};
    SHOW(cyc(min_cycle_directed(3, dag)), "");

    api("【4】 min_cycle_through_directed(n, wedges, s) / min_cycle_through_undirected(n, wedges, s)", "optional<MinCycle>",
        "頂点 s を通る最小閉路（vs[0] == s）。重みを 1 にすれば「辺の本数が最小」（ABC376 D のような問題）", "O(M log N)");
    SHOW(cyc(min_cycle_through_directed(4, d, 3)), "3 を通るのは 1 → 2 → 3 → 1 だけ");
    SHOW(cyc(min_cycle_through_directed(4, d, 0)), "");
    SHOW(cyc(min_cycle_through_undirected(5, w, 1)), "1 を通る最小は 0-1-2-3（重み 7）");
    SHOW(cyc(min_cycle_through_undirected(5, w, 3)), "");
}

}  // namespace mcy_demo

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
    mcy_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    mcy_test::benchmark();    // 速度計測
    mcy_demo::demo();         // 使い方デモ
    return 0;
}
