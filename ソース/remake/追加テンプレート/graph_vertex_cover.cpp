// =============================================================================
//  頂点被覆・最大独立集合（小さい N の分枝・K が小さいときの FPT・二部グラフの König）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点被覆（どの辺も少なくとも片方の端が入っている頂点集合）と独立集合（どの 2 つも隣り合わない頂点集合）は
//  補集合の関係にある（最小の頂点被覆 = 全体 − 最大の独立集合）。次の 3 通りの解き方を持つ
//    ・N ≤ 60 くらい: 次数 0・1 の頂点を先に決め、それ以外は「次数最大の頂点を入れる / 入れない」で分ける分枝限定（重み付きも同じ）
//    ・被覆の大きさ K が小さい（N, M は大きくてよい）: 次数 > K の頂点は必ず入れる（Buss の核化）→ 次数 ≥ 3 の頂点で分枝  O(K(N+M) + 1.47^K K^2) くらい
//    ・二部グラフ: 最大マッチングから König の定理で構成  O(M √N)
//    例: 「どの辺も両端が選ばれない最大の人数」= 最大独立集合、「全部の辺を見張る最小の人数」= 最小頂点被覆
//
//  機能一覧（g は無向グラフの隣接リスト vector<vector<int>>、頂点は 0〜N−1。返す頂点の一覧は昇順）     計算量
//    independent_set_max(g)                最大独立集合（頂点の一覧）。N ≤ 64                           O(1.4^N くらい)
//    vertex_cover_min(g)                   最小頂点被覆（最大独立集合の補集合）。N ≤ 64
//    independent_set_max_weight(g, w)      重み付き最大独立集合 → {重みの和, 頂点の一覧}。w は負でもよい（w ≤ 0 の頂点は選ばない）
//    vertex_cover_min_weight(g, w)         重み付き最小頂点被覆 → {重みの和, 頂点の一覧}。w ≥ 0 が必要
//    vertex_cover_at_most_k(g, K)          大きさ K 以下の頂点被覆 → optional<頂点の一覧>（無ければ nullopt）
//                                          N, M が大きくても K が小さければ速い。K は 40 くらいまで
//    bipartite_vertex_cover(nl, nr, edges) 二部グラフ（左 0〜nl−1・右 0〜nr−1、edges は {左, 右} の組）の最小頂点被覆
//                                          → {左の頂点の一覧, 右の頂点の一覧}。大きさ = 最大マッチング
//    vertex_cover_min_bipartite(g)         二部グラフと分かっている一般の形の g の最小頂点被覆 → optional（二部グラフでなければ nullopt）
//    independent_set_max_bipartite(g)      同じく最大独立集合 → optional
//
//  注意: 多重辺は 1 本として扱う。自己ループのある頂点は必ず被覆に入る（独立集合には入らない）。辺は両方向の隣接リストに入れておく
//        （片方だけでも辺として扱う）。N > 64 で分枝版を呼ぶと abort。vertex_cover_at_most_k の再帰の深さは高々 K
//        分枝は最悪 O(1.4^N) なので、N = 64 でも病的な形のグラフでは遅くなりうる（ランダムなグラフでは数 ms）
//  速さの目安: N = 64・次数 5 の正則に近いランダムグラフで independent_set_max 約 0.001〜0.005 秒・重み付き 約 0.003〜0.007 秒、
//    vertex_cover_at_most_k（N = M = 2×10^5、K = 20）約 0.05 秒、bipartite_vertex_cover（左右 10^5、M = 5×10^5）約 0.08 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    vc_test::random_test()  … 全部分集合を調べる愚直解・互いの結果との突き合わせ
//    vc_test::benchmark()    … 速度計測
//    vc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <optional>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace vc_internal {
[[noreturn]] inline void fail(const char* func, const char* msg) {
    std::cerr << func << ": " << msg << "\n";
    std::abort();
}
using u64 = unsigned long long;

// 重み付き最大独立集合（N ≤ 64、重みは正）の分枝限定
struct MisSolver {
    int n = 0;
    u64 adj[64] = {};
    long long w[64] = {};
    long long best = 0;
    u64 best_set = 0;
    void dfs(u64 rem, long long cur, u64 chosen) {
        for (;;) {
            if (!rem) {
                if (cur > best) best = cur, best_set = chosen;
                return;
            }
            long long tot = 0;
            for (u64 r = rem; r; r &= r - 1) tot += w[__builtin_ctzll(r)];
            if (cur + tot <= best) return;  // 残り全部入れても今の最良に届かない
            int vmax = -1, dmax = -1;
            bool reduced = false;
            for (u64 r = rem; r; r &= r - 1) {
                const int v = __builtin_ctzll(r);
                const u64 nb = adj[v] & rem;
                const int d = __builtin_popcountll(nb);
                if (d == 0) {  // 孤立 → 必ず入れる
                    cur += w[v], chosen |= 1ULL << v, rem &= ~(1ULL << v);
                    reduced = true;
                    break;
                }
                if (d == 1) {
                    const int u = __builtin_ctzll(nb);
                    if (w[v] >= w[u]) {  // 葉 v は隣より軽くないなら入れてよい
                        cur += w[v], chosen |= 1ULL << v, rem &= ~((1ULL << v) | (1ULL << u));
                        reduced = true;
                        break;
                    }
                    if (__builtin_popcountll(adj[u] & rem) == 1) {  // 孤立した辺は重い方
                        cur += w[u], chosen |= 1ULL << u, rem &= ~((1ULL << v) | (1ULL << u));
                        reduced = true;
                        break;
                    }
                }
                if (d > dmax) dmax = d, vmax = v;
            }
            if (reduced) continue;
            dfs(rem & ~(adj[vmax] | (1ULL << vmax)), cur + w[vmax], chosen | (1ULL << vmax));  // vmax を入れる
            rem &= ~(1ULL << vmax);                                                           // 入れない
        }
    }
};

inline std::pair<long long, std::vector<int>> mis_weight(const std::vector<std::vector<int>>& g, const std::vector<long long>& w) {
    const int n = (int)g.size();
    if (n > 64) fail("independent_set / vertex_cover", "N <= 64 が必要");
    if ((int)w.size() != n) fail("independent_set / vertex_cover", "w の長さが N と違う");
    MisSolver s;
    s.n = n;
    std::vector<char> loop(n, 0);
    for (int v = 0; v < n; ++v)
        for (const int u : g[v]) {
            if (u == v) {
                loop[v] = 1;
            } else {
                s.adj[v] |= 1ULL << u;
                s.adj[u] |= 1ULL << v;
            }
        }
    u64 rem = 0;
    for (int v = 0; v < n; ++v) {
        s.w[v] = w[v];
        if (!loop[v] && w[v] > 0) rem |= 1ULL << v;
    }
    s.dfs(rem, 0, 0);
    std::vector<int> res;
    for (int v = 0; v < n; ++v)
        if (s.best_set >> v & 1) res.push_back(v);
    return {s.best, res};
}

inline std::vector<int> complement_of(int n, const std::vector<int>& s) {
    std::vector<char> in(n, 0);
    for (const int v : s) in[v] = 1;
    std::vector<int> res;
    for (int v = 0; v < n; ++v)
        if (!in[v]) res.push_back(v);
    return res;
}

// K 以下の頂点被覆（核化した後の小さいグラフ上の分枝）
struct FptVc {
    int n;
    long long m = 0;
    std::vector<std::vector<int>> g;
    std::vector<int> deg, stk;
    std::vector<char> removed;
    FptVc(int n_, const std::vector<std::pair<int, int>>& edges) : n(n_), g(n_), deg(n_, 0), removed(n_, 0) {
        for (const auto& e : edges) g[e.first].push_back(e.second), g[e.second].push_back(e.first);
        for (int v = 0; v < n; ++v) deg[v] = (int)g[v].size();
        m = (long long)edges.size();
    }
    void take(int v) {
        removed[v] = 1;
        for (const int u : g[v])
            if (!removed[u]) --deg[u], --m;
        stk.push_back(v);
    }
    void undo_to(size_t sz) {
        while (stk.size() > sz) {
            const int v = stk.back();
            stk.pop_back();
            for (const int u : g[v])
                if (!removed[u]) ++deg[u], ++m;
            removed[v] = 0;
        }
    }
    bool rec(int k) {
        const size_t base = stk.size();
        int vmax = -1, dmax = 0;
        for (;;) {
            if (m == 0) return true;
            if (k == 0) return undo_to(base), false;
            int v1 = -1;
            vmax = -1, dmax = 0;
            for (int v = 0; v < n; ++v)
                if (!removed[v]) {
                    if (deg[v] > dmax) dmax = deg[v], vmax = v;
                    if (deg[v] == 1 && v1 < 0) v1 = v;
                }
            if ((long long)dmax * k < m) return undo_to(base), false;  // k 個で覆える辺の数の上限
            if (v1 >= 0) {  // 葉の隣は必ず入れてよい
                int u = -1;
                for (const int x : g[v1])
                    if (!removed[x]) {
                        u = x;
                        break;
                    }
                take(u), --k;
                continue;
            }
            if (dmax == 2) {  // 残りは閉路だけ → 適当な頂点を入れてよい
                take(vmax), --k;
                continue;
            }
            break;
        }
        const size_t b2 = stk.size();
        take(vmax);  // vmax を入れる
        if (rec(k - 1)) return true;
        undo_to(b2);
        if (dmax <= k) {  // vmax を入れない → 隣を全部入れる
            for (const int x : g[vmax])
                if (!removed[x]) take(x);
            if (rec(k - dmax)) return true;
            undo_to(b2);
        }
        undo_to(base);
        return false;
    }
};

// Hopcroft–Karp（非再帰）。matchL[l] = 右の相手（なければ −1）
struct BipartiteMatching {
    int nl, nr;
    std::vector<int> start, to, matchL, matchR;
    BipartiteMatching(int nl_, int nr_, const std::vector<std::pair<int, int>>& edges) : nl(nl_), nr(nr_), start(nl_ + 1, 0), to(edges.size()), matchL(nl_, -1), matchR(nr_, -1) {
        for (const auto& e : edges) ++start[e.first + 1];
        for (int i = 0; i < nl; ++i) start[i + 1] += start[i];
        std::vector<int> pos(start.begin(), start.end() - 1);
        for (const auto& e : edges) to[pos[e.first]++] = e.second;
        std::vector<int> dist(nl), it(nl), q, stk;
        for (;;) {
            q.clear();
            for (int l = 0; l < nl; ++l) {
                dist[l] = matchL[l] < 0 ? 0 : -1;
                if (matchL[l] < 0) q.push_back(l);
            }
            bool found = false;
            for (size_t h = 0; h < q.size(); ++h) {
                const int u = q[h];
                for (int i = start[u]; i < start[u + 1]; ++i) {
                    const int w = matchR[to[i]];
                    if (w < 0) {
                        found = true;
                    } else if (dist[w] < 0) {
                        dist[w] = dist[u] + 1;
                        q.push_back(w);
                    }
                }
            }
            if (!found) break;
            for (int l = 0; l < nl; ++l) it[l] = start[l];
            for (int root = 0; root < nl; ++root) {
                if (matchL[root] >= 0) continue;
                stk.assign(1, root);
                while (!stk.empty()) {
                    const int u = stk.back();
                    if (it[u] == start[u + 1]) {  // 行き止まり
                        dist[u] = -1;
                        stk.pop_back();
                        if (!stk.empty()) ++it[stk.back()];
                        continue;
                    }
                    const int r = to[it[u]];
                    const int w = matchR[r];
                    if (w < 0) {  // 増加路が見つかった
                        for (size_t i = stk.size(); i-- > 0;) {
                            const int a = stk[i], rr = to[it[a]];
                            matchL[a] = rr, matchR[rr] = a;
                        }
                        break;
                    }
                    if (dist[w] == dist[u] + 1)
                        stk.push_back(w);
                    else
                        ++it[u];
                }
            }
        }
    }
};
}  // namespace vc_internal

// 最大独立集合（N ≤ 64）
inline std::vector<int> independent_set_max(const std::vector<std::vector<int>>& g) {
    return vc_internal::mis_weight(g, std::vector<long long>(g.size(), 1)).second;
}
// 最小頂点被覆（N ≤ 64）
inline std::vector<int> vertex_cover_min(const std::vector<std::vector<int>>& g) {
    return vc_internal::complement_of((int)g.size(), independent_set_max(g));
}
// 重み付き最大独立集合 → {重みの和, 頂点の一覧}（N ≤ 64）
inline std::pair<long long, std::vector<int>> independent_set_max_weight(const std::vector<std::vector<int>>& g, const std::vector<long long>& w) {
    return vc_internal::mis_weight(g, w);
}
// 重み付き最小頂点被覆 → {重みの和, 頂点の一覧}（N ≤ 64、w ≥ 0）
inline std::pair<long long, std::vector<int>> vertex_cover_min_weight(const std::vector<std::vector<int>>& g, const std::vector<long long>& w) {
    long long total = 0;
    for (const long long x : w) {
        if (x < 0) vc_internal::fail("vertex_cover_min_weight", "w >= 0 が必要");
        total += x;
    }
    const auto r = vc_internal::mis_weight(g, w);
    return {total - r.first, vc_internal::complement_of((int)g.size(), r.second)};
}
// 大きさ K 以下の頂点被覆（なければ nullopt）
inline std::optional<std::vector<int>> vertex_cover_at_most_k(const std::vector<std::vector<int>>& g, int K) {
    const int n = (int)g.size();
    if (K < 0) return std::nullopt;
    std::vector<int> sel;
    std::vector<char> forced(n, 0);
    std::vector<std::pair<int, int>> es;
    for (int v = 0; v < n; ++v)
        for (const int u : g[v]) {
            if (u == v)
                forced[v] = 1;
            else
                es.emplace_back(std::min(u, v), std::max(u, v));
        }
    std::sort(es.begin(), es.end());
    es.erase(std::unique(es.begin(), es.end()), es.end());
    int k = K;
    for (int v = 0; v < n; ++v)
        if (forced[v]) sel.push_back(v), --k;  // 自己ループは必ず入れる
    if (k < 0) return std::nullopt;
    vc_internal::FptVc big(n, es);
    for (const int v : sel) big.take(v);
    for (bool found = true; found;) {  // 次数 > k の頂点は必ず入れる
        found = false;
        for (int v = 0; v < n; ++v)
            if (!big.removed[v] && big.deg[v] > k) {
                if (k == 0) return std::nullopt;
                big.take(v), sel.push_back(v), --k, found = true;
            }
    }
    if (big.m > (long long)k * k) return std::nullopt;  // 次数 ≤ k なので k 個では覆えない
    std::vector<int> id(n, -1), back;
    std::vector<std::pair<int, int>> es2;
    for (const auto& e : es)
        if (!big.removed[e.first] && !big.removed[e.second]) {
            for (const int x : {e.first, e.second})
                if (id[x] < 0) id[x] = (int)back.size(), back.push_back(x);
            es2.emplace_back(id[e.first], id[e.second]);
        }
    vc_internal::FptVc small((int)back.size(), es2);
    if (!small.rec(k)) return std::nullopt;
    for (const int v : small.stk) sel.push_back(back[v]);
    std::sort(sel.begin(), sel.end());
    return sel;
}
// 二部グラフの最小頂点被覆 → {左の一覧, 右の一覧}
inline std::pair<std::vector<int>, std::vector<int>> bipartite_vertex_cover(int nl, int nr, const std::vector<std::pair<int, int>>& edges) {
    vc_internal::BipartiteMatching bm(nl, nr, edges);
    std::vector<char> visL(nl, 0), visR(nr, 0);
    std::vector<int> q;
    for (int l = 0; l < nl; ++l)
        if (bm.matchL[l] < 0) visL[l] = 1, q.push_back(l);
    for (size_t h = 0; h < q.size(); ++h) {  // 左 → 右は任意の辺、右 → 左は選ばれた辺
        const int u = q[h];
        for (int i = bm.start[u]; i < bm.start[u + 1]; ++i) {
            const int r = bm.to[i];
            if (visR[r]) continue;
            visR[r] = 1;
            const int w = bm.matchR[r];
            if (w >= 0 && !visL[w]) visL[w] = 1, q.push_back(w);
        }
    }
    std::pair<std::vector<int>, std::vector<int>> res;
    for (int l = 0; l < nl; ++l)
        if (!visL[l]) res.first.push_back(l);
    for (int r = 0; r < nr; ++r)
        if (visR[r]) res.second.push_back(r);
    return res;
}
// 二部グラフの最小頂点被覆（一般の隣接リストの形）
inline std::optional<std::vector<int>> vertex_cover_min_bipartite(const std::vector<std::vector<int>>& g) {
    const int n = (int)g.size();
    std::vector<int> color(n, -1), idx(n, 0), q;
    int nl = 0, nr = 0;
    for (int s = 0; s < n; ++s) {
        if (color[s] >= 0) continue;
        color[s] = 0, q.assign(1, s);
        for (size_t h = 0; h < q.size(); ++h)
            for (const int u : g[q[h]]) {
                if (color[u] < 0)
                    color[u] = color[q[h]] ^ 1, q.push_back(u);
                else if (color[u] == color[q[h]])
                    return std::nullopt;
            }
    }
    std::vector<int> lv, rv;
    for (int v = 0; v < n; ++v) {
        if (color[v] == 0)
            idx[v] = nl++, lv.push_back(v);
        else
            idx[v] = nr++, rv.push_back(v);
    }
    std::vector<std::pair<int, int>> es;
    for (int v = 0; v < n; ++v)
        for (const int u : g[v])
            if (color[v] == 0) es.emplace_back(idx[v], idx[u]);
            else es.emplace_back(idx[u], idx[v]);
    const auto c = bipartite_vertex_cover(nl, nr, es);
    std::vector<int> res;
    for (const int l : c.first) res.push_back(lv[l]);
    for (const int r : c.second) res.push_back(rv[r]);
    std::sort(res.begin(), res.end());
    return res;
}
// 二部グラフの最大独立集合
inline std::optional<std::vector<int>> independent_set_max_bipartite(const std::vector<std::vector<int>>& g) {
    const auto c = vertex_cover_min_bipartite(g);
    if (!c) return std::nullopt;
    return vc_internal::complement_of((int)g.size(), *c);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace vc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define VC_CHECK(...)                                                                                        \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[graph_vertex_cover] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                    \
        }                                                                                                    \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using Graph = std::vector<std::vector<int>>;

// 辺（自己ループ・多重辺も入る）から隣接リストを作る（無向なので両方向）
static Graph make_graph(int n, const std::vector<std::pair<int, int>>& es) {
    Graph g(n);
    for (const auto& e : es) {
        g[e.first].push_back(e.second);
        if (e.first != e.second) g[e.second].push_back(e.first);
    }
    return g;
}
static bool is_cover(int n, const std::vector<std::pair<int, int>>& es, const std::vector<int>& c) {
    std::vector<char> in(n, 0);
    for (const int v : c) {
        if (v < 0 || v >= n || in[v]) return false;  // 範囲外・重複
        in[v] = 1;
    }
    for (const auto& e : es)
        if (!in[e.first] && !in[e.second]) return false;
    return true;
}
static bool is_sorted_vec(const std::vector<int>& c) {
    return std::is_sorted(c.begin(), c.end());
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) 全部分集合を調べる愚直解との突き合わせ（最小被覆の大きさ・重み・独立集合・FPT）
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, it % 10 == 0 ? 14 : 9);
        const int maxm = n * (n + 1) / 2 + 2;
        const int m = n == 0 ? 0 : (int)rnd(rng, 0, std::min(maxm, (it % 3 == 0) ? 3 * n : 2 * n));
        std::vector<std::pair<int, int>> es;
        for (int i = 0; i < m; ++i) {
            const int a = (int)rnd(rng, 0, n - 1);
            int b = (int)rnd(rng, 0, n - 1);
            if (rnd(rng, 0, 9) != 0 && b == a && n > 1) b = (a + 1) % n;  // 自己ループは 1 割くらい
            es.emplace_back(a, b);
        }
        const Graph g = make_graph(n, es);
        std::vector<long long> wcov(n), wany(n);
        for (int v = 0; v < n; ++v) wcov[v] = rnd(rng, 0, 6), wany[v] = rnd(rng, -2, 6);
        // 愚直解
        int best_size = n + 1;
        long long best_wcov = (long long)4e18, best_indep = 0;
        for (int mask = 0; mask < (1 << n); ++mask) {
            bool cover = true;
            for (const auto& e : es)
                if (!(mask >> e.first & 1) && !(mask >> e.second & 1)) {
                    cover = false;
                    break;
                }
            if (!cover) continue;
            best_size = std::min(best_size, __builtin_popcount(mask));
            long long wc = 0;
            for (int v = 0; v < n; ++v)
                if (mask >> v & 1) wc += wcov[v];
            best_wcov = std::min(best_wcov, wc);
            // 独立集合の重み: w ≤ 0 の頂点は選ばなくてよいので、補集合のうち正のものだけ数える
            long long wp = 0;
            for (int v = 0; v < n; ++v)
                if (!(mask >> v & 1) && wany[v] > 0) wp += wany[v];
            best_indep = std::max(best_indep, wp);
        }
        const auto vc = vertex_cover_min(g);
        VC_CHECK(is_sorted_vec(vc) && is_cover(n, es, vc) && (int)vc.size() == best_size);
        const auto is = independent_set_max(g);
        VC_CHECK((int)is.size() == n - best_size && is_sorted_vec(is));
        {  // is は独立集合で、vc の補集合
            std::vector<char> in(n, 0);
            for (const int v : is) in[v] = 1;
            for (const auto& e : es) VC_CHECK(!(in[e.first] && in[e.second]));
        }
        const auto wc = vertex_cover_min_weight(g, wcov);
        long long sum = 0;
        for (const int v : wc.second) sum += wcov[v];
        VC_CHECK(is_cover(n, es, wc.second) && wc.first == best_wcov && sum == wc.first);
        const auto wi = independent_set_max_weight(g, wany);
        long long s2 = 0;
        {
            std::vector<char> in(n, 0);
            for (const int v : wi.second) in[v] = 1, s2 += wany[v];
            for (const auto& e : es) VC_CHECK(!(in[e.first] && in[e.second]));
        }
        VC_CHECK(wi.first == best_indep && s2 == wi.first);
        for (int K = 0; K <= n + 1; ++K) {
            const auto f = vertex_cover_at_most_k(g, K);
            VC_CHECK(f.has_value() == (K >= best_size));
            if (f) VC_CHECK((int)f->size() <= K && is_cover(n, es, *f) && is_sorted_vec(*f));
        }
        cases += 5 + n + 2;
    }
    // (2) もう少し大きい疎なグラフ: 分枝（最大独立集合）と FPT（K を増やして最初に通る K）を突き合わせる
    for (int it = 0; it < 12 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 20, 34);
        const int m = (int)rnd(rng, n, 2 * n);
        std::vector<std::pair<int, int>> es;
        for (int i = 0; i < m; ++i) {
            const int a = (int)rnd(rng, 0, n - 1);
            const int b = (int)rnd(rng, 0, n - 1);
            if (a != b) es.emplace_back(a, b);
        }
        const Graph g = make_graph(n, es);
        const auto vc = vertex_cover_min(g);
        VC_CHECK(is_cover(n, es, vc));
        const int k = (int)vc.size();
        VC_CHECK(!vertex_cover_at_most_k(g, k - 1).has_value());
        const auto f = vertex_cover_at_most_k(g, k);
        VC_CHECK(f.has_value() && (int)f->size() <= k && is_cover(n, es, *f));
        cases += 3;
    }
    // (3) 二部グラフ: 全部分集合との突き合わせ・一般形・二部でないグラフ
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int nl = (int)rnd(rng, 0, 6), nr = (int)rnd(rng, 0, 6);
        const int m = nl * nr == 0 ? 0 : (int)rnd(rng, 0, 12);
        std::vector<std::pair<int, int>> es;
        for (int i = 0; i < m; ++i) es.emplace_back((int)rnd(rng, 0, nl - 1), (int)rnd(rng, 0, nr - 1));
        int best = nl + nr + 1;
        for (int mask = 0; mask < (1 << (nl + nr)); ++mask) {
            bool ok = true;
            for (const auto& e : es)
                if (!(mask >> e.first & 1) && !(mask >> (nl + e.second) & 1)) {
                    ok = false;
                    break;
                }
            if (ok) best = std::min(best, __builtin_popcount(mask));
        }
        const auto c = bipartite_vertex_cover(nl, nr, es);
        VC_CHECK((int)(c.first.size() + c.second.size()) == best);
        std::vector<char> inl(nl, 0), inr(nr, 0);
        for (const int l : c.first) inl[l] = 1;
        for (const int r : c.second) inr[r] = 1;
        for (const auto& e : es) VC_CHECK(inl[e.first] || inr[e.second]);
        // 一般の形（頂点 0〜nl−1 が左、nl〜が右）
        std::vector<std::pair<int, int>> es2;
        for (const auto& e : es) es2.emplace_back(e.first, nl + e.second);
        const Graph g = make_graph(nl + nr, es2);
        const auto c2 = vertex_cover_min_bipartite(g);
        VC_CHECK(c2.has_value() && (int)c2->size() == best && is_cover(nl + nr, es2, *c2));
        const auto i2 = independent_set_max_bipartite(g);
        VC_CHECK(i2.has_value() && (int)i2->size() == nl + nr - best);
        cases += 4;
    }
    {  // 奇数長の閉路・自己ループは二部グラフではない
        Graph tri = make_graph(3, {{0, 1}, {1, 2}, {2, 0}});
        VC_CHECK(!vertex_cover_min_bipartite(tri).has_value() && !independent_set_max_bipartite(tri).has_value());
        Graph loop = make_graph(2, {{0, 1}, {1, 1}});
        VC_CHECK(!vertex_cover_min_bipartite(loop).has_value());
        Graph sq = make_graph(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
        VC_CHECK(vertex_cover_min_bipartite(sq).has_value() && vertex_cover_min_bipartite(sq)->size() == 2);
        cases += 3;
    }
    // (4) 大きめの二部グラフ: 最大マッチングの大きさ（König）が貪欲＋全探索でない別の方法（Kuhn 法）と一致するか
    for (int it = 0; it < 6 * TEST_SCALE; ++it) {
        const int nl = (int)rnd(rng, 20, 60), nr = (int)rnd(rng, 20, 60);
        const int m = (int)rnd(rng, nl, 3 * nl);
        std::vector<std::pair<int, int>> es;
        std::vector<std::vector<int>> adj(nl);
        for (int i = 0; i < m; ++i) {
            const int a = (int)rnd(rng, 0, nl - 1), b = (int)rnd(rng, 0, nr - 1);
            es.emplace_back(a, b), adj[a].push_back(b);
        }
        std::vector<int> mt(nr, -1);
        int match = 0;
        for (int s = 0; s < nl; ++s) {  // Kuhn 法
            std::vector<char> seen(nr, 0);
            std::function<bool(int)> dfs = [&](int u) {
                for (const int r : adj[u]) {
                    if (seen[r]) continue;
                    seen[r] = 1;
                    if (mt[r] < 0 || dfs(mt[r])) return mt[r] = u, true;
                }
                return false;
            };
            if (dfs(s)) ++match;
        }
        const auto c = bipartite_vertex_cover(nl, nr, es);
        VC_CHECK((int)(c.first.size() + c.second.size()) == match);
        std::vector<char> inl(nl, 0), inr(nr, 0);
        for (const int l : c.first) inl[l] = 1;
        for (const int r : c.second) inr[r] = 1;
        for (const auto& e : es) VC_CHECK(inl[e.first] || inr[e.second]);
        cases += 2;
    }
    std::cout << "[graph_vertex_cover] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_vertex_cover] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {  // 最大独立集合: N = 50、辺の確率 0.3 / N = 60 で各頂点の次数が 3 前後
        const int n = TEST_SCALE == 1 ? 30 : 50;
        std::vector<std::pair<int, int>> es;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (rnd(rng, 0, 9) < 3) es.emplace_back(i, j);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = independent_set_max(make_graph(n, es));
        std::cout << "[graph_vertex_cover] benchmark: independent_set_max N = " << n << " (辺の確率 0.3) " << elapsed_ms(t0) << " ms  (size " << r.size() << ")\n";
    }
    {
        const int n = TEST_SCALE == 1 ? 30 : 64, d = 5;  // 5 正則に近いランダムグラフ（分枝には厳しい形）
        std::vector<int> st;
        for (int v = 0; v < n; ++v)
            for (int i = 0; i < d; ++i) st.push_back(v);
        std::shuffle(st.begin(), st.end(), rng);
        std::vector<std::pair<int, int>> es;
        for (size_t i = 0; i + 1 < st.size(); i += 2)
            if (st[i] != st[i + 1]) es.emplace_back(st[i], st[i + 1]);
        const auto t0 = std::chrono::steady_clock::now();
        const auto g = make_graph(n, es);
        const auto r = independent_set_max(g);
        std::cout << "[graph_vertex_cover] benchmark: independent_set_max N = " << n << " (M = " << es.size() << "、次数 5 前後) " << elapsed_ms(t0) << " ms  (size " << r.size() << ")\n";
        std::vector<long long> w(n);
        for (auto& x : w) x = rnd(rng, 1, 100);
        const auto t1 = std::chrono::steady_clock::now();
        const auto r2 = independent_set_max_weight(g, w);
        std::cout << "[graph_vertex_cover] benchmark: independent_set_max_weight 同じグラフ " << elapsed_ms(t1) << " ms  (重み " << r2.first << ")\n";
    }
    {  // FPT: N = 2×10^5、M = 2×10^5 の辺がすべて 20 頂点のどれかにつながる
        const int n = TEST_SCALE == 1 ? 20000 : 200000, K = 20;
        std::vector<std::pair<int, int>> es;
        for (int i = 0; i < n; ++i) es.emplace_back((int)rnd(rng, 0, K - 1), (int)rnd(rng, 0, n - 1));
        const auto g = make_graph(n, es);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = vertex_cover_at_most_k(g, K);
        std::cout << "[graph_vertex_cover] benchmark: vertex_cover_at_most_k N = " << n << ", M = " << n << ", K = " << K << " " << elapsed_ms(t0) << " ms  (" << (r ? (int)r->size() : -1) << ")\n";
        const auto t1 = std::chrono::steady_clock::now();
        const auto r2 = vertex_cover_at_most_k(g, K - 5);
        std::cout << "[graph_vertex_cover] benchmark: vertex_cover_at_most_k （K = " << K - 5 << "、無い場合） " << elapsed_ms(t1) << " ms  (" << (r2 ? 1 : 0) << ")\n";
    }
    {  // 二部グラフ: 左右 10^5、M = 5×10^5
        const int n = TEST_SCALE == 1 ? 10000 : 100000;
        std::vector<std::pair<int, int>> es;
        for (int i = 0; i < 5 * n; ++i) es.emplace_back((int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1));
        const auto t0 = std::chrono::steady_clock::now();
        const auto c = bipartite_vertex_cover(n, n, es);
        std::cout << "[graph_vertex_cover] benchmark: bipartite_vertex_cover 左右 " << n << ", M = " << es.size() << " " << elapsed_ms(t0) << " ms  (size " << c.first.size() + c.second.size() << ")\n";
    }
}

}  // namespace vc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace vc_demo {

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
#define SHOW(expr, comment) vc_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    vc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("頂点被覆・最大独立集合（graph_vertex_cover） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  independent_set_max(g) / vertex_cover_min(g) / independent_set_max_weight(g, w) / vertex_cover_min_weight(g, w)\n"
              << "  vertex_cover_at_most_k(g, K) / bipartite_vertex_cover(nl, nr, edges) / vertex_cover_min_bipartite(g) / independent_set_max_bipartite(g)\n";

    // 5 点の閉路 0-1-2-3-4-0 に辺 0-2 を足した形
    std::vector<std::vector<int>> g(5);
    for (const auto& e : std::vector<std::pair<int, int>>{{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}, {0, 2}})
        g[e.first].push_back(e.second), g[e.second].push_back(e.first);
    std::vector<long long> w = {5, 1, 1, 4, 3};

    api("【1】 independent_set_max(g) / vertex_cover_min(g)", "vector<int>", "最大独立集合 / 最小頂点被覆（補集合）。N ≤ 64", "O(1.4^N くらい)");
    note("g: 5 点の閉路 0-1-2-3-4-0 に辺 0-2 を足したもの");
    SHOW(independent_set_max(g), "どの 2 つも隣り合わない最大の頂点の集合");
    SHOW(vertex_cover_min(g), "全部の辺を覆う最小の頂点の集合");

    api("【2】 independent_set_max_weight(g, w) / vertex_cover_min_weight(g, w)", "pair<long long, vector<int>>", "重み付き（重みの和, 頂点の一覧）。w は 0 以上（独立集合のほうは負でもよい）", "O(1.4^N くらい)");
    note("w = [5, 1, 1, 4, 3]");
    SHOW(independent_set_max_weight(g, w), "重みの和が最大の独立集合");
    SHOW(vertex_cover_min_weight(g, w), "重みの和が最小の被覆");

    api("【3】 vertex_cover_at_most_k(g, K)", "optional<vector<int>>", "大きさ K 以下の頂点被覆（無ければ nullopt）。N, M が大きくても K が小さければ速い", "O(K(N+M) + 1.47^K K^2) くらい");
    SHOW(vertex_cover_at_most_k(g, 3), "3 個で覆える");
    SHOW(vertex_cover_at_most_k(g, 2), "2 個では覆えない");
    {
        std::vector<std::vector<int>> star(100000);  // 頂点 0 から 99999 本の辺
        for (int i = 1; i < 100000; ++i) star[0].push_back(i), star[i].push_back(0);
        note("N = 100000 の星グラフ（中心 0）に K = 1 → " + to_s(vertex_cover_at_most_k(star, 1)));
    }

    api("【4】 bipartite_vertex_cover(nl, nr, edges)", "pair<vector<int>, vector<int>>", "二部グラフの最小頂点被覆 {左の一覧, 右の一覧}（König の定理）", "O(M √N)");
    {
        const std::vector<std::pair<int, int>> edges = {{0, 0}, {0, 1}, {1, 1}, {2, 1}, {2, 2}};
        SHOW(bipartite_vertex_cover(3, 3, edges), "左 3 点・右 3 点、辺 (0,0) (0,1) (1,1) (2,1) (2,2)");
    }

    api("【5】 vertex_cover_min_bipartite(g) / independent_set_max_bipartite(g)", "optional<vector<int>>", "二部グラフ（偶数長の閉路だけ）の最小頂点被覆 / 最大独立集合。二部でなければ nullopt", "O(N + M √N)");
    {
        std::vector<std::vector<int>> sq(4);  // 4 点の閉路
        for (int i = 0; i < 4; ++i) sq[i].push_back((i + 1) % 4), sq[(i + 1) % 4].push_back(i);
        SHOW(vertex_cover_min_bipartite(sq), "4 点の閉路は 2 点で覆える");
        SHOW(independent_set_max_bipartite(sq), "その補集合");
        SHOW(vertex_cover_min_bipartite(g), "g は三角形 0-1-2 を含むので二部グラフではない");
    }
}

}  // namespace vc_demo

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
    vc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    vc_test::benchmark();    // 速度計測
    vc_demo::demo();         // 使い方デモ
    return 0;
}

