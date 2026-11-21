// =============================================================================
//  中国人郵便配達問題（全部の辺を 1 回以上通って戻る最短の長さと、その巡回路。無向・有向）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  無向: 次数が奇数の頂点（K 個）を最短路でペアにして、そのペアの最短路の辺をもう 1 回ずつ足せば全部の次数が偶数になり、
//        オイラー閉路ができる。ペアの取り方は最小重みの完全マッチング（bit DP）。
//        K 回の Dijkstra O(K M log N) ＋ bit DP O(2^K K)
//  有向: 各頂点の（入次数 − 出次数）を、辺をコピーして足すことで 0 にする。「入次数が多い頂点 → 出次数が多い頂点」へ
//        辺に沿って流す最小費用流（辺の費用 = 重み、容量は無制限）で、どの辺を何回足すかが決まる
//    例: 「全部の道を 1 回以上通って出発点に戻る最短の道のり」「一筆書きにするために足す辺の最小の重み」
//
//  機能一覧（頂点は 0〜N−1、辺は PostmanEdge{u, v, w}（w ≥ 0）の vector。多重辺・自己ループ可。start は出発点で、省略（−1）なら最初の辺の u）  計算量
//    chinese_postman(n, edges, start = -1)              無向グラフ。→ optional<PostmanResult>              O(K M log N + 2^K K)
//    chinese_postman_length(n, edges)                   無向グラフ。長さだけ（巡回路は作らない）→ optional<long long>
//    chinese_postman_directed(n, edges, start = -1)     有向グラフ（辺は u → v）。→ optional<PostmanResult>   最小費用流（流量 ≤ M）
//    chinese_postman_directed_length(n, edges)          有向グラフ。長さだけ → optional<long long>
//      結果 PostmanResult r: r.length（巡回路の長さ = 辺の重みの総和）/ r.vertices（頂点の列。start から始まり start で終わる。長さ = 通る辺の数 + 1）/
//                            r.edge_ids（通る辺の番号の列。edges の添字。同じ辺を 2 回以上通ることもある）
//      nullopt になる場合: 辺のある頂点がつながっていない（有向は強連結でない）、start に辺がない
//      辺がないとき: 長さ 0、r.vertices は空（start 指定があるときは {start}）、r.edge_ids は空
//
//  注意: 奇数次数の頂点の数 K は 24 以下（超えると abort。メモリ 8 × 2^K byte）。K ≤ 20 なら 2^K K = 2×10^7 で十分速い。重みは 0 以上
//        有向版は最小費用流（最短路を 1 本ずつ・同じ長さの路はまとめて流す）で、不足を埋める流量が大きい大きなグラフには向かない
//        辺をコピーした巡回路の長さは M を超えることがある（コピー分の辺も全部並べる）ので、頂点の列が長くなりすぎる入力に注意
//  速さの目安: 無向（N = 2×10^5、M = 4.5×10^5、K = 20）約 2 秒（ほとんどが K = 20 回の Dijkstra）、N = 40・K = 20 の bit DP 約 0.01 秒。
//    有向（N = 2000、M = 10^4 のランダムな強連結グラフ）約 0.9 秒。最小費用流は流す量が多いと遅い（N = 2×10^4、M = 10^5 のランダムなグラフは 1 分以上かかった）ので、有向版は M が 10^4 くらいまで
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    cpp_test::random_test()  … 辺を足す回数の全探索・全ペアの再帰との突き合わせ、巡回路の検査
//    cpp_test::benchmark()    … 速度計測
//    cpp_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
struct PostmanEdge {
    int u, v;
    long long w;
};
struct PostmanResult {
    long long length = 0;
    std::vector<int> vertices;
    std::vector<int> edge_ids;
};

namespace cpp_internal {
constexpr long long INF = 4000000000000000000LL;
[[noreturn]] inline void fail(const char* func, const char* msg) {
    std::cerr << func << ": " << msg << "\n";
    std::abort();
}
inline void validate(const char* func, int n, const std::vector<PostmanEdge>& es) {
    for (const auto& e : es) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n) fail(func, "頂点の番号が範囲外");
        if (e.w < 0) fail(func, "重みは 0 以上");
    }
}
// 頂点の列と辺の番号の列を作る共通部分（Hierholzer、非再帰）。
// 辺 c は from[c] → to[c]（undirected なら両向き）、orig[c] = 元の辺の番号
inline void euler_circuit(int n, int s, bool undirected, const std::vector<int>& from, const std::vector<int>& to, const std::vector<int>& orig, PostmanResult& res) {
    const int mc = (int)from.size();
    std::vector<int> start(n + 1, 0), hto, hid;
    for (int c = 0; c < mc; ++c) {
        ++start[from[c] + 1];
        if (undirected) ++start[to[c] + 1];
    }
    for (int v = 0; v < n; ++v) start[v + 1] += start[v];
    hto.resize(start[n]), hid.resize(start[n]);
    std::vector<int> pos(start.begin(), start.end() - 1);
    for (int c = 0; c < mc; ++c) {
        hto[pos[from[c]]] = to[c], hid[pos[from[c]]++] = c;
        if (undirected) hto[pos[to[c]]] = from[c], hid[pos[to[c]]++] = c;
    }
    std::vector<int> it(start.begin(), start.end() - 1);
    std::vector<char> used(mc, 0);
    std::vector<std::pair<int, int>> stk;  // (頂点, そこに着くのに使った辺。なければ −1)
    stk.reserve(mc + 1);
    stk.emplace_back(s, -1);
    res.vertices.clear(), res.edge_ids.clear();
    while (!stk.empty()) {
        const int v = stk.back().first;
        while (it[v] < start[v + 1] && used[hid[it[v]]]) ++it[v];
        if (it[v] < start[v + 1]) {
            const int c = hid[it[v]], u = hto[it[v]];
            ++it[v];
            used[c] = 1;
            stk.emplace_back(u, c);
        } else {
            res.vertices.push_back(v);
            if (stk.back().second >= 0) res.edge_ids.push_back(orig[stk.back().second]);
            stk.pop_back();
        }
    }
    std::reverse(res.vertices.begin(), res.vertices.end());
    std::reverse(res.edge_ids.begin(), res.edge_ids.end());
}

inline std::optional<PostmanResult> undirected(int n, const std::vector<PostmanEdge>& es, int start, bool build) {
    validate("chinese_postman", n, es);
    const int m = (int)es.size();
    PostmanResult res;
    if (m == 0) {
        if (start >= 0) res.vertices.push_back(start);
        return res;
    }
    const int s = start >= 0 ? start : es[0].u;
    std::vector<int> adj_start(n + 1, 0), adj_to(2 * (size_t)m), adj_id(2 * (size_t)m), deg(n, 0);
    for (const auto& e : es) ++adj_start[e.u + 1], ++adj_start[e.v + 1], ++deg[e.u], ++deg[e.v];
    for (int v = 0; v < n; ++v) adj_start[v + 1] += adj_start[v];
    {
        std::vector<int> pos(adj_start.begin(), adj_start.end() - 1);
        for (int i = 0; i < m; ++i) {
            adj_to[pos[es[i].u]] = es[i].v, adj_id[pos[es[i].u]++] = i;
            adj_to[pos[es[i].v]] = es[i].u, adj_id[pos[es[i].v]++] = i;
        }
    }
    if (deg[s] == 0) return std::nullopt;
    {  // つながっているか
        std::vector<char> seen(n, 0);
        std::vector<int> q(1, s);
        seen[s] = 1;
        for (size_t h = 0; h < q.size(); ++h)
            for (int i = adj_start[q[h]]; i < adj_start[q[h] + 1]; ++i)
                if (!seen[adj_to[i]]) seen[adj_to[i]] = 1, q.push_back(adj_to[i]);
        for (int v = 0; v < n; ++v)
            if (deg[v] > 0 && !seen[v]) return std::nullopt;
    }
    long long total = 0;
    for (const auto& e : es) total += e.w;
    std::vector<int> odd;
    for (int v = 0; v < n; ++v)
        if (deg[v] % 2) odd.push_back(v);
    const int K = (int)odd.size();
    if (K > 24) fail("chinese_postman", "奇数次数の頂点が 24 個を超える");
    std::vector<int> extra;  // 足す辺（元の辺の番号）
    long long add = 0;
    if (K > 0) {
        std::vector<std::vector<int>> par(build ? K : 0);
        std::vector<std::vector<long long>> d(K, std::vector<long long>(K, 0));
        std::vector<long long> dist(n);
        std::vector<int> pe(n);
        for (int i = 0; i < K; ++i) {
            std::fill(dist.begin(), dist.end(), INF);
            std::fill(pe.begin(), pe.end(), -1);
            std::priority_queue<std::pair<long long, int>, std::vector<std::pair<long long, int>>, std::greater<std::pair<long long, int>>> pq;
            dist[odd[i]] = 0;
            pq.emplace(0, odd[i]);
            while (!pq.empty()) {
                const auto [dv, v] = pq.top();
                pq.pop();
                if (dv > dist[v]) continue;
                for (int k = adj_start[v]; k < adj_start[v + 1]; ++k) {
                    const long long nd = dv + es[adj_id[k]].w;
                    if (nd < dist[adj_to[k]]) dist[adj_to[k]] = nd, pe[adj_to[k]] = adj_id[k], pq.emplace(nd, adj_to[k]);
                }
            }
            for (int j = 0; j < K; ++j) d[i][j] = dist[odd[j]];
            if (build) par[i] = pe;
        }
        std::vector<long long> dp((size_t)1 << K, INF);
        dp[0] = 0;
        for (unsigned mask = 1; mask < (1u << K); ++mask) {
            if (__builtin_popcount(mask) & 1) continue;
            const int i = __builtin_ctz(mask);
            const unsigned rest = mask ^ (1u << i);
            long long best = INF;
            for (unsigned r = rest; r; r &= r - 1) {
                const int j = __builtin_ctz(r);
                const long long x = dp[rest ^ (1u << j)] + d[i][j];
                if (x < best) best = x;
            }
            dp[mask] = best;
        }
        add = dp[(1u << K) - 1];
        if (build) {
            unsigned mask = (1u << K) - 1;
            while (mask) {
                const int i = __builtin_ctz(mask);
                const unsigned rest = mask ^ (1u << i);
                int jj = -1;
                for (unsigned r = rest; r; r &= r - 1) {
                    const int j = __builtin_ctz(r);
                    if (dp[mask] == dp[rest ^ (1u << j)] + d[i][j]) {
                        jj = j;
                        break;
                    }
                }
                for (int v = odd[jj]; v != odd[i];) {  // odd[i] から odd[jj] への最短路の辺を足す
                    const int e = par[i][v];
                    extra.push_back(e);
                    v = es[e].u == v ? es[e].v : es[e].u;
                }
                mask = rest ^ (1u << jj);
            }
        }
    }
    res.length = total + add;
    if (!build) return res;
    std::vector<int> from, to, orig;
    for (int i = 0; i < m; ++i) from.push_back(es[i].u), to.push_back(es[i].v), orig.push_back(i);
    for (const int e : extra) from.push_back(es[e].u), to.push_back(es[e].v), orig.push_back(e);
    euler_circuit(n, s, true, from, to, orig, res);
    return res;
}

// 最小費用流（容量・費用とも非負、Dijkstra + ポテンシャル）
struct MinCostFlow {
    struct E {
        int to;
        long long cap, cost;
    };
    std::vector<E> e;
    std::vector<std::vector<int>> g;
    explicit MinCostFlow(int n) : g(n) {}
    int add(int u, int v, long long cap, long long cost) {
        g[u].push_back((int)e.size()), e.push_back({v, cap, cost});
        g[v].push_back((int)e.size()), e.push_back({u, 0, -cost});
        return (int)e.size() - 2;
    }
    // 流せるだけ流して費用を返す。Dijkstra でポテンシャルを更新したあと、最短路だけの辺（簡約費用 0）で Dinic のように何本もまとめて流す
    long long run(int s, int t) {
        const int n = (int)g.size();
        std::vector<long long> h(n, 0), dist(n);
        std::vector<int> level(n), it(n), stk;
        long long cost = 0;
        for (;;) {
            std::fill(dist.begin(), dist.end(), INF);
            std::priority_queue<std::pair<long long, int>, std::vector<std::pair<long long, int>>, std::greater<std::pair<long long, int>>> pq;
            dist[s] = 0;
            pq.emplace(0, s);
            while (!pq.empty()) {
                const auto [dv, v] = pq.top();
                pq.pop();
                if (dv > dist[v]) continue;
                if (v == t) break;  // t までの距離が確定すればよい（残りは dist[t] 以上）
                for (const int id : g[v]) {
                    if (e[id].cap <= 0) continue;
                    const long long nd = dv + e[id].cost + h[v] - h[e[id].to];
                    if (nd < dist[e[id].to]) dist[e[id].to] = nd, pq.emplace(nd, e[id].to);
                }
            }
            if (dist[t] >= INF) break;
            for (int v = 0; v < n; ++v) h[v] += std::min(dist[v], dist[t]);  // t より遠い（届かない）頂点も dist[t] だけ進めて、簡約費用を非負に保つ
            for (;;) {  // 簡約費用 0 の辺だけで BFS の層を作り、塞がるまで流す
                std::fill(level.begin(), level.end(), -1);
                std::vector<int> q(1, s);
                level[s] = 0;
                for (size_t qi = 0; qi < q.size(); ++qi)
                    for (const int id : g[q[qi]])
                        if (e[id].cap > 0 && level[e[id].to] < 0 && e[id].cost + h[q[qi]] - h[e[id].to] == 0) level[e[id].to] = level[q[qi]] + 1, q.push_back(e[id].to);
                if (level[t] < 0) break;
                std::fill(it.begin(), it.end(), 0);
                stk.clear();
                for (;;) {
                    const int v = stk.empty() ? s : e[stk.back()].to;
                    if (v == t) {
                        long long f = INF;
                        for (const int id : stk) f = std::min(f, e[id].cap);
                        for (const int id : stk) e[id].cap -= f, e[id ^ 1].cap += f;
                        cost += f * (h[t] - h[s]);
                        stk.clear();
                        continue;
                    }
                    bool moved = false;
                    for (; it[v] < (int)g[v].size(); ++it[v]) {
                        const int id = g[v][it[v]];
                        const int u = e[id].to;
                        if (e[id].cap > 0 && level[u] == level[v] + 1 && e[id].cost + h[v] - h[u] == 0) {
                            stk.push_back(id);
                            moved = true;
                            break;
                        }
                    }
                    if (moved) continue;
                    if (stk.empty()) break;
                    level[v] = -1;  // 行き止まり
                    stk.pop_back();
                }
            }
        }
        return cost;
    }
};

inline std::optional<PostmanResult> directed(int n, const std::vector<PostmanEdge>& es, int start, bool build) {
    validate("chinese_postman_directed", n, es);
    const int m = (int)es.size();
    PostmanResult res;
    if (m == 0) {
        if (start >= 0) res.vertices.push_back(start);
        return res;
    }
    const int s = start >= 0 ? start : es[0].u;
    std::vector<long long> bal(n, 0);  // 入次数 − 出次数
    std::vector<char> has(n, 0);
    long long total = 0;
    for (const auto& e : es) --bal[e.u], ++bal[e.v], has[e.u] = has[e.v] = 1, total += e.w;
    if (!has[s]) return std::nullopt;
    for (int pass = 0; pass < 2; ++pass) {  // s から全部の辺のある頂点に行けて、s に戻れるか（強連結）
        std::vector<std::vector<int>> g(n);
        for (const auto& e : es) pass == 0 ? g[e.u].push_back(e.v) : g[e.v].push_back(e.u);
        std::vector<char> seen(n, 0);
        std::vector<int> q(1, s);
        seen[s] = 1;
        for (size_t h = 0; h < q.size(); ++h)
            for (const int u : g[q[h]])
                if (!seen[u]) seen[u] = 1, q.push_back(u);
        for (int v = 0; v < n; ++v)
            if (has[v] && !seen[v]) return std::nullopt;
    }
    MinCostFlow mcf(n + 2);
    long long need = 0;
    for (int v = 0; v < n; ++v) {
        if (bal[v] > 0) mcf.add(n, v, bal[v], 0), need += bal[v];  // 入次数が多い頂点から辺を足して出ていく
        if (bal[v] < 0) mcf.add(v, n + 1, -bal[v], 0);
    }
    std::vector<int> eid(m);
    for (int i = 0; i < m; ++i) eid[i] = mcf.add(es[i].u, es[i].v, need + 1, es[i].w);
    const long long cost = mcf.run(n, n + 1);
    res.length = total + cost;
    if (!build) return res;
    std::vector<int> from, to, orig;
    for (int i = 0; i < m; ++i) {
        const long long copies = 1 + mcf.e[eid[i] ^ 1].cap;  // 逆辺の容量 = 流した量
        for (long long k = 0; k < copies; ++k) from.push_back(es[i].u), to.push_back(es[i].v), orig.push_back(i);
    }
    euler_circuit(n, s, false, from, to, orig, res);
    return res;
}
}  // namespace cpp_internal

// 無向グラフの中国人郵便配達問題（長さと巡回路）
inline std::optional<PostmanResult> chinese_postman(int n, const std::vector<PostmanEdge>& edges, int start = -1) {
    return cpp_internal::undirected(n, edges, start, true);
}
// 無向グラフ: 長さだけ
inline std::optional<long long> chinese_postman_length(int n, const std::vector<PostmanEdge>& edges) {
    const auto r = cpp_internal::undirected(n, edges, -1, false);
    if (!r) return std::nullopt;
    return r->length;
}
// 有向グラフの中国人郵便配達問題（長さと巡回路）
inline std::optional<PostmanResult> chinese_postman_directed(int n, const std::vector<PostmanEdge>& edges, int start = -1) {
    return cpp_internal::directed(n, edges, start, true);
}
// 有向グラフ: 長さだけ
inline std::optional<long long> chinese_postman_directed_length(int n, const std::vector<PostmanEdge>& edges) {
    const auto r = cpp_internal::directed(n, edges, -1, false);
    if (!r) return std::nullopt;
    return r->length;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace cpp_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define CPP_CHECK(...)                                                                                          \
    do {                                                                                                        \
        if (!(__VA_ARGS__)) {                                                                                   \
            std::cerr << "[graph_chinese_postman] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                       \
        }                                                                                                       \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 辺のある頂点が（有向なら強）連結か
static bool connected(int n, const std::vector<PostmanEdge>& es, bool directed) {
    if (es.empty()) return true;
    std::vector<std::vector<char>> r(n, std::vector<char>(n, 0));
    for (int i = 0; i < n; ++i) r[i][i] = 1;
    for (const auto& e : es) {
        r[e.u][e.v] = 1;
        if (!directed) r[e.v][e.u] = 1;
    }
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (r[i][k] && r[k][j]) r[i][j] = 1;
    std::vector<char> has(n, 0);
    for (const auto& e : es) has[e.u] = has[e.v] = 1;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (has[i] && has[j] && !r[i][j]) return false;
    return true;
}

// 巡回路の検査: start から始まって戻り、辺の番号の列が頂点の列と合い、全部の辺を使い、長さが一致する
static void verify(int n, const std::vector<PostmanEdge>& es, const PostmanResult& r, long long want_len, bool directed, int start) {
    (void)n;
    CPP_CHECK(r.length == want_len);
    CPP_CHECK(r.vertices.size() == r.edge_ids.size() + 1);
    CPP_CHECK(r.vertices.front() == start && r.vertices.back() == start);
    std::vector<int> cnt(es.size(), 0);
    long long len = 0;
    for (size_t i = 0; i < r.edge_ids.size(); ++i) {
        const auto& e = es[r.edge_ids[i]];
        const int a = r.vertices[i], b = r.vertices[i + 1];
        CPP_CHECK((e.u == a && e.v == b) || (!directed && e.u == b && e.v == a));
        ++cnt[r.edge_ids[i]];
        len += e.w;
    }
    CPP_CHECK(len == want_len);
    for (const int c : cnt) CPP_CHECK(c >= 1);
}

// 奇数次数の頂点を全部のペアの再帰で最短路（Floyd–Warshall）で結ぶ愚直解
static long long naive_pair(std::vector<int>& odd, const std::vector<std::vector<long long>>& dist, std::vector<char>& used) {
    int i = 0;
    while (i < (int)odd.size() && used[i]) ++i;
    if (i == (int)odd.size()) return 0;
    used[i] = 1;
    long long best = (long long)4e18;
    for (int j = i + 1; j < (int)odd.size(); ++j)
        if (!used[j]) {
            used[j] = 1;
            best = std::min(best, dist[odd[i]][odd[j]] + naive_pair(odd, dist, used));
            used[j] = 0;
        }
    used[i] = 0;
    return best;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) 無向: 辺を足す（各辺 0 回か 1 回）全探索と比較
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 6);
        const int m = (int)rnd(rng, 0, 9);
        std::vector<PostmanEdge> es;
        for (int i = 0; i < m; ++i) es.push_back(PostmanEdge{(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, it % 3 == 0 ? 1 : 6)});
        const bool conn = connected(n, es, false);
        const auto r = chinese_postman(n, es);
        const auto len = chinese_postman_length(n, es);
        if (!conn) {
            CPP_CHECK(!r.has_value() && !len.has_value());
            ++cases;
            continue;
        }
        long long total = 0;
        for (const auto& e : es) total += e.w;
        long long best = (long long)4e18;
        for (int mask = 0; mask < (1 << m); ++mask) {
            std::vector<int> deg(n, 0);
            long long add = 0;
            for (int i = 0; i < m; ++i) {
                ++deg[es[i].u], ++deg[es[i].v];
                if (mask >> i & 1) ++deg[es[i].u], ++deg[es[i].v], add += es[i].w;
            }
            bool ok = true;
            for (int v = 0; v < n; ++v)
                if (deg[v] % 2) ok = false;
            if (ok) best = std::min(best, add);
        }
        CPP_CHECK(r.has_value() && len.has_value() && *len == total + best);
        if (m == 0) {
            CPP_CHECK(r->vertices.empty() && r->edge_ids.empty() && r->length == 0);
        } else {
            verify(n, es, *r, total + best, false, es[0].u);
            const int st = (int)rnd(rng, 0, n - 1);  // 出発点の指定
            bool has = false;
            for (const auto& e : es) has |= e.u == st || e.v == st;
            const auto r2 = chinese_postman(n, es, st);
            CPP_CHECK(r2.has_value() == has);
            if (has) verify(n, es, *r2, total + best, false, st);
        }
        cases += 4;
    }
    // (2) 無向: 奇数次数の頂点が多い（K ≤ 10）グラフを、全ペアの再帰＋Floyd–Warshall と比較
    for (int it = 0; it < 40 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 14);
        std::vector<PostmanEdge> es;
        for (int v = 1; v < n; ++v) es.push_back(PostmanEdge{(int)rnd(rng, 0, v - 1), v, rnd(rng, 0, 20)});  // 木
        const int extra = (int)rnd(rng, 0, 2 * n);
        for (int i = 0; i < extra; ++i) es.push_back(PostmanEdge{(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, 20)});
        std::vector<int> deg(n, 0);
        for (const auto& e : es) ++deg[e.u], ++deg[e.v];
        std::vector<int> odd;
        for (int v = 0; v < n; ++v)
            if (deg[v] % 2) odd.push_back(v);
        if (odd.size() > 12) {  // 多すぎるときは辺を足して減らす
            for (size_t i = 12; i + 1 < odd.size(); i += 2) es.push_back(PostmanEdge{odd[i], odd[i + 1], rnd(rng, 0, 20)});
            std::fill(deg.begin(), deg.end(), 0);
            for (const auto& e : es) ++deg[e.u], ++deg[e.v];
            odd.clear();
            for (int v = 0; v < n; ++v)
                if (deg[v] % 2) odd.push_back(v);
        }
        std::vector<std::vector<long long>> dist(n, std::vector<long long>(n, (long long)1e15));
        for (int i = 0; i < n; ++i) dist[i][i] = 0;
        long long total = 0;
        for (const auto& e : es) dist[e.u][e.v] = std::min(dist[e.u][e.v], e.w), dist[e.v][e.u] = std::min(dist[e.v][e.u], e.w), total += e.w;
        for (int k = 0; k < n; ++k)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) dist[i][j] = std::min(dist[i][j], dist[i][k] + dist[k][j]);
        std::vector<char> used(odd.size(), 0);
        const long long want = total + naive_pair(odd, dist, used);
        const auto r = chinese_postman(n, es);
        CPP_CHECK(r.has_value());
        verify(n, es, *r, want, false, es[0].u);
        cases += 2;
    }
    // (3) 有向: 強連結なグラフ（全部の頂点を通る閉路 + 余分な辺）を、辺をコピーする回数の全探索と比較
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 4);
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<PostmanEdge> es;
        if (n > 1)
            for (int i = 0; i < n; ++i) es.push_back(PostmanEdge{perm[i], perm[(i + 1) % n], rnd(rng, 0, 6)});
        const int extra = (int)rnd(rng, 0, 3);
        for (int i = 0; i < extra; ++i) es.push_back(PostmanEdge{(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, it % 3 == 0 ? 1 : 6)});
        if (n == 1 && es.empty()) es.push_back(PostmanEdge{0, 0, 1});
        const int m = (int)es.size();
        long long total = 0;
        for (const auto& e : es) total += e.w;
        // 各辺を 0〜extra 回コピーして、各頂点の入次数 = 出次数にする最小費用
        long long best = (long long)4e18;
        std::vector<int> t(m, 0);
        for (;;) {
            std::vector<int> bal(n, 0);
            long long add = 0;
            for (int i = 0; i < m; ++i) bal[es[i].u] += 1 + t[i], bal[es[i].v] -= 1 + t[i], add += (long long)t[i] * es[i].w;
            bool ok = true;
            for (int v = 0; v < n; ++v)
                if (bal[v]) ok = false;
            if (ok) best = std::min(best, add);
            int p = 0;
            while (p < m && t[p] == extra) t[p++] = 0;
            if (p == m) break;
            ++t[p];
        }
        const auto r = chinese_postman_directed(n, es);
        const auto len = chinese_postman_directed_length(n, es);
        CPP_CHECK(r.has_value() && len.has_value() && *len == total + best);
        verify(n, es, *r, total + best, true, es[0].u);
        const int st = (int)rnd(rng, 0, n - 1);
        bool has = false;
        for (const auto& e : es) has |= e.u == st || e.v == st;
        const auto r2 = chinese_postman_directed(n, es, st);
        CPP_CHECK(r2.has_value() == has);
        if (has) verify(n, es, *r2, total + best, true, st);
        cases += 4;
    }
    // (4) 有向: 強連結でないもの・辺なし・自己ループだけ
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 5);
        const int m = (int)rnd(rng, 0, 7);
        std::vector<PostmanEdge> es;
        for (int i = 0; i < m; ++i) es.push_back(PostmanEdge{(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, 5)});
        const bool conn = connected(n, es, true);
        const auto len = chinese_postman_directed_length(n, es);
        CPP_CHECK(len.has_value() == conn);
        if (conn && m > 0) {
            const auto r = chinese_postman_directed(n, es);
            CPP_CHECK(r.has_value() && *len == r->length);
            verify(n, es, *r, *len, true, es[0].u);
        }
        cases += 2;
    }
    {  // 境界: 辺なし・自己ループ 1 本・2 点の往復・つながらない無向
        CPP_CHECK(chinese_postman(3, {}).has_value() && chinese_postman(3, {})->length == 0 && chinese_postman(3, {})->vertices.empty());
        CPP_CHECK(chinese_postman(3, {}, 2)->vertices == std::vector<int>{2});
        const auto a = chinese_postman(1, {PostmanEdge{0, 0, 5}});
        CPP_CHECK(a && a->length == 5 && a->vertices == std::vector<int>({0, 0}) && a->edge_ids == std::vector<int>({0}));
        const auto b = chinese_postman(2, {PostmanEdge{0, 1, 3}});
        CPP_CHECK(b && b->length == 6 && b->vertices.size() == 3);
        CPP_CHECK(!chinese_postman(4, {PostmanEdge{0, 1, 1}, PostmanEdge{2, 3, 1}}).has_value());
        CPP_CHECK(!chinese_postman_directed(2, {PostmanEdge{0, 1, 1}}).has_value());
        cases += 6;
    }
    std::cout << "[graph_chinese_postman] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_chinese_postman] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {  // 無向: N = 2×10^5、M = 4×10^5 で奇数次数の頂点がちょうど 20 個
        const int n = TEST_SCALE == 1 ? 300 : 200000;  // デバッグビルドの priority_queue は操作ごとに O(サイズ) の検査をするので小さく
        std::vector<PostmanEdge> es;
        for (int v = 1; v < n; ++v) es.push_back(PostmanEdge{(int)rnd(rng, 0, v - 1), v, rnd(rng, 1, 1000)});
        for (int i = 0; i < n; ++i) es.push_back(PostmanEdge{(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 1, 1000)});
        std::vector<int> deg(n, 0);
        for (const auto& e : es) ++deg[e.u], ++deg[e.v];
        std::vector<int> odd;
        for (int v = 0; v < n; ++v)
            if (deg[v] % 2) odd.push_back(v);
        for (size_t i = 20; i + 1 < odd.size(); i += 2) es.push_back(PostmanEdge{odd[i], odd[i + 1], rnd(rng, 1, 1000)});
        const auto t0 = std::chrono::steady_clock::now();
        const auto len = chinese_postman_length(n, es);
        const long long ms1 = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto r = chinese_postman(n, es);
        std::cout << "[graph_chinese_postman] benchmark: 無向 N = " << n << ", M = " << es.size() << ", K = 20: chinese_postman_length " << ms1 << " ms / chinese_postman（巡回路つき） " << elapsed_ms(t1) << " ms  (" << *len % 1000 << ", "
                  << r->vertices.size() << ")\n";
    }
    {  // 無向: K = 20 で M が小さい（bit DP が主）
        const int n = 40;
        std::vector<PostmanEdge> es;
        for (int v = 1; v < n; ++v) es.push_back(PostmanEdge{(int)rnd(rng, 0, v - 1), v, rnd(rng, 1, 1000)});
        std::vector<int> deg(n, 0);
        for (const auto& e : es) ++deg[e.u], ++deg[e.v];
        std::vector<int> odd;
        for (int v = 0; v < n; ++v)
            if (deg[v] % 2) odd.push_back(v);
        for (size_t i = 20; i + 1 < odd.size(); i += 2) es.push_back(PostmanEdge{odd[i], odd[i + 1], rnd(rng, 1, 1000)});
        int k = 0;
        std::fill(deg.begin(), deg.end(), 0);
        for (const auto& e : es) ++deg[e.u], ++deg[e.v];
        for (int v = 0; v < n; ++v) k += deg[v] % 2;
        const auto t0 = std::chrono::steady_clock::now();
        const auto len = chinese_postman_length(n, es);
        std::cout << "[graph_chinese_postman] benchmark: 無向 N = " << n << ", K = " << k << " (bit DP) " << elapsed_ms(t0) << " ms  (" << *len % 1000 << ")\n";
    }
    {  // 有向: N = 2000、M = 10^4（不足を埋める流量が大きいと SSP は遅い）
        const int n = TEST_SCALE == 1 ? 60 : 2000;
        std::vector<PostmanEdge> es;
        for (int v = 0; v < n; ++v) es.push_back(PostmanEdge{v, (v + 1) % n, rnd(rng, 1, 1000)});
        for (int i = 0; i < 4 * n; ++i) es.push_back(PostmanEdge{(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 1, 1000)});
        const auto t0 = std::chrono::steady_clock::now();
        const auto len = chinese_postman_directed_length(n, es);
        const long long ms1 = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto r = chinese_postman_directed(n, es);
        std::cout << "[graph_chinese_postman] benchmark: 有向 N = " << n << ", M = " << es.size() << ": chinese_postman_directed_length " << ms1 << " ms / chinese_postman_directed（巡回路つき） " << elapsed_ms(t1) << " ms  (" << *len % 1000 << ", "
                  << r->vertices.size() << ")\n";
    }
}

}  // namespace cpp_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace cpp_demo {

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
#define SHOW(expr, comment) cpp_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    cpp_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("中国人郵便配達問題（graph_chinese_postman） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  chinese_postman(n, edges, start = -1) / chinese_postman_length(n, edges)\n"
              << "  chinese_postman_directed(n, edges, start = -1) / chinese_postman_directed_length(n, edges)\n"
              << "  辺 PostmanEdge{u, v, w}、結果 PostmanResult: length / vertices / edge_ids\n";

    api("【1】 chinese_postman(n, edges, start) / chinese_postman_length(n, edges)", "optional<PostmanResult> / optional<long long>", "無向グラフの全部の辺を 1 回以上通って戻る最短の長さと巡回路 / 長さだけ（つながっていなければ nullopt）", "O(K M log N + 2^K K)");
    RUN(std::vector<PostmanEdge> es = {{0, 1, 1}, {1, 2, 2}, {2, 3, 3}, {3, 0, 4}, {0, 2, 5}});
    note("4 点の閉路 0-1-2-3-0（重み 1, 2, 3, 4）と対角線 0-2（重み 5）。次数が奇数なのは頂点 0 と 2");
    SHOW(chinese_postman_length(4, es), "辺の重みの和 15 + 0 と 2 を結ぶ最短路（0-1-2 で 3）");
    RUN(auto r = chinese_postman(4, es));
    SHOW(r->length, "巡回路の長さ");
    SHOW(r->vertices, "頂点の列（start = 最初の辺の u = 0 から始まって戻る）");
    SHOW(r->edge_ids, "通る辺の番号の列（同じ辺を 2 回通ることがある）");
    RUN(auto r2 = chinese_postman(4, es, 2));
    SHOW(r2->vertices, "start = 2 から始める");
    SHOW(chinese_postman_length(4, std::vector<PostmanEdge>{{0, 1, 1}, {2, 3, 1}}), "つながっていない → nullopt");

    api("【2】 chinese_postman_directed(n, edges, start) / chinese_postman_directed_length(n, edges)", "optional<PostmanResult> / optional<long long>", "有向グラフ（辺は u → v）の全部の辺を 1 回以上通って戻る最短の長さと巡回路（強連結でなければ nullopt）", "最小費用流");
    RUN(std::vector<PostmanEdge> ds = {{0, 1, 1}, {1, 2, 1}, {2, 0, 1}, {0, 2, 10}, {2, 1, 2}});
    note("三角形 0→1→2→0（重み 1）に 0→2（重み 10）と 2→1（重み 2）を足したもの");
    SHOW(chinese_postman_directed_length(3, ds), "辺の重みの和 15 + 足す辺（頂点 2 の出次数が多く、頂点 0 の出次数が足りない…を最小費用流で埋める）");
    RUN(auto d = chinese_postman_directed(3, ds));
    SHOW(d->length, "巡回路の長さ");
    SHOW(d->vertices, "頂点の列");
    SHOW(d->edge_ids, "通る辺の番号の列");
    SHOW(chinese_postman_directed_length(2, std::vector<PostmanEdge>{{0, 1, 1}}), "強連結でない（戻れない）→ nullopt");
}

}  // namespace cpp_demo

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
    cpp_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    cpp_test::benchmark();    // 速度計測
    cpp_demo::demo();         // 使い方デモ
    return 0;
}

