// =============================================================================
//  推移閉包・到達可能性（有向グラフの全点対の到達判定を bitset で・クエリのオフライン一括処理・DAG の推移簡約）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  有向グラフ（閉路・自己ループ・多重辺があってもよい）で「u から v へ辺をたどって行けるか」を扱う。
//  SCC に分けて 1 つの頂点に縮め、できた DAG を行き先側から順に、各成分の「行ける頂点の集合」を bitset の OR でまとめる。
//  頂点数が大きくてメモリが足りないときは、クエリ (u, v) を先に全部もらって 64 個ずつまとめて調べる版を使う
//    例: 「N ≤ 2×10^4 くらいで到達できる頂点の個数を全頂点について求める」「到達できるかのクエリが多い」「DAG で不要な辺を消したい」
//
//  機能一覧（頂点は 0 〜 n−1。edges は {u, v}（u → v）の vector）                                計算量
//    TransitiveClosure tc(n, edges)         辺を全部渡して計算まで行う                              O(N M / 64 + (N + M))
//    TransitiveClosure tc(n); tc.add_edge(u, v); ...; tc.build();   辺を足してから計算する
//    tc.reachable(u, v)                     u から v へ行けるか（u == v は true）                    O(1)
//    tc.reach_count(u)                      u から行ける頂点の数（u 自身を含む）                      O(1)
//    tc.reach_list(u)                       u から行ける頂点の列（昇順・u 自身を含む）                 O(N / 64 + 答えの個数)
//    reachable_offline(n, edges, queries)   クエリ {u, v} 全部の答え（vector<bool>）。メモリ O(N + M + Q)   O((N + M) Q / 64)
//    transitive_reduction_keep(n, edges)    DAG の推移簡約: 辺ごとの「残す(true)/不要(false)」。       O(N M / 64 + M log M)
//                                           閉路・自己ループがあれば nullopt。同じ (u, v) の多重辺は最初の 1 本だけ残す
//    transitive_reduction_edges(n, edges)   残す辺だけの vector（元の順）。閉路があれば nullopt          〃
//
//  注意: TransitiveClosure のメモリは (SCC の数) × N / 8 バイト。N = 5×10^4 で最大 約 300 MB、N = 10^5 は無理
//        → N が大きいときは reachable_offline を使う。reach_* と reachable は build() の後に呼ぶ
//  速さの目安: N = 30000・M = 10^5 の DAG で構築 約 0.5 秒・推移簡約 約 0.5 秒、reachable_offline は N = 50000・M = 10^5・Q = 50000 で 約 1.2 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    tcl_test::random_test()  … 各頂点から BFS する愚直解との突き合わせ
//    tcl_test::benchmark()    … 速度計測
//    tcl_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace tcl_internal {
// CSR 形式の隣接リスト（辺 (u, v) を u の行に入れる）
struct Csr {
    std::vector<int> st, to;
    Csr() = default;
    Csr(int n, const std::vector<std::pair<int, int>>& edges) : st(n + 1, 0), to(edges.size()) {
        for (const auto& e : edges) ++st[e.first + 1];
        for (int i = 0; i < n; ++i) st[i + 1] += st[i];
        std::vector<int> pos(st.begin(), st.end() - 1);
        for (const auto& e : edges) to[pos[e.first]++] = e.second;
    }
};
// 非再帰の Tarjan。comp[v] = 成分番号を返し、成分の数を返す。
// 成分番号は「行き先側が先」: 辺 u → v で成分が違えば comp[u] > comp[v]
inline int scc(int n, const Csr& g, std::vector<int>& comp) {
    comp.assign(n, -1);
    std::vector<int> ord(n, -1), low(n, 0), it(g.st.begin(), g.st.begin() + n), stk, call;
    stk.reserve(n);
    call.reserve(n);
    int t = 0, nc = 0;
    for (int s = 0; s < n; ++s) {
        if (ord[s] != -1) continue;
        ord[s] = low[s] = t++;
        stk.push_back(s);
        call.push_back(s);
        while (!call.empty()) {
            const int u = call.back();
            if (it[u] < g.st[u + 1]) {
                const int v = g.to[it[u]++];
                if (ord[v] == -1) {
                    ord[v] = low[v] = t++;
                    stk.push_back(v);
                    call.push_back(v);
                } else if (comp[v] == -1) {
                    low[u] = std::min(low[u], ord[v]);
                }
            } else {
                call.pop_back();
                if (low[u] == ord[u]) {
                    while (true) {
                        const int w = stk.back();
                        stk.pop_back();
                        comp[w] = nc;
                        if (w == u) break;
                    }
                    ++nc;
                }
                if (!call.empty()) low[call.back()] = std::min(low[call.back()], low[u]);
            }
        }
    }
    return nc;
}
}  // namespace tcl_internal

struct TransitiveClosure {
    TransitiveClosure() = default;
    explicit TransitiveClosure(int n) : n_(n) {}
    TransitiveClosure(int n, const std::vector<std::pair<int, int>>& edges) : n_(n), edges_(edges) { build(); }
    void add_edge(int u, int v) { edges_.emplace_back(u, v); }
    void build() {
        const tcl_internal::Csr g(n_, edges_);
        nc_ = tcl_internal::scc(n_, g, comp_);
        W_ = (n_ + 63) >> 6;
        std::vector<int> cst(nc_ + 1, 0), cv(n_);  // 成分ごとの頂点
        for (int v = 0; v < n_; ++v) ++cst[comp_[v] + 1];
        for (int c = 0; c < nc_; ++c) cst[c + 1] += cst[c];
        {
            std::vector<int> pos(cst.begin(), cst.end() - 1);
            for (int v = 0; v < n_; ++v) cv[pos[comp_[v]]++] = v;
        }
        rows_.assign((size_t)nc_ * W_, 0);
        cnt_.assign(nc_, 0);
        std::vector<int> mark(nc_, -1);
        for (int c = 0; c < nc_; ++c) {
            unsigned long long* row = &rows_[(size_t)c * W_];
            for (int i = cst[c]; i < cst[c + 1]; ++i) row[cv[i] >> 6] |= 1ULL << (cv[i] & 63);
            for (int i = cst[c]; i < cst[c + 1]; ++i) {
                const int v = cv[i];
                for (int e = g.st[v]; e < g.st[v + 1]; ++e) {
                    const int d = comp_[g.to[e]];
                    if (d == c || mark[d] == c) continue;  // 同じ成分・同じ行き先の成分は 1 回だけ
                    mark[d] = c;
                    const unsigned long long* o = &rows_[(size_t)d * W_];
                    for (int k = 0; k < W_; ++k) row[k] |= o[k];
                }
            }
            int s = 0;
            for (int k = 0; k < W_; ++k) s += __builtin_popcountll(row[k]);
            cnt_[c] = s;
        }
    }
    bool reachable(int u, int v) const { return (rows_[(size_t)comp_[u] * W_ + (v >> 6)] >> (v & 63)) & 1; }
    int reach_count(int u) const { return cnt_[comp_[u]]; }
    std::vector<int> reach_list(int u) const {
        std::vector<int> res;
        res.reserve(cnt_[comp_[u]]);
        const unsigned long long* row = &rows_[(size_t)comp_[u] * W_];
        for (int k = 0; k < W_; ++k) {
            for (unsigned long long x = row[k]; x; x &= x - 1) res.push_back(k * 64 + __builtin_ctzll(x));
        }
        return res;
    }

   private:
    int n_ = 0, nc_ = 0, W_ = 0;
    std::vector<std::pair<int, int>> edges_;
    std::vector<int> comp_, cnt_;
    std::vector<unsigned long long> rows_;  // 成分 c の行 = rows_[c * W_ .. (c + 1) * W_)。頂点 v が行けるなら v 番目のビットが 1
};

// クエリ {u, v}（u から v へ行けるか）を全部まとめて答える。メモリは O(N + M + Q)
inline std::vector<bool> reachable_offline(int n, const std::vector<std::pair<int, int>>& edges,
                                           const std::vector<std::pair<int, int>>& queries) {
    const int Q = (int)queries.size();
    std::vector<bool> ans(Q, false);
    const tcl_internal::Csr g(n, edges);
    std::vector<int> comp;
    const int nc = tcl_internal::scc(n, g, comp);
    // 成分グラフ（c → d, d < c）の CSR
    std::vector<int> cst(nc + 1, 0), cto;
    for (int u = 0; u < n; ++u)
        for (int e = g.st[u]; e < g.st[u + 1]; ++e)
            if (comp[u] != comp[g.to[e]]) ++cst[comp[u] + 1];
    for (int c = 0; c < nc; ++c) cst[c + 1] += cst[c];
    cto.resize(cst[nc]);
    {
        std::vector<int> pos(cst.begin(), cst.end() - 1);
        for (int u = 0; u < n; ++u)
            for (int e = g.st[u]; e < g.st[u + 1]; ++e)
                if (comp[u] != comp[g.to[e]]) cto[pos[comp[u]]++] = comp[g.to[e]];
    }
    std::vector<unsigned long long> mask(nc);
    for (int base = 0; base < Q; base += 64) {
        const int m = std::min(64, Q - base);
        std::fill(mask.begin(), mask.end(), 0ULL);
        for (int j = 0; j < m; ++j) mask[comp[queries[base + j].second]] |= 1ULL << j;  // j 番目のクエリの行き先
        for (int c = 0; c < nc; ++c) {  // 行き先側（番号が小さい）から順に
            unsigned long long x = mask[c];
            for (int e = cst[c]; e < cst[c + 1]; ++e) x |= mask[cto[e]];
            mask[c] = x;
        }
        for (int j = 0; j < m; ++j) ans[base + j] = (mask[comp[queries[base + j].first]] >> j) & 1;
    }
    return ans;
}

// DAG の推移簡約。keep[i] = 辺 i を残すか。閉路・自己ループがあれば nullopt
inline std::optional<std::vector<bool>> transitive_reduction_keep(int n, const std::vector<std::pair<int, int>>& edges) {
    const int m = (int)edges.size();
    std::vector<int> indeg(n, 0);
    for (const auto& e : edges) {
        if (e.first == e.second) return std::nullopt;
        ++indeg[e.second];
    }
    const tcl_internal::Csr g(n, edges);
    std::vector<int> ord, pos(n, 0);  // トポロジカル順
    ord.reserve(n);
    for (int v = 0; v < n; ++v)
        if (indeg[v] == 0) ord.push_back(v);
    for (size_t h = 0; h < ord.size(); ++h) {
        const int u = ord[h];
        for (int e = g.st[u]; e < g.st[u + 1]; ++e)
            if (--indeg[g.to[e]] == 0) ord.push_back(g.to[e]);
    }
    if ((int)ord.size() != n) return std::nullopt;
    for (int i = 0; i < n; ++i) pos[ord[i]] = i;
    // 辺を (始点, 行き先のトポロジカル順) の順に並べる
    std::vector<int> idx(m);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        if (edges[a].first != edges[b].first) return edges[a].first < edges[b].first;
        if (edges[a].second != edges[b].second) return pos[edges[a].second] < pos[edges[b].second];
        return a < b;  // 多重辺は番号が小さいほうを残す
    });
    std::vector<int> st(n + 1, 0);
    for (const auto& e : edges) ++st[e.first + 1];
    for (int i = 0; i < n; ++i) st[i + 1] += st[i];
    const int W = (n + 63) >> 6;
    std::vector<unsigned long long> rows((size_t)n * W, 0);
    std::vector<bool> keep(m, false);
    for (int i = n - 1; i >= 0; --i) {  // 行き先側から
        const int u = ord[i];
        unsigned long long* row = &rows[(size_t)u * W];
        row[u >> 6] |= 1ULL << (u & 63);
        for (int k = st[u]; k < st[u + 1]; ++k) {
            const int id = idx[k], v = edges[id].second;
            if ((row[v >> 6] >> (v & 63)) & 1) continue;  // すでに別の道で行ける → 不要な辺
            keep[id] = true;
            const unsigned long long* o = &rows[(size_t)v * W];
            for (int j = 0; j < W; ++j) row[j] |= o[j];
        }
    }
    return keep;
}
inline std::optional<std::vector<std::pair<int, int>>> transitive_reduction_edges(int n, const std::vector<std::pair<int, int>>& edges) {
    const auto keep = transitive_reduction_keep(n, edges);
    if (!keep) return std::nullopt;
    std::vector<std::pair<int, int>> res;
    for (size_t i = 0; i < edges.size(); ++i)
        if ((*keep)[i]) res.push_back(edges[i]);
    return res;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace tcl_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define TCL_CHECK(...)                                                                                       \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[graph_transitive_closure] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                    \
        }                                                                                                    \
    } while (0)

using Edges = std::vector<std::pair<int, int>>;

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// kind 0: 何でもあり（自己ループ・多重辺あり） / 1: DAG（多重辺あり） / 2: 自己ループなしの一般グラフ
static Edges gen(std::mt19937_64& rng, int n, int m, int kind) {
    Edges es;
    if (n == 0) return es;
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    std::shuffle(p.begin(), p.end(), rng);
    for (int i = 0; i < m; ++i) {
        if (kind == 1) {
            if (n < 2) break;
            int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            if (a == b) continue;
            if (a > b) std::swap(a, b);
            es.push_back({p[a], p[b]});
        } else {
            const int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            if (kind == 2 && a == b) continue;
            es.push_back({a, b});
        }
    }
    return es;
}

// 愚直解: 各頂点から BFS。skip_u, skip_v が負でなければ「始点 skip_u・行き先 skip_v の辺」を使わない
static std::vector<char> bfs(int n, const Edges& es, int s, int skip_u = -1, int skip_v = -1) {
    std::vector<std::vector<int>> adj(n);
    for (const auto& e : es)
        if (!(e.first == skip_u && e.second == skip_v)) adj[e.first].push_back(e.second);
    std::vector<char> seen(n, 0);
    std::vector<int> q = {s};
    seen[s] = 1;
    for (size_t h = 0; h < q.size(); ++h)
        for (int v : adj[q[h]])
            if (!seen[v]) seen[v] = 1, q.push_back(v);
    return seen;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    auto run = [&](int n, const Edges& es, bool check_reduction) {
        std::vector<std::vector<char>> R(n);
        for (int u = 0; u < n; ++u) R[u] = bfs(n, es, u);
        const TransitiveClosure tc(n, es);
        TransitiveClosure tc2(n);
        for (const auto& e : es) tc2.add_edge(e.first, e.second);
        tc2.build();
        for (int u = 0; u < n; ++u) {
            int cnt = 0;
            std::vector<int> lst;
            for (int v = 0; v < n; ++v) {
                TCL_CHECK((bool)R[u][v] == tc.reachable(u, v));
                TCL_CHECK((bool)R[u][v] == tc2.reachable(u, v));
                if (R[u][v]) ++cnt, lst.push_back(v);
                ++cases;
            }
            TCL_CHECK(tc.reach_count(u) == cnt);
            TCL_CHECK(tc.reach_list(u) == lst);
            TCL_CHECK(tc2.reach_list(u) == lst);
            cases += 3;
        }
        // オフライン: 全ペアと、ランダムな重複つきの 64 個を超えるクエリ
        Edges qs;
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < n; ++v) qs.push_back({u, v});
        if (n > 0)
            for (int i = 0; i < 150; ++i) qs.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1)});
        std::shuffle(qs.begin(), qs.end(), rng);
        const auto ans = reachable_offline(n, es, qs);
        TCL_CHECK(ans.size() == qs.size());
        for (size_t i = 0; i < qs.size(); ++i) TCL_CHECK((bool)R[qs[i].first][qs[i].second] == ans[i]);
        cases += (long long)qs.size();
        // 推移簡約
        bool cyclic = false;
        for (const auto& e : es)
            if (e.first == e.second) cyclic = true;
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < n; ++v)
                if (u != v && R[u][v] && R[v][u]) cyclic = true;
        const auto keep = transitive_reduction_keep(n, es);
        const auto red = transitive_reduction_edges(n, es);
        TCL_CHECK(keep.has_value() == !cyclic);
        TCL_CHECK(red.has_value() == !cyclic);
        ++cases;
        if (!cyclic && check_reduction) {
            Edges expect;
            for (size_t i = 0; i < es.size(); ++i) {
                bool dup = false;
                for (size_t j = 0; j < i; ++j)
                    if (es[j] == es[i]) dup = true;
                bool need = !dup && !bfs(n, es, es[i].first, es[i].first, es[i].second)[es[i].second];
                TCL_CHECK((*keep)[i] == need);
                if (need) expect.push_back(es[i]);
            }
            TCL_CHECK(*red == expect);
            for (int u = 0; u < n; ++u) {  // 簡約しても到達関係は同じ
                const auto r2 = bfs(n, *red, u);
                TCL_CHECK(r2 == R[u]);
            }
            cases += (long long)es.size() + n;
        }
    };
    // 小さいグラフ（全部のペア・全部の辺を愚直と比較）
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 10);
        const int m = (int)rnd(rng, 0, n * 2 + 3);
        run(n, gen(rng, n, m, (int)rnd(rng, 0, 2)), true);
    }
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {  // 密なもの
        const int n = (int)rnd(rng, 1, 9);
        run(n, gen(rng, n, (int)rnd(rng, n, n * n), (int)rnd(rng, 0, 2)), true);
    }
    // 64 頂点を超える大きさ（複数ワードの bitset）
    for (int it = 0; it < 12 * TEST_SCALE / (TEST_SCALE == 1 ? 1 : 2); ++it) {
        const int n = (int)rnd(rng, 60, 140);
        const int m = (int)rnd(rng, n / 2, 3 * n);
        run(n, gen(rng, n, m, (int)rnd(rng, 0, 2)), it % 2 == 0);
        run(n, gen(rng, n, m, 1), true);
    }
    // 長い鎖（再帰を使っていないことの確認）と全部同じ頂点の自己ループ
    {
        const int n = 200000;
        Edges es;
        for (int i = 0; i + 1 < n; ++i) es.push_back({i, i + 1});
        const TransitiveClosure big(2, Edges{{0, 1}});
        TCL_CHECK(big.reachable(0, 1) && !big.reachable(1, 0));
        const auto ans = reachable_offline(n, es, Edges{{0, n - 1}, {n - 1, 0}, {5, 5}, {7, 3}});
        TCL_CHECK(ans[0] && !ans[1] && ans[2] && !ans[3]);
        es.push_back({n - 1, 0});
        const auto ans2 = reachable_offline(n, es, Edges{{n - 1, 5}, {5, n - 1}});
        TCL_CHECK(ans2[0] && ans2[1]);
        cases += 8;
    }
    std::cout << "[graph_transitive_closure] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_transitive_closure] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 2000 : 30000;
    const int M = TEST_SCALE == 1 ? 6000 : 100000;
    {
        const Edges es = gen(rng, N, M, 1);  // DAG（SCC が大きくならない）
        const auto t0 = std::chrono::steady_clock::now();
        const TransitiveClosure tc(N, es);
        long long sum = 0;
        for (int u = 0; u < N; ++u) sum += tc.reach_count(u);
        std::cout << "[graph_transitive_closure] benchmark: TransitiveClosure  N=" << N << " M=" << M << " (DAG)  " << elapsed_ms(t0)
                  << " ms  (check " << sum % 1000 << ")\n";
        const auto t1 = std::chrono::steady_clock::now();
        const auto keep = transitive_reduction_keep(N, es);
        long long kept = 0;
        for (size_t i = 0; i < es.size(); ++i) kept += (*keep)[i];
        std::cout << "[graph_transitive_closure] benchmark: transitive_reduction_keep  " << elapsed_ms(t1) << " ms  (残る辺 " << kept << ")\n";
    }
    {
        const Edges es = gen(rng, N, M, 2);  // 一般のグラフ（巨大な SCC ができる）
        const auto t0 = std::chrono::steady_clock::now();
        const TransitiveClosure tc(N, es);
        std::cout << "[graph_transitive_closure] benchmark: TransitiveClosure  N=" << N << " M=" << M << " (一般)  " << elapsed_ms(t0)
                  << " ms  (check " << tc.reach_count(0) % 1000 << ")\n";
    }
    {
        const int N2 = TEST_SCALE == 1 ? 5000 : 50000, M2 = TEST_SCALE == 1 ? 10000 : 100000, Q = TEST_SCALE == 1 ? 5000 : 50000;
        const Edges es = gen(rng, N2, M2, 1);
        Edges qs;
        for (int i = 0; i < Q; ++i) qs.push_back({(int)rnd(rng, 0, N2 - 1), (int)rnd(rng, 0, N2 - 1)});
        const auto t0 = std::chrono::steady_clock::now();
        const auto ans = reachable_offline(N2, es, qs);
        long long yes = 0;
        for (int i = 0; i < Q; ++i) yes += ans[i];
        std::cout << "[graph_transitive_closure] benchmark: reachable_offline  N=" << N2 << " M=" << M2 << " Q=" << Q << "  " << elapsed_ms(t0)
                  << " ms  (check " << yes << ")\n";
    }
}

}  // namespace tcl_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace tcl_demo {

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
#define SHOW(expr, comment) tcl_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    tcl_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("推移閉包・到達可能性（graph_transitive_closure） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  TransitiveClosure tc(n, edges) / tc(n) + add_edge + build : reachable / reach_count / reach_list\n"
              << "  reachable_offline(n, edges, queries)\n"
              << "  transitive_reduction_keep(n, edges) / transitive_reduction_edges(n, edges)\n";

    api("【1】 TransitiveClosure tc(n, edges) / tc.reachable(u, v)", "bool", "u から辺をたどって v へ行けるか（閉路があってもよい。u == v は true）", "構築 O(N M / 64)・判定 O(1)");
    std::vector<std::pair<int, int>> edges = {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {4, 3}};
    note("edges = " + to_s(edges) + "   （0 → 1 → 2 → 0 の閉路と、2 → 3、4 → 3）");
    RUN(TransitiveClosure tc(5, edges));
    SHOW(tc.reachable(0, 3), "0 → 1 → 2 → 3");
    SHOW(tc.reachable(3, 0), "3 からは出る辺がない");
    SHOW(tc.reachable(2, 1), "2 → 0 → 1");
    SHOW(tc.reachable(4, 0), "4 は 3 にしか行けない");

    api("【2】 tc.reach_count(u) / tc.reach_list(u)", "int / vector<int>", "u から行ける頂点の数（u 自身を含む）/ その頂点の列（昇順）", "O(1) / O(N / 64 + 答え)");
    SHOW(tc.reach_count(0), "0, 1, 2, 3");
    SHOW(tc.reach_list(0), "");
    SHOW(tc.reach_list(4), "");
    SHOW(tc.reach_list(3), "");

    api("【3】 TransitiveClosure tc(n); tc.add_edge(u, v); tc.build()", "—", "辺を 1 本ずつ足してから build() で計算する（build の後に reachable などを呼ぶ）", "O(N M / 64)");
    RUN(TransitiveClosure t2(4));
    RUN(t2.add_edge(0, 1); t2.add_edge(1, 2); t2.add_edge(3, 2); t2.build());
    SHOW(t2.reach_list(0), "0 → 1 → 2");
    SHOW(t2.reachable(3, 1), "3 → 2 だけ");

    api("【4】 reachable_offline(n, edges, queries)", "vector<bool>", "クエリ {u, v} 全部の「u から v へ行けるか」。64 個ずつまとめて調べるのでメモリが小さい", "O((N + M) Q / 64)");
    std::vector<std::pair<int, int>> qs = {{0, 3}, {3, 0}, {2, 1}, {4, 0}, {4, 4}};
    SHOW(reachable_offline(5, edges, qs), "上の tc.reachable と同じ答え（最後は 4 → 4 で true）");

    api("【5】 transitive_reduction_keep(n, edges) / transitive_reduction_edges(n, edges)", "optional<vector<bool>> / optional<vector<pair>>",
        "DAG の推移簡約。辺ごとの残す/不要 / 残す辺だけのリスト。閉路・自己ループがあれば nullopt", "O(N M / 64 + M log M)");
    std::vector<std::pair<int, int>> dag = {{0, 1}, {1, 2}, {0, 2}, {2, 3}, {0, 3}, {1, 3}, {0, 1}};
    note("dag = " + to_s(dag) + "   （0 → 1 → 2 → 3 の鎖に、飛ばす辺と 0 → 1 の重複が付いている）");
    SHOW(transitive_reduction_keep(4, dag), "0 → 2、0 → 3、1 → 3 は不要。重複は最初の 1 本だけ残す");
    SHOW(transitive_reduction_edges(4, dag), "");
    SHOW(transitive_reduction_edges(5, edges), "edges は 0 → 1 → 2 → 0 の閉路があるので nullopt");
}

}  // namespace tcl_demo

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
    tcl_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    tcl_test::benchmark();    // 速度計測
    tcl_demo::demo();         // 使い方デモ
    return 0;
}
