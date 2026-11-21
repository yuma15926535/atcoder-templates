// =============================================================================
//  ネットワーク単体法の最小費用 b-flow（頂点の供給・需要、辺の下限・上限・負でもよい費用 → 実行可能か・最小費用・各辺の流量・ポテンシャル）・最小費用循環   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点 v の供給 b_v（b_v > 0 なら湧き出し、< 0 なら吸い込み。「出る流量 − 入る流量 = b_v」）と、辺ごとの
//  流量の範囲 [lo, hi]・1 流量あたりの費用 cost（負でもよい・負閉路があってもよい）が与えられたとき、
//  全部の条件を満たす流し方のうち費用の合計が最小のものを求める。普通の最小費用流（s から t へ F 流す）は b_s = F, b_t = −F にするだけ
//  解き方: ネットワーク単体法（辺の一部で作った全域木を基底にして、「辺を 1 本入れて閉路に沿って流量を変え、1 本出す」を
//  費用が下がらなくなるまで繰り返す）。人工頂点（根）とビッグ M の人工辺で最初の木を作り、人工辺に流れが残れば実行不可能。
//  負の費用・負閉路・下限・上限なしの辺をそのまま扱え、主双対法（流量 F が大きいと遅い）と違って流量の大きさにほぼよらない
//    例: 「s から t へ F 流す最小費用（負の費用の辺・下限つき）」「流量が大きい輸送問題・割り当て」「負閉路を使ってよい最小費用循環」
//
//  機能一覧（流量・費用は long long。頂点は 0 始まり。CAP_INF = 4×10^18 が「上限なし」）                   計算量
//    NetworkSimplex ns(n)                    頂点 n 個
//    ns.add_edge(u, v, lo, hi, cost) -> int  u → v の辺（流量 lo 以上 hi 以下、1 流量あたり cost）。辺番号を返す。hi = CAP_INF で上限なし   O(1)
//    ns.add_edge(u, v, hi, cost) -> int      下限 0 の辺                                              O(1)
//    ns.set_supply(v, b) / ns.add_supply(v, b)   頂点 v の供給 b（負なら需要）。足し合わせは 0 でなければ実行不可能   O(1)
//    ns.solve() -> NetSimplexResult          解く。r.status = OK / INFEASIBLE（実行不可能）/ UNBOUNDED（費用がいくらでも下がる）
//                                              理論上の最悪は多項式でないが、実際は速い（下の速さの目安）
//    ns.solve_st(s, t, F) -> NetSimplexResult    s から t へちょうど F 流す最小費用流（供給は一時的に上書き。F 流せなければ INFEASIBLE）
//    r.ok()                                  status == OK か
//    r.cost                                  最小費用（long long）
//    r.flow[id]                              辺 id の流量（lo 以上 hi 以下）
//    r.potential[v]                          ポテンシャル p_v（双対解）。rc = cost + p_u − p_v として、rc > 0 の辺は流量 = lo、rc < 0 の辺は流量 = hi
//    min_cost_circulation_ns(n, edges) -> NetSimplexResult   供給なし（b = 0）の最小費用循環。edges は NetSimplexEdge{from, to, lo, hi, cost} の配列
//    NetSimplexEdge / NetSimplexResult       辺の入力・結果の型
//
//  注意:
//    - 費用が負でも、負閉路があってもよい（上限が有限なら、負閉路は上限まで流す）。上限なしの辺だけでできた負閉路があって実行可能なら UNBOUNDED
//    - 上限なし（hi = CAP_INF）の辺は内部で十分大きな有限値（総供給 + 有限な上限の合計 + 下限の 2 倍の合計 + 1）に置き換えて解く
//    - 流量・供給・下限・上限（有限のもの）の合計は 10^18 未満、費用の絶対値 × 頂点数 × 4 は long long に収まること。
//      最小費用は内部で __int128 で数えて long long に直す（答えが long long に収まる前提）
//    - 流量が一意でない場合はどれか 1 つの最適解を返す。r.potential はその最適性の証明（上の rc の条件）になっている
//    - 同じ問題で flow_min_cost_bflow.cpp（主双対法）と同じ形の答えが出る。型の名前が違うので、2 つを同時に貼ってもぶつからない
//  速さの目安: 乱数グラフ N = 2×10^4, M = 10^5（容量 1〜1000・流量 255）約 0.06〜0.09 秒、割り当て 400 × 400（辺 16 万）約 0.04 秒、
//              層状グラフ 40 層 × 40（流量 約 1.4×10^6）約 0.05〜0.08 秒（素朴な逐次最短路は約 2〜3 秒）。流量が大きい問題ほど主双対法より有利。
//              苦手: 木やパスのように細長いグラフで、全頂点に供給・需要があるとき（N = 3×10^4 で約 1.5 秒、N = 10^5 で約 26 秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    ns_test::random_test()  … 流量の全列挙・負閉路消去（愚直）・ポテンシャルによる最適性の検査との突き合わせ
//    ns_test::benchmark()    … 速度計測（素朴な逐次最短路と比較）
//    ns_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdlib>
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
namespace nsx_internal {
// 全域木（根 + 頂点 n 個）を持つネットワーク単体法。辺 0..m-1 が本物、m + v が頂点 v の人工辺
struct Core {
    static constexpr signed char LOWER = 1, UPPER = -1, TREE = 0, UP = 1, DOWN = -1;
    int n, m, root;
    std::vector<int> src, dst, parent, pred, depth, fchild, nsib, psib, path, ep;
    std::vector<long long> cap, cost, flow, pot;
    std::vector<signed char> state, pdir, ed;
    int block = 10, next_arc = 0;

    Core(int n_, int m_) : n(n_), m(m_), root(n_), src(m_ + n_), dst(m_ + n_), parent(n_ + 1, -1), pred(n_ + 1, -1), depth(n_ + 1, 0), fchild(n_ + 1, -1), nsib(n_ + 1, -1), psib(n_ + 1, -1), cap(m_ + n_), cost(m_ + n_), flow(m_ + n_, 0), pot(n_ + 1, 0), state(m_ + n_, LOWER), pdir(n_ + 1, 0) {}

    void link(int v, int p) {
        nsib[v] = fchild[p], psib[v] = -1;
        if (fchild[p] != -1) psib[fchild[p]] = v;
        fchild[p] = v, parent[v] = p;
    }
    void unlink(int v) {
        const int p = parent[v];
        if (psib[v] != -1) nsib[psib[v]] = nsib[v];
        else fchild[p] = nsib[v];
        if (nsib[v] != -1) psib[nsib[v]] = psib[v];
    }
    // 入れる辺を探す（ブロックごとに、減少が最大の辺）。見つからなければ false（最適）
    bool find_entering(int& in) {
        long long best = 0;
        int cnt = block, e = next_arc;
        in = -1;
        for (int it = 0; it < m; ++it, ++e) {
            if (e == m) e = 0;
            const long long c = (long long)state[e] * (cost[e] + pot[src[e]] - pot[dst[e]]);
            if (c < best) best = c, in = e;
            if (--cnt == 0) {
                if (best < 0) break;
                cnt = block;
            }
        }
        if (best >= 0) return false;
        next_arc = e;
        return true;
    }
    void pivot(int in) {
        int first = src[in], second = dst[in];
        if (state[in] == UPPER) std::swap(first, second);  // 流れは first → second の向きに増やす（閉路は first から in を通って second へ、木を上って下りる）
        int x = first, y = second;
        while (x != y) {
            if (depth[x] > depth[y]) x = parent[x];
            else if (depth[y] > depth[x]) y = parent[y];
            else x = parent[x], y = parent[y];
        }
        const int join = x;
        long long delta = cap[in];
        int u_out = -1, result = 0;
        for (int u = first; u != join; u = parent[u]) {  // 閉路は join から first へ下る向き
            const int e = pred[u];
            const long long d = pdir[u] == DOWN ? cap[e] - flow[e] : flow[e];
            if (d < delta) delta = d, u_out = u, result = 1;
        }
        for (int u = second; u != join; u = parent[u]) {  // 閉路は second から join へ上る向き
            const int e = pred[u];
            const long long d = pdir[u] == UP ? cap[e] - flow[e] : flow[e];
            if (d <= delta) delta = d, u_out = u, result = 2;
        }
        if (delta > 0) {
            const long long val = (long long)state[in] * delta;
            flow[in] += val;
            for (int u = src[in]; u != join; u = parent[u]) flow[pred[u]] -= (long long)pdir[u] * val;
            for (int u = dst[in]; u != join; u = parent[u]) flow[pred[u]] += (long long)pdir[u] * val;
        }
        if (result == 0) {  // 入れる辺自身が詰まった（木は変わらない）
            state[in] = -state[in];
            return;
        }
        const int e_out = pred[u_out];
        const int u_in = result == 1 ? first : second, v_in = result == 1 ? second : first;
        state[in] = TREE;
        state[e_out] = flow[e_out] == 0 ? LOWER : UPPER;
        // 木の付け替え: u_in から u_out までの道の親子を逆にして、u_in を v_in の下につなぐ
        path.clear();
        for (int v = u_in;; v = parent[v]) {
            path.push_back(v);
            if (v == u_out) break;
        }
        const int k = (int)path.size() - 1;
        ep.resize(k + 1), ed.resize(k + 1);
        for (int i = 0; i <= k; ++i) unlink(path[i]);
        for (int i = 0; i < k; ++i) ep[i] = pred[path[i]], ed[i] = pdir[path[i]];
        pred[u_in] = in, pdir[u_in] = src[in] == u_in ? UP : DOWN;
        link(u_in, v_in);
        for (int i = 1; i <= k; ++i) {
            pred[path[i]] = ep[i - 1], pdir[path[i]] = (signed char)-ed[i - 1];
            link(path[i], path[i - 1]);
        }
        // u_in の下の部分木のポテンシャルと深さを付け直す
        int v = u_in;
        while (true) {
            const int p = parent[v];
            pot[v] = pdir[v] == UP ? pot[p] - cost[pred[v]] : pot[p] + cost[pred[v]];
            depth[v] = depth[p] + 1;
            if (fchild[v] != -1) {
                v = fchild[v];
            } else {
                while (v != u_in && nsib[v] == -1) v = parent[v];
                if (v == u_in) break;
                v = nsib[v];
            }
        }
    }
    // b（出る − 入る）を満たす最小費用流を求める。art_cost は人工辺の費用、art_cap は人工辺の容量
    void run(const std::vector<long long>& b, long long art_cost, long long art_cap) {
        for (int v = 0; v < n; ++v) {
            const int e = m + v;
            cost[e] = art_cost, cap[e] = art_cap, state[e] = TREE;
            if (b[v] >= 0) src[e] = v, dst[e] = root, flow[e] = b[v], pdir[v] = UP, pot[v] = -art_cost;
            else src[e] = root, dst[e] = v, flow[e] = -b[v], pdir[v] = DOWN, pot[v] = art_cost;
            parent[v] = root, pred[v] = e, depth[v] = 1;
            nsib[v] = v + 1 < n ? v + 1 : -1, psib[v] = v > 0 ? v - 1 : -1;
        }
        fchild[root] = n > 0 ? 0 : -1, parent[root] = -1, depth[root] = 0, pot[root] = 0;
        block = std::max(10, (int)std::sqrt((double)m));
        int in;
        while (find_entering(in)) pivot(in);
    }
};
}  // namespace nsx_internal

struct NetSimplexEdge {
    int from, to;
    long long lo, hi, cost;  // 流量は lo 以上 hi 以下、1 流量あたり cost
};

struct NetSimplexResult {
    static constexpr int OK = 0, INFEASIBLE = 1, UNBOUNDED = 2;
    int status = INFEASIBLE;
    long long cost = 0;                // 最小費用（OK のときだけ）
    std::vector<long long> flow;       // 辺ごとの流量（OK のときだけ）
    std::vector<long long> potential;  // ポテンシャル（OK のときだけ。rc = cost + p_u − p_v > 0 なら流量 = lo、< 0 なら流量 = hi）
    bool ok() const { return status == OK; }
};

struct NetworkSimplex {
    static constexpr long long CAP_INF = 4000000000000000000LL;  // hi に渡すと「上限なし」
    explicit NetworkSimplex(int n = 0) : n_(n), b_(n, 0) {}
    int size() const { return n_; }
    int edge_count() const { return (int)edges_.size(); }
    int add_edge(int from, int to, long long lo, long long hi, long long cost) {
        edges_.push_back({from, to, lo, hi, cost});
        return (int)edges_.size() - 1;
    }
    int add_edge(int from, int to, long long hi, long long cost) { return add_edge(from, to, 0, hi, cost); }
    void set_supply(int v, long long b) { b_[v] = b; }
    void add_supply(int v, long long b) { b_[v] += b; }
    NetSimplexResult solve() const { return solve_b(b_); }
    NetSimplexResult solve_st(int s, int t, long long F) const {
        std::vector<long long> b(n_, 0);
        b[s] += F, b[t] -= F;
        return solve_b(b);
    }

   private:
    int n_;
    std::vector<long long> b_;
    std::vector<NetSimplexEdge> edges_;

    NetSimplexResult solve_b(std::vector<long long> bb) const {
        NetSimplexResult res;  // 初期状態は INFEASIBLE
        const int n = n_, m = (int)edges_.size();
        __int128 sb = 0, Tb = 1;
        for (long long x : bb) sb += x, Tb += x < 0 ? -x : x;
        if (sb != 0) return res;
        bool has_neg_inf = false;
        long long maxc = 0;
        for (const auto& e : edges_) {
            if (e.lo > e.hi) return res;
            Tb += 2 * (__int128)(e.lo < 0 ? -e.lo : e.lo);
            if (e.hi < CAP_INF) Tb += (__int128)e.hi - e.lo;
            else if (e.cost < 0) has_neg_inf = true;
            maxc = std::max(maxc, e.cost < 0 ? -e.cost : e.cost);
        }
        const long long T = Tb > (__int128)2000000000000000000LL ? 2000000000000000000LL : (long long)Tb;  // 上限なしの辺の置き換え先
        nsx_internal::Core c(n, m);
        for (int k = 0; k < m; ++k) {
            const auto& e = edges_[k];
            const long long hi = e.hi >= CAP_INF ? T : e.hi;
            c.src[k] = e.from, c.dst[k] = e.to, c.cost[k] = e.cost, c.cap[k] = hi - e.lo;
            bb[e.from] -= e.lo, bb[e.to] += e.lo;
        }
        c.run(bb, (maxc + 1) * (long long)(n + 1), CAP_INF);
        for (int v = 0; v < n; ++v)
            if (c.flow[m + v] != 0) return res;  // 人工辺に流れが残る = 実行不可能
        if (has_neg_inf) {  // 上限なしの辺だけでできた負閉路があるか（ベルマン・フォード）
            std::vector<long long> d(n, 0);
            for (int iter = 0; iter < n; ++iter) {
                bool changed = false;
                for (const auto& e : edges_)
                    if (e.hi >= CAP_INF && d[e.from] + e.cost < d[e.to]) d[e.to] = d[e.from] + e.cost, changed = true;
                if (!changed) break;
                if (iter == n - 1) {
                    res.status = NetSimplexResult::UNBOUNDED;
                    return res;
                }
            }
        }
        res.flow.resize(m);
        __int128 total = 0;
        for (int k = 0; k < m; ++k) {
            res.flow[k] = edges_[k].lo + c.flow[k];
            total += (__int128)edges_[k].cost * res.flow[k];
        }
        res.status = NetSimplexResult::OK;
        res.cost = (long long)total;
        res.potential.assign(c.pot.begin(), c.pot.begin() + n);
        return res;
    }
};

// 最小費用循環（供給なし）。edges の添字がそのまま辺番号
inline NetSimplexResult min_cost_circulation_ns(int n, const std::vector<NetSimplexEdge>& edges) {
    NetworkSimplex ns(n);
    for (const auto& e : edges) ns.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
    return ns.solve();
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace ns_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define NS_CHECK(...)                                                                                       \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[flow_network_simplex] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";            \
            std::exit(1);                                                                                \
        }                                                                                               \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using Edge = NetSimplexEdge;
using Res = NetSimplexResult;
using Solver = NetworkSimplex;
static Res circ_solve(int n, const std::vector<Edge>& E) { return min_cost_circulation_ns(n, E); }

using ll = long long;

// 愚直解 1: 辺ごとの流量を全部列挙して、供給の条件を満たすものの最小費用を返す。上限なしの辺は上限を cap_inf に置き換える
struct Brute {
    int n;
    const std::vector<Edge>& E;
    const std::vector<ll>& b;
    ll cap_inf;
    std::vector<ll> f, bal;
    std::optional<ll> best;
    Brute(int n_, const std::vector<Edge>& E_, const std::vector<ll>& b_, ll ci) : n(n_), E(E_), b(b_), cap_inf(ci), f(E_.size()), bal(n_, 0) {}
    void rec(size_t k, ll cost) {
        if (k == E.size()) {
            for (int v = 0; v < n; ++v)
                if (bal[v] != b[v]) return;
            if (!best || cost < *best) best = cost;
            return;
        }
        const auto& e = E[k];
        const ll hi = e.hi >= Solver::CAP_INF ? cap_inf : e.hi;
        for (ll x = e.lo; x <= hi; ++x) {
            bal[e.from] += x, bal[e.to] -= x;
            rec(k + 1, cost + x * e.cost);
            bal[e.from] -= x, bal[e.to] += x;
        }
    }
    std::optional<ll> run() {
        rec(0, 0);
        return best;
    }
};

// 愚直解 2（少し大きい入力用）: Dinic で実行可能な流れを作り、ベルマン・フォードで負閉路を見つけて消す。
// 実行不可能なら nullopt。上限なしの辺だけの負閉路があるなら unbounded = true（このときも nullopt）
struct RefDinic {
    struct E {
        int to;
        ll cap;
    };
    std::vector<E> es;
    std::vector<std::vector<int>> g;
    std::vector<int> level, it;
    explicit RefDinic(int n) : g(n), level(n), it(n) {}
    int add(int u, int v, ll c) {
        g[u].push_back((int)es.size()), es.push_back({v, c});
        g[v].push_back((int)es.size()), es.push_back({u, 0});
        return (int)es.size() - 2;
    }
    bool bfs(int s, int t) {
        std::fill(level.begin(), level.end(), -1);
        std::vector<int> q = {s};
        level[s] = 0;
        for (size_t i = 0; i < q.size(); ++i)
            for (int id : g[q[i]])
                if (es[id].cap > 0 && level[es[id].to] < 0) level[es[id].to] = level[q[i]] + 1, q.push_back(es[id].to);
        return level[t] >= 0;
    }
    ll dfs(int v, int t, ll f) {
        if (v == t) return f;
        for (int& i = it[v]; i < (int)g[v].size(); ++i) {
            const int id = g[v][i];
            if (es[id].cap > 0 && level[es[id].to] == level[v] + 1) {
                const ll d = dfs(es[id].to, t, std::min(f, es[id].cap));
                if (d > 0) {
                    es[id].cap -= d, es[id ^ 1].cap += d;
                    return d;
                }
            }
        }
        return 0;
    }
    ll run(int s, int t) {
        ll total = 0;
        while (bfs(s, t)) {
            std::fill(it.begin(), it.end(), 0);
            while (ll f = dfs(s, t, (ll)4e18)) total += f;
        }
        return total;
    }
};

static std::optional<ll> ref_cost(int n, const std::vector<Edge>& E, const std::vector<ll>& b, bool& unbounded) {
    unbounded = false;
    const int m = (int)E.size();
    ll sb = 0, T = 1;
    for (ll x : b) sb += x, T += std::abs(x);
    if (sb != 0) return std::nullopt;
    for (const auto& e : E) {
        if (e.lo > e.hi) return std::nullopt;
        T += 2 * std::abs(e.lo);
        if (e.hi < Solver::CAP_INF) T += e.hi - e.lo;
    }
    std::vector<ll> bb = b, cap(m);
    for (int k = 0; k < m; ++k) {
        const ll hi = E[k].hi >= Solver::CAP_INF ? T : E[k].hi;
        cap[k] = hi - E[k].lo;
        bb[E[k].from] -= E[k].lo, bb[E[k].to] += E[k].lo;
    }
    // 実行可能な流れ
    RefDinic d(n + 2);
    std::vector<int> id(m);
    for (int k = 0; k < m; ++k) id[k] = d.add(E[k].from, E[k].to, cap[k]);
    ll need = 0;
    for (int v = 0; v < n; ++v) {
        if (bb[v] > 0) d.add(n, v, bb[v]), need += bb[v];
        if (bb[v] < 0) d.add(v, n + 1, -bb[v]);
    }
    if (d.run(n, n + 1) != need) return std::nullopt;
    std::vector<ll> g(m);
    for (int k = 0; k < m; ++k) g[k] = d.es[id[k] ^ 1].cap;
    // 上限なしの辺だけの負閉路
    {
        std::vector<ll> dist(n, 0);
        bool neg = false;
        for (int iter = 0; iter <= n && !neg; ++iter) {
            bool ch = false;
            for (int k = 0; k < m; ++k)
                if (E[k].hi >= Solver::CAP_INF && dist[E[k].from] + E[k].cost < dist[E[k].to]) dist[E[k].to] = dist[E[k].from] + E[k].cost, ch = true;
            if (!ch) break;
            if (iter == n) neg = true;
        }
        if (neg) return unbounded = true, std::nullopt;
    }
    // 負閉路消去
    while (true) {
        std::vector<ll> dist(n, 0);
        std::vector<int> pe(n, -1);  // 到達した辺（k * 2 + 向き）
        int last = -1;
        for (int iter = 0; iter < n; ++iter) {
            last = -1;
            for (int k = 0; k < m; ++k) {
                if (g[k] < cap[k] && dist[E[k].from] + E[k].cost < dist[E[k].to]) dist[E[k].to] = dist[E[k].from] + E[k].cost, pe[E[k].to] = 2 * k, last = E[k].to;
                if (g[k] > 0 && dist[E[k].to] - E[k].cost < dist[E[k].from]) dist[E[k].from] = dist[E[k].to] - E[k].cost, pe[E[k].from] = 2 * k + 1, last = E[k].from;
            }
            if (last < 0) break;
        }
        if (last < 0) break;
        int v = last;
        for (int i = 0; i < n; ++i) v = (pe[v] & 1) ? E[pe[v] / 2].to : E[pe[v] / 2].from;  // 閉路の上に乗る
        std::vector<int> cyc;
        ll delta = (ll)4e18;
        for (int u = v;;) {
            const int k = pe[u] / 2;
            cyc.push_back(pe[u]);
            delta = std::min(delta, (pe[u] & 1) ? g[k] : cap[k] - g[k]);
            u = (pe[u] & 1) ? E[k].to : E[k].from;
            if (u == v) break;
        }
        for (int x : cyc) g[x / 2] += (x & 1) ? -delta : delta;
    }
    ll total = 0;
    for (int k = 0; k < m; ++k) total += E[k].cost * (E[k].lo + g[k]);
    return total;
}

// 結果の検査: 流量が範囲内・供給を満たす・費用が合う・ポテンシャルが最適性の条件（rc > 0 なら lo、rc < 0 なら hi）を満たす
static void verify(int n, const std::vector<Edge>& E, const std::vector<ll>& b, const Res& r) {
    NS_CHECK(r.ok() && r.flow.size() == E.size() && (int)r.potential.size() == n);
    std::vector<ll> bal(n, 0);
    __int128 cost = 0;
    for (size_t k = 0; k < E.size(); ++k) {
        const auto& e = E[k];
        NS_CHECK(e.lo <= r.flow[k] && r.flow[k] <= e.hi);
        bal[e.from] += r.flow[k], bal[e.to] -= r.flow[k];
        cost += (__int128)e.cost * r.flow[k];
        const ll rc = e.cost + r.potential[e.from] - r.potential[e.to];
        if (rc > 0) NS_CHECK(r.flow[k] == e.lo);
        if (rc < 0) NS_CHECK(r.flow[k] == e.hi);
    }
    for (int v = 0; v < n; ++v) NS_CHECK(bal[v] == b[v]);
    NS_CHECK((ll)cost == r.cost);
}

// 小さいグラフを作る。circ なら供給なし。そうでなければ、ランダムな流量から供給を作る（実行可能になる）か、でたらめな供給（実行不可能になりやすい）
static void gen_small(std::mt19937_64& rng, int max_n, int max_m, int max_inf, bool circ, int& n, std::vector<Edge>& E, std::vector<ll>& b) {
    n = (int)rnd(rng, 1, max_n);
    const int m = (int)rnd(rng, 0, max_m);
    E.clear();
    b.assign(n, 0);
    int inf_cnt = 0;
    for (int k = 0; k < m; ++k) {
        Edge e;
        e.from = (int)rnd(rng, 0, n - 1), e.to = (int)rnd(rng, 0, n - 1);
        e.lo = rnd(rng, -1, 2), e.hi = e.lo + rnd(rng, 0, 3), e.cost = rnd(rng, -5, 5);
        if (inf_cnt < max_inf && rnd(rng, 0, 3) == 0) e.hi = Solver::CAP_INF, ++inf_cnt;
        E.push_back(e);
    }
    if (circ) return;
    if (rnd(rng, 0, 1)) {
        for (const auto& e : E) {
            const ll f = rnd(rng, e.lo, std::min(e.hi, e.lo + 3));
            b[e.from] += f, b[e.to] -= f;
        }
    } else {
        ll s = 0;
        for (int v = 0; v + 1 < n; ++v) b[v] = rnd(rng, -2, 2), s += b[v];
        b[n - 1] = -s;
    }
}

static Res solve_with(int n, const std::vector<Edge>& E, const std::vector<ll>& b) {
    Solver sv(n);
    for (const auto& e : E) sv.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
    for (int v = 0; v < n; ++v) (v % 2 ? sv.add_supply(v, b[v]) : sv.set_supply(v, b[v]));
    return sv.solve();
}

// 上限なしの辺だけでできた負閉路があるか（Floyd–Warshall）
static bool has_neg_inf_cycle(int n, const std::vector<Edge>& E) {
    std::vector<std::vector<ll>> d(n, std::vector<ll>(n, (ll)4e18));
    for (int v = 0; v < n; ++v) d[v][v] = 0;
    for (const auto& e : E)
        if (e.hi >= Solver::CAP_INF) d[e.from][e.to] = std::min(d[e.from][e.to], e.cost);
    for (int x = 0; x < n; ++x)
        for (int y = 0; y < n; ++y)
            for (int z = 0; z < n; ++z)
                if (d[y][x] < (ll)4e18 && d[x][z] < (ll)4e18) d[y][z] = std::min(d[y][z], d[y][x] + d[x][z]);
    for (int v = 0; v < n; ++v)
        if (d[v][v] < 0) return true;
    return false;
}

static void random_test() {
    std::mt19937_64 rng(20261122);
    ll cases = 0;
    // (1) 有限の辺だけ: 流量の全列挙と一致・実行可能でない場合も一致・ポテンシャルで最適性を確認
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        int n;
        std::vector<Edge> E;
        std::vector<ll> b;
        const bool circ = rnd(rng, 0, 4) == 0;
        gen_small(rng, 5, 6, 0, circ, n, E, b);
        const Res r = circ ? circ_solve(n, E) : solve_with(n, E, b);
        const auto br = Brute(n, E, b, 0).run();
        if (!br) {
            NS_CHECK(r.status == Res::INFEASIBLE && !r.ok());
        } else {
            NS_CHECK(r.ok() && r.cost == *br);
            verify(n, E, b, r);
        }
        cases += 3;
    }
    // (2) 上限なしの辺あり: 上限を大きくした愚直解と比べる（上限を増やして費用が下がるなら UNBOUNDED）
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        int n;
        std::vector<Edge> E;
        std::vector<ll> b;
        gen_small(rng, 4, 4, 2, rnd(rng, 0, 4) == 0, n, E, b);
        {
            ll s = 0;
            for (int v = 0; v + 1 < n; ++v) b[v] = std::max<ll>(-1, std::min<ll>(1, b[v])), s += b[v];
            b[n - 1] = -s;
        }
        ll B1 = 1;
        for (ll v : b) B1 += std::abs(v);
        for (const auto& e : E) {
            B1 += 2 * std::abs(e.lo);
            if (e.hi < Solver::CAP_INF) B1 += e.hi - e.lo;
        }
        const auto br1 = Brute(n, E, b, B1).run(), br2 = Brute(n, E, b, 2 * B1 + 3).run();
        const Res r = solve_with(n, E, b);
        if (r.status == Res::INFEASIBLE) {
            NS_CHECK(!br1 && !br2);
        } else if (r.status == Res::UNBOUNDED) {
            NS_CHECK(br1 && br2 && *br2 < *br1);
        } else {
            NS_CHECK(br1 && br2 && *br1 == *br2 && r.cost == *br1);
            verify(n, E, b, r);
        }
        cases += 2;
    }
    // (3) 少し大きいグラフ: 愚直解 2（Dinic + 負閉路消去）と費用・実行可能性・UNBOUNDED が一致、ポテンシャルで最適性を確認
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 25), m = (int)rnd(rng, 0, 90);
        std::vector<Edge> E;
        std::vector<ll> b(n, 0);
        const bool by_flow = rnd(rng, 0, 2) != 0;
        for (int k = 0; k < m; ++k) {
            Edge e;
            e.from = (int)rnd(rng, 0, n - 1), e.to = (int)rnd(rng, 0, n - 1);
            e.lo = rnd(rng, -3, 5), e.hi = e.lo + rnd(rng, 0, 8), e.cost = rnd(rng, -50, 50);
            const ll f = rnd(rng, e.lo, e.hi);
            if (rnd(rng, 0, 9) == 0) e.hi = Solver::CAP_INF;
            if (by_flow) b[e.from] += f, b[e.to] -= f;
            E.push_back(e);
        }
        if (!by_flow) {
            ll s = 0;
            for (int v = 0; v + 1 < n; ++v) b[v] = rnd(rng, -4, 4), s += b[v];
            b[n - 1] = -s;
        }
        bool unb;
        const auto rc = ref_cost(n, E, b, unb);
        const Res r = solve_with(n, E, b);
        if (unb) {
            NS_CHECK(r.status == Res::UNBOUNDED);
        } else if (!rc) {
            NS_CHECK(r.status == Res::INFEASIBLE);
        } else {
            NS_CHECK(r.ok() && r.cost == *rc);
            verify(n, E, b, r);
        }
        cases += 2;
    }
    // (4) 値が大きいグラフ（費用・容量 10^9 前後）: 実行可能（流量から供給を作る）なので OK か UNBOUNDED。ポテンシャルで最適性を確認
    for (int it = 0; it < 80 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 30), m = (int)rnd(rng, 0, 120);
        std::vector<Edge> E;
        std::vector<ll> b(n, 0);
        for (int k = 0; k < m; ++k) {
            Edge e;
            e.from = (int)rnd(rng, 0, n - 1), e.to = (int)rnd(rng, 0, n - 1);
            e.lo = rnd(rng, 0, 1000000), e.hi = e.lo + rnd(rng, 0, 1000000000), e.cost = rnd(rng, -1000000000, 1000000000);
            const ll f = rnd(rng, e.lo, e.hi);
            if (rnd(rng, 0, 14) == 0) e.hi = Solver::CAP_INF;
            b[e.from] += f, b[e.to] -= f;
            E.push_back(e);
        }
        const Res r = solve_with(n, E, b);
        if (has_neg_inf_cycle(n, E)) {
            NS_CHECK(r.status == Res::UNBOUNDED);
        } else {
            NS_CHECK(r.ok());
            verify(n, E, b, r);
        }
        cases += 2;
    }
    // (5) s から t へ F 流す（solve_st）: 愚直解 2 と比較
    for (int it = 0; it < 100 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 12), m = (int)rnd(rng, 0, 40);
        std::vector<Edge> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), 0, rnd(rng, 0, 6), rnd(rng, -9, 9)});
        const int s = (int)rnd(rng, 0, n - 1);
        int t = (int)rnd(rng, 0, n - 1);
        if (t == s) t = (s + 1) % n;
        const ll F = rnd(rng, 0, 8);
        Solver sv(n);
        for (const auto& e : E) sv.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
        sv.set_supply(0, 12345);  // solve_st は供給を使わない・書き換えない
        const Res r = sv.solve_st(s, t, F);
        std::vector<ll> b(n, 0);
        b[s] += F, b[t] -= F;
        bool unb;
        const auto rc = ref_cost(n, E, b, unb);
        if (!rc) {
            NS_CHECK(r.status == Res::INFEASIBLE);
        } else {
            NS_CHECK(r.ok() && r.cost == *rc);
            verify(n, E, b, r);
        }
        NS_CHECK(sv.solve().status == Res::INFEASIBLE);  // 供給 12345 だけ残っている（合計が 0 でない）
        cases += 3;
    }
    {  // 境界: 供給の合計が 0 でない・下限 > 上限・辺なし・頂点 0 個・自己ループ・上限なしの負の自己ループ・大きい供給
        Solver a(2);
        a.set_supply(0, 1);
        NS_CHECK(a.solve().status == Res::INFEASIBLE);
        Solver c(2);
        c.add_edge(0, 1, 3, 2, 1);
        NS_CHECK(c.solve().status == Res::INFEASIBLE);
        Solver z(0);
        NS_CHECK(z.solve().ok() && z.solve().cost == 0);
        Solver s(1);
        const int id = s.add_edge(0, 0, 0, 5, -3);
        const Res rs = s.solve();
        NS_CHECK(rs.ok() && rs.cost == -15 && rs.flow[id] == 5);
        Solver u(1);
        u.add_edge(0, 0, 0, Solver::CAP_INF, -1);
        NS_CHECK(u.solve().status == Res::UNBOUNDED);
        Solver w(3);  // 上限なし + 費用 0 以上は有限
        w.add_edge(0, 1, 0, Solver::CAP_INF, 2), w.add_edge(1, 2, 0, Solver::CAP_INF, -1), w.set_supply(0, 1000000000000LL), w.set_supply(2, -1000000000000LL);
        NS_CHECK(w.solve().ok() && w.solve().cost == 1000000000000LL);
        Solver q(2);  // 辺なし・供給 0
        NS_CHECK(q.solve().ok() && q.solve().cost == 0 && q.solve().flow.empty());
        Solver h(2);  // 0 流す
        h.add_edge(0, 1, 5, -2);
        NS_CHECK(h.solve_st(0, 1, 0).ok() && h.solve_st(0, 1, 0).cost == 0 && h.solve_st(0, 1, 6).status == Res::INFEASIBLE && h.solve_st(0, 1, 5).cost == -10);
        cases += 9;
    }
    std::cout << "[flow_network_simplex] random_test: OK (" << cases << " cases)\n";
}

// 比較用: s から t へ F 流す最小費用の素朴な解（SPFA で最短の増加路を 1 本ずつ流す。費用 0 以上・下限なし）。F 流せなければ nullopt
static std::optional<ll> naive_ssp(int n, const std::vector<Edge>& E, int s, int t, ll F) {
    struct A {
        int to;
        ll cap, cost;
    };
    std::vector<A> a;
    std::vector<std::vector<int>> g(n);
    for (const auto& e : E) {
        g[e.from].push_back((int)a.size()), a.push_back({e.to, e.hi, e.cost});
        g[e.to].push_back((int)a.size()), a.push_back({e.from, 0, -e.cost});
    }
    ll cost = 0;
    std::vector<ll> dist(n);
    std::vector<int> pe(n);
    std::vector<char> inq(n);
    while (F > 0) {
        std::fill(dist.begin(), dist.end(), (ll)4e18);
        std::fill(pe.begin(), pe.end(), -1);
        std::queue<int> q;
        dist[s] = 0, q.push(s);
        while (!q.empty()) {
            const int v = q.front();
            q.pop(), inq[v] = 0;
            for (int id : g[v])
                if (a[id].cap > 0 && dist[v] + a[id].cost < dist[a[id].to]) {
                    dist[a[id].to] = dist[v] + a[id].cost, pe[a[id].to] = id;
                    if (!inq[a[id].to]) inq[a[id].to] = 1, q.push(a[id].to);
                }
        }
        if (dist[t] >= (ll)4e18) return std::nullopt;
        ll f = F;
        for (int v = t; v != s; v = a[pe[v] ^ 1].to) f = std::min(f, a[pe[v]].cap);
        for (int v = t; v != s; v = a[pe[v] ^ 1].to) a[pe[v]].cap -= f, a[pe[v] ^ 1].cap += f;
        cost += f * dist[t], F -= f;
    }
    return cost;
}

static ll max_flow_value(int n, const std::vector<Edge>& E, int s, int t) {
    RefDinic d(n);
    for (const auto& e : E) d.add(e.from, e.to, e.hi);
    return d.run(s, t);
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[flow_network_simplex] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    auto run_case = [&](const std::string& title, int n, const std::vector<Edge>& E, int s, int t, ll F) {
        const auto t0 = std::chrono::steady_clock::now();
        Solver sv(n);
        for (const auto& e : E) sv.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
        const Res r = sv.solve_st(s, t, F);
        const long long t_ns = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto nv = naive_ssp(n, E, s, t, F);
        const long long t_nv = elapsed_ms(t1);
        NS_CHECK(r.ok() && nv && r.cost == *nv);
        std::cout << "[flow_network_simplex] benchmark: " << title << "  " << t_ns << " ms / 素朴な逐次最短路（SPFA、テスト側） " << t_nv << " ms  (流量 " << F << ", check " << r.cost % 1000 << ")\n";
    };
    {  // 乱数グラフ
        const int n = TEST_SCALE == 1 ? 100 : 20000, m = 5 * n;
        std::vector<Edge> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), 0, rnd(rng, 1, 1000), rnd(rng, 0, 1000000)});
        const ll F = max_flow_value(n, E, 0, n - 1) / 2;
        run_case("乱数グラフ N = " + std::to_string(n) + ", M = " + std::to_string(m) + "（容量 1〜1000・費用 0〜10^6）", n, E, 0, n - 1, F);
    }
    {  // 割り当て問題（完全二部グラフ）
        const int K = TEST_SCALE == 1 ? 40 : 400;
        const int n = 2 * K + 2, s = 2 * K, t = 2 * K + 1;
        std::vector<Edge> E;
        for (int i = 0; i < K; ++i) {
            E.push_back({s, i, 0, 1, 0}), E.push_back({K + i, t, 0, 1, 0});
            for (int j = 0; j < K; ++j) E.push_back({i, K + j, 0, 1, rnd(rng, 0, 1000000000)});
        }
        run_case("割り当て " + std::to_string(K) + " × " + std::to_string(K) + "（辺 " + std::to_string(K * K) + "）", n, E, s, t, K);
    }
    {  // 層状グラフで流量が大きい
        const int L = TEST_SCALE == 1 ? 10 : 40, W = TEST_SCALE == 1 ? 8 : 40;
        const int n = L * W + 2, s = L * W, t = L * W + 1;
        std::vector<Edge> E;
        for (int w = 0; w < W; ++w) E.push_back({s, w, 0, 1000000000, rnd(rng, 0, 100)}), E.push_back({(L - 1) * W + w, t, 0, 1000000000, rnd(rng, 0, 100)});
        for (int l = 0; l + 1 < L; ++l)
            for (int w = 0; w < W; ++w)
                for (int e = 0; e < 3; ++e) E.push_back({l * W + w, (l + 1) * W + (int)rnd(rng, 0, W - 1), 0, rnd(rng, 1, 100000), rnd(rng, 0, 1000)});
        const ll F = max_flow_value(n, E, s, t) / 2;
        run_case("層状グラフ（" + std::to_string(L) + " 層 × " + std::to_string(W) + "）で流量 " + std::to_string(F) + "（容量 10^5 程度）", n, E, s, t, F);
    }
}

}  // namespace ns_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace ns_demo {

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
#define SHOW(expr, comment) ns_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    ns_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("ネットワーク単体法の最小費用 b-flow（flow_network_simplex） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  NetworkSimplex ns(n): add_edge(u, v, lo, hi, cost) / add_edge(u, v, hi, cost) / set_supply / add_supply / solve / solve_st(s, t, F) / size / edge_count\n"
              << "  NetSimplexResult r: status（OK / INFEASIBLE / UNBOUNDED）/ ok() / cost / flow[id] / potential[v]\n"
              << "  min_cost_circulation_ns(n, edges)   NetSimplexEdge{from, to, lo, hi, cost}\n";

    api("【1】 add_edge(u, v, hi, cost) / set_supply(v, b) / solve()：輸送問題", "int / void / NetSimplexResult",
        "辺を足す（上限 hi・1 流量あたり cost）/ 供給（正）と需要（負）を決める / 最小費用の流し方を求める", "実際は速い（最悪は多項式でない）");
    RUN(NetworkSimplex ns(4));
    RUN(int e0 = ns.add_edge(0, 2, 5, 1); int e1 = ns.add_edge(0, 3, 5, 4); int e2 = ns.add_edge(1, 2, 5, 3); int e3 = ns.add_edge(1, 3, 5, 1));
    RUN(ns.set_supply(0, 3); ns.set_supply(1, 4); ns.set_supply(2, -2); ns.set_supply(3, -5));
    RUN(NetSimplexResult r = ns.solve());
    SHOW(r.ok(), "status == NetSimplexResult::OK");
    SHOW(r.cost, "0 → 2 に 2（費用 1）、0 → 3 に 1（4）、1 → 3 に 4（1）= 2 + 4 + 4");
    SHOW(r.flow[e0], "辺 0 → 2 の流量");
    SHOW(r.flow, "辺ごとの流量");
    SHOW(std::vector<long long>({r.flow[e1], r.flow[e2], r.flow[e3]}), "e1, e2, e3");
    {
        bool tight = true;  // ポテンシャルの意味: rc = cost + p_u − p_v > 0 の辺は流量 = 下限（0）
        const long long cs[4] = {1, 4, 3, 1};
        const int us[4] = {0, 0, 1, 1}, vs[4] = {2, 3, 2, 3};
        for (int k = 0; k < 4; ++k) {
            const long long rc = cs[k] + r.potential[us[k]] - r.potential[vs[k]];
            if (rc > 0 && r.flow[k] != 0) tight = false;
        }
        note("r.potential = " + to_s(r.potential) + "（rc > 0 の辺は流量 0 になっている: " + to_s(tight) + "）");
    }
    SHOW(ns.size(), "頂点数");
    SHOW(ns.edge_count(), "辺の数");

    api("【2】 add_edge(u, v, lo, hi, cost) / add_supply：下限つきの辺・費用が負の辺", "int / void",
        "流量を lo 以上 hi 以下にする辺。cost は負でもよい。add_supply は供給に足す（set_supply は置き換え）", "O(1)");
    RUN(NetworkSimplex g(3));
    RUN(int a = g.add_edge(0, 1, 2, 6, 5); int b = g.add_edge(1, 2, 0, 4, -3); int c = g.add_edge(0, 2, 0, 9, 1));
    RUN(g.add_supply(0, 5); g.add_supply(2, -3); g.add_supply(2, -2));
    RUN(NetSimplexResult rg = g.solve());
    SHOW(rg.cost, "0 → 1 → 2 を 2 本（費用 5 − 3 = 2 ずつ）と 0 → 2 を 3 本（1 ずつ）= 4 + 3。0 → 1 の下限 2 を満たす");
    SHOW(std::vector<long long>({rg.flow[a], rg.flow[b], rg.flow[c]}), "辺 a, b, c の流量");

    api("【3】 min_cost_circulation_ns(n, edges)：最小費用循環（負閉路は上限まで流す）", "NetSimplexResult",
        "供給なし。負の費用の閉路があれば上限いっぱいに流して費用を下げる", "実際は速い（最悪は多項式でない）");
    RUN(std::vector<NetSimplexEdge> edges = {{0, 1, 0, 3, -2}, {1, 2, 0, 2, -2}, {2, 0, 0, 5, 1}, {2, 1, 0, 9, 4}});
    RUN(NetSimplexResult rc = min_cost_circulation_ns(3, edges));
    SHOW(rc.cost, "閉路 0 → 1 → 2 → 0 の費用は −2 − 2 + 1 = −3。上限 2 まで流して −6");
    SHOW(rc.flow, "辺ごとの流量");

    api("【4】 r.status：実行不可能・上限なし（CAP_INF）の負閉路", "int", "OK（0）/ INFEASIBLE（1）/ UNBOUNDED（2）", "—");
    RUN(NetworkSimplex bad(2); bad.add_edge(0, 1, 3, 1); bad.set_supply(0, 5); bad.set_supply(1, -5));
    SHOW(bad.solve().status == NetSimplexResult::INFEASIBLE, "辺の容量 3 では 5 流せない");
    RUN(NetworkSimplex inf(2); inf.add_edge(0, 1, 0, NetworkSimplex::CAP_INF, -1); inf.add_edge(1, 0, 0, NetworkSimplex::CAP_INF, 0));
    SHOW(inf.solve().status == NetSimplexResult::UNBOUNDED, "上限なしの辺だけの負閉路があるので、費用がいくらでも下がる");
    RUN(NetworkSimplex lim(2); lim.add_edge(0, 1, 0, NetworkSimplex::CAP_INF, 3); lim.set_supply(0, 4); lim.set_supply(1, -4));
    SHOW(lim.solve().cost, "上限なしの辺も、負閉路がなければ普通に解ける（4 × 3）");

    api("【5】 solve_st(s, t, F)：s から t へ流量をちょうど F にする最小費用流", "NetSimplexResult", "供給を使わずに b_s = F、b_t = −F で解く（F 流せなければ INFEASIBLE）", "実際は速い（最悪は多項式でない）");
    RUN(NetworkSimplex st(3); st.add_edge(0, 1, 2, 1); st.add_edge(1, 2, 2, 1); st.add_edge(0, 2, 2, 5));
    SHOW(st.solve_st(0, 2, 3).cost, "2 本は 0 → 1 → 2（費用 2 ずつ）、1 本は 0 → 2（5）");
    SHOW(st.solve_st(0, 2, 5).ok(), "容量の合計 4 を超えるので実行不可能");
    SHOW(st.solve_st(0, 2, 1000000000000LL).status, "流量が大きくても同じ（1 = INFEASIBLE）");
    RUN(NetworkSimplex big(2); big.add_edge(0, 1, 2000000000000LL, 7));
    SHOW(big.solve_st(0, 1, 1000000000000LL).cost, "F = 10^12 でも一瞬（主双対法は流量でなく経路の数に比例）");
}

}  // namespace ns_demo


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
    ns_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    ns_test::benchmark();    // 速度計測
    ns_demo::demo();         // 使い方デモ
    return 0;
}
