// =============================================================================
//  最小費用 b-flow（頂点の供給・需要、辺の下限・上限・負でもよい費用 → 実行可能か・最小費用・各辺の流量・ポテンシャル）・最小費用循環   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点 v の供給 b_v（b_v > 0 なら湧き出し、< 0 なら吸い込み。「出る流量 − 入る流量 = b_v」）と、辺ごとの
//  流量の範囲 [lo, hi]・1 流量あたりの費用 cost（負でもよい・負閉路があってもよい）が与えられたとき、
//  全部の条件を満たす流し方のうち費用の合計が最小のものを求める。普通の最小費用流（s から t へ F 流す）は b_s = F, b_t = −F にするだけ
//    例: 「s から t へ F 流す最小費用（負の費用の辺・下限つき）」「割り当て・輸送問題」「燃やす埋めるでは表せない、費用が負の閉路を使うもの」
//        「各辺に最低でも流す量（下限）があるときの最小費用」
//  解き方: 下限の分と、負費用の辺（先に上限まで流しておき逆辺を使う）を b に回して「費用が 0 以上の辺だけ」にしたうえで、
//  超頂点 S, T をつけた最小費用流（主双対法: ダイクストラ + ポテンシャル、同じ距離の道は Dinic の阻塞流でまとめて流す）
//
//  機能一覧（流量・費用は long long。頂点は 0 始まり。CAP_INF = 4×10^18 が「上限なし」）                   計算量
//    MinCostBFlow bf(n)                    頂点 n 個
//    bf.add_edge(u, v, lo, hi, cost) -> int   u → v の辺（流量 lo 以上 hi 以下、1 流量あたり cost）。辺番号を返す。hi = CAP_INF で上限なし   O(1)
//    bf.add_edge(u, v, hi, cost) -> int       下限 0 の辺                                              O(1)
//    bf.set_supply(v, b) / bf.add_supply(v, b)   頂点 v の供給 b（負なら需要）。足し合わせは 0 でなければ実行不可能   O(1)
//    bf.solve() -> BFlowResult             解く。r.status = OK / INFEASIBLE（実行不可能）/ UNBOUNDED（費用がいくらでも下がる）
//                                           O(F (N + M) log N)（F = 異なる最短距離の個数に近い回数のダイクストラ。ふつうの流量では高速）
//    r.ok()                                status == OK か
//    r.cost                                最小費用（long long）
//    r.flow[id]                            辺 id の流量（lo 以上 hi 以下）
//    r.potential[v]                        ポテンシャル p_v（双対解）。rc = cost + p_u − p_v として、rc > 0 の辺は流量 = lo、rc < 0 の辺は流量 = hi
//    min_cost_circulation(n, edges) -> BFlowResult   供給なし（b = 0）の最小費用循環。edges は BFlowEdge{from, to, lo, hi, cost} の配列
//    BFlowEdge / BFlowResult                辺の入力・結果の型
//
//  注意:
//    - 費用が負でも、負閉路があってもよい（上限が有限なら、負閉路は上限まで流す）。上限なしの辺だけでできた負閉路があって実行可能なら UNBOUNDED
//    - 上限なし（hi = CAP_INF）の辺は内部で十分大きな有限値（総供給 + 有限な上限の合計 + 下限の 2 倍の合計 + 1）に置き換えて解く
//    - 流量・供給・下限・上限（有限のもの）の合計は 10^18 未満、費用の絶対値 × 頂点数 は long long に収まること。
//      最小費用は内部で __int128 で数えて long long に直す（答えが long long に収まる前提）
//    - 流量が一意でない場合はどれか 1 つの最適解を返す。r.potential はその最適性の証明（上の rc の条件）になっている
//  速さの目安: 乱数グラフ N = 1000, M = 5000（負の費用・下限つき・供給が多い）約 1.2 秒、割り当て 300 × 300（辺 9 万）約 0.8 秒、
//              層状グラフ 50 層 × 50 で流量 2000 約 0.3 秒。費用の種類が多く流量が大きいと、ダイクストラの回数（異なる最短距離の数）に比例して遅くなる
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    bf_test::random_test()  … 流量の全列挙の愚直解・ポテンシャルによる最適性の検査との突き合わせ
//    bf_test::benchmark()    … 速度計測
//    bf_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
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
namespace mcbf_internal {
// 費用 0 以上の辺だけのグラフで s → t の最小費用流を流す（主双対法: ダイクストラでポテンシャルを更新 → 費用 0 の辺だけで Dinic）
struct PrimalDual {
    static constexpr long long DINF = 2000000000000000000LL;
    int n;
    std::vector<int> head, nxt, to, level, it, que, path;
    std::vector<long long> cap, cost, h, dist;
    explicit PrimalDual(int n_) : n(n_), head(n_, -1), level(n_), it(n_), h(n_, 0), dist(n_) { que.reserve(n_); }
    int add_arc(int u, int v, long long c, long long w) {  // 前向きの辺の番号を返す（逆辺は番号 ^ 1）
        to.push_back(v), cap.push_back(c), cost.push_back(w), nxt.push_back(head[u]), head[u] = (int)to.size() - 1;
        to.push_back(u), cap.push_back(0), cost.push_back(-w), nxt.push_back(head[v]), head[v] = (int)to.size() - 1;
        return (int)to.size() - 2;
    }
    bool admissible(int e, int v) const { return cap[e] > 0 && cost[e] + h[v] - h[to[e]] == 0; }
    bool bfs(int s, int t) {  // 費用 0（ポテンシャル込み）の辺だけで層を作る
        std::fill(level.begin(), level.end(), -1);
        que.clear(), que.push_back(s), level[s] = 0;
        for (size_t qi = 0; qi < que.size(); ++qi) {
            const int v = que[qi];
            for (int e = head[v]; e != -1; e = nxt[e]) {
                if (level[to[e]] < 0 && admissible(e, v)) {
                    level[to[e]] = level[v] + 1;
                    if (to[e] == t) return true;
                    que.push_back(to[e]);
                }
            }
        }
        return false;
    }
    long long run(int s, int t) {  // 流せた量を返す（コストは呼び出し側で辺の流量から数える）
        long long total = 0;
        std::priority_queue<std::pair<long long, int>, std::vector<std::pair<long long, int>>, std::greater<std::pair<long long, int>>> pq;
        while (true) {
            std::fill(dist.begin(), dist.end(), DINF);
            dist[s] = 0, pq.push({0, s});
            while (!pq.empty()) {
                const auto [d, v] = pq.top();
                pq.pop();
                if (d > dist[v]) continue;
                if (v == t) break;  // t が確定したら打ち切り（残りは dist[t] 以上なので min で丸める）
                for (int e = head[v]; e != -1; e = nxt[e]) {
                    if (cap[e] <= 0) continue;
                    const long long nd = d + cost[e] + h[v] - h[to[e]];
                    if (nd < dist[to[e]]) dist[to[e]] = nd, pq.push({nd, to[e]});
                }
            }
            while (!pq.empty()) pq.pop();
            if (dist[t] >= DINF) break;
            for (int v = 0; v < n; ++v) h[v] += std::min(dist[v], dist[t]);
            while (bfs(s, t)) {  // 費用 0 の辺だけの最大流（阻塞流）
                it = head;
                path.clear();
                int v = s;
                while (true) {
                    if (v == t) {
                        long long f = LLONG_MAX;
                        for (int e : path) f = std::min(f, cap[e]);
                        size_t first = path.size();
                        for (size_t i = 0; i < path.size(); ++i) {
                            cap[path[i]] -= f, cap[path[i] ^ 1] += f;
                            if (cap[path[i]] == 0 && first == path.size()) first = i;
                        }
                        total += f;
                        path.resize(first);
                        v = first == 0 ? s : to[path[first - 1]];
                        continue;
                    }
                    int& e = it[v];
                    while (e != -1 && !(level[to[e]] == level[v] + 1 && admissible(e, v))) e = nxt[e];
                    if (e != -1) {
                        path.push_back(e), v = to[e];
                    } else {
                        if (path.empty()) break;
                        level[v] = -1;  // 行き止まり
                        v = to[path.back() ^ 1], path.pop_back();
                    }
                }
            }
        }
        return total;
    }
};
}  // namespace mcbf_internal

struct BFlowEdge {
    int from, to;
    long long lo, hi, cost;  // 流量は lo 以上 hi 以下、1 流量あたり cost
};

struct BFlowResult {
    static constexpr int OK = 0, INFEASIBLE = 1, UNBOUNDED = 2;
    int status = INFEASIBLE;
    long long cost = 0;                  // 最小費用（OK のときだけ）
    std::vector<long long> flow;         // 辺ごとの流量（OK のときだけ）
    std::vector<long long> potential;    // ポテンシャル（OK のときだけ。rc = cost + p_u − p_v > 0 なら流量 = lo、< 0 なら流量 = hi）
    bool ok() const { return status == OK; }
};

struct MinCostBFlow {
    static constexpr long long CAP_INF = 4000000000000000000LL;  // hi に渡すと「上限なし」
    explicit MinCostBFlow(int n = 0) : n_(n), b_(n, 0) {}
    int size() const { return n_; }
    int edge_count() const { return (int)edges_.size(); }
    int add_edge(int from, int to, long long lo, long long hi, long long cost) {
        edges_.push_back({from, to, lo, hi, cost});
        return (int)edges_.size() - 1;
    }
    int add_edge(int from, int to, long long hi, long long cost) { return add_edge(from, to, 0, hi, cost); }
    void set_supply(int v, long long b) { b_[v] = b; }
    void add_supply(int v, long long b) { b_[v] += b; }

    BFlowResult solve() const {
        BFlowResult res;  // 初期状態は INFEASIBLE
        const int n = n_, m = (int)edges_.size();
        __int128 sb = 0, Tb = 1;
        for (long long b : b_) sb += b, Tb += b < 0 ? -b : b;
        if (sb != 0) return res;
        bool has_neg_inf = false;
        for (const auto& e : edges_) {
            if (e.lo > e.hi) return res;
            Tb += 2 * (__int128)(e.lo < 0 ? -e.lo : e.lo);
            if (e.hi < CAP_INF) Tb += (__int128)e.hi - e.lo;
            else if (e.cost < 0) has_neg_inf = true;
        }
        const long long T = Tb > (__int128)2000000000000000000LL ? 2000000000000000000LL : (long long)Tb;  // 上限なしの辺の置き換え先
        std::vector<long long> bb = b_;
        mcbf_internal::PrimalDual g(n + 2);
        std::vector<int> arc(m);
        std::vector<long long> capv(m);
        std::vector<char> flip(m, 0);
        for (int k = 0; k < m; ++k) {
            const auto& e = edges_[k];
            const long long hi = e.hi >= CAP_INF ? T : e.hi;
            const long long cp = hi - e.lo;  // lo を引いたあとの容量
            bb[e.from] -= e.lo, bb[e.to] += e.lo;
            capv[k] = cp;
            if (e.cost >= 0) {
                arc[k] = g.add_arc(e.from, e.to, cp, e.cost);
            } else {  // 先に上限まで流しておき、逆向きの辺（費用 −cost ≥ 0）で戻す
                bb[e.from] -= cp, bb[e.to] += cp;
                arc[k] = g.add_arc(e.to, e.from, cp, -e.cost);
                flip[k] = 1;
            }
        }
        const int S = n, TT = n + 1;
        long long need = 0;
        for (int v = 0; v < n; ++v) {
            if (bb[v] > 0) g.add_arc(S, v, bb[v], 0), need += bb[v];
            else if (bb[v] < 0) g.add_arc(v, TT, -bb[v], 0);
        }
        if (g.run(S, TT) < need) return res;  // 実行不可能
        res.flow.assign(m, 0);
        __int128 total = 0;
        for (int k = 0; k < m; ++k) {
            const long long residual = g.cap[arc[k]];
            res.flow[k] = edges_[k].lo + (flip[k] ? residual : capv[k] - residual);
            total += (__int128)edges_[k].cost * res.flow[k];
        }
        if (has_neg_inf) {  // 上限なしの辺だけでできた負閉路があるか（ベルマン・フォード）
            std::vector<long long> d(n, 0);
            for (int iter = 0; iter < n; ++iter) {
                bool changed = false;
                for (const auto& e : edges_)
                    if (e.hi >= CAP_INF && d[e.from] + e.cost < d[e.to]) d[e.to] = d[e.from] + e.cost, changed = true;
                if (!changed) break;
                if (iter == n - 1) {
                    res.status = BFlowResult::UNBOUNDED;
                    res.flow.clear();
                    return res;
                }
            }
        }
        res.status = BFlowResult::OK;
        res.cost = (long long)total;
        res.potential.assign(g.h.begin(), g.h.begin() + n);
        return res;
    }

   private:
    int n_;
    std::vector<long long> b_;
    std::vector<BFlowEdge> edges_;
};

// 最小費用循環（供給なし）。edges の添字がそのまま辺番号
inline BFlowResult min_cost_circulation(int n, const std::vector<BFlowEdge>& edges) {
    MinCostBFlow bf(n);
    for (const auto& e : edges) bf.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
    return bf.solve();
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace bf_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define BF_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[flow_min_cost_bflow] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";  \
            std::exit(1);                                                                                   \
        }                                                                                                   \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;

// 愚直解: 辺ごとの流量を全部列挙して、供給の条件を満たすものの最小費用を返す。上限なしの辺は上限を cap_inf に置き換える
struct Brute {
    int n;
    const std::vector<BFlowEdge>& E;
    const std::vector<ll>& b;
    ll cap_inf;
    std::vector<ll> f, bal;
    std::optional<ll> best;
    Brute(int n_, const std::vector<BFlowEdge>& E_, const std::vector<ll>& b_, ll ci) : n(n_), E(E_), b(b_), cap_inf(ci), f(E_.size()), bal(n_, 0) {}
    void rec(size_t k, ll cost) {
        if (k == E.size()) {
            for (int v = 0; v < n; ++v)
                if (bal[v] != b[v]) return;
            if (!best || cost < *best) best = cost;
            return;
        }
        const auto& e = E[k];
        const ll hi = e.hi >= MinCostBFlow::CAP_INF ? cap_inf : e.hi;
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

// 結果の検査: 流量が範囲内・供給を満たす・費用が合う・ポテンシャルが最適性の条件（rc > 0 なら lo、rc < 0 なら hi）を満たす
static void verify(int n, const std::vector<BFlowEdge>& E, const std::vector<ll>& b, const BFlowResult& r) {
    BF_CHECK(r.ok() && r.flow.size() == E.size() && (int)r.potential.size() == n);
    std::vector<ll> bal(n, 0);
    __int128 cost = 0;
    for (size_t k = 0; k < E.size(); ++k) {
        const auto& e = E[k];
        BF_CHECK(e.lo <= r.flow[k] && r.flow[k] <= e.hi);
        bal[e.from] += r.flow[k], bal[e.to] -= r.flow[k];
        cost += (__int128)e.cost * r.flow[k];
        const ll rc = e.cost + r.potential[e.from] - r.potential[e.to];
        if (rc > 0) BF_CHECK(r.flow[k] == e.lo);
        if (rc < 0) BF_CHECK(r.flow[k] == e.hi);
    }
    for (int v = 0; v < n; ++v) BF_CHECK(bal[v] == b[v]);
    BF_CHECK((ll)cost == r.cost);
}

// 小さいグラフを作る。feasible_by_flow なら、ランダムな流量から供給を作る（実行可能になる）
static void gen_small(std::mt19937_64& rng, int max_n, int max_m, int max_inf, bool circ, int& n, std::vector<BFlowEdge>& E, std::vector<ll>& b) {
    n = (int)rnd(rng, 1, max_n);
    const int m = (int)rnd(rng, 0, max_m);
    E.clear();
    b.assign(n, 0);
    int inf_cnt = 0;
    for (int k = 0; k < m; ++k) {
        BFlowEdge e;
        e.from = (int)rnd(rng, 0, n - 1), e.to = (int)rnd(rng, 0, n - 1);
        e.lo = rnd(rng, -1, 2), e.hi = e.lo + rnd(rng, 0, 3), e.cost = rnd(rng, -5, 5);
        if (inf_cnt < max_inf && rnd(rng, 0, 3) == 0) e.hi = MinCostBFlow::CAP_INF, ++inf_cnt;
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

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll cases = 0;
    // (1) 有限の辺だけ: 流量の全列挙と一致・実行可能でない場合も一致・ポテンシャルで最適性を確認
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        int n;
        std::vector<BFlowEdge> E;
        std::vector<ll> b;
        const bool circ = rnd(rng, 0, 4) == 0;
        gen_small(rng, 5, 6, 0, circ, n, E, b);
        MinCostBFlow bf(n);
        for (const auto& e : E) bf.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
        for (int v = 0; v < n; ++v) (v % 2 ? bf.add_supply(v, b[v]) : bf.set_supply(v, b[v]));
        const BFlowResult r = circ ? min_cost_circulation(n, E) : bf.solve();
        const auto br = Brute(n, E, b, 0).run();
        if (!br) {
            BF_CHECK(r.status == BFlowResult::INFEASIBLE && !r.ok());
        } else {
            BF_CHECK(r.ok() && r.cost == *br);
            verify(n, E, b, r);
        }
        cases += 3;
    }
    // (2) 上限なしの辺あり: 上限を大きくした愚直解と比べる（上限を増やして費用が下がるなら UNBOUNDED）
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        int n;
        std::vector<BFlowEdge> E;
        std::vector<ll> b;
        gen_small(rng, 4, 4, 2, rnd(rng, 0, 4) == 0, n, E, b);
        for (auto& v : b) v = std::max<ll>(-1, std::min<ll>(1, v));
        {  // 総和が 0 になるよう最後の頂点で調整（-1..1 に収める必要はない）
            ll s = 0;
            for (int v = 0; v + 1 < n; ++v) s += b[v];
            b[n - 1] = -s;
        }
        ll B1 = 1;
        for (ll v : b) B1 += std::abs(v);
        for (const auto& e : E) {
            B1 += 2 * std::abs(e.lo);
            if (e.hi < MinCostBFlow::CAP_INF) B1 += e.hi - e.lo;
        }
        const auto br1 = Brute(n, E, b, B1).run(), br2 = Brute(n, E, b, 2 * B1 + 3).run();
        MinCostBFlow bf(n);
        for (const auto& e : E) bf.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
        for (int v = 0; v < n; ++v) bf.set_supply(v, b[v]);
        const BFlowResult r = bf.solve();
        if (r.status == BFlowResult::INFEASIBLE) {
            BF_CHECK(!br1 && !br2);
        } else if (r.status == BFlowResult::UNBOUNDED) {
            BF_CHECK(br1 && br2 && *br2 < *br1);
        } else {
            BF_CHECK(br1 && br2 && *br1 == *br2 && r.cost == *br1);
            verify(n, E, b, r);
        }
        cases += 2;
    }
    // (3) 少し大きいグラフ: 実行可能（流量から供給を作る）なので OK か UNBOUNDED のはず。UNBOUNDED は上限なしの辺の負閉路（Floyd–Warshall）と一致、OK はポテンシャルで最適性を確認
    for (int it = 0; it < 120 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 25), m = (int)rnd(rng, 0, 90);
        std::vector<BFlowEdge> E;
        std::vector<ll> b(n, 0);
        for (int k = 0; k < m; ++k) {
            BFlowEdge e;
            e.from = (int)rnd(rng, 0, n - 1), e.to = (int)rnd(rng, 0, n - 1);
            e.lo = rnd(rng, -3, 5), e.hi = e.lo + rnd(rng, 0, 8), e.cost = rnd(rng, -50, 50);
            const bool inf = rnd(rng, 0, 9) == 0;
            const ll f = rnd(rng, e.lo, e.hi);
            if (inf) e.hi = MinCostBFlow::CAP_INF;
            b[e.from] += f, b[e.to] -= f;
            E.push_back(e);
        }
        std::vector<std::vector<ll>> d(n, std::vector<ll>(n, (ll)4e18));
        for (int v = 0; v < n; ++v) d[v][v] = 0;
        for (const auto& e : E)
            if (e.hi >= MinCostBFlow::CAP_INF) d[e.from][e.to] = std::min(d[e.from][e.to], e.cost);
        for (int x = 0; x < n; ++x)
            for (int y = 0; y < n; ++y)
                for (int z = 0; z < n; ++z)
                    if (d[y][x] < (ll)4e18 && d[x][z] < (ll)4e18) d[y][z] = std::min(d[y][z], d[y][x] + d[x][z]);
        bool neg = false;
        for (int v = 0; v < n; ++v) neg |= d[v][v] < 0;
        MinCostBFlow bf(n);
        for (const auto& e : E) bf.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
        for (int v = 0; v < n; ++v) bf.set_supply(v, b[v]);
        const BFlowResult r = bf.solve();
        if (neg) {
            BF_CHECK(r.status == BFlowResult::UNBOUNDED);
        } else {
            BF_CHECK(r.ok());
            verify(n, E, b, r);
        }
        cases += 2;
    }
    {  // 境界: 供給の合計が 0 でない・下限 > 上限・辺なし・頂点 0 個・自己ループ・上限なしの負の自己ループ
        MinCostBFlow a(2);
        a.set_supply(0, 1);
        BF_CHECK(a.solve().status == BFlowResult::INFEASIBLE);
        MinCostBFlow c(2);
        c.add_edge(0, 1, 3, 2, 1);
        BF_CHECK(c.solve().status == BFlowResult::INFEASIBLE);
        MinCostBFlow z(0);
        BF_CHECK(z.solve().ok() && z.solve().cost == 0);
        MinCostBFlow s(1);
        const int id = s.add_edge(0, 0, 0, 5, -3);
        const BFlowResult rs = s.solve();
        BF_CHECK(rs.ok() && rs.cost == -15 && rs.flow[id] == 5);
        MinCostBFlow u(1);
        u.add_edge(0, 0, 0, MinCostBFlow::CAP_INF, -1);
        BF_CHECK(u.solve().status == BFlowResult::UNBOUNDED);
        MinCostBFlow w(3);  // 上限なし + 費用 0 以上は有限
        w.add_edge(0, 1, 0, MinCostBFlow::CAP_INF, 2), w.add_edge(1, 2, 0, MinCostBFlow::CAP_INF, -1), w.set_supply(0, 1000000000000LL), w.set_supply(2, -1000000000000LL);
        BF_CHECK(w.solve().ok() && w.solve().cost == 1000000000000LL);
        cases += 6;
    }
    std::cout << "[flow_min_cost_bflow] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[flow_min_cost_bflow] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {  // 流量から供給を作った乱数グラフ（負の費用・下限つき）
        const int n = TEST_SCALE == 1 ? 200 : 1000, m = 5 * n;
        const auto t0 = std::chrono::steady_clock::now();
        MinCostBFlow bf(n);
        std::vector<ll> b(n, 0);
        for (int k = 0; k < m; ++k) {
            const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
            const ll lo = rnd(rng, 0, 2), hi = lo + rnd(rng, 0, 50), cost = rnd(rng, -1000000, 1000000);
            const ll f = rnd(rng, lo, hi);
            bf.add_edge(u, v, lo, hi, cost);
            b[u] += f, b[v] -= f;
        }
        for (int v = 0; v < n; ++v) bf.set_supply(v, b[v]);
        const BFlowResult r = bf.solve();
        std::cout << "[flow_min_cost_bflow] benchmark: 乱数グラフ N = " << n << ", M = " << m << "（負の費用・下限つき）  " << elapsed_ms(t0) << " ms  (check "
                  << (r.ok() ? r.cost % 1000 : -1) << ")\n";
    }
    {  // 割り当て問題（完全二部グラフ）: 左 K 人・右 K 人・費用は乱数
        const int K = TEST_SCALE == 1 ? 60 : 300;
        const auto t0 = std::chrono::steady_clock::now();
        MinCostBFlow bf(2 * K);
        for (int i = 0; i < K; ++i) {
            bf.set_supply(i, 1), bf.set_supply(K + i, -1);
            for (int j = 0; j < K; ++j) bf.add_edge(i, K + j, 0, 1, rnd(rng, 0, 1000000000));
        }
        const BFlowResult r = bf.solve();
        std::cout << "[flow_min_cost_bflow] benchmark: 割り当て " << K << " × " << K << "（辺 " << K * K << "）  " << elapsed_ms(t0) << " ms  (check "
                  << (r.ok() ? r.cost % 1000 : -1) << ")\n";
    }
    {  // 輸送問題: s から t へ大きな流量を、中継つきの層状グラフで流す（流量が大きく経路が少ない）
        const int L = TEST_SCALE == 1 ? 20 : 50, W = TEST_SCALE == 1 ? 10 : 50;
        const int n = L * W + 2, s = L * W, t = L * W + 1;
        const auto t0 = std::chrono::steady_clock::now();
        MinCostBFlow bf(n);
        for (int w = 0; w < W; ++w) bf.add_edge(s, w, 0, 1000000000, rnd(rng, 0, 100)), bf.add_edge((L - 1) * W + w, t, 0, 1000000000, rnd(rng, 0, 100));
        for (int l = 0; l + 1 < L; ++l)
            for (int w = 0; w < W; ++w)
                for (int e = 0; e < 3; ++e) bf.add_edge(l * W + w, (l + 1) * W + (int)rnd(rng, 0, W - 1), 0, rnd(rng, 1, 1000), rnd(rng, 0, 1000));
        bf.set_supply(s, 2000), bf.set_supply(t, -2000);
        const BFlowResult r = bf.solve();
        std::cout << "[flow_min_cost_bflow] benchmark: 層状グラフ（" << L << " 層 × " << W << "）で流量 2000  " << elapsed_ms(t0) << " ms  (check "
                  << (r.ok() ? r.cost % 1000 : -1) << ")\n";
    }
}

}  // namespace bf_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace bf_demo {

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
#define SHOW(expr, comment) bf_demo::show(#expr, (expr), comment)
#define RUN(...)                \
    bf_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("最小費用 b-flow（flow_min_cost_bflow） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  MinCostBFlow bf(n): add_edge(u, v, lo, hi, cost) / add_edge(u, v, hi, cost) / set_supply / add_supply / solve / size / edge_count\n"
              << "  BFlowResult r: status（OK / INFEASIBLE / UNBOUNDED）/ ok() / cost / flow[id] / potential[v]\n"
              << "  min_cost_circulation(n, edges)   BFlowEdge{from, to, lo, hi, cost}\n";

    api("【1】 add_edge(u, v, hi, cost) / set_supply(v, b) / solve()：輸送問題", "int / void / BFlowResult",
        "辺を足す（上限 hi・1 流量あたり cost）/ 供給（正）と需要（負）を決める / 最小費用の流し方を求める", "O(F (N + M) log N)");
    RUN(MinCostBFlow bf(4));
    RUN(int e0 = bf.add_edge(0, 2, 5, 1); int e1 = bf.add_edge(0, 3, 5, 4); int e2 = bf.add_edge(1, 2, 5, 3); int e3 = bf.add_edge(1, 3, 5, 1));
    RUN(bf.set_supply(0, 3); bf.set_supply(1, 4); bf.set_supply(2, -2); bf.set_supply(3, -5));
    RUN(BFlowResult r = bf.solve());
    SHOW(r.ok(), "status == BFlowResult::OK");
    SHOW(r.cost, "0 → 2 に 2（費用 1）、0 → 3 に 1（4）、1 → 3 に 4（1）= 2 + 4 + 4");
    SHOW(r.flow[e0], "辺 0 → 2 の流量");
    SHOW(r.flow, "辺ごとの流量");
    SHOW(std::vector<long long>({r.flow[e1], r.flow[e2], r.flow[e3]}), "e1, e2, e3");
    SHOW(r.potential, "ポテンシャル（cost + p_u − p_v > 0 の辺は流量 = lo、< 0 の辺は流量 = hi）");
    SHOW(bf.size(), "頂点数");
    SHOW(bf.edge_count(), "辺の数");

    api("【2】 add_edge(u, v, lo, hi, cost) / add_supply：下限つきの辺・費用が負の辺", "int / void",
        "流量を lo 以上 hi 以下にする辺。cost は負でもよい。add_supply は供給に足す（set_supply は置き換え）", "O(1)");
    RUN(MinCostBFlow g(3));
    RUN(int a = g.add_edge(0, 1, 2, 6, 5); int b = g.add_edge(1, 2, 0, 4, -3); int c = g.add_edge(0, 2, 0, 9, 1));
    RUN(g.add_supply(0, 5); g.add_supply(2, -3); g.add_supply(2, -2));
    RUN(BFlowResult rg = g.solve());
    SHOW(rg.cost, "0 → 1 → 2 を 2 本（費用 5 − 3 = 2 ずつ）と 0 → 2 を 3 本（1 ずつ）= 4 + 3。0 → 1 の下限 2 を満たす");
    SHOW(std::vector<long long>({rg.flow[a], rg.flow[b], rg.flow[c]}), "辺 a, b, c の流量");

    api("【3】 min_cost_circulation(n, edges)：最小費用循環（負閉路は上限まで流す）", "BFlowResult",
        "供給なし。負の費用の閉路があれば上限いっぱいに流して費用を下げる", "O(F (N + M) log N)");
    RUN(std::vector<BFlowEdge> edges = {{0, 1, 0, 3, -2}, {1, 2, 0, 2, -2}, {2, 0, 0, 5, 1}, {2, 1, 0, 9, 4}});
    RUN(BFlowResult rc = min_cost_circulation(3, edges));
    SHOW(rc.cost, "閉路 0 → 1 → 2 → 0 の費用は −2 − 2 + 1 = −3。上限 2 まで流して −6");
    SHOW(rc.flow, "辺ごとの流量");

    api("【4】 r.status：実行不可能・上限なし（CAP_INF）の負閉路", "int", "OK（0）/ INFEASIBLE（1）/ UNBOUNDED（2）", "—");
    RUN(MinCostBFlow bad(2); bad.add_edge(0, 1, 3, 1); bad.set_supply(0, 5); bad.set_supply(1, -5));
    SHOW(bad.solve().status == BFlowResult::INFEASIBLE, "辺の容量 3 では 5 流せない");
    RUN(MinCostBFlow inf(2); inf.add_edge(0, 1, 0, MinCostBFlow::CAP_INF, -1); inf.add_edge(1, 0, 0, MinCostBFlow::CAP_INF, 0));
    SHOW(inf.solve().status == BFlowResult::UNBOUNDED, "上限なしの辺だけの負閉路があるので、費用がいくらでも下がる");
    RUN(MinCostBFlow lim(2); lim.add_edge(0, 1, 0, MinCostBFlow::CAP_INF, 3); lim.set_supply(0, 4); lim.set_supply(1, -4));
    SHOW(lim.solve().cost, "上限なしの辺も、負閉路がなければ普通に解ける（4 × 3）");

    api("【5】 s から t へ流量をちょうど F にする最小費用流", "BFlowResult", "b_s = F、b_t = −F にするだけ（F 流せなければ INFEASIBLE）", "O(F (N + M) log N)");
    RUN(MinCostBFlow st(3); st.add_edge(0, 1, 2, 1); st.add_edge(1, 2, 2, 1); st.add_edge(0, 2, 2, 5));
    RUN(st.set_supply(0, 3); st.set_supply(2, -3));
    SHOW(st.solve().cost, "2 本は 0 → 1 → 2（費用 2 ずつ）、1 本は 0 → 2（5）");
    RUN(st.set_supply(0, 5); st.set_supply(2, -5));
    SHOW(st.solve().ok(), "容量の合計 4 を超えるので実行不可能");
}

}  // namespace bf_demo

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
    bf_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    bf_test::benchmark();    // 速度計測
    bf_demo::demo();         // 使い方デモ
    return 0;
}
