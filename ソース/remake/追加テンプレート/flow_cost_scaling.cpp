// =============================================================================
//  コストスケーリング法の最小費用流（s から t へ F 流す版・頂点の供給需要つきの b-flow 版・最小費用循環。負の費用・下限・上限なしの辺も可）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点 v の供給 b_v（b_v > 0 なら湧き出し、< 0 なら吸い込み。「出る流量 − 入る流量 = b_v」）と、辺ごとの
//  流量の範囲 [lo, hi]・1 流量あたりの費用 cost（負でもよい・負閉路があってもよい）が与えられたとき、
//  全部の条件を満たす流し方のうち費用の合計が最小のものを求める。普通の最小費用流（s から t へ F 流す）は solve_st(s, t, F)
//  解き方: Goldberg–Tarjan のコストスケーリング（費用を (頂点数 + 1) 倍して、許す誤差 ε を 1/8 ずつ小さくしながら、
//  各段階でプッシュ・リラベルをして ε 最適な流れに直す。最後に ε = 1 になれば最適）。
//  流量 F や容量が大きくても、費用が大きくても、計算量が流量の大きさにほとんどよらない（主双対法は流量が大きいと遅くなる）
//    例: 「流量が 10^9 や 10^12 の最小費用流」「容量も費用も大きい輸送問題」「s から t へ F 流す最小費用（負の費用・下限つき）」
//
//  機能一覧（流量・費用は long long。頂点は 0 始まり。CAP_INF = 4×10^18 が「上限なし」）                   計算量
//    CostScaling cs(n)                       頂点 n 個
//    cs.add_edge(u, v, lo, hi, cost) -> int  u → v の辺（流量 lo 以上 hi 以下、1 流量あたり cost）。辺番号を返す。hi = CAP_INF で上限なし   O(1)
//    cs.add_edge(u, v, hi, cost) -> int      下限 0 の辺                                              O(1)
//    cs.set_supply(v, b) / cs.add_supply(v, b)   頂点 v の供給 b（負なら需要）。足し合わせは 0 でなければ実行不可能   O(1)
//    cs.solve(with_potential = true) -> CostScalingResult   b-flow を解く。r.status = OK / INFEASIBLE（実行不可能）/ UNBOUNDED（費用がいくらでも下がる）/ TOO_LARGE（値が大きすぎる）
//                                              O(N^2 M log(N C)) 程度が最悪（C = 最大の費用の絶対値）。実際はずっと速い
//    cs.solve_st(s, t, F, with_potential = true) -> CostScalingResult   s から t へちょうど F 流す最小費用流（供給は使わない。F 流せなければ INFEASIBLE）
//    r.ok()                                  status == OK か
//    r.cost                                  最小費用（long long）
//    r.flow[id]                              辺 id の流量（lo 以上 hi 以下）
//    r.potential[v]                          ポテンシャル p_v（双対解。with_potential = false なら空）。rc = cost + p_u − p_v として、rc > 0 の辺は流量 = lo、rc < 0 の辺は流量 = hi
//    min_cost_circulation_cs(n, edges) -> CostScalingResult   供給なし（b = 0）の最小費用循環。edges は CostScalingEdge{from, to, lo, hi, cost} の配列
//    CostScalingEdge / CostScalingResult     辺の入力・結果の型
//
//  注意:
//    - 費用が負でも、負閉路があってもよい（上限が有限なら、負閉路は上限まで流す）。上限なしの辺だけでできた負閉路があって実行可能なら UNBOUNDED
//    - 上限なし（hi = CAP_INF）の辺は内部で十分大きな有限値（総供給 + 有限な上限の合計 + 下限の 2 倍の合計 + 1）に置き換えて解く
//    - 値の大きさの制限: 8 × (N + 1)^2 × (最大の |cost| + 1) < 4×10^18（途中のポテンシャルが long long に収まる条件。N = 10^4 なら費用 4×10^9 まで、N = 10^5 なら 5×10^7 まで）と、
//      （上限なしを置き換えたあとの）容量・供給の合計が 4×10^18 以下。守れないと status = TOO_LARGE を返す（そのときは flow_min_cost_bflow など別の方法を使う）
//    - 最小費用は内部で __int128 で数えて long long に直す（答えが long long に収まる前提）
//    - 流量が一意でない場合はどれか 1 つの最適解を返す。r.potential はその最適性の証明（上の rc の条件）になっている。
//      ポテンシャルは最後に残余グラフで求め直す（with_potential = false で省ける）
//    - 疎で大きなグラフ・細長いグラフでは、ネットワーク単体法（flow_network_simplex.cpp）や主双対法（flow_min_cost_bflow.cpp）の方が速いことが多い。
//      この方法が向くのは、流量・容量・費用が大きくて主双対法（流量や異なる最短距離の数に比例）が遅くなるとき
//  速さの目安: 乱数グラフ N = 2×10^4, M = 10^5（容量 1〜1000）約 0.1 秒、割り当て 400 × 400（辺 16 万・費用 10^9 まで）約 0.1 秒、
//              層状グラフ 40 層 × 40（容量 10^12・流量 約 1.4×10^13）約 0.1 秒、格子 100 × 100（流量 500）約 0.5 秒。
//              素朴な逐次最短路（SPFA）は同じ入力で 約 0.1 秒 / 0.6〜0.9 秒 / 1.1〜1.5 秒 / 2.7〜3.7 秒。
//              苦手: 木やパスのように細長いグラフで頂点が多いと遅い（全頂点に供給・需要がある木で N = 3×10^4 が約 10 秒。ネットワーク単体法なら約 1.5 秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    cs_test::random_test()  … 流量の全列挙・負閉路消去（愚直）・ポテンシャルによる最適性の検査との突き合わせ
//    cs_test::benchmark()    … 速度計測（素朴な逐次最短路と比較）
//    cs_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace csx_internal {
struct Arc {
    int to, rev;  // rev は逆向きの辺の位置（配列の添字）
    long long cap, cost;  // 残余容量・（スケーリングした）費用
};
// 辺が CSR 形式で並んだグラフ上のコストスケーリング（プッシュ・リラベル）
struct Core {
    int n;
    std::vector<int> st, cur, ring;
    std::vector<Arc> a;
    std::vector<long long> p, ex, dist;  // ポテンシャル・余り（出す予定の量 − 実際に出した量 + 入った量）・global update 用の距離
    std::vector<char> inq;
    int qh = 0, qt = 0;  // 余りのある頂点の待ち行列（FIFO）
    bool stuck = false;
    long long work = 0, work_limit = 0;

    explicit Core(int n_) : n(n_), st(n_ + 1, 0), cur(n_), ring(n_ + 1), p(n_, 0), ex(n_, 0), dist(n_), inq(n_, 0) {}

    void enqueue(int v) {
        if (inq[v]) return;
        inq[v] = 1, ring[qt] = v;
        if (++qt == n + 1) qt = 0;
    }
    void discharge(int v, long long eps) {
        while (ex[v] > 0) {
            const int end = st[v + 1];
            for (int& k = cur[v]; k < end; ++k) {
                Arc& x = a[k];
                if (x.cap > 0 && x.cost + p[v] < p[x.to]) {  // 許容辺（reduced cost < 0）
                    const long long d = std::min(ex[v], x.cap);
                    const int w = x.to;
                    x.cap -= d, a[x.rev].cap += d, ex[v] -= d;
                    if (ex[w] <= 0 && ex[w] + d > 0) enqueue(w);
                    ex[w] += d;
                    if (ex[v] == 0) return;
                }
            }
            long long best = LLONG_MIN;  // relabel: すべての残余辺の reduced cost を −ε 以上にする
            for (int k = st[v]; k < end; ++k)
                if (a[k].cap > 0) best = std::max(best, p[a[k].to] - a[k].cost - eps);
            if (best == LLONG_MIN) {  // 出ていける辺がない = 実行不可能（事前に調べてあるので起きない）
                stuck = true;
                return;
            }
            p[v] = best, cur[v] = st[v];
            work += end - st[v] + 12;
        }
    }
    // global update: 余りのない側（余りが負の頂点）までの「ε 単位の距離」を求めて、ポテンシャルをその分だけ下げる。
    // 余りのある頂点から負の頂点まで許容辺（reduced cost < 0）だけの道ができるので、押し戻しの往復が減る。ε 最適は保たれる
    void global_update(long long eps) {
        int remaining = 0;
        for (int v = 0; v < n; ++v) remaining += ex[v] > 0;
        if (remaining == 0) return;
        using PLI = std::pair<long long, int>;
        std::priority_queue<PLI, std::vector<PLI>, std::greater<PLI>> pq;
        std::fill(dist.begin(), dist.end(), LLONG_MAX);
        for (int v = 0; v < n; ++v)
            if (ex[v] < 0) dist[v] = 0, pq.push({0, v});
        long long D = 0, scanned = n;
        while (!pq.empty()) {
            const auto [d, w] = pq.top();
            pq.pop();
            if (d > dist[w]) continue;
            D = d;
            if (ex[w] > 0 && --remaining == 0) break;
            scanned += st[w + 1] - st[w];
            for (int k = st[w]; k < st[w + 1]; ++k) {
                const Arc& r = a[a[k].rev];  // v → w の辺
                if (r.cap <= 0) continue;
                const int v = a[k].to;
                const long long rc = r.cost + p[v] - p[w], nd = d + (rc < 0 ? 0 : rc / eps + 1);
                if (nd < dist[v]) dist[v] = nd, pq.push({nd, v});
            }
        }
        work_limit = std::max((long long)a.size() / 4 + 3LL * n, 2 * scanned);  // 次の global update までの仕事量（update 自体の費用に比例させる）
        if (remaining > 0) {  // 余りのある頂点から、余りが負の頂点へ行く残余の道がない = 実行不可能
            stuck = true;
            return;
        }
        long long pmin = 0;
        for (int v = 0; v < n; ++v) pmin = std::min(pmin, p[v]);
        if ((__int128)D * eps > (__int128)1000000000000000000LL || pmin - D * eps < -2000000000000000000LL) return;  // あふれそうなら何もしない
        qh = qt = 0;
        for (int v = 0; v < n; ++v) {
            p[v] -= eps * std::min(dist[v], D), cur[v] = st[v], inq[v] = 0;
            if (ex[v] > 0) enqueue(v);
        }
    }
    void refine(long long eps) {
        for (int v = 0; v < n; ++v) {  // reduced cost < 0 の辺をいっぱいにして 0 最適にする（許容辺の閉路ができないようにする）
            for (int k = st[v]; k < st[v + 1]; ++k) {
                Arc& x = a[k];
                if (x.cap > 0 && x.cost + p[v] < p[x.to]) {
                    const long long d = x.cap;
                    ex[v] -= d, ex[x.to] += d, a[x.rev].cap += d, x.cap = 0;
                }
            }
        }
        qh = qt = 0;
        std::fill(inq.begin(), inq.end(), 0);
        for (int v = 0; v < n; ++v) {
            cur[v] = st[v];
            if (ex[v] > 0) enqueue(v);
        }
        work = 0, work_limit = (long long)a.size() / 4 + 3LL * n;
        global_update(eps);
        while (qh != qt && !stuck) {
            const int v = ring[qh];
            if (++qh == n + 1) qh = 0;
            inq[v] = 0;
            discharge(v, eps);
            if (work >= work_limit) work = 0, global_update(eps);
        }
    }
    // maxc = 費用（スケーリング後）の絶対値の最大
    void run(long long maxc) {
        long long eps = maxc;
        while (!stuck) {
            eps = std::max<long long>(1, (eps + ALPHA - 1) / ALPHA);
            refine(eps);
            if (eps == 1) break;
        }
    }
    static constexpr long long ALPHA = 8;
};
}  // namespace csx_internal

struct CostScalingEdge {
    int from, to;
    long long lo, hi, cost;  // 流量は lo 以上 hi 以下、1 流量あたり cost
};

struct CostScalingResult {
    static constexpr int OK = 0, INFEASIBLE = 1, UNBOUNDED = 2, TOO_LARGE = 3;
    int status = INFEASIBLE;
    long long cost = 0;                // 最小費用（OK のときだけ）
    std::vector<long long> flow;       // 辺ごとの流量（OK のときだけ）
    std::vector<long long> potential;  // ポテンシャル（OK で with_potential のときだけ。rc = cost + p_u − p_v > 0 なら流量 = lo、< 0 なら流量 = hi）
    bool ok() const { return status == OK; }
};

struct CostScaling {
    static constexpr long long CAP_INF = 4000000000000000000LL;  // hi に渡すと「上限なし」
    explicit CostScaling(int n = 0) : n_(n), b_(n, 0) {}
    int size() const { return n_; }
    int edge_count() const { return (int)edges_.size(); }
    int add_edge(int from, int to, long long lo, long long hi, long long cost) {
        edges_.push_back({from, to, lo, hi, cost});
        return (int)edges_.size() - 1;
    }
    int add_edge(int from, int to, long long hi, long long cost) { return add_edge(from, to, 0, hi, cost); }
    void set_supply(int v, long long b) { b_[v] = b; }
    void add_supply(int v, long long b) { b_[v] += b; }
    CostScalingResult solve(bool with_potential = true) const { return solve_b(b_, with_potential); }
    CostScalingResult solve_st(int s, int t, long long F, bool with_potential = true) const {
        std::vector<long long> b(n_, 0);
        b[s] += F, b[t] -= F;
        return solve_b(b, with_potential);
    }

   private:
    int n_;
    std::vector<long long> b_;
    std::vector<CostScalingEdge> edges_;

    CostScalingResult solve_b(std::vector<long long> bb, bool with_potential) const {
        CostScalingResult res;  // 初期状態は INFEASIBLE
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
        std::vector<long long> capv(m);
        __int128 capsum = 0;
        for (int k = 0; k < m; ++k) {
            const auto& e = edges_[k];
            capv[k] = (e.hi >= CAP_INF ? T : e.hi) - e.lo;
            capsum += capv[k];
            bb[e.from] -= e.lo, bb[e.to] += e.lo;
        }
        for (long long x : bb) capsum += x < 0 ? -x : x;
        const long long K = n + 1;  // 費用を K 倍する（ε < 1 なら最適）
        if (capsum > (__int128)4000000000000000000LL || (__int128)8 * (n + 1) * (n + 1) * (maxc + 1) > (__int128)4000000000000000000LL) {
            res.status = CostScalingResult::TOO_LARGE;
            return res;
        }
        csx_internal::Core c(n);
        for (const auto& e : edges_)
            if (e.from != e.to) ++c.st[e.from + 1], ++c.st[e.to + 1];
        for (int v = 0; v < n; ++v) c.st[v + 1] += c.st[v];
        c.a.resize(c.st[n]);
        std::vector<int> fill(c.st.begin(), c.st.begin() + n), pos(m, -1);
        for (int k = 0; k < m; ++k) {
            const auto& e = edges_[k];
            if (e.from == e.to) continue;
            const int pp = fill[e.from]++, qq = fill[e.to]++;
            c.a[pp] = {e.to, qq, capv[k], e.cost * K};
            c.a[qq] = {e.from, pp, 0, -e.cost * K};
            pos[k] = pp;
        }
        c.ex = bb;
        c.run(maxc * K);
        if (c.stuck) return res;  // 余りが行き場をなくした = 実行不可能
        if (has_neg_inf) {  // 上限なしの辺だけでできた負閉路があるか（ベルマン・フォード）
            std::vector<long long> d(n, 0);
            for (int iter = 0; iter < n; ++iter) {
                bool changed = false;
                for (const auto& e : edges_)
                    if (e.hi >= CAP_INF && d[e.from] + e.cost < d[e.to]) d[e.to] = d[e.from] + e.cost, changed = true;
                if (!changed) break;
                if (iter == n - 1) {
                    res.status = CostScalingResult::UNBOUNDED;
                    return res;
                }
            }
        }
        // 自己ループは費用が負なら上限まで流す（流れの保存には影響しない）
        res.flow.resize(m);
        __int128 total = 0;
        for (int k = 0; k < m; ++k) {
            const auto& e = edges_[k];
            const long long g = pos[k] >= 0 ? c.a[c.a[pos[k]].rev].cap : (e.cost < 0 ? capv[k] : 0);
            res.flow[k] = e.lo + g;
            total += (__int128)e.cost * res.flow[k];
        }
        res.status = CostScalingResult::OK;
        res.cost = (long long)total;
        if (with_potential) {  // 本物の費用でのポテンシャル: スケーリング後のポテンシャルを K で割ったもの（違反は高々 1）から始めて、残余グラフでベルマン・フォードの緩和をする
            std::vector<long long> q(n);
            for (int v = 0; v < n; ++v) q[v] = c.p[v] >= 0 ? c.p[v] / K : -((-c.p[v] + K - 1) / K);  // 床関数
            std::vector<char> in(n, 1);
            std::vector<int> ring(n + 1);
            int h = 0, t = 0;
            for (int v = 0; v < n; ++v) ring[t++] = v;
            if (t == n + 1) t = 0;
            int cnt = n;
            while (cnt > 0) {  // 最短路の緩和: p[w] を p[v] + cost まで下げる（rc(v → w) = cost + p_v − p_w < 0 の違反を直す）
                const int v = ring[h];
                if (++h == n + 1) h = 0;
                --cnt, in[v] = 0;
                for (int k = c.st[v]; k < c.st[v + 1]; ++k) {
                    const auto& x = c.a[k];
                    if (x.cap <= 0) continue;
                    const long long nq = q[v] + x.cost / K;
                    if (nq < q[x.to]) {
                        q[x.to] = nq;
                        if (!in[x.to]) in[x.to] = 1, ring[t] = x.to, ++cnt, t = t + 1 == n + 1 ? 0 : t + 1;
                    }
                }
            }
            // 自己ループ以外はこれで rc ≥ 0（残余のある向き）。自己ループは費用 ≥ 0 なら流量 lo、負なら hi
            res.potential = q;
        }
        return res;
    }
};

// 最小費用循環（供給なし）。edges の添字がそのまま辺番号
inline CostScalingResult min_cost_circulation_cs(int n, const std::vector<CostScalingEdge>& edges) {
    CostScaling cs(n);
    for (const auto& e : edges) cs.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
    return cs.solve();
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace cs_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define CS_CHECK(...)                                                                                       \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[flow_cost_scaling] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";            \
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

using Edge = CostScalingEdge;
using Res = CostScalingResult;
using Solver = CostScaling;
static Res circ_solve(int n, const std::vector<Edge>& E) { return min_cost_circulation_cs(n, E); }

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
    CS_CHECK(r.ok() && r.flow.size() == E.size() && (int)r.potential.size() == n);
    std::vector<ll> bal(n, 0);
    __int128 cost = 0;
    for (size_t k = 0; k < E.size(); ++k) {
        const auto& e = E[k];
        CS_CHECK(e.lo <= r.flow[k] && r.flow[k] <= e.hi);
        bal[e.from] += r.flow[k], bal[e.to] -= r.flow[k];
        cost += (__int128)e.cost * r.flow[k];
        const ll rc = e.cost + r.potential[e.from] - r.potential[e.to];
        if (rc > 0) CS_CHECK(r.flow[k] == e.lo);
        if (rc < 0) CS_CHECK(r.flow[k] == e.hi);
    }
    for (int v = 0; v < n; ++v) CS_CHECK(bal[v] == b[v]);
    CS_CHECK((ll)cost == r.cost);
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
            CS_CHECK(r.status == Res::INFEASIBLE && !r.ok());
        } else {
            CS_CHECK(r.ok() && r.cost == *br);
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
            CS_CHECK(!br1 && !br2);
        } else if (r.status == Res::UNBOUNDED) {
            CS_CHECK(br1 && br2 && *br2 < *br1);
        } else {
            CS_CHECK(br1 && br2 && *br1 == *br2 && r.cost == *br1);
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
            CS_CHECK(r.status == Res::UNBOUNDED);
        } else if (!rc) {
            CS_CHECK(r.status == Res::INFEASIBLE);
        } else {
            CS_CHECK(r.ok() && r.cost == *rc);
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
            CS_CHECK(r.status == Res::UNBOUNDED);
        } else {
            CS_CHECK(r.ok());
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
            CS_CHECK(r.status == Res::INFEASIBLE);
        } else {
            CS_CHECK(r.ok() && r.cost == *rc);
            verify(n, E, b, r);
        }
        CS_CHECK(sv.solve().status == Res::INFEASIBLE);  // 供給 12345 だけ残っている（合計が 0 でない）
        cases += 3;
    }
    {  // 境界: 供給の合計が 0 でない・下限 > 上限・辺なし・頂点 0 個・自己ループ・上限なしの負の自己ループ・大きい供給
        Solver a(2);
        a.set_supply(0, 1);
        CS_CHECK(a.solve().status == Res::INFEASIBLE);
        Solver c(2);
        c.add_edge(0, 1, 3, 2, 1);
        CS_CHECK(c.solve().status == Res::INFEASIBLE);
        Solver z(0);
        CS_CHECK(z.solve().ok() && z.solve().cost == 0);
        Solver s(1);
        const int id = s.add_edge(0, 0, 0, 5, -3);
        const Res rs = s.solve();
        CS_CHECK(rs.ok() && rs.cost == -15 && rs.flow[id] == 5);
        Solver u(1);
        u.add_edge(0, 0, 0, Solver::CAP_INF, -1);
        CS_CHECK(u.solve().status == Res::UNBOUNDED);
        Solver w(3);  // 上限なし + 費用 0 以上は有限
        w.add_edge(0, 1, 0, Solver::CAP_INF, 2), w.add_edge(1, 2, 0, Solver::CAP_INF, -1), w.set_supply(0, 1000000000000LL), w.set_supply(2, -1000000000000LL);
        CS_CHECK(w.solve().ok() && w.solve().cost == 1000000000000LL);
        Solver q(2);  // 辺なし・供給 0
        CS_CHECK(q.solve().ok() && q.solve().cost == 0 && q.solve().flow.empty());
        Solver h(2);  // 0 流す
        h.add_edge(0, 1, 5, -2);
        CS_CHECK(h.solve_st(0, 1, 0).ok() && h.solve_st(0, 1, 0).cost == 0 && h.solve_st(0, 1, 6).status == Res::INFEASIBLE && h.solve_st(0, 1, 5).cost == -10);
        {  // 値が大きすぎる・ポテンシャルを省く
            Solver big(2);
            big.add_edge(0, 1, 0, 5, 1000000000000000000LL);
            big.set_supply(0, 1), big.set_supply(1, -1);
            CS_CHECK(big.solve().status == Res::TOO_LARGE);
            Solver sm(3);
            sm.add_edge(0, 1, 4, 2), sm.add_edge(1, 2, 4, 3);
            const Res np = sm.solve_st(0, 2, 3, false);
            CS_CHECK(np.ok() && np.cost == 15 && np.potential.empty() && np.flow[0] == 3);
            const Res wp = sm.solve_st(0, 2, 3);
            CS_CHECK(wp.ok() && wp.potential.size() == 3);
        }
        cases += 9;
    }
    std::cout << "[flow_cost_scaling] random_test: OK (" << cases << " cases)\n";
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
    if (TEST_SCALE == 1) std::cout << "[flow_cost_scaling] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    auto run_case = [&](const std::string& title, int n, const std::vector<Edge>& E, int s, int t, ll F) {
        const auto t0 = std::chrono::steady_clock::now();
        Solver sv(n);
        for (const auto& e : E) sv.add_edge(e.from, e.to, e.lo, e.hi, e.cost);
        const Res r = sv.solve_st(s, t, F);
        const long long t_ns = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto nv = naive_ssp(n, E, s, t, F);
        const long long t_nv = elapsed_ms(t1);
        CS_CHECK(r.ok() && nv && r.cost == *nv);
        std::cout << "[flow_cost_scaling] benchmark: " << title << "  " << t_ns << " ms / 素朴な逐次最短路（SPFA、テスト側） " << t_nv << " ms  (流量 " << F << ", check " << r.cost % 1000 << ")\n";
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
        for (int w = 0; w < W; ++w) E.push_back({s, w, 0, 1000000000000LL, rnd(rng, 0, 100)}), E.push_back({(L - 1) * W + w, t, 0, 1000000000000LL, rnd(rng, 0, 100)});
        for (int l = 0; l + 1 < L; ++l)
            for (int w = 0; w < W; ++w)
                for (int e = 0; e < 3; ++e) E.push_back({l * W + w, (l + 1) * W + (int)rnd(rng, 0, W - 1), 0, rnd(rng, 1, 1000000000000LL), rnd(rng, 0, 1000)});
        const ll F = max_flow_value(n, E, s, t) / 2;
        run_case("層状グラフ（" + std::to_string(L) + " 層 × " + std::to_string(W) + "）で流量 " + std::to_string(F) + "（容量 10^12 程度）", n, E, s, t, F);
    }
    {  // 格子（細長くない・疎なグラフ。この方法の苦手な形）
        const int Wd = TEST_SCALE == 1 ? 15 : 100;
        const int n = Wd * Wd + 2, s = Wd * Wd, t = Wd * Wd + 1;
        std::vector<Edge> E;
        for (int i = 0; i < Wd; ++i)
            for (int j = 0; j < Wd; ++j) {
                const int v = i * Wd + j;
                if (j + 1 < Wd) E.push_back({v, v + 1, 0, rnd(rng, 1, 100), rnd(rng, 0, 1000)}), E.push_back({v + 1, v, 0, rnd(rng, 1, 100), rnd(rng, 0, 1000)});
                if (i + 1 < Wd) E.push_back({v, v + Wd, 0, rnd(rng, 1, 100), rnd(rng, 0, 1000)}), E.push_back({v + Wd, v, 0, rnd(rng, 1, 100), rnd(rng, 0, 1000)});
            }
        for (int i = 0; i < Wd; ++i) E.push_back({s, i * Wd, 0, 1000000, 0}), E.push_back({i * Wd + Wd - 1, t, 0, 1000000, 0});
        run_case("格子 " + std::to_string(Wd) + " × " + std::to_string(Wd) + "（左の列から右の列へ流量 " + std::to_string(Wd * 5) + "）", n, E, s, t, Wd * 5);
    }
}

}  // namespace cs_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace cs_demo {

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
#define SHOW(expr, comment) cs_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    cs_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("コストスケーリング法の最小費用流（flow_cost_scaling） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  CostScaling cs(n): add_edge(u, v, lo, hi, cost) / add_edge(u, v, hi, cost) / set_supply / add_supply\n"
              << "                     solve(with_potential) / solve_st(s, t, F, with_potential) / size / edge_count\n"
              << "  CostScalingResult r: status（OK / INFEASIBLE / UNBOUNDED / TOO_LARGE）/ ok() / cost / flow[id] / potential[v]\n"
              << "  min_cost_circulation_cs(n, edges)   CostScalingEdge{from, to, lo, hi, cost}\n";

    api("【1】 add_edge(u, v, hi, cost) / set_supply(v, b) / solve()：輸送問題", "int / void / CostScalingResult",
        "辺を足す（上限 hi・1 流量あたり cost）/ 供給（正）と需要（負）を決める / 最小費用の流し方を求める", "O(N^2 M log(N C)) 程度が最悪。実際は速い");
    RUN(CostScaling cs(4));
    RUN(int e0 = cs.add_edge(0, 2, 5, 1); int e1 = cs.add_edge(0, 3, 5, 4); int e2 = cs.add_edge(1, 2, 5, 3); int e3 = cs.add_edge(1, 3, 5, 1));
    RUN(cs.set_supply(0, 3); cs.set_supply(1, 4); cs.set_supply(2, -2); cs.set_supply(3, -5));
    RUN(CostScalingResult r = cs.solve());
    SHOW(r.ok(), "status == CostScalingResult::OK");
    SHOW(r.cost, "0 → 2 に 2（費用 1）、0 → 3 に 1（4）、1 → 3 に 4（1）= 2 + 4 + 4");
    SHOW(r.flow[e0], "辺 0 → 2 の流量");
    SHOW(r.flow, "辺ごとの流量");
    SHOW(std::vector<long long>({r.flow[e1], r.flow[e2], r.flow[e3]}), "e1, e2, e3");
    {
        bool tight = true;  // ポテンシャルの意味: rc = cost + p_u − p_v > 0 の辺は流量 = 下限（0）
        const long long cs_[4] = {1, 4, 3, 1};
        const int us[4] = {0, 0, 1, 1}, vs[4] = {2, 3, 2, 3};
        for (int k = 0; k < 4; ++k) {
            const long long rc = cs_[k] + r.potential[us[k]] - r.potential[vs[k]];
            if (rc > 0 && r.flow[k] != 0) tight = false;
        }
        note("r.potential = " + to_s(r.potential) + "（rc > 0 の辺は流量 0 になっている: " + to_s(tight) + "）");
    }
    SHOW(cs.size(), "頂点数");
    SHOW(cs.edge_count(), "辺の数");

    api("【2】 add_edge(u, v, lo, hi, cost) / add_supply：下限つきの辺・費用が負の辺", "int / void",
        "流量を lo 以上 hi 以下にする辺。cost は負でもよい。add_supply は供給に足す（set_supply は置き換え）", "O(1)");
    RUN(CostScaling g(3));
    RUN(int a = g.add_edge(0, 1, 2, 6, 5); int b = g.add_edge(1, 2, 0, 4, -3); int c = g.add_edge(0, 2, 0, 9, 1));
    RUN(g.add_supply(0, 5); g.add_supply(2, -3); g.add_supply(2, -2));
    RUN(CostScalingResult rg = g.solve());
    SHOW(rg.cost, "0 → 1 → 2 を 2 本（費用 5 − 3 = 2 ずつ）と 0 → 2 を 3 本（1 ずつ）= 4 + 3。0 → 1 の下限 2 を満たす");
    SHOW(std::vector<long long>({rg.flow[a], rg.flow[b], rg.flow[c]}), "辺 a, b, c の流量");

    api("【3】 min_cost_circulation_cs(n, edges)：最小費用循環（負閉路は上限まで流す）", "CostScalingResult",
        "供給なし。負の費用の閉路があれば上限いっぱいに流して費用を下げる", "O(N^2 M log(N C)) 程度が最悪");
    RUN(std::vector<CostScalingEdge> edges = {{0, 1, 0, 3, -2}, {1, 2, 0, 2, -2}, {2, 0, 0, 5, 1}, {2, 1, 0, 9, 4}});
    RUN(CostScalingResult rc = min_cost_circulation_cs(3, edges));
    SHOW(rc.cost, "閉路 0 → 1 → 2 → 0 の費用は −2 − 2 + 1 = −3。上限 2 まで流して −6");
    SHOW(rc.flow, "辺ごとの流量");

    api("【4】 r.status：実行不可能・上限なし（CAP_INF）の負閉路・値が大きすぎる", "int", "OK（0）/ INFEASIBLE（1）/ UNBOUNDED（2）/ TOO_LARGE（3）", "—");
    RUN(CostScaling bad(2); bad.add_edge(0, 1, 3, 1); bad.set_supply(0, 5); bad.set_supply(1, -5));
    SHOW(bad.solve().status == CostScalingResult::INFEASIBLE, "辺の容量 3 では 5 流せない");
    RUN(CostScaling inf(2); inf.add_edge(0, 1, 0, CostScaling::CAP_INF, -1); inf.add_edge(1, 0, 0, CostScaling::CAP_INF, 0));
    SHOW(inf.solve().status == CostScalingResult::UNBOUNDED, "上限なしの辺だけの負閉路があるので、費用がいくらでも下がる");
    RUN(CostScaling lim(2); lim.add_edge(0, 1, 0, CostScaling::CAP_INF, 3); lim.set_supply(0, 4); lim.set_supply(1, -4));
    SHOW(lim.solve().cost, "上限なしの辺も、負閉路がなければ普通に解ける（4 × 3）");
    RUN(CostScaling huge(2); huge.add_edge(0, 1, 5, 1000000000000000000LL); huge.set_supply(0, 1); huge.set_supply(1, -1));
    SHOW(huge.solve().status == CostScalingResult::TOO_LARGE, "費用が 10^18 では途中の値があふれるので TOO_LARGE");

    api("【5】 solve_st(s, t, F, with_potential)：s から t へ流量をちょうど F にする最小費用流", "CostScalingResult", "供給を使わずに b_s = F、b_t = −F で解く（F 流せなければ INFEASIBLE）。with_potential = false でポテンシャルを省く", "O(N^2 M log(N C)) 程度が最悪");
    RUN(CostScaling st(3); st.add_edge(0, 1, 2, 1); st.add_edge(1, 2, 2, 1); st.add_edge(0, 2, 2, 5));
    SHOW(st.solve_st(0, 2, 3).cost, "2 本は 0 → 1 → 2（費用 2 ずつ）、1 本は 0 → 2（5）");
    SHOW(st.solve_st(0, 2, 5).ok(), "容量の合計 4 を超えるので実行不可能");
    SHOW(st.solve_st(0, 2, 3, false).potential.size(), "with_potential = false ならポテンシャルは空");
    RUN(CostScaling big(2); big.add_edge(0, 1, 2000000000000LL, 7));
    SHOW(big.solve_st(0, 1, 1000000000000LL).cost, "F = 10^12 でも一瞬（流量の大きさにほぼよらない）");
}

}  // namespace cs_demo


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
    cs_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    cs_test::benchmark();    // 速度計測
    cs_demo::demo();         // 使い方デモ
    return 0;
}
