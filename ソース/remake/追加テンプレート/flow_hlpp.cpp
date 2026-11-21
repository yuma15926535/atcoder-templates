// =============================================================================
//  最大流（Highest-Label Push-Relabel。gap relabel・global relabel つき。最小カット・各辺の流量つき）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  プッシュ・リラベル法（頂点に余り（excess）をためて、高さの低い隣へ押し出す）のうち、「余りのある頂点のうち最も高いものから処理する」版。
//  gap relabel（ある高さの頂点が 1 つもなくなったら、それより上の頂点は t に行けないので一気に持ち上げる）と
//  global relabel（定期的に t からの逆向き BFS で高さを正確に付け直す）を入れてある。辺が多い・密なグラフで Dinic より速いことが多い
//  第 1 段階で最大流の値と最小カットが決まり、第 2 段階で余りを s に戻して「ふつうの流れ」にする（各辺の流量が取れる）
//    例: 辺が多い最大流・最小カット（燃やす埋める・画像の領域分割のような s, t につなぐ辺が多いグラフ）
//
//  機能一覧（容量・流量は long long。頂点は 0 始まり。CAP_INF = 4×10^18 が「無限」）                      計算量
//    HLPP g(n)                       頂点 n 個
//    g.add_vertex() -> int           頂点を 1 つ足す（番号を返す）                                        O(1)
//    g.add_edge(u, v, cap) -> int    u → v の辺（容量 cap）。辺番号を返す                                  O(1)
//    g.flow(s, t) -> long long       s から t への最大流を流して、今回増えた量を返す。辺を足してからもう一度呼べる   O(N^2 √M)（実際はずっと速い）
//    g.min_cut(s) -> vector<char>    残余グラフで s から行ける頂点が 1（最小カットの s 側）                  O(N + M)
//    g.cut_edges(s) -> vector<int>   最小カットをまたぐ辺（s 側 → 反対側）の辺番号                          O(N + M)
//    g.get_edge(id) / g.edges()      {from, to, cap, flow}（辺ごとの容量と流量）                           O(1) / O(M)
//    g.flow_of(id)                   辺 id の流量                                                        O(1)
//    g.reset_flow()                  流量を全部 0 に戻す（辺は残す）                                       O(M)
//    g.size() / g.edge_count()       頂点数 / 辺の数
//
//  注意:
//    - flow は「今回増えた量」を返す。辺を足してから同じ s, t でもう一度呼ぶと、いまの流れを残して続きを流す（毎回 O(N + M) で組み直す）。s == t は 0
//    - s から出る辺の容量の合計が 9×10^18 を超えないこと（CAP_INF の辺は 2 本まで。s から無限の道がある問題は扱わない）
//    - limit（流す量の上限）はない。F だけ流したいときは s に容量 F の辺を 1 本つないだ頂点を新しい s にする
//    - 流れが一意でないとき、どの最大流が出るかは決まっていない。最小カットの s 側は残余グラフで s から行ける頂点（最小の s 側）
//    - 再帰は使っていない（頂点が多くても落ちない）
//  速さの目安: 乱数グラフ N = 5×10^4, M = 3×10^5（容量 1〜10^9）約 0.08 秒（Dinic 約 0.2 秒）、密なグラフ N = 1000, M = 2×10^5 約 0.03 秒（Dinic 約 0.08 秒）、
//              格子 300 × 300（全頂点が s, t につながる）約 0.3 秒（Dinic 約 1.2 秒）、二部マッチング 左右 5×10^4・辺 2.5×10^5 約 0.17 秒（Dinic 約 0.38 秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    hl_test::random_test()  … 自前の Dinic との突き合わせ（流量・最小カット・辺ごとの流量・逐次増加）
//    hl_test::benchmark()    … 速度計測（Dinic と比較）
//    hl_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace hlpp_internal {
struct Arc {
    int to, rev;  // rev は逆向きの辺の位置（配列の添字）
    long long cap;
};
// 辺が CSR 形式で並んだグラフ上の Highest-Label Push-Relabel
struct Core {
    int n, s, t, H;  // H = 2n（高さの上限。これ以上は「どこにも行けない」）
    std::vector<int> st, h, cur, cnt, lhead, lnext, lprev, ahead, anext, que;
    std::vector<Arc> a;
    std::vector<long long> ex;
    int hi_act = -1, max_all = 0;
    bool phase2 = false;
    long long work = 0, work_limit = 0;

    Core(int n_, int s_, int t_) : n(n_), s(s_), t(t_), H(2 * n_), st(n_ + 1, 0), h(n_), cur(n_), cnt(n_ + 1, 0), lhead(n_ + 1, -1), lnext(n_), lprev(n_), ahead(2 * n_ + 2, -1), anext(n_), ex(n_, 0) { que.reserve(n_); }

    void list_add(int v) {  // 高さ h[v] < n の頂点の一覧（gap 用）
        const int x = h[v];
        lnext[v] = lhead[x], lprev[v] = -1;
        if (lhead[x] != -1) lprev[lhead[x]] = v;
        lhead[x] = v, ++cnt[x];
        if (x > max_all) max_all = x;
    }
    void list_remove(int v) {
        const int x = h[v];
        if (lprev[v] != -1) lnext[lprev[v]] = lnext[v];
        else lhead[x] = lnext[v];
        if (lnext[v] != -1) lprev[lnext[v]] = lprev[v];
        --cnt[x];
    }
    void act_push(int v) {  // 余りのある頂点を高さごとの箱に入れる
        anext[v] = ahead[h[v]], ahead[h[v]] = v;
        if (h[v] > hi_act) hi_act = h[v];
    }
    // t からの逆向き BFS で高さを付け直す（t に行けない頂点は n + s までの距離。どちらも行けないものは H）
    void global_relabel() {
        std::fill(h.begin(), h.end(), H);
        std::fill(lhead.begin(), lhead.end(), -1);
        std::fill(cnt.begin(), cnt.end(), 0);
        std::fill(ahead.begin(), ahead.end(), -1);
        hi_act = -1, max_all = 0;
        for (int round = 0; round < 2; ++round) {
            const int root = round == 0 ? t : s;
            h[root] = round == 0 ? 0 : n;
            que.clear(), que.push_back(root);
            for (size_t i = 0; i < que.size(); ++i) {
                const int v = que[i];
                for (int k = st[v]; k < st[v + 1]; ++k) {
                    const int w = a[k].to;
                    if (h[w] == H && w != s && a[a[k].rev].cap > 0) h[w] = h[v] + 1, que.push_back(w);
                }
            }
        }
        for (int v = 0; v < n; ++v) {
            cur[v] = st[v];
            if (v == s || v == t || h[v] >= H) continue;
            if (h[v] < n) list_add(v);
            if (ex[v] > 0 && (phase2 || h[v] < n)) act_push(v);
        }
    }
    // v を持ち上げる。さらに押し出せる（この段階で扱う）なら true
    bool relabel(int v) {
        const int oh = h[v];
        int nh = H;
        for (int k = st[v]; k < st[v + 1]; ++k)
            if (a[k].cap > 0) nh = std::min(nh, h[a[k].to] + 1);
        work += st[v + 1] - st[v] + 12;
        if (oh < n) {
            list_remove(v);
            if (cnt[oh] == 0) {  // gap: 高さ oh の頂点がもうない → oh より上（n 未満）は t に行けない
                for (int x = oh + 1; x <= max_all; ++x) {
                    for (int u = lhead[x]; u != -1; u = lnext[u]) h[u] = n + 1;
                    lhead[x] = -1, cnt[x] = 0, ahead[x] = -1;
                }
                max_all = oh - 1;
                if (nh < n + 1) nh = n + 1;
            }
        }
        h[v] = nh, cur[v] = st[v];
        if (nh >= H) return h[v] = H, false;
        if (nh < n) list_add(v);
        return phase2 || nh < n;
    }
    void discharge(int v) {
        while (true) {
            const int hv = h[v];
            for (int& k = cur[v]; k < st[v + 1]; ++k) {
                Arc& x = a[k];
                if (x.cap > 0 && h[x.to] + 1 == hv) {
                    const long long d = std::min(ex[v], x.cap);
                    const int w = x.to;
                    x.cap -= d, a[x.rev].cap += d;
                    if (w != s && w != t && ex[w] == 0) ex[w] = d, act_push(w);
                    else ex[w] += d;
                    ex[v] -= d;
                    if (ex[v] == 0) return;
                }
            }
            if (!relabel(v)) return;
        }
    }
    void loop() {
        while (true) {
            while (hi_act >= 0 && ahead[hi_act] == -1) --hi_act;
            if (hi_act < 0) break;
            const int v = ahead[hi_act];
            ahead[hi_act] = anext[v];
            discharge(v);
            if (work >= work_limit) work = 0, global_relabel();
        }
    }
    // s から出る辺を全部いっぱいにしてから実行。流れた量（t に着いた量）を返す
    long long run() {
        for (int k = st[s]; k < st[s + 1]; ++k) {
            if (a[k].cap > 0 && a[k].to != s) ex[a[k].to] += a[k].cap, a[a[k].rev].cap += a[k].cap, a[k].cap = 0;
        }
        work_limit = (long long)a.size() + 12LL * n;
        phase2 = false;
        global_relabel();
        loop();
        const long long res = ex[t];
        phase2 = true;  // 第 2 段階: 余りを s に戻す
        global_relabel();
        loop();
        return res;
    }
};
}  // namespace hlpp_internal

struct HLPP {
    static constexpr long long CAP_INF = 4000000000000000000LL;
    struct Edge {
        int from, to;
        long long cap, flow;
    };
    explicit HLPP(int n = 0) : n_(n) {}
    int size() const { return n_; }
    int edge_count() const { return (int)e_.size(); }
    int add_vertex() { return n_++; }
    int add_edge(int from, int to, long long cap) {
        e_.push_back({from, to, cap, 0});
        return (int)e_.size() - 1;
    }
    long long flow(int s, int t) {
        if (s == t) return 0;
        const int n = n_, m = (int)e_.size();
        hlpp_internal::Core c(n, s, t);
        for (const auto& e : e_)
            if (e.from != e.to) ++c.st[e.from + 1], ++c.st[e.to + 1];
        for (int v = 0; v < n; ++v) c.st[v + 1] += c.st[v];
        c.a.resize(c.st[n]);
        std::vector<int> fill(c.st.begin(), c.st.begin() + n), pos(m, -1);
        for (int i = 0; i < m; ++i) {
            const Edge& e = e_[i];
            if (e.from == e.to) continue;
            const int p = fill[e.from]++, q = fill[e.to]++;
            c.a[p] = {e.to, q, e.cap - e.flow};
            c.a[q] = {e.from, p, e.flow};
            pos[i] = p;
        }
        const long long res = c.run();
        for (int i = 0; i < m; ++i)
            if (pos[i] >= 0) e_[i].flow = c.a[c.a[pos[i]].rev].cap;
        return res;
    }
    std::vector<char> min_cut(int s) const {
        const int m = (int)e_.size();
        std::vector<int> head(n_, -1), nxt(2 * m);
        for (int i = 0; i < m; ++i) {
            nxt[2 * i] = head[e_[i].from], head[e_[i].from] = 2 * i;
            nxt[2 * i + 1] = head[e_[i].to], head[e_[i].to] = 2 * i + 1;
        }
        std::vector<char> seen(n_, 0);
        std::vector<int> stk = {s};
        seen[s] = 1;
        while (!stk.empty()) {
            const int v = stk.back();
            stk.pop_back();
            for (int k = head[v]; k != -1; k = nxt[k]) {
                const Edge& e = e_[k >> 1];
                const int w = (k & 1) ? e.from : e.to;
                const long long r = (k & 1) ? e.flow : e.cap - e.flow;
                if (r > 0 && !seen[w]) seen[w] = 1, stk.push_back(w);
            }
        }
        return seen;
    }
    std::vector<int> cut_edges(int s) const {
        const std::vector<char> side = min_cut(s);
        std::vector<int> ids;
        for (int i = 0; i < (int)e_.size(); ++i)
            if (side[e_[i].from] && !side[e_[i].to]) ids.push_back(i);
        return ids;
    }
    Edge get_edge(int i) const { return e_[i]; }
    std::vector<Edge> edges() const { return e_; }
    long long flow_of(int i) const { return e_[i].flow; }
    void reset_flow() {
        for (auto& e : e_) e.flow = 0;
    }

   private:
    int n_;
    std::vector<Edge> e_;
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace hl_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define HL_CHECK(...)                                                                                          \
    do {                                                                                                       \
        if (!(__VA_ARGS__)) {                                                                                  \
            std::cerr << "[flow_hlpp] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";     \
            std::exit(1);                                                                                      \
        }                                                                                                      \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;

// 比較用の Dinic（テスト側の別実装。再帰版）
struct Dinic {
    struct E {
        int to;
        ll cap;
    };
    std::vector<E> es;
    std::vector<std::vector<int>> g;
    std::vector<int> level, it;
    explicit Dinic(int n) : g(n), level(n), it(n) {}
    void add(int u, int v, ll c) {
        g[u].push_back((int)es.size()), es.push_back({v, c});
        g[v].push_back((int)es.size()), es.push_back({u, 0});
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
        if (s == t) return 0;
        while (bfs(s, t)) {
            std::fill(it.begin(), it.end(), 0);
            while (ll f = dfs(s, t, (ll)4e18)) total += f;
        }
        return total;
    }
};

struct Ed {
    int u, v;
    ll cap;
};

static ll dinic_value(int n, const std::vector<Ed>& E, int s, int t) {
    Dinic d(n);
    for (const auto& e : E) d.add(e.u, e.v, e.cap);
    return d.run(s, t);
}

// 流れの検査: 容量の範囲・s と t 以外で保存・s から出る正味の量が total
static void verify_flow(const HLPP& g, const std::vector<Ed>& E, int s, int t, ll total) {
    std::vector<ll> bal(g.size(), 0);
    HL_CHECK(g.edge_count() == (int)E.size());
    for (size_t i = 0; i < E.size(); ++i) {
        const auto e = g.get_edge((int)i);
        HL_CHECK(e.from == E[i].u && e.to == E[i].v && e.cap == E[i].cap);
        HL_CHECK(0 <= e.flow && e.flow <= e.cap && g.flow_of((int)i) == e.flow);
        bal[e.from] += e.flow, bal[e.to] -= e.flow;
    }
    for (int v = 0; v < g.size(); ++v)
        if (v != s && v != t) HL_CHECK(bal[v] == 0);
    HL_CHECK(bal[s] == total && bal[t] == -total);
    HL_CHECK(g.edges().size() == E.size());
}

// 最大流に達しているときの最小カットの検査
static void verify_cut(const HLPP& g, const std::vector<Ed>& E, int s, int t, ll total) {
    const auto side = g.min_cut(s);
    HL_CHECK(side[s] == 1 && side[t] == 0);
    ll cut = 0;
    std::vector<int> ids;
    for (size_t i = 0; i < E.size(); ++i) {
        if (side[E[i].u] && !side[E[i].v]) {
            cut += E[i].cap, ids.push_back((int)i);
            HL_CHECK(g.flow_of((int)i) == E[i].cap);
        }
        if (!side[E[i].u] && side[E[i].v]) HL_CHECK(g.flow_of((int)i) == 0);
    }
    HL_CHECK(cut == total);
    HL_CHECK(g.cut_edges(s) == ids);
}

// 頂点・辺の様子を変えたグラフを作る（kind: 0 一様 / 1 t に入る辺が細い（余りが s に戻る）/ 2 層状 / 3 途中に行き止まりの枝が多い）
static std::vector<Ed> gen_graph(std::mt19937_64& rng, int n, int m, int kind, ll maxcap, int s, int t) {
    std::vector<Ed> E;
    auto cap = [&]() { return rnd(rng, 0, maxcap); };
    if (kind == 2 && n >= 4) {  // 層状
        const int W = std::max(1, (int)std::sqrt((double)n));
        for (int k = 0; k < m; ++k) {
            const int u = (int)rnd(rng, 0, n - 1), v = std::min(n - 1, (u / W + 1) * W + (int)rnd(rng, 0, W - 1));
            E.push_back({u, v, cap()});
        }
        return E;
    }
    for (int k = 0; k < m; ++k) {
        Ed e = {(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), cap()};
        if (kind == 1 && e.v == t) e.cap = rnd(rng, 0, std::max<ll>(1, maxcap / 20));
        if (kind == 3 && e.v != t && rnd(rng, 0, 2) == 0) e.v = (int)rnd(rng, 0, n - 1) % std::max(1, n / 2) + n / 2;  // 後ろ半分への辺が多い
        if (kind == 3 && e.u == t) e.u = s;
        E.push_back(e);
    }
    return E;
}

static void check_once(int n, const std::vector<Ed>& E, int s, int t, ll& cases) {
    const ll want = dinic_value(n, E, s, t);
    HLPP g(n);
    for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
    const ll f = g.flow(s, t);
    HL_CHECK(f == want);
    verify_flow(g, E, s, t, f);
    verify_cut(g, E, s, t, f);
    HL_CHECK(g.flow(s, t) == 0);  // もう流せない
    verify_flow(g, E, s, t, f);
    cases += 5;
}

static void random_test() {
    std::mt19937_64 rng(20261121);
    ll cases = 0;
    // (1) 小さいグラフ: Dinic との比較・流れの検査・最小カットの検査（容量が小さい / 大きい / 0 が多い）
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 8), m = (int)rnd(rng, 0, 22);
        const int cm = (int)rnd(rng, 0, 3);
        const ll maxcap = cm == 0 ? 1 : cm == 1 ? 10 : cm == 2 ? 1000000000000LL : 3;
        const int s = (int)rnd(rng, 0, n - 1);
        int t = (int)rnd(rng, 0, n - 1);
        if (t == s) t = (s + 1) % n;
        check_once(n, gen_graph(rng, n, m, (int)rnd(rng, 0, 3), maxcap, s, t), s, t, cases);
    }
    // (2) 中くらいのグラフ（global relabel・gap が実際に動く大きさ）
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 20, 400), m = (int)rnd(rng, n, 6 * n);
        const int s = (int)rnd(rng, 0, n - 1);
        int t = (int)rnd(rng, 0, n - 1);
        if (t == s) t = (s + 1) % n;
        check_once(n, gen_graph(rng, n, m, it % 4, it % 3 == 0 ? 1 : it % 3 == 1 ? 100 : 1000000000, s, t), s, t, cases);
    }
    // (3) 逐次増加: 辺（と頂点）を足しながら、毎回その時点の最大流（Dinic）と合うか
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        int n = (int)rnd(rng, 2, 7);
        const int s = 0, t = 1;
        HLPP g(n);
        std::vector<Ed> E;
        ll total = 0;
        const int rounds = (int)rnd(rng, 1, 6);
        for (int r = 0; r < rounds; ++r) {
            if (rnd(rng, 0, 3) == 0) g.add_vertex(), ++n;
            const int add = (int)rnd(rng, 0, 6);
            for (int k = 0; k < add; ++k) {
                const Ed e = {(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 0, 8)};
                E.push_back(e);
                HL_CHECK(g.add_edge(e.u, e.v, e.cap) == (int)E.size() - 1);
            }
            total += g.flow(s, t);
            HL_CHECK(total == dinic_value(n, E, s, t));
            verify_flow(g, E, s, t, total);
            verify_cut(g, E, s, t, total);
            HL_CHECK(g.size() == n);
            cases += 4;
        }
    }
    // (4) reset_flow のあとにもう一度
    for (int it = 0; it < 100 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 30), m = (int)rnd(rng, 0, 100);
        const int s = 0, t = n - 1;
        const auto E = gen_graph(rng, n, m, it % 4, 20, s, t);
        HLPP g(n);
        for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
        const ll f = g.flow(s, t);
        g.reset_flow();
        for (int i = 0; i < g.edge_count(); ++i) HL_CHECK(g.flow_of(i) == 0);
        HL_CHECK(g.flow(s, t) == f);
        verify_flow(g, E, s, t, f);
        cases += 3;
    }
    {  // 境界: 辺なし・s == t・容量 0・CAP_INF の辺・自己ループ・並列辺・逆向きの辺だけ・s に入る辺
        HLPP a(2);
        HL_CHECK(a.flow(0, 1) == 0);
        HL_CHECK(a.min_cut(0)[0] == 1 && a.min_cut(0)[1] == 0 && a.cut_edges(0).empty());
        HLPP b(3);
        b.add_edge(0, 1, 5), b.add_edge(1, 2, 5);
        HL_CHECK(b.flow(1, 1) == 0 && b.flow(0, 0) == 0);
        HL_CHECK(b.flow(0, 2) == 5 && b.flow(0, 2) == 0);
        HLPP c(2);
        c.add_edge(0, 1, HLPP::CAP_INF);
        HL_CHECK(c.flow(0, 1) == HLPP::CAP_INF);
        HLPP d(3);
        d.add_edge(0, 1, HLPP::CAP_INF), d.add_edge(1, 2, 7), d.add_edge(1, 1, 100), d.add_edge(0, 2, 3), d.add_edge(0, 2, 4);
        HL_CHECK(d.flow(0, 2) == 14);
        HLPP e(2);
        e.add_edge(1, 0, 9);
        HL_CHECK(e.flow(0, 1) == 0 && e.flow(1, 0) == 9);
        HLPP f(4);  // s に入る辺（余りが s に戻る）・行き止まり
        f.add_edge(0, 1, 10), f.add_edge(1, 2, 1), f.add_edge(1, 3, 10), f.add_edge(3, 0, 5), f.add_edge(0, 3, 4);
        HL_CHECK(f.flow(0, 2) == 1);
        HLPP g(1);
        HL_CHECK(g.flow(0, 0) == 0);
        cases += 16;
    }
    std::cout << "[flow_hlpp] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[flow_hlpp] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    auto run_case = [&](const std::string& title, int n, const std::vector<Ed>& E, int s, int t) {
        const auto t0 = std::chrono::steady_clock::now();
        HLPP g(n);
        for (const auto& e : E) g.add_edge(e.u, e.v, e.cap);
        const ll v_hl = g.flow(s, t);
        const long long t_hl = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const ll v_di = dinic_value(n, E, s, t);
        const long long t_di = elapsed_ms(t1);
        HL_CHECK(v_hl == v_di);
        std::cout << "[flow_hlpp] benchmark: " << title << "  HLPP " << t_hl << " ms / Dinic（テスト側） " << t_di << " ms  (流量 " << v_di % 1000000007 << ")\n";
    };
    {  // 乱数グラフ（疎）
        const int n = TEST_SCALE == 1 ? 500 : 50000, m = 6 * n;
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 1, 1000000000)});
        run_case("乱数グラフ N = " + std::to_string(n) + ", M = " + std::to_string(m) + "（容量 1〜10^9）", n, E, 0, n - 1);
    }
    {  // 密なグラフ
        const int n = TEST_SCALE == 1 ? 100 : 1000, m = TEST_SCALE == 1 ? 2000 : 200000;
        std::vector<Ed> E;
        for (int k = 0; k < m; ++k) E.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, 1, 1000)});
        run_case("密なグラフ N = " + std::to_string(n) + ", M = " + std::to_string(m) + "（容量 1〜1000）", n, E, 0, n - 1);
    }
    {  // 格子（画像の領域分割: 全頂点が s, t に細い辺でつながり、隣どうしは太い辺）
        const int W = TEST_SCALE == 1 ? 20 : 300;
        const int n = W * W + 2, s = W * W, t = W * W + 1;
        std::vector<Ed> E;
        for (int i = 0; i < W; ++i)
            for (int j = 0; j < W; ++j) {
                const int v = i * W + j;
                E.push_back({s, v, rnd(rng, 0, 100)}), E.push_back({v, t, rnd(rng, 0, 100)});
                if (j + 1 < W) E.push_back({v, v + 1, rnd(rng, 0, 50)}), E.push_back({v + 1, v, rnd(rng, 0, 50)});
                if (i + 1 < W) E.push_back({v, v + W, rnd(rng, 0, 50)}), E.push_back({v + W, v, rnd(rng, 0, 50)});
            }
        run_case("格子 " + std::to_string(W) + " × " + std::to_string(W) + "（s, t に全頂点がつながる）", n, E, s, t);
    }
    {  // 二部マッチング
        const int K = TEST_SCALE == 1 ? 150 : 50000, d = 5;
        const int n = 2 * K + 2, s = 2 * K, t = 2 * K + 1;
        std::vector<Ed> E;
        for (int i = 0; i < K; ++i) {
            E.push_back({s, i, 1}), E.push_back({K + i, t, 1});
            for (int j = 0; j < d; ++j) E.push_back({i, K + (int)rnd(rng, 0, K - 1), 1});
        }
        run_case("二部マッチング 左右 " + std::to_string(K) + " 頂点・辺 " + std::to_string(K * d), n, E, s, t);
    }
}

}  // namespace hl_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace hl_demo {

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
#define SHOW(expr, comment) hl_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    hl_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("Highest-Label Push-Relabel の最大流（flow_hlpp） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  HLPP g(n): add_vertex / add_edge(u, v, cap) / flow(s, t) / min_cut(s) / cut_edges(s)\n"
              << "             get_edge(id) / edges() / flow_of(id) / reset_flow() / size() / edge_count()\n";

    api("【1】 add_edge(u, v, cap) / flow(s, t)", "int / long long", "辺を足す（辺番号を返す）/ s から t への最大流を流して、今回増えた量を返す", "O(N^2 √M)");
    RUN(HLPP g(4));
    RUN(int e0 = g.add_edge(0, 1, 3); int e1 = g.add_edge(0, 2, 2); int e2 = g.add_edge(1, 2, 1); int e3 = g.add_edge(1, 3, 2); int e4 = g.add_edge(2, 3, 3));
    SHOW(g.flow(0, 3), "最大流");
    SHOW(g.flow_of(e0), "辺 0 → 1 の流量");
    SHOW(std::vector<long long>({g.flow_of(e1), g.flow_of(e2), g.flow_of(e3), g.flow_of(e4)}), "e1, e2, e3, e4 の流量");
    SHOW(g.size(), "頂点数");
    SHOW(g.edge_count(), "辺の数");

    api("【2】 min_cut(s) / cut_edges(s)", "vector<char> / vector<int>", "最大流を流したあと、残余グラフで s から行ける頂点（最小カットの s 側）/ カットをまたぐ辺の番号", "O(N + M)");
    SHOW(g.min_cut(0), "頂点ごとの s 側（1）か反対側（0）か");
    SHOW(g.cut_edges(0), "カットをまたぐ辺（容量の合計 = 最大流）");

    api("【3】 get_edge(id) / edges() / flow_of(id)", "Edge / vector<Edge> / long long", "{from, to, cap, flow}。辺ごとの容量と流量", "O(1) / O(M) / O(1)");
    {
        const auto e = g.get_edge(e3);
        note("g.get_edge(e3) -> from = " + to_s(e.from) + ", to = " + to_s(e.to) + ", cap = " + to_s(e.cap) + ", flow = " + to_s(e.flow));
        long long sum = 0;
        for (const auto& x : g.edges()) sum += x.flow;
        note("g.edges() の流量の合計 = " + to_s(sum));
    }

    api("【4】 辺を足したあとにもう一度 flow：続きを流す", "long long", "前の流れを残したまま続きを流す。返り値は「今回増えた量」", "O(N^2 √M)");
    RUN(HLPP inc(4));
    RUN(inc.add_edge(0, 1, 1); inc.add_edge(1, 3, 1));
    SHOW(inc.flow(0, 3), "最初の最大流");
    RUN(inc.add_edge(0, 2, 5); inc.add_edge(2, 3, 2));
    SHOW(inc.flow(0, 3), "辺を足したあとに増えた量");
    SHOW(inc.flow(0, 3), "これ以上は増えない");

    api("【5】 add_vertex() / reset_flow()", "int / void", "頂点を足す（番号を返す）/ 流量を全部 0 に戻して流し直せるようにする", "O(1) / O(M)");
    RUN(int nv = inc.add_vertex());
    RUN(inc.add_edge(3, nv, 10));
    SHOW(inc.flow(0, nv), "新しい頂点まで流す。すでに頂点 3 まで流れているので続きの分");
    RUN(inc.reset_flow());
    SHOW(inc.flow(0, nv), "リセットしたので、最初から流して合計");

    api("【6】 s に戻る流れ・行き止まり", "—", "t に行けない枝に流れ込んだ余りは、第 2 段階で s に戻される（各辺の流量は保存則を満たす）", "—");
    RUN(HLPP dead(4));
    RUN(int a0 = dead.add_edge(0, 1, 10); int a1 = dead.add_edge(1, 2, 3); int a2 = dead.add_edge(1, 3, 10));
    SHOW(dead.flow(0, 2), "t = 2 には 3 までしか届かない");
    SHOW(std::vector<long long>({dead.flow_of(a0), dead.flow_of(a1), dead.flow_of(a2)}), "行き止まりの頂点 3 には流れない（0 → 1 は 3）");
}

}  // namespace hl_demo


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
    hl_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    hl_test::benchmark();    // 速度計測
    hl_demo::demo();         // 使い方デモ
    return 0;
}
