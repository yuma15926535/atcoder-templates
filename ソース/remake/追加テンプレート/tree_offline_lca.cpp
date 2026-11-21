// =============================================================================
//  オフライン LCA（Tarjan 法・非再帰。2 点間の距離（辺の本数・重み付き）も同じ枠で）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  木（頂点 0..N−1、根 r）と、先に全部の質問 (u, v) がわかっているとき、LCA を全質問まとめて求める。
//  DFS の帰りがけに Union-Find で部分木を親の集合へ併合し、もう一方の端が終わっていれば
//  その集合の代表（DFS の途中の祖先）が LCA になる。
//    例: 「木上の 2 点間の距離をまとめて求める」「頂点の組の最近共通祖先の配列」
//
//  機能一覧（頂点は 0 始まり。辺 (u, v, w) は無向・w は重み。重みなしは w = 1）                       計算量
//    struct LcaTreeEdge { int u, v; long long w; }        辺
//    struct LcaOfflineResult { lca, dist, hops; }         各質問の LCA（届かなければ −1）・重み付き距離・辺の本数
//    lca_offline(N, edges, root, queries)                 全質問の LCA と距離。queries は (u, v) の列    O((N + Q) α(N))
//    lca_offline_unweighted(N, edges, root, queries)      重みなし木の LCA だけを vector<int> で返す        O((N + Q) α(N))
//
//  注意: 木は連結で、辺は N−1 本（閉路なし）であること。頂点 u または v が範囲外、または根から届かない質問の答えは −1。
//        距離は dist = depth(u) + depth(v) − 2·depth(lca)（depth は根からの重み和）。hops は同じ式の辺の本数。
//        非再帰の DFS なので、深さが 2×10^5 の一直線の木でも落ちない。
//  速さの目安: N = Q = 2×10^5 の深い木で 約 160 ms（benchmark で実測・Release）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    lca_test::random_test()  … ランダムな木・質問で、親をたどる愚直な LCA・距離と比べる（森の場合の −1 も確認）
//    lca_test::benchmark()    … 速度計測
//    lca_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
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
struct LcaTreeEdge {
    int u, v;
    long long w;  // 重み（重みなしは 1）
};
struct LcaOfflineResult {
    std::vector<int> lca;        // 各質問の最近共通祖先（届かなければ −1）
    std::vector<long long> dist;  // 重み付き距離（届かなければ −1）
    std::vector<int> hops;       // 辺の本数（届かなければ −1）
};

// 全質問の LCA と距離を Tarjan のオフライン法で求める（非再帰）
inline LcaOfflineResult lca_offline(int n, const std::vector<LcaTreeEdge>& edges, int root,
                                    const std::vector<std::pair<int, int>>& queries) {
    const int Q = (int)queries.size();
    LcaOfflineResult res;
    res.lca.assign(Q, -1);
    res.dist.assign(Q, -1);
    res.hops.assign(Q, -1);
    if (n <= 0 || root < 0 || root >= n) return res;

    std::vector<std::vector<std::pair<int, long long>>> adj(n);
    for (const auto& e : edges) {
        adj[e.u].push_back({e.v, e.w});
        adj[e.v].push_back({e.u, e.w});
    }
    // 質問を両端に付ける（u == v は 1 回だけ付ける）
    std::vector<int> qu(Q, -1), qv(Q, -1);
    std::vector<std::vector<int>> qat(n);
    for (int q = 0; q < Q; ++q) {
        const int u = queries[q].first, v = queries[q].second;
        if (u < 0 || u >= n || v < 0 || v >= n) continue;
        qu[q] = u;
        qv[q] = v;
        qat[u].push_back(q);
        if (v != u) qat[v].push_back(q);
    }

    // Union-Find: 各集合の代表の anc が、その集合の「まだ終わっていない最上の祖先」
    std::vector<int> up(n), sz(n, 1), anc(n, -1);
    for (int i = 0; i < n; ++i) up[i] = i;
    auto dsu_find = [&](int x) {
        while (up[x] != x) {
            up[x] = up[up[x]];
            x = up[x];
        }
        return x;
    };
    // 終わった子 c の集合を、親 p の集合へ併合する（代表の anc は p）
    auto unite_into_parent = [&](int c, int p) {
        int a = dsu_find(c), b = dsu_find(p);
        if (a == b) return;
        if (sz[a] > sz[b]) std::swap(a, b);
        up[a] = b;
        sz[b] += sz[a];
        anc[b] = p;
    };

    std::vector<int> par(n, -1), hop(n, 0), it(n, 0);
    std::vector<long long> wd(n, 0);
    std::vector<char> seen(n, 0), done(n, 0);
    std::vector<int> stk;
    stk.reserve(n);
    seen[root] = 1;
    anc[root] = root;
    stk.push_back(root);
    while (!stk.empty()) {
        const int u = stk.back();
        if (it[u] < (int)adj[u].size()) {
            const auto [v, w] = adj[u][it[u]++];
            if (v == par[u] || seen[v]) continue;  // 木なので親以外には既に来ない（念のため）
            seen[v] = 1;
            par[v] = u;
            wd[v] = wd[u] + w;
            hop[v] = hop[u] + 1;
            up[v] = v;
            sz[v] = 1;
            anc[v] = v;
            stk.push_back(v);
        } else {
            // u の部分木が全部終わった: u を終わりにしてから、u に付いた質問を答える
            done[u] = 1;
            for (int q : qat[u]) {
                const int other = (qu[q] == u) ? qv[q] : qu[q];
                if (!done[other]) continue;  // 後で終わる方の端で答える
                const int a = anc[dsu_find(other)];
                res.lca[q] = a;
                res.dist[q] = wd[u] + wd[other] - 2 * wd[a];
                res.hops[q] = hop[u] + hop[other] - 2 * hop[a];
            }
            stk.pop_back();
            if (!stk.empty()) unite_into_parent(u, stk.back());
        }
    }
    return res;
}

// 重みなし木の LCA だけを返す
inline std::vector<int> lca_offline_unweighted(int n, const std::vector<std::pair<int, int>>& edges, int root,
                                               const std::vector<std::pair<int, int>>& queries) {
    std::vector<LcaTreeEdge> we;
    we.reserve(edges.size());
    for (const auto& [u, v] : edges) we.push_back({u, v, 1});
    return lca_offline(n, we, root, queries).lca;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace lca_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define LCA_CHECK(...)                                                                               \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[tree_offline_lca] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
    } while (0)

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 愚直: 根から DFS（再帰でなく BFS）して親・深さ（辺数・重み和）を作り、深さをそろえて親をたどる
struct NaiveTree {
    std::vector<int> par, hop, reached;
    std::vector<long long> wd;
    NaiveTree(int n, const std::vector<LcaTreeEdge>& edges, int root) : par(n, -1), hop(n, 0), reached(n, 0), wd(n, 0) {
        std::vector<std::vector<std::pair<int, long long>>> adj(n);
        for (const auto& e : edges) {
            adj[e.u].push_back({e.v, e.w});
            adj[e.v].push_back({e.u, e.w});
        }
        std::vector<int> q{root};
        reached[root] = 1;
        for (std::size_t h = 0; h < q.size(); ++h) {
            const int u = q[h];
            for (const auto& [v, w] : adj[u]) {
                if (reached[v]) continue;
                reached[v] = 1;
                par[v] = u;
                hop[v] = hop[u] + 1;
                wd[v] = wd[u] + w;
                q.push_back(v);
            }
        }
    }
    // 愚直な LCA（届かなければ −1）
    int lca(int u, int v) const {
        if (!reached[u] || !reached[v]) return -1;
        while (hop[u] > hop[v]) u = par[u];
        while (hop[v] > hop[u]) v = par[v];
        while (u != v) {
            u = par[u];
            v = par[v];
        }
        return u;
    }
};

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // [1] ランダムな木（親の番号を乱数で選び、頂点番号を混ぜる）・重みあり/なし・ランダムな根
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 60);
        std::vector<int> perm(n);
        for (int i = 0; i < n; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<LcaTreeEdge> edges;
        for (int i = 1; i < n; ++i) {
            const int p = (int)rnd(rng, 0, i - 1);
            const long long w = (it % 2 == 0) ? 1 : rnd(rng, 1, 10);
            edges.push_back({perm[i], perm[p], w});
        }
        const int root = (int)rnd(rng, 0, n - 1);
        std::vector<std::pair<int, int>> queries;
        const int Q = (int)rnd(rng, 0, 40);
        for (int q = 0; q < Q; ++q) queries.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1)});
        queries.push_back({root, root});  // 同じ頂点の組

        const auto res = lca_offline(n, edges, root, queries);
        const NaiveTree nt(n, edges, root);
        for (std::size_t q = 0; q < queries.size(); ++q) {
            const int u = queries[q].first, v = queries[q].second;
            const int e_lca = nt.lca(u, v);
            LCA_CHECK(res.lca[q] == e_lca);
            if (e_lca >= 0) {
                LCA_CHECK(res.dist[q] == nt.wd[u] + nt.wd[v] - 2 * nt.wd[e_lca]);
                LCA_CHECK(res.hops[q] == nt.hop[u] + nt.hop[v] - 2 * nt.hop[e_lca]);
            }
            ++cases;
        }
        // unweighted 版の LCA も同じ
        std::vector<std::pair<int, int>> pe;
        for (const auto& e : edges) pe.push_back({e.u, e.v});
        const auto lu = lca_offline_unweighted(n, pe, root, queries);
        for (std::size_t q = 0; q < queries.size(); ++q) LCA_CHECK(lu[q] == res.lca[q]);  // LCA は重みに依らない
        ++cases;
    }

    // [2] 一直線の木（深い木）と星の木
    for (int it = 0; it < 30 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 2, 300);
        std::vector<LcaTreeEdge> edges;
        const bool star = (it % 2 == 1);
        for (int i = 1; i < n; ++i) edges.push_back({star ? 0 : i - 1, i, rnd(rng, 1, 5)});
        const int root = star ? 0 : (int)rnd(rng, 0, n - 1);
        std::vector<std::pair<int, int>> queries;
        for (int q = 0; q < 60; ++q) queries.push_back({(int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1)});
        const auto res = lca_offline(n, edges, root, queries);
        const NaiveTree nt(n, edges, root);
        for (std::size_t q = 0; q < queries.size(); ++q) {
            const int u = queries[q].first, v = queries[q].second;
            const int e_lca = nt.lca(u, v);
            LCA_CHECK(res.lca[q] == e_lca);
            if (e_lca >= 0) LCA_CHECK(res.dist[q] == nt.wd[u] + nt.wd[v] - 2 * nt.wd[e_lca]);
            ++cases;
        }
    }

    // [3] 森（根から届かない頂点）: 届かない質問は −1、届く質問は正しい
    {
        const std::vector<LcaTreeEdge> edges = {{0, 1, 1}, {1, 2, 1}, {3, 4, 1}, {4, 5, 1}};
        const auto res = lca_offline(6, edges, 0, {{0, 2}, {2, 0}, {1, 1}, {0, 5}, {3, 4}, {3, 3}});
        LCA_CHECK(res.lca[0] == 0 && res.dist[0] == 2 && res.hops[0] == 2);
        LCA_CHECK(res.lca[1] == 0 && res.dist[1] == 2);
        LCA_CHECK(res.lca[2] == 1 && res.dist[2] == 0 && res.hops[2] == 0);
        LCA_CHECK(res.lca[3] == -1 && res.dist[3] == -1);
        LCA_CHECK(res.lca[4] == -1 && res.dist[4] == -1);
        LCA_CHECK(res.lca[5] == -1 && res.hops[5] == -1);
        cases += 6;
    }

    std::cout << "[tree_offline_lca] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[tree_offline_lca] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    const int Q = N;
    // 深い木: 親は直前の頂点（一直線）か、ランダムに少し前の頂点。根は 0
    std::vector<int> parent(N, -1);
    std::vector<LcaTreeEdge> edges;
    edges.reserve(N);
    for (int i = 1; i < N; ++i) {
        parent[i] = (rng() % 2 == 0) ? i - 1 : (int)(rng() % i);
        edges.push_back({parent[i], i, 1});
    }
    std::vector<std::pair<int, int>> queries(Q);
    for (auto& [u, v] : queries) {
        u = (int)(rng() % N);
        v = (int)(rng() % N);
    }
    const auto t0 = std::chrono::steady_clock::now();
    const auto res = lca_offline(N, edges, 0, queries);
    const long long ms = elapsed_ms(t0);
    // 確認: 乱数で 300 件だけ、親をたどる愚直な LCA と比べる（親の番号は子より小さいので深さは順に決まる）
    std::vector<int> hop(N, 0);
    for (int i = 1; i < N; ++i) hop[i] = hop[parent[i]] + 1;
    for (int s = 0; s < 300; ++s) {
        const int q = (int)(rng() % Q);
        int a = queries[q].first, b = queries[q].second;
        while (hop[a] > hop[b]) a = parent[a];
        while (hop[b] > hop[a]) b = parent[b];
        while (a != b) {
            a = parent[a];
            b = parent[b];
        }
        LCA_CHECK(res.lca[q] == a);
    }
    std::cout << "[tree_offline_lca] benchmark: N = " << N << ", Q = " << Q << " の質問を処理 " << ms << " ms（300 件を確認済み）\n";
}

}  // namespace lca_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace lca_demo {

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
#define SHOW(expr, comment) lca_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    lca_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("オフライン LCA（tree_offline_lca） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  lca_offline(N, edges, root, queries) -> LcaOfflineResult { lca, dist, hops }\n"
              << "  lca_offline_unweighted(N, edges, root, queries) -> vector<int>\n";

    api("【1】 辺と根と質問の準備（頂点 0..5、根 0）", "—", "辺 (u, v, 重み): 0-1:2, 0-2:3, 1-3:1, 1-4:4, 2-5:2", "—");
    RUN(std::vector<LcaTreeEdge> edges = {{0, 1, 2}, {0, 2, 3}, {1, 3, 1}, {1, 4, 4}, {2, 5, 2}});
    RUN(std::vector<std::pair<int, int>> qs = {{3, 4}, {3, 5}, {4, 2}, {3, 3}});
    note("質問は (3,4) (3,5) (4,2) (3,3)");

    api("【2】 lca_offline(N, edges, root, queries)", "LcaOfflineResult", "全質問の LCA・重み付き距離・辺の本数。届かなければ −1", "O((N + Q) α(N))");
    RUN(auto res = lca_offline(6, edges, 0, qs));
    SHOW(res.lca, "3 と 4 の共通祖先は 1、3 と 5 は 0、4 と 2 は 0、3 と 3 は 3 自身");
    SHOW(res.dist, "(3,4): 1+4 = 5、(3,5): 1+2+3+2 = 8、(4,2): 4+2+3 = 9、(3,3): 0");
    SHOW(res.hops, "辺の本数（重みを無視）");

    api("【3】 lca_offline_unweighted(N, edges, root, queries)", "vector<int>", "重みなし木の LCA だけを返す（辺は pair で渡す）", "O((N + Q) α(N))");
    RUN(std::vector<std::pair<int, int>> pe = {{0, 1}, {0, 2}, {1, 3}, {1, 4}, {2, 5}});
    SHOW(lca_offline_unweighted(6, pe, 0, qs), "重みを使わないので LCA は (2) と同じ");
}

}  // namespace lca_demo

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
    lca_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    lca_test::benchmark();    // 速度計測
    lca_demo::demo();         // 使い方デモ
    return 0;
}
