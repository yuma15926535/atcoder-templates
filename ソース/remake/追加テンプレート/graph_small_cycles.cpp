// =============================================================================
//  三角形・4-サイクルの列挙と個数（無向単純グラフ。各頂点・各辺が含まれる三角形の数）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  頂点を次数の小さい順に並べ、辺を「順位の小さいほう → 大きいほう」に向けると、各頂点から出る辺は高々 √(2M) 本になる。
//  これで三角形を O(M √M) で全部見つけられる。4-サイクルは「順位が最大の頂点 a」を決めて、a の隣の b を通って
//  向かい側の頂点 c への道を数えれば、1 つの 4-サイクルをちょうど 1 回数えられる（O(M √M)）。
//    例: 「三角形の個数」「各頂点が入っている三角形の数」「4 頂点の閉路の個数」
//
//  機能一覧（頂点は 0 〜 n−1。edges は {u, v} の vector。単純グラフ＝自己ループ・多重辺なし）          計算量
//    triangle_count(n, edges)                三角形の個数                                               O(M √M)
//    triangle_enumerate(n, edges, f)         三角形 {a, b, c} ごとに f(a, b, c) を 1 回呼ぶ（順は次数の小さい順で、番号順ではない） O(M √M + 個数)
//    triangle_count_per_vertex(n, edges)     各頂点が入っている三角形の数（vector<long long>）              O(M √M)
//    triangle_count_per_edge(n, edges)       各辺（edges の添字）が入っている三角形の数                     O(M √M)
//    four_cycle_count(n, edges)              長さ 4 の閉路（4 頂点の単純閉路。向き・始点は区別しない）の個数  O(M √M)
//
//  注意: 自己ループ・多重辺があると答えが狂う（呼ぶ前に取り除く）。個数は long long（M = 2×10^5 の完全グラフ近くでも収まる）
//        K_4 は三角形 4 個・4-サイクル 3 個
//  速さの目安: 600 頂点の完全グラフ＋ランダム辺（N = 2×10^5・M = 約 20 万）で 三角形の個数 約 0.16 秒、各頂点＋各辺の三角形数 約 0.9 秒、4-サイクル 約 0.3 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    smc_test::random_test()  … 全探索との突き合わせ
//    smc_test::benchmark()    … 速度計測
//    smc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace smc_internal {
// 次数の小さい順に番号を付け直したグラフ。隣接リストは新しい番号の昇順。up[u] = u より大きい隣の先頭位置
struct Ranked {
    int n;
    std::vector<int> st, to, eid, up, new_id, old_id;
    Ranked(int n_, const std::vector<std::pair<int, int>>& edges) : n(n_), st(n_ + 1, 0), up(n_), new_id(n_), old_id(n_) {
        std::vector<int> deg(n, 0);
        for (const auto& e : edges) ++deg[e.first], ++deg[e.second];
        std::iota(old_id.begin(), old_id.end(), 0);
        std::sort(old_id.begin(), old_id.end(), [&](int a, int b) { return deg[a] != deg[b] ? deg[a] < deg[b] : a < b; });
        for (int i = 0; i < n; ++i) new_id[old_id[i]] = i;
        for (const auto& e : edges) ++st[new_id[e.first] + 1], ++st[new_id[e.second] + 1];
        for (int i = 0; i < n; ++i) st[i + 1] += st[i];
        to.resize(st[n]);
        eid.resize(st[n]);
        std::vector<int> pos(st.begin(), st.end() - 1);
        for (int i = 0; i < (int)edges.size(); ++i) {
            const int a = new_id[edges[i].first], b = new_id[edges[i].second];
            to[pos[a]] = b, eid[pos[a]++] = i;
            to[pos[b]] = a, eid[pos[b]++] = i;
        }
        // 隣接リストを昇順に（番号の小さい頂点から順に入れ直す）
        std::vector<int> to2(to.size()), eid2(to.size());
        std::copy(st.begin(), st.end() - 1, pos.begin());
        for (int u = 0; u < n; ++u)
            for (int k = st[u]; k < st[u + 1]; ++k) {
                const int v = to[k];
                to2[pos[v]] = u, eid2[pos[v]++] = eid[k];
            }
        to.swap(to2);
        eid.swap(eid2);
        for (int u = 0; u < n; ++u) up[u] = (int)(std::upper_bound(to.begin() + st[u], to.begin() + st[u + 1], u) - to.begin());
    }
};

// 三角形ごとに f(a, b, c, e_ab, e_bc, e_ac) を呼ぶ（a, b, c は新しい番号、e_* は辺の番号）
template <class F>
inline void each_triangle(const Ranked& g, F&& f) {
    std::vector<int> mark(g.n, -1);  // mark[w] = u → w の辺の位置
    for (int u = 0; u < g.n; ++u) {
        for (int k = g.up[u]; k < g.st[u + 1]; ++k) mark[g.to[k]] = k;
        for (int k = g.up[u]; k < g.st[u + 1]; ++k) {
            const int v = g.to[k];
            for (int j = g.up[v]; j < g.st[v + 1]; ++j) {
                const int w = g.to[j];
                if (mark[w] >= 0) f(u, v, w, g.eid[k], g.eid[j], g.eid[mark[w]]);
            }
        }
        for (int k = g.up[u]; k < g.st[u + 1]; ++k) mark[g.to[k]] = -1;
    }
}
}  // namespace smc_internal

inline long long triangle_count(int n, const std::vector<std::pair<int, int>>& edges) {
    const smc_internal::Ranked g(n, edges);
    long long cnt = 0;
    smc_internal::each_triangle(g, [&](int, int, int, int, int, int) { ++cnt; });
    return cnt;
}

template <class F>
inline void triangle_enumerate(int n, const std::vector<std::pair<int, int>>& edges, F&& f) {
    const smc_internal::Ranked g(n, edges);
    smc_internal::each_triangle(g, [&](int a, int b, int c, int, int, int) { f(g.old_id[a], g.old_id[b], g.old_id[c]); });
}

inline std::vector<long long> triangle_count_per_vertex(int n, const std::vector<std::pair<int, int>>& edges) {
    const smc_internal::Ranked g(n, edges);
    std::vector<long long> res(n, 0);
    smc_internal::each_triangle(g, [&](int a, int b, int c, int, int, int) { ++res[a], ++res[b], ++res[c]; });
    std::vector<long long> out(n);
    for (int v = 0; v < n; ++v) out[g.old_id[v]] = res[v];
    return out;
}

inline std::vector<long long> triangle_count_per_edge(int n, const std::vector<std::pair<int, int>>& edges) {
    const smc_internal::Ranked g(n, edges);
    std::vector<long long> res(edges.size(), 0);
    smc_internal::each_triangle(g, [&](int, int, int, int e1, int e2, int e3) { ++res[e1], ++res[e2], ++res[e3]; });
    return res;
}

inline long long four_cycle_count(int n, const std::vector<std::pair<int, int>>& edges) {
    const smc_internal::Ranked g(n, edges);
    std::vector<int> cnt(n, 0);
    long long ans = 0;
    for (int a = 0; a < n; ++a) {  // a = 順位が最大の頂点
        for (int k = g.st[a]; k < g.up[a]; ++k) {
            const int b = g.to[k];
            for (int j = g.st[b]; j < g.st[b + 1] && g.to[j] < a; ++j) ans += cnt[g.to[j]]++;
        }
        for (int k = g.st[a]; k < g.up[a]; ++k) {
            const int b = g.to[k];
            for (int j = g.st[b]; j < g.st[b + 1] && g.to[j] < a; ++j) cnt[g.to[j]] = 0;
        }
    }
    return ans;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace smc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define SMC_CHECK(...)                                                                                       \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[graph_small_cycles] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";   \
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

// 単純グラフ（密度 p%）。辺の向きと並びはランダム
static Edges gen(std::mt19937_64& rng, int n, int pct) {
    Edges es;
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b)
            if (rnd(rng, 0, 99) < pct) es.push_back(rnd(rng, 0, 1) ? std::make_pair(a, b) : std::make_pair(b, a));
    std::shuffle(es.begin(), es.end(), rng);
    return es;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 10);
        const int pct = it % 7 == 0 ? 100 : (int)rnd(rng, 0, 100);
        const Edges es = gen(rng, n, pct);
        std::vector<std::vector<char>> A(n, std::vector<char>(n, 0));
        for (const auto& e : es) A[e.first][e.second] = A[e.second][e.first] = 1;
        // 愚直: 3 重ループ / 4 頂点の組ごとに 3 通りの閉路
        long long tri = 0, c4 = 0;
        std::vector<long long> pv(n, 0);
        std::set<std::vector<int>> tris;
        for (int a = 0; a < n; ++a)
            for (int b = a + 1; b < n; ++b)
                for (int c = b + 1; c < n; ++c)
                    if (A[a][b] && A[b][c] && A[a][c]) ++tri, ++pv[a], ++pv[b], ++pv[c], tris.insert({a, b, c});
        for (int a = 0; a < n; ++a)
            for (int b = a + 1; b < n; ++b)
                for (int c = b + 1; c < n; ++c)
                    for (int d = c + 1; d < n; ++d) {
                        c4 += A[a][b] && A[b][c] && A[c][d] && A[d][a];
                        c4 += A[a][b] && A[b][d] && A[d][c] && A[c][a];
                        c4 += A[a][c] && A[c][b] && A[b][d] && A[d][a];
                    }
        std::vector<long long> pe(es.size(), 0);
        for (size_t i = 0; i < es.size(); ++i)
            for (int c = 0; c < n; ++c)
                if (A[es[i].first][c] && A[es[i].second][c]) ++pe[i];
        SMC_CHECK(triangle_count(n, es) == tri);
        SMC_CHECK(triangle_count_per_vertex(n, es) == pv);
        SMC_CHECK(triangle_count_per_edge(n, es) == pe);
        SMC_CHECK(four_cycle_count(n, es) == c4);
        std::set<std::vector<int>> got;
        long long calls = 0;
        triangle_enumerate(n, es, [&](int a, int b, int c) {
            std::vector<int> t = {a, b, c};
            std::sort(t.begin(), t.end());
            got.insert(t);
            ++calls;
        });
        SMC_CHECK(got == tris && calls == tri);
        cases += 6;
    }
    // 大きめ: 完全グラフの公式（三角形 C(n,3)、4-サイクル 3 C(n,4)）と完全二部グラフ（4-サイクル C(a,2) C(b,2)）
    for (int n = 0; n <= 60; n += 3) {
        Edges es;
        for (int a = 0; a < n; ++a)
            for (int b = a + 1; b < n; ++b) es.push_back({a, b});
        const long long N = n;
        SMC_CHECK(triangle_count(n, es) == N * (N - 1) * (N - 2) / 6);
        SMC_CHECK(four_cycle_count(n, es) == 3 * (N * (N - 1) * (N - 2) * (N - 3) / 24));
        Edges bp;
        const int h = n / 2;
        for (int a = 0; a < h; ++a)
            for (int b = h; b < n; ++b) bp.push_back({a, b});
        const long long A = h, B = n - h;
        SMC_CHECK(triangle_count(n, bp) == 0);
        SMC_CHECK(four_cycle_count(n, bp) == A * (A - 1) / 2 * (B * (B - 1) / 2));
        cases += 4;
    }
    std::cout << "[graph_small_cycles] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_small_cycles] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int K = TEST_SCALE == 1 ? 100 : 600, N = TEST_SCALE == 1 ? 5000 : 200000;
    Edges es;
    for (int a = 0; a < K; ++a)
        for (int b = a + 1; b < K; ++b) es.push_back({a, b});
    for (int i = 0; i < N / 10; ++i) {
        const int a = (int)rnd(rng, 0, N - 1), b = (int)rnd(rng, 0, N - 1);
        if (a != b && !(a < K && b < K)) es.push_back({a, b});
    }
    // 多重辺を除く（向きは {小, 大} にそろえる）
    for (auto& e : es)
        if (e.first > e.second) std::swap(e.first, e.second);
    std::sort(es.begin(), es.end());
    es.erase(std::unique(es.begin(), es.end()), es.end());
    auto t0 = std::chrono::steady_clock::now();
    const long long t = triangle_count(N, es);
    std::cout << "[graph_small_cycles] benchmark: triangle_count  N=" << N << " M=" << es.size() << "  " << elapsed_ms(t0) << " ms  (check " << t % 1000 << ")\n";
    t0 = std::chrono::steady_clock::now();
    const auto pv = triangle_count_per_vertex(N, es);
    const auto pe = triangle_count_per_edge(N, es);
    std::cout << "[graph_small_cycles] benchmark: per_vertex + per_edge  " << elapsed_ms(t0) << " ms  (check " << (pv[0] + pe[0]) % 1000 << ")\n";
    t0 = std::chrono::steady_clock::now();
    const long long c = four_cycle_count(N, es);
    std::cout << "[graph_small_cycles] benchmark: four_cycle_count  " << elapsed_ms(t0) << " ms  (check " << c % 1000 << ")\n";
}

}  // namespace smc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace smc_demo {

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
#define SHOW(expr, comment) smc_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    smc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("三角形・4-サイクル（graph_small_cycles） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  triangle_count / triangle_enumerate / triangle_count_per_vertex / triangle_count_per_edge / four_cycle_count\n";

    std::vector<std::pair<int, int>> es = {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 0}, {1, 3}};
    note("es = " + to_s(es) + "   （4 頂点の完全グラフ K4。単純グラフであること）");

    api("【1】 triangle_count(n, edges)", "long long", "三角形（3 頂点が互いにつながっている組）の個数", "O(M √M)");
    SHOW(triangle_count(4, es), "K4 は C(4,3) = 4 個");

    api("【2】 triangle_enumerate(n, edges, f)", "void", "三角形ごとに f(a, b, c) を 1 回呼ぶ（a, b, c の順は次数の小さい順）", "O(M √M + 個数)");
    {
        std::vector<std::vector<int>> found;
        RUN(triangle_enumerate(4, es, [&](int a, int b, int c) { found.push_back({std::min({a, b, c}), a + b + c - std::min({a, b, c}) - std::max({a, b, c}), std::max({a, b, c})}); }));
        std::sort(found.begin(), found.end());
        note("見つかった三角形（小さい順に並べ直したもの） = " + to_s(found));
    }

    api("【3】 triangle_count_per_vertex(n, edges) / triangle_count_per_edge(n, edges)", "vector<long long>",
        "各頂点が入っている三角形の数 / 各辺（edges の添字）が入っている三角形の数", "O(M √M)");
    SHOW(triangle_count_per_vertex(4, es), "どの頂点も 3 個");
    SHOW(triangle_count_per_edge(4, es), "どの辺も 2 個");
    std::vector<std::pair<int, int>> tail = {{0, 1}, {1, 2}, {2, 0}, {2, 3}};
    SHOW(triangle_count_per_vertex(4, tail), "頂点 3 は三角形に入っていない");
    SHOW(triangle_count_per_edge(4, tail), "辺 {2, 3} は 0 個");

    api("【4】 four_cycle_count(n, edges)", "long long", "長さ 4 の閉路（4 頂点の単純閉路。向き・始点は区別しない）の個数", "O(M √M)");
    SHOW(four_cycle_count(4, es), "K4 は 3 個（対角線の選び方）");
    std::vector<std::pair<int, int>> sq = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
    SHOW(four_cycle_count(4, sq), "正方形 1 個");
    std::vector<std::pair<int, int>> k23 = {{0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}};
    SHOW(four_cycle_count(5, k23), "K_{2,3} は C(3,2) = 3 個");
}

}  // namespace smc_demo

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
    smc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    smc_test::benchmark();    // 速度計測
    smc_demo::demo();         // 使い方デモ
    return 0;
}
