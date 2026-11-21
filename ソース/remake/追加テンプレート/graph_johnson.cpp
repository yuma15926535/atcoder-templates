// =============================================================================
//  Johnson 法（負の辺がある有向グラフの全点対最短路・負閉路の検出）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  負の辺があっても、全部の頂点から距離 0 で始めるベルマンフォードでポテンシャル h を求め、辺の重みを
//  w' = w + h[u] − h[v]（0 以上になる）に直せば、各始点からダイクストラで最短路が求まる。負閉路があると h は定まらない
//    例: 「負の辺を含む有向グラフの全点対の最短距離」（N ≤ 1000 程度。N ≤ 400 ならワーシャルフロイドでよい）、
//        「負閉路があるか（どこからでも）」
//  頂点は 0 始まり。多重辺・自己ループ可（重み 0 以上の自己ループは無視されるだけ。負の自己ループは負閉路）
//
//  機能一覧（重み・距離は long long。届かない距離は Johnson::INF = 4×10^18）                       計算量
//    Johnson jn(n)                           n 頂点・辺なし
//    jn.add_edge(u, v, w)                    有向辺 u → v（重み w は負でもよい）                     O(1)
//    jn.build()                              ポテンシャルを求める。負閉路があれば false を返す        O(NM)（実際は早く終わる）
//    jn.has_negative_cycle()                 グラフのどこかに負閉路があるか（build() を呼ばなくてもよい）
//    jn.potential()                          ポテンシャル h（build() が true のとき。h[v] ≤ 0）
//    jn.dist_from(s)                         s からの最短距離の vector（届かないところは INF）        O(M log N)
//    jn.dist_from_many(sources)              各始点からの距離の行列（行 i が sources[i] から）         O(|S| M log N)
//    jn.all_pairs()                          全点対の最短距離の行列 d[s][t]                          O(N M log N)
//      ※ 負閉路があるときの dist_from / dist_from_many / all_pairs は空の vector を返す
//    johnson_all_pairs(n, edges)             edges は vector<tuple<int, int, long long>>（u, v, w）。   O(N M log N)
//                                            負閉路があれば std::nullopt、なければ全点対の行列
//    johnson_from(n, edges, sources)         必要な始点だけ。負閉路があれば std::nullopt              O(NM + |S| M log N)
//
//  注意: 負閉路は「グラフのどこにあっても」検出する（始点から行けるものだけではない）。始点から行ける負閉路だけを
//        見たいときは別途ベルマンフォードを使う。|重み| × N が 4×10^18 を超えないこと（あふれ注意）
//  速さの目安: all_pairs（N = 1000、M = 5000）約 0.3 秒、build + dist_from（N = 2×10^5、M = 4×10^5）約 0.05 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    johnson_test::random_test()  … ワーシャルフロイドとの突き合わせ（負閉路の有無・距離）
//    johnson_test::benchmark()    … 速度計測
//    johnson_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
#include <tuple>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct Johnson {
    static constexpr long long INF = 4000000000000000000LL;  // 届かない
    explicit Johnson(int n = 0) : n_(n) {}
    int size() const { return n_; }
    void add_edge(int u, int v, long long w) {
        eu_.push_back(u), ev_.push_back(v), ew_.push_back(w);
        state_ = 0;
    }
    // ポテンシャルを求める。負閉路があれば false
    bool build() {
        if (state_) return state_ == 1;
        const int m = (int)eu_.size();
        st_.assign(n_ + 1, 0);
        for (int i = 0; i < m; ++i) ++st_[eu_[i] + 1];
        for (int i = 0; i < n_; ++i) st_[i + 1] += st_[i];
        to_.assign(m, 0), rw_.assign(m, 0);
        std::vector<int> pos(st_.begin(), st_.end() - 1);
        for (int i = 0; i < m; ++i) {
            const int p = pos[eu_[i]]++;
            to_[p] = ev_[i], rw_[p] = ew_[i];
        }
        h_.assign(n_, 0);  // 仮想の始点から全頂点へ重み 0 の辺があるとみなす
        bool changed = false;
        for (int round = 0; round < n_; ++round) {
            changed = false;
            for (int u = 0; u < n_; ++u) {
                const long long hu = h_[u];
                for (int e = st_[u]; e < st_[u + 1]; ++e) {
                    if (hu + rw_[e] < h_[to_[e]]) h_[to_[e]] = hu + rw_[e], changed = true;
                }
            }
            if (!changed) break;
        }
        if (changed) {  // n 周しても更新される → 負閉路
            state_ = 2;
            return false;
        }
        for (int u = 0; u < n_; ++u)
            for (int e = st_[u]; e < st_[u + 1]; ++e) rw_[e] += h_[u] - h_[to_[e]];  // 0 以上になる
        state_ = 1;
        return true;
    }
    bool has_negative_cycle() { return !build(); }
    const std::vector<long long>& potential() {
        build();
        return h_;
    }
    std::vector<long long> dist_from(int s) {
        if (!build()) return {};
        std::vector<long long> d;
        dijkstra(s, d);
        return d;
    }
    std::vector<std::vector<long long>> dist_from_many(const std::vector<int>& sources) {
        std::vector<std::vector<long long>> res;
        if (!build()) return res;
        res.resize(sources.size());
        for (size_t i = 0; i < sources.size(); ++i) dijkstra(sources[i], res[i]);
        return res;
    }
    std::vector<std::vector<long long>> all_pairs() {
        std::vector<int> all(n_);
        for (int i = 0; i < n_; ++i) all[i] = i;
        return dist_from_many(all);
    }

   private:
    int n_;
    int state_ = 0;  // 0: 未計算、1: 負閉路なし、2: 負閉路あり
    std::vector<int> eu_, ev_;
    std::vector<long long> ew_;
    std::vector<int> st_, to_;
    std::vector<long long> rw_, h_;  // rw_: 変形後の重み（0 以上）
    void dijkstra(int s, std::vector<long long>& d) const {
        d.assign(n_, INF);
        using P = std::pair<long long, int>;
        std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
        d[s] = 0;
        pq.push({0, s});
        while (!pq.empty()) {
            const auto [du, u] = pq.top();
            pq.pop();
            if (du > d[u]) continue;
            for (int e = st_[u]; e < st_[u + 1]; ++e) {
                const long long nd = du + rw_[e];
                if (nd < d[to_[e]]) d[to_[e]] = nd, pq.push({nd, to_[e]});
            }
        }
        for (int v = 0; v < n_; ++v)
            if (d[v] < INF) d[v] += h_[v] - h_[s];  // 元の重みでの距離に戻す
    }
};
// edges: (u, v, w) の vector。負閉路があれば nullopt
inline std::optional<std::vector<std::vector<long long>>> johnson_from(int n, const std::vector<std::tuple<int, int, long long>>& edges,
                                                                       const std::vector<int>& sources) {
    Johnson jn(n);
    for (const auto& [u, v, w] : edges) jn.add_edge(u, v, w);
    if (!jn.build()) return std::nullopt;
    return jn.dist_from_many(sources);
}
inline std::optional<std::vector<std::vector<long long>>> johnson_all_pairs(int n, const std::vector<std::tuple<int, int, long long>>& edges) {
    std::vector<int> all(n);
    for (int i = 0; i < n; ++i) all[i] = i;
    return johnson_from(n, edges, all);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace johnson_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define JN_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[graph_johnson] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
using Edges = std::vector<std::tuple<int, int, ll>>;

// ワーシャルフロイド。負閉路があれば false
static bool floyd(int n, const Edges& es, std::vector<std::vector<ll>>& d) {
    const ll INF = Johnson::INF;
    d.assign(n, std::vector<ll>(n, INF));
    for (int i = 0; i < n; ++i) d[i][i] = 0;
    for (const auto& [u, v, w] : es) d[u][v] = std::min(d[u][v], w);
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i) {
            if (d[i][k] >= INF) continue;
            for (int j = 0; j < n; ++j) {
                if (d[k][j] >= INF) continue;
                d[i][j] = std::min(d[i][j], d[i][k] + d[k][j]);
            }
        }
    for (int i = 0; i < n; ++i)
        if (d[i][i] < 0) return false;
    return true;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    long long neg_cyc = 0, ok_neg_edge = 0;
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 9);
        const int m = n == 0 ? 0 : (int)rnd(rng, 0, 20);
        const int mode = (int)rnd(rng, 0, 3);  // 0: 一様ランダム（負閉路あり得る）、1: 負閉路なしの保証（ポテンシャル付き）、2: 大きい値、3: 全部同じ重み
        std::vector<ll> p(n);
        for (auto& x : p) x = rnd(rng, 0, 15);
        Edges es;
        for (int i = 0; i < m; ++i) {
            const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
            ll w;
            if (mode == 0) w = rnd(rng, -4, 12);
            else if (mode == 1) w = rnd(rng, 0, 8) + p[u] - p[v];
            else if (mode == 2) w = rnd(rng, -1000000000, 1000000000);
            else w = 3;
            es.emplace_back(u, v, w);
        }
        std::vector<std::vector<ll>> fw;
        const bool no_cyc = floyd(n, es, fw);
        // 本体
        Johnson jn(n);
        for (const auto& [u, v, w] : es) jn.add_edge(u, v, w);
        JN_CHECK(jn.has_negative_cycle() == !no_cyc);
        JN_CHECK(jn.build() == no_cyc);
        auto ap = johnson_all_pairs(n, es);
        JN_CHECK(ap.has_value() == no_cyc);
        cases += 3;
        if (!no_cyc) {
            ++neg_cyc;
            JN_CHECK(jn.all_pairs().empty() && jn.dist_from(0).empty());
            ++cases;
            continue;
        }
        bool has_neg = false;
        for (const auto& e : es) has_neg |= std::get<2>(e) < 0;
        ok_neg_edge += has_neg;
        JN_CHECK(*ap == fw);
        JN_CHECK(jn.all_pairs() == fw);
        // 一部の始点だけ・順序と重複あり
        std::vector<int> src;
        const int sc = n == 0 ? 0 : (int)rnd(rng, 0, 4);
        for (int i = 0; i < sc; ++i) src.push_back((int)rnd(rng, 0, n - 1));
        auto part = johnson_from(n, es, src);
        JN_CHECK(part.has_value() && part->size() == src.size());
        for (size_t i = 0; i < src.size(); ++i) {
            JN_CHECK((*part)[i] == fw[src[i]]);
            JN_CHECK(jn.dist_from(src[i]) == fw[src[i]]);
        }
        // ポテンシャルで変形した重みが 0 以上
        const auto& h = jn.potential();
        for (const auto& [u, v, w] : es) JN_CHECK(w + h[u] - h[v] >= 0);
        // 辺を足した後でも再計算される
        if (n > 0) {
            const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
            const ll w = rnd(rng, -4, 12);
            es.emplace_back(u, v, w);
            jn.add_edge(u, v, w);
            const bool ok2 = floyd(n, es, fw);
            JN_CHECK(jn.build() == ok2);
            if (ok2) JN_CHECK(jn.all_pairs() == fw);
            cases += 2;
        }
        cases += 3 + (long long)src.size() * 2 + (long long)es.size();
    }
    JN_CHECK(neg_cyc > 50 && ok_neg_edge > 200);  // 両方の場合が十分に出ている
    std::cout << "[graph_johnson] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_johnson] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {  // 全点対
        const int N = TEST_SCALE == 1 ? 100 : 1000, M = 5 * N;
        std::vector<ll> p(N);
        for (auto& x : p) x = rnd(rng, 0, 1000);
        Johnson jn(N);
        for (int i = 0; i < M; ++i) {
            const int u = (int)rnd(rng, 0, N - 1), v = (int)rnd(rng, 0, N - 1);
            jn.add_edge(u, v, rnd(rng, 0, 1000) + p[u] - p[v]);
        }
        const auto t0 = std::chrono::steady_clock::now();
        const auto d = jn.all_pairs();
        ll chk = 0;
        for (const auto& r : d)
            for (ll x : r) chk += x < Johnson::INF ? x % 1000 : 0;
        std::cout << "[graph_johnson] benchmark: all_pairs N = " << N << ", M = " << M << "  " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
    {  // 1 始点・大きいグラフ
        const int N = TEST_SCALE == 1 ? 5000 : 200000, M = 2 * N;
        std::vector<ll> p(N);
        for (auto& x : p) x = rnd(rng, 0, 1000);
        const auto t0 = std::chrono::steady_clock::now();
        Johnson jn(N);
        for (int i = 0; i < M; ++i) {
            const int u = (int)rnd(rng, 0, N - 1), v = (int)rnd(rng, 0, N - 1);
            jn.add_edge(u, v, rnd(rng, 0, 1000) + p[u] - p[v]);
        }
        const bool ok = jn.build();
        const auto d = jn.dist_from(0);
        std::cout << "[graph_johnson] benchmark: build + dist_from N = " << N << ", M = " << M << "  " << elapsed_ms(t0) << " ms  (ok " << ok << ", check "
                  << (d.empty() ? 0 : d[N - 1] % 1000) << ")\n";
    }
}

}  // namespace johnson_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace johnson_demo {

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
#define SHOW(expr, comment) johnson_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    johnson_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Johnson 法（graph_johnson） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  Johnson jn(n): add_edge / build / has_negative_cycle / potential / dist_from / dist_from_many / all_pairs / size\n"
              << "  johnson_all_pairs(n, edges) / johnson_from(n, edges, sources)\n";

    api("【1】 add_edge(u, v, w) / dist_from(s) / all_pairs()", "void / vector<long long> / vector<vector<long long>>",
        "有向辺（負でもよい）を足す / s からの最短距離（届かないと INF）/ 全点対の距離", "O(1) / O(M log N) / O(N M log N)");
    RUN(Johnson jn(4));
    RUN(jn.add_edge(0, 1, 4); jn.add_edge(0, 2, 2); jn.add_edge(2, 1, -3); jn.add_edge(1, 3, 2));
    SHOW(jn.dist_from(0), "0 → 2 → 1 は 2 + (−3) = −1。3 までは 1");
    SHOW(jn.dist_from(3), "3 からはどこへも行けない（INF = 4×10^18）");
    SHOW(jn.all_pairs()[2], "2 からの距離");
    SHOW(jn.dist_from_many({1, 0}), "必要な始点だけ（行は sources の順）");

    api("【2】 build() / has_negative_cycle() / potential()", "bool / bool / vector<long long>",
        "ポテンシャルを求める（負閉路があれば false）/ 負閉路があるか / ポテンシャル", "O(NM)");
    SHOW(jn.build(), "負閉路なし → true");
    SHOW(jn.potential(), "全頂点から距離 0 で始めた最短距離（0 以下）");
    RUN(jn.add_edge(3, 0, 1));
    SHOW(jn.has_negative_cycle(), "0→2→1→3→0 は 2−3+2+1 = 2 > 0 なので負閉路ではない");
    RUN(jn.add_edge(1, 2, 0));
    SHOW(jn.has_negative_cycle(), "2→1→2 は −3 + 0 = −3 < 0 → 負閉路");
    SHOW(jn.all_pairs().size(), "負閉路があると空");

    api("【3】 johnson_all_pairs(n, edges) / johnson_from(n, edges, sources)", "optional<vector<vector<long long>>>",
        "辺のリスト (u, v, w) から直接。負閉路があれば nullopt", "O(N M log N)");
    {
        const std::vector<std::tuple<int, int, long long>> es = {{0, 1, 5}, {1, 2, -2}, {2, 0, 1}, {2, 3, 4}};
        const auto ap = johnson_all_pairs(4, es);
        note("johnson_all_pairs(4, es) の 0 行目 -> " + to_s((*ap)[0]) + "    // 0→1→2→3 は 5 − 2 + 4 = 7");
        const auto part = johnson_from(4, es, {2});
        note("johnson_from(4, es, {2}) -> " + to_s(*part));
        const std::vector<std::tuple<int, int, long long>> bad = {{0, 1, 1}, {1, 0, -2}};
        note(std::string("負閉路ありのとき has_value() -> ") + to_s(johnson_all_pairs(2, bad).has_value()));
    }
}

}  // namespace johnson_demo

// =============================================================================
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
    johnson_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    johnson_test::benchmark();    // 速度計測
    johnson_demo::demo();         // 使い方デモ
    return 0;
}
