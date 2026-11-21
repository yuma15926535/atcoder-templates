// =============================================================================
//  完全永続 Union-Find（どの版からでも unite して新しい版を作れる。過去の版にも same / size を聞ける）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  辺を足していくときの「各時刻の連結状態」を全部残し、後から「版 v のとき a と b はつながっているか」を聞ける。
//  版 v から枝分かれして別々に unite することもできる（unite は元の版を壊さず、新しい版の番号を返す）。
//  親の配列を永続セグ木（path copy）で持ち、union by size・経路圧縮なし（深さ O(log N)）
//    例: 「辺を時刻順に足したとき、クエリの 2 点が初めてつながる時刻」（二分探索や版を使った問題）、
//        「過去の状態に戻って分岐する」「オンラインの永続クエリ」
//
//  機能一覧（版は int の番号。0 が最初の版 = 全頂点が別々）                                       計算量
//    PersistentUnionFindFull uf(n)       頂点 n 個（0 〜 n−1）・版 0 を作る                              O(N)
//    uf.unite(ver, a, b)                 版 ver で a, b を併合した新しい版の番号を返す                   O(log^2 N)
//                                        （すでに同じ成分でも新しい版を 1 つ作る。中身は ver と同じ）
//    uf.find(ver, a)                     版 ver での a の代表（成分の根）                               O(log^2 N)
//    uf.same(ver, a, b)                  版 ver で a, b が同じ成分か                                    O(log^2 N)
//    uf.size(ver, a)                     版 ver での a の成分の頂点数                                   O(log^2 N)
//    uf.count_components(ver)            版 ver の成分数                                               O(1)
//    uf.num_versions() / uf.num_vertices()   これまでに作った版の数（次の版の番号）/ 頂点数            O(1)
//
//  注意: 版の番号は unite のたびに 1 つずつ増える（0, 1, 2, ...）。ver・頂点の範囲チェックはしない（速さ優先）
//        メモリは unite 1 回あたり約 2 log N 個のノード（N = 2×10^5 で 1 回あたり約 300 バイト）
//  速さの目安: N = 2×10^5 で unite を 2×10^5 回（2 割は古い版から分岐）約 0.4 秒、same と size を 2×10^5 回ずつ（版はばらばら）約 0.3 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    puf_test::random_test()  … 版ごとに成分ラベルの配列をコピーして持つ愚直解との突き合わせ
//    puf_test::benchmark()    … 速度計測
//    puf_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
class PersistentUnionFindFull {
   public:
    explicit PersistentUnionFindFull(int n = 0) : n_(n) {
        t_.reserve(2 * (size_t)std::max(n, 1) + 64);
        const int r = n > 0 ? build(0, n) : 0;
        root_.push_back(r);
        comp_.push_back(n);
    }
    // 版 ver で a, b を併合した新しい版の番号を返す
    int unite(int ver, int a, int b) {
        const int nv = (int)root_.size();
        const int rt = root_[ver];
        int ra = find_root(rt, a), rb = find_root(rt, b);
        if (ra == rb) {
            root_.push_back(rt);
            comp_.push_back(comp_[ver]);
            return nv;
        }
        int sa = -get(rt, ra), sb = -get(rt, rb);
        if (sa < sb) std::swap(ra, rb), std::swap(sa, sb);
        const int r1 = set(rt, rb, ra);        // 小さい方の親を大きい方にする
        const int r2 = set(r1, ra, -(sa + sb));  // 大きい方の根にサイズを入れる
        root_.push_back(r2);
        comp_.push_back(comp_[ver] - 1);
        return nv;
    }
    int find(int ver, int a) const { return find_root(root_[ver], a); }
    bool same(int ver, int a, int b) const {
        const int rt = root_[ver];
        return find_root(rt, a) == find_root(rt, b);
    }
    int size(int ver, int a) const {
        const int rt = root_[ver];
        return -get(rt, find_root(rt, a));
    }
    int count_components(int ver) const { return comp_[ver]; }
    int num_versions() const { return (int)root_.size(); }
    int num_vertices() const { return n_; }

   private:
    struct Node {
        int l, r;  // 葉では l に値を入れる（値 < 0: 根で、−値 が成分の大きさ。値 ≥ 0: 親の頂点）
    };
    int n_;
    std::vector<Node> t_;
    std::vector<int> root_, comp_;  // 版ごとの根ノード / 成分数
    int build(int l, int r) {
        const int id = (int)t_.size();
        t_.push_back({-1, -1});
        if (r - l == 1) return id;  // 葉: 値 −1（大きさ 1 の根）
        const int m = (l + r) >> 1;
        const int a = build(l, m);
        const int b = build(m, r);
        t_[id] = {a, b};
        return id;
    }
    int get(int v, int i) const {
        int l = 0, r = n_;
        while (r - l > 1) {
            const int m = (l + r) >> 1;
            if (i < m) v = t_[v].l, r = m;
            else v = t_[v].r, l = m;
        }
        return t_[v].l;
    }
    int set(int v, int i, int x) {  // path copy
        int l = 0, r = n_;
        const int res = (int)t_.size();
        t_.push_back(t_[v]);
        int cur = res;
        while (r - l > 1) {
            const int m = (l + r) >> 1;
            const int c = (int)t_.size();
            if (i < m) {
                t_.push_back(t_[t_[cur].l]);
                t_[cur].l = c;
                r = m;
            } else {
                t_.push_back(t_[t_[cur].r]);
                t_[cur].r = c;
                l = m;
            }
            cur = c;
        }
        t_[cur].l = x;
        return res;
    }
    int find_root(int rt, int a) const {
        for (;;) {
            const int p = get(rt, a);
            if (p < 0) return a;
            a = p;
        }
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace puf_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define PUF_CHECK(...)                                                                                       \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[ds_persistent_union_find_full] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                    \
        }                                                                                                    \
    } while (0)

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // n = 0 は版 0 だけ（頂点が無い）
    {
        PersistentUnionFindFull z(0);
        PUF_CHECK(z.num_versions() == 1 && z.num_vertices() == 0 && z.count_components(0) == 0);
        ++cases;
    }
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, it % 3 == 0 ? 3 : 14);
        PersistentUnionFindFull uf(n);
        std::vector<std::vector<int>> lab(1, std::vector<int>(n));  // 愚直: 版ごとの成分ラベル
        for (int i = 0; i < n; ++i) lab[0][i] = i;
        const int ops = (int)rnd(rng, 1, 30);
        for (int t = 0; t < ops; ++t) {
            const int nvv = (int)lab.size();
            // 新しい版（直前）から続けることが多いが、古い版から分岐もする
            const int ver = rng() % 3 == 0 ? (int)rnd(rng, 0, nvv - 1) : nvv - 1;
            const int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
            std::vector<int> nl = lab[ver];
            const int la = nl[a], lb = nl[b];
            for (int& v : nl)
                if (v == lb) v = la;
            lab.push_back(nl);
            const int nv = uf.unite(ver, a, b);
            PUF_CHECK(nv == nvv);
            PUF_CHECK(uf.num_versions() == nvv + 1);
            ++cases;
        }
        // 全部の版・全部の頂点を愚直と比べる（途中の版が壊れていないことの確認も兼ねる）
        for (int v = 0; v < (int)lab.size(); ++v) {
            const auto& L = lab[v];
            int comps = 0;
            for (int i = 0; i < n; ++i)
                if (std::find(L.begin(), L.end(), L[i]) - L.begin() == i) ++comps;
            PUF_CHECK(uf.count_components(v) == comps);
            for (int i = 0; i < n; ++i) {
                int sz = 0;
                for (int j = 0; j < n; ++j) sz += (L[j] == L[i]);
                PUF_CHECK(uf.size(v, i) == sz);
                const int r = uf.find(v, i);
                PUF_CHECK(L[r] == L[i]);
                PUF_CHECK(uf.find(v, r) == r);
                for (int j = 0; j < n; ++j) {
                    PUF_CHECK(uf.same(v, i, j) == (L[i] == L[j]));
                    PUF_CHECK((uf.find(v, i) == uf.find(v, j)) == (L[i] == L[j]));
                }
            }
            cases += 1 + n;
        }
    }
    std::cout << "[ds_persistent_union_find_full] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_persistent_union_find_full] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    const int Q = N;
    const auto t0 = std::chrono::steady_clock::now();
    PersistentUnionFindFull uf(N);
    int ver = 0;
    for (int i = 0; i < N; ++i) {
        // 8 割は最新の版から、2 割は古い版から分岐
        const int from = rng() % 5 == 0 ? (int)rnd(rng, 0, uf.num_versions() - 1) : uf.num_versions() - 1;
        ver = uf.unite(from, (int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1));
    }
    const long long t_unite = elapsed_ms(t0);
    const auto t1 = std::chrono::steady_clock::now();
    long long chk = 0;
    for (int i = 0; i < Q; ++i) {
        const int v = (int)rnd(rng, 0, ver);
        chk += uf.same(v, (int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1)) + uf.size(v, (int)rnd(rng, 0, N - 1));
    }
    std::cout << "[ds_persistent_union_find_full] benchmark: N = " << N << "  unite " << N << " 回 " << t_unite << " ms / same と size を " << Q
              << " 回ずつ（版はばらばら） " << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace puf_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace puf_demo {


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
#define SHOW(expr, comment) puf_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    puf_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("完全永続 Union-Find（ds_persistent_union_find_full） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  PersistentUnionFindFull uf(n): unite(ver, a, b) / find(ver, a) / same(ver, a, b) / size(ver, a)\n"
              << "                                 count_components(ver) / num_versions() / num_vertices()\n";

    api("【1】 uf.unite(ver, a, b)", "int", "版 ver で a, b を併合した新しい版の番号。元の版 ver は変わらない", "O(log^2 N)");
    RUN(PersistentUnionFindFull uf(6));
    RUN(int v1 = uf.unite(0, 0, 1));
    RUN(int v2 = uf.unite(v1, 1, 2));
    RUN(int v3 = uf.unite(v1, 3, 4));  // 版 v1 から枝分かれ（v2 とは別の世界）
    SHOW(v1, "最初の unite は版 1");
    SHOW(v2, "");
    SHOW(v3, "版 1 から分かれたので版 3");
    RUN(int v4 = uf.unite(v3, 0, 1));  // すでに同じ成分: 新しい版は作るが中身は v3 と同じ
    SHOW(v4, "");

    api("【2】 uf.same(ver, a, b) / uf.find(ver, a)", "bool / int", "版 ver で a, b が同じ成分か / a の代表", "O(log^2 N)");
    SHOW(uf.same(v2, 0, 2), "版 2 では 0-1-2 がつながっている");
    SHOW(uf.same(v3, 0, 2), "版 3 は 0-1 と 3-4 だけ（2 はまだ）");
    SHOW(uf.same(v1, 0, 1), "過去の版 1 にも聞ける");
    SHOW(uf.same(0, 0, 1), "版 0 は全部ばらばら");
    SHOW(uf.find(v2, 0) == uf.find(v2, 2), "同じ成分なら代表が同じ");

    api("【3】 uf.size(ver, a) / uf.count_components(ver)", "int / int", "版 ver での a の成分の大きさ / 成分数", "O(log^2 N) / O(1)");
    SHOW(uf.size(v2, 0), "{0, 1, 2}");
    SHOW(uf.size(v3, 0), "{0, 1}");
    SHOW(uf.count_components(0), "最初は 6 個");
    SHOW(uf.count_components(v2), "6 − 2");
    SHOW(uf.count_components(v4), "v3 と同じ（4）");

    api("【4】 uf.num_versions() / uf.num_vertices()", "int / int", "これまでに作った版の数（次の版の番号）/ 頂点数", "O(1)");
    SHOW(uf.num_versions(), "版 0〜4 の 5 個");
    SHOW(uf.num_vertices(), "");

    api("【5】 典型: 辺を時刻順に足し、2 点が初めてつながる時刻を二分探索", "int", "版 t = 先頭 t 本の辺を足した状態（辺 i の次の版が i + 1）", "1 回の質問あたり O(log M log^2 N)");
    {
        const std::vector<std::pair<int, int>> edges = {{0, 1}, {2, 3}, {1, 2}, {3, 4}};
        PersistentUnionFindFull g(5);
        int cur = 0;
        for (auto [a, b] : edges) cur = g.unite(cur, a, b);
        int lo = 0, hi = (int)edges.size();  // same(hi) が真になる最小の版
        while (hi - lo > 1) {
            const int mid = (lo + hi) / 2;
            (g.same(mid, 0, 3) ? hi : lo) = mid;
        }
        note("辺 " + to_s(edges) + " を順に足すとき、0 と 3 が初めてつながるのは " + to_s(g.same(lo, 0, 3) ? lo : hi) + " 本目の後");
    }
}

}  // namespace puf_demo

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
    puf_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    puf_test::benchmark();    // 速度計測
    puf_demo::demo();         // 使い方デモ
    return 0;
}
