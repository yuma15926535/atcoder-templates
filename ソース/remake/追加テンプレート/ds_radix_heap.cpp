// =============================================================================
//  Radix Heap（取り出すキーが単調非減少のときに使える高速な優先度付きキュー。Dijkstra 用の dijkstra_radix_heap 付き）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  キー（unsigned long long）を「最後に取り出したキーとの排他的論理和の最上位ビット」で 65 個のバケツに振り分けて持つ。
//  priority_queue より定数倍が小さい。ただし push するキーは、最後に pop したキー以上でなければならない
//  （Dijkstra のように「いま取り出した距離 + 非負の重み」を入れていく使い方なら必ず満たす）。top() を呼んだ時点で「最後に見たキー」が進む。キーが小さい順に取り出される
//    例: 重みが非負の最短路（Dijkstra）、キーが単調に増えるイベント処理（時刻順のシミュレーション）
//
//  機能一覧（キーは unsigned long long、V は一緒に持つ値の型。既定は int）                          計算量
//    RadixHeap<V> h                     空のヒープ（最小が先に出る）
//    h.push(key, value)                 追加。key < last_key()（最後に top / pop で見たキー）なら止める       O(1)
//    h.top()                            最小のキーの {key, value}（const ref）。空なら止める。バケツを整理するので const でない   O(1)（ならし）
//    h.pop()                            最小のキーの {key, value} を取り除いて返す。空なら止める             O(log 最大キー)（ならし。各要素は最大 64 回しか移動しない）
//    h.size() / h.empty() / h.clear()   要素数 / 空か / 空にして last_key を 0 に戻す         O(1) / O(1) / O(65)
//    h.last_key()                       最後に top / pop で見たキー（まだなら 0）。これより小さいキーは push できない  O(1)
//    dijkstra_radix_heap(g, s)          g[v] = {(to, w)} の隣接リストで s からの最短距離（重みは非負）。到達できない頂点は LLONG_MAX
//                                       第 3 引数に vector<int>* を渡すと最短路の 1 つ前の頂点（s と到達不可は -1）も返す       O((N + M) log 最大キー)
//
//  注意: 同じキーの要素を取り出す順番は決まっていない。重みが負の辺は不可（キーが戻るので止まるか、間違った答えになる）。
//        dijkstra_radix_heap の距離は long long に収まる範囲（距離 + 重みがあふれる値は不可）
//  速さの目安: 10^6 個を push してから全部 pop で 約 0.07 秒（priority_queue は 約 0.24 秒、約 3 倍速い）。Dijkstra（N = 2×10^5、M = 10^6）は 重み 1〜10^9 で 約 0.09 秒（priority_queue は 約 0.12 秒）、重み 1〜10 で 約 0.03 秒（priority_queue は 約 0.08 秒）。
//        重みが小さい・距離の範囲が狭いほど差が大きい
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    rh_test::random_test()  … multiset の愚直解、Dijkstra は Floyd–Warshall と突き合わせる
//    rh_test::benchmark()    … 速度計測（priority_queue と比較）
//    rh_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
template <class V = int>
struct RadixHeap {
    using Item = std::pair<unsigned long long, V>;
    void push(unsigned long long key, const V& value) {
        if (key < last_) fail("push: key が最後に top / pop したキーより小さい");
        ++size_;
        v_[bucket(key ^ last_)].emplace_back(key, value);
    }
    const Item& top() {
        fill();
        return v_[0].back();
    }
    Item pop() {
        fill();
        Item r = std::move(v_[0].back());
        v_[0].pop_back();
        --size_;
        return r;
    }
    size_t size() const { return size_; }
    bool empty() const { return size_ == 0; }
    unsigned long long last_key() const { return last_; }
    void clear() {
        for (auto& b : v_) b.clear();
        size_ = 0;
        last_ = 0;
    }

   private:
    std::vector<Item> v_[65];  // v_[b] = last_ との排他的論理和の最上位ビットが b − 1 のもの（v_[0] は last_ と同じキー）
    unsigned long long last_ = 0;
    size_t size_ = 0;
    [[noreturn]] static void fail(const char* msg) {
        std::cerr << "RadixHeap::" << msg << "\n";
        std::abort();
    }
    static int bucket(unsigned long long x) { return x ? 64 - __builtin_clzll(x) : 0; }
    void fill() {  // v_[0] が空でない状態にする
        if (size_ == 0) fail("top / pop: ヒープが空");
        if (!v_[0].empty()) return;
        int i = 1;
        while (v_[i].empty()) ++i;
        unsigned long long m = v_[i][0].first;
        for (const auto& it : v_[i]) m = std::min(m, it.first);
        last_ = m;
        for (auto& it : v_[i]) v_[bucket(it.first ^ last_)].push_back(std::move(it));
        v_[i].clear();
    }
};

// Dijkstra（辺の重みは非負）。dist[v] = s からの最短距離、到達できなければ LLONG_MAX
inline std::vector<long long> dijkstra_radix_heap(const std::vector<std::vector<std::pair<int, long long>>>& g, int s,
                                                  std::vector<int>* prev = nullptr) {
    const int n = (int)g.size();
    std::vector<long long> dist(n, LLONG_MAX);
    if (prev) prev->assign(n, -1);
    RadixHeap<int> h;
    dist[s] = 0;
    h.push(0, s);
    while (!h.empty()) {
        const auto [d, v] = h.pop();
        if ((long long)d > dist[v]) continue;
        for (const auto& [to, w] : g[v]) {
            const long long nd = (long long)d + w;
            if (nd < dist[to]) {
                dist[to] = nd;
                if (prev) (*prev)[to] = v;
                h.push((unsigned long long)nd, to);
            }
        }
    }
    return dist;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace rh_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define RH_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[ds_radix_heap] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

using ll = long long;
using ull = unsigned long long;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

static long long test_heap(std::mt19937_64& rng, int mode) {
    // mode 0: 小さいキー / 1: 広いキー / 2: 2^64 に近いキー / 3: 同じキーだらけ
    long long cases = 0;
    RadixHeap<int> h;
    std::multiset<std::pair<ull, int>> ref;
    ull last = 0;
    const int ops = (int)rnd(rng, 1, 400);
    int id = 0;
    RH_CHECK(h.empty() && h.size() == 0 && h.last_key() == 0);
    for (int t = 0; t < ops; ++t) {
        const int k = (int)rnd(rng, 0, 9);
        if (k < 6 || ref.empty()) {
            ull key;
            if (mode == 0) key = last + (ull)rnd(rng, 0, 20);
            else if (mode == 1) key = last + (rng() >> (int)rnd(rng, 0, 63));
            else if (mode == 2) key = ULLONG_MAX - (ull)rnd(rng, 0, 300);
            else key = last + (ull)rnd(rng, 0, 1);
            if (key < last) key = last;
            h.push(key, id);
            ref.insert({key, id});
            ++id;
        } else if (k < 8) {
            const auto it = h.top();
            RH_CHECK(it.first == ref.begin()->first);
            RH_CHECK(ref.count(it));
            last = it.first;  // top でも「最後に見たキー」になる
            RH_CHECK(h.last_key() == last);
            ++cases;
        } else {
            const auto it = h.pop();
            RH_CHECK(it.first == ref.begin()->first);
            ref.erase(ref.find(it));
            last = it.first;
            RH_CHECK(h.last_key() == last);
            ++cases;
        }
        RH_CHECK(h.size() == ref.size() && h.empty() == ref.empty());
        ++cases;
    }
    while (!ref.empty()) {  // 全部取り出して昇順か
        const auto it = h.pop();
        RH_CHECK(it.first == ref.begin()->first);
        auto f = ref.find(it);
        RH_CHECK(f != ref.end());
        ref.erase(f);
        ++cases;
    }
    RH_CHECK(h.empty());
    h.clear();
    RH_CHECK(h.empty() && h.last_key() == 0);
    h.push(3, 1);
    RH_CHECK(h.top().first == 3 && h.top().second == 1 && h.size() == 1);
    return cases + 1;
}

static long long test_dijkstra(std::mt19937_64& rng) {
    long long cases = 0;
    const int n = (int)rnd(rng, 1, 9);
    const int m = (int)rnd(rng, 0, 25);
    const int wmode = (int)rnd(rng, 0, 2);
    std::vector<std::vector<std::pair<int, ll>>> g(n);
    const ll INF = LLONG_MAX;
    std::vector<std::vector<ll>> d(n, std::vector<ll>(n, INF));
    for (int i = 0; i < n; ++i) d[i][i] = 0;
    for (int i = 0; i < m; ++i) {
        const int a = (int)rnd(rng, 0, n - 1), b = (int)rnd(rng, 0, n - 1);
        const ll w = wmode == 0 ? rnd(rng, 0, 3) : wmode == 1 ? rnd(rng, 0, 100) : rnd(rng, 0, 1000000000000000LL);
        g[a].push_back({b, w});
        d[a][b] = std::min(d[a][b], w);
    }
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (d[i][k] != INF && d[k][j] != INF) d[i][j] = std::min(d[i][j], d[i][k] + d[k][j]);
    for (int s = 0; s < n; ++s) {
        std::vector<int> prev;
        const auto dist = dijkstra_radix_heap(g, s, &prev);
        RH_CHECK(dist == d[s]);
        RH_CHECK(dijkstra_radix_heap(g, s) == d[s]);
        for (int v = 0; v < n; ++v) {
            if (v == s || dist[v] == INF) {
                RH_CHECK(prev[v] == -1);
            } else {
                bool ok = false;  // prev[v] から v への辺で距離がちょうど合う
                for (auto [to, w] : g[prev[v]]) ok |= (to == v && dist[prev[v]] + w == dist[v]);
                RH_CHECK(ok);
            }
            ++cases;
        }
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    for (int it = 0; it < 800 * TEST_SCALE; ++it) cases += test_heap(rng, it % 4);
    for (int it = 0; it < 600 * TEST_SCALE; ++it) cases += test_dijkstra(rng);
    // 頂点 1 つ・辺なし
    {
        std::vector<std::vector<std::pair<int, ll>>> g(1);
        RH_CHECK(dijkstra_radix_heap(g, 0) == std::vector<ll>{0});
        ++cases;
    }
    std::cout << "[ds_radix_heap] random_test: OK (" << cases << " cases)\n";
}

// 比較用: priority_queue の Dijkstra
static std::vector<ll> dijkstra_pq(const std::vector<std::vector<std::pair<int, ll>>>& g, int s) {
    std::vector<ll> dist(g.size(), LLONG_MAX);
    std::priority_queue<std::pair<ll, int>, std::vector<std::pair<ll, int>>, std::greater<>> pq;
    dist[s] = 0;
    pq.push({0, s});
    while (!pq.empty()) {
        const auto [d, v] = pq.top();
        pq.pop();
        if (d > dist[v]) continue;
        for (const auto& [to, w] : g[v])
            if (d + w < dist[to]) dist[to] = d + w, pq.push({d + w, to});
    }
    return dist;
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_radix_heap] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    // (1) ヒープだけ: 全部 push してから全部 pop
    {
        const int N = TEST_SCALE == 1 ? 1000 : 1000000;
        std::vector<ull> keys(N);
        for (auto& k : keys) k = (ull)rnd(rng, 0, 1000000000);
        auto t0 = std::chrono::steady_clock::now();
        RadixHeap<int> h;
        for (int i = 0; i < N; ++i) h.push(keys[i], i);
        ull s1 = 0;
        while (!h.empty()) s1 += h.pop().first;
        const ll t_h = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        std::priority_queue<std::pair<ull, int>, std::vector<std::pair<ull, int>>, std::greater<>> pq;
        for (int i = 0; i < N; ++i) pq.push({keys[i], i});
        ull s2 = 0;
        while (!pq.empty()) s2 += pq.top().first, pq.pop();
        const ll t_p = elapsed_ms(t0);
        RH_CHECK(s1 == s2);
        std::cout << "[ds_radix_heap] benchmark: push を " << N << " 回 → pop を " << N << " 回  RadixHeap " << t_h << " ms / priority_queue " << t_p
                  << " ms\n";
    }
    // (2) Dijkstra
    for (int wmax : {1000000000, 10}) {
        const int N = TEST_SCALE == 1 ? 300 : 200000, M = TEST_SCALE == 1 ? 1500 : 1000000;
        std::vector<std::vector<std::pair<int, ll>>> g(N);
        for (int i = 0; i < M; ++i) {
            const int a = (int)rnd(rng, 0, N - 1), b = (int)rnd(rng, 0, N - 1);
            g[a].push_back({b, rnd(rng, 1, wmax)});
        }
        auto t0 = std::chrono::steady_clock::now();
        const auto d1 = dijkstra_radix_heap(g, 0);
        const ll t_h = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto d2 = dijkstra_pq(g, 0);
        const ll t_p = elapsed_ms(t0);
        RH_CHECK(d1 == d2);
        std::cout << "[ds_radix_heap] benchmark: Dijkstra N = " << N << ", M = " << M << ", 重み 1〜" << wmax << "  RadixHeap " << t_h
                  << " ms / priority_queue " << t_p << " ms\n";
    }
}

}  // namespace rh_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace rh_demo {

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
#define SHOW(expr, comment) rh_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    rh_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Radix Heap（ds_radix_heap） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  RadixHeap<V> h: push / top / pop / size / empty / clear / last_key\n"
              << "  dijkstra_radix_heap(g, s[, &prev])\n";

    api("【1】 push(key, value) / top() / pop()", "void / const pair& / pair", "追加 / 最小のキーの {key, value} / それを取り除いて返す", "O(1) / O(1)（ならし）/ O(log 最大キー)（ならし）");
    RUN(RadixHeap<int> h);
    RUN(h.push(5, 50); h.push(3, 30); h.push(9, 90); h.push(3, 31));
    SHOW(h.top().first, "最小のキーは 3（top を呼ぶと last_key も 3 になる）");
    SHOW(h.pop().first, "キー 3 の要素を 1 つ取り出す（同じキーの順番は決まっていない）");
    SHOW(h.pop().first, "もう 1 つのキー 3");
    SHOW(h.last_key(), "最後に top / pop で見たキー。これより小さいキーは push できない");
    RUN(h.push(4, 40));
    SHOW(h.pop().second, "キー 4 の値");

    api("【2】 size() / empty() / clear()", "size_t / bool / void", "要素数 / 空か / 空にして last_key を 0 に戻す", "O(1) / O(1) / O(65)");
    SHOW(h.size(), "キー 5 と 9 が残っている");
    SHOW(h.empty(), "");
    RUN(h.clear());
    SHOW(h.empty(), "");
    SHOW(h.last_key(), "0 に戻った");

    api("【3】 dijkstra_radix_heap(g, s) / (g, s, &prev)", "vector<long long>", "隣接リスト g（{to, w}）で s からの最短距離。到達不可は LLONG_MAX。prev に最短路の 1 つ前の頂点", "O((N + M) log 最大キー)");
    {
        std::vector<std::vector<std::pair<int, long long>>> g(5);
        g[0] = {{1, 4}, {2, 1}};
        g[2] = {{1, 2}, {3, 7}};
        g[1] = {{3, 1}};
        // 頂点 4 には辺がない
        std::vector<int> prev;
        const auto dist = dijkstra_radix_heap(g, 0, &prev);
        note("辺: 0→1 (4), 0→2 (1), 2→1 (2), 2→3 (7), 1→3 (1)。頂点 4 は孤立");
        note("dist = " + to_s(dist) + "（LLONG_MAX は到達不可）");
        note("prev = " + to_s(prev));
    }
}

}  // namespace rh_demo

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
    rh_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    rh_test::benchmark();    // 速度計測
    rh_demo::demo();         // 使い方デモ
    return 0;
}
