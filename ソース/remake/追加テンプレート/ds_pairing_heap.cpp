// =============================================================================
//  Pairing Heap（併合 O(1)・要素のキーを小さくする decrease_key・要素の削除ができるヒープ。ノードは配列のプールで管理）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  ペアリングヒープ。priority_queue にない「2 つのヒープの併合」「入れた要素の値を後から小さくする」「入れた要素を指定して削除」ができる。
//  ノードは 1 つのプール（vector）に置き、ヒープは「根のノード番号（int）。空は −1」で表す。複数のヒープが同じプールを共有するので、併合は O(1)
//    例: decrease_key を使う Dijkstra、ヒープどうしの併合が要る問題（木の上の併合、Union-Find でまとめた成分ごとのヒープ）、
//        あとから消したい要素のあるヒープ（遅延削除の代わり）
//
//  機能一覧（PairingHeap<T, Cmp>。Cmp(x, y) が真のとき x の方が先に出る。既定の std::less なら最小ヒープ、std::greater なら最大ヒープ）   計算量
//    PairingHeap<T> H / H.reserve(n)    プール（ヒープを入れる入れ物）/ ノードの領域を確保
//    H.push(h, x)                       ヒープ h に x を入れ、新しい根を返す（h = −1 から始める）。第 3 引数に int* を渡すと追加したノードの番号が入る   O(1)
//    H.create(x)                        x だけの新しいヒープを作り、そのノード番号（= 根）を返す                                  O(1)
//    H.meld(a, b)                       ヒープ a と b を併合した根を返す（a, b はもう使わない。a ≠ b、−1 も可）                      O(1)
//    H.top(h) / H.top_id(h)             先頭の値 / そのノード番号（= h）。空（−1）なら止める                                        O(1)
//    H.pop(h)                           先頭を取り除いた新しい根を返す（取り除いたノード番号は再利用される）                          償却 O(log N)
//    H.decrease_key(h, id, x)           ノード id の値を x に変える（x は元の値より先に出る側か同じでなければならない）。新しい根を返す   償却 O(log N) 以下（実測ではほぼ定数）
//    H.erase(h, id)                     ノード id を取り除いた新しい根を返す（id は h に属するもの）                                  償却 O(log N)
//    H.value(id)                        ノード id の現在の値                                                                       O(1)
//    H.empty(h)                         h == −1 か                                                                                 O(1)
//    H.live()                           プールの中で生きているノードの総数（全ヒープの合計）                                         O(1)
//
//  注意: ノード番号は push / create が返す。pop / erase したあとの番号は使えない（別の要素に再利用される）。
//        ヒープごとの要素数は持たない（要るなら自分で数える）。再帰は使わないので、深いヒープでもスタックはあふれない
//  速さの目安: 10^6 個を全部 push してから全部 pop で 約 1.25 秒（priority_queue は 約 0.24 秒で、こちらは約 5 倍遅い）。push 3 回ごとに pop 1 回（10^6 回 push）は 約 0.03 秒（priority_queue は 約 0.05 秒）。
//        Dijkstra（N = 2×10^5、M = 10^6）は decrease_key 版 約 0.25 秒（priority_queue の遅延削除版は 約 0.18 秒）。10^6 個の 1 要素ヒープの併合は 約 0.09 秒。
//        単純な push / pop だけなら priority_queue の方が速い。併合・decrease_key・erase が要るときに使う（なければ priority_queue）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    ph_test::random_test()  … multiset の愚直解と突き合わせ（併合・decrease_key・erase 込み）
//    ph_test::benchmark()    … 速度計測（priority_queue と比較）
//    ph_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
template <class T, class Cmp = std::less<T>>
struct PairingHeap {
    explicit PairingHeap(Cmp cmp = Cmp()) : cmp_(cmp) {}
    void reserve(size_t n) { nd_.reserve(n); }
    int create(const T& x) {
        int id;
        if (free_ >= 0) {
            id = free_;
            free_ = nd_[id].next;
            nd_[id] = Node{x, -1, -1, -1};
        } else {
            id = (int)nd_.size();
            nd_.push_back(Node{x, -1, -1, -1});
        }
        ++live_;
        return id;
    }
    int push(int h, const T& x, int* id = nullptr) {
        const int v = create(x);
        if (id) *id = v;
        return meld(h, v);
    }
    int meld(int a, int b) {
        if (a < 0) return b;
        if (b < 0) return a;
        return link(a, b);
    }
    const T& top(int h) const {
        if (h < 0) fail("top: ヒープが空");
        return nd_[h].val;
    }
    int top_id(int h) const {
        if (h < 0) fail("top_id: ヒープが空");
        return h;
    }
    int pop(int h) {
        if (h < 0) fail("pop: ヒープが空");
        const int c = nd_[h].child;
        release(h);
        return merge_pairs(c);
    }
    int decrease_key(int h, int id, const T& x) {
        if (cmp_(x, nd_[id].val) == false && cmp_(nd_[id].val, x)) fail("decrease_key: 新しい値が元の値より後ろ側");
        nd_[id].val = x;
        if (id == h) return h;
        cut(id);
        return link(h, id);
    }
    int erase(int h, int id) {
        if (id == h) return pop(h);
        cut(id);
        const int sub = merge_pairs(nd_[id].child);
        release(id);
        return meld(h, sub);
    }
    const T& value(int id) const { return nd_[id].val; }
    static bool empty(int h) { return h < 0; }
    size_t live() const { return live_; }

   private:
    struct Node {
        T val;
        int child, next, prev;  // 最初の子 / 次の兄弟 / （最初の子なら親、そうでなければ前の兄弟。根は −1）
    };
    std::vector<Node> nd_;
    std::vector<int> tmp_;
    Cmp cmp_;
    int free_ = -1;
    size_t live_ = 0;
    [[noreturn]] static void fail(const char* msg) {
        std::cerr << "PairingHeap::" << msg << "\n";
        std::abort();
    }
    void release(int id) {
        nd_[id].next = free_;
        free_ = id;
        --live_;
    }
    // 根 a, b（どちらも兄弟なし）を結ぶ。先に出る側が根になる
    int link(int a, int b) {
        if (cmp_(nd_[b].val, nd_[a].val)) std::swap(a, b);
        const int c = nd_[a].child;
        nd_[b].next = c;
        nd_[b].prev = a;
        if (c >= 0) nd_[c].prev = b;
        nd_[a].child = b;
        nd_[a].next = nd_[a].prev = -1;
        return a;
    }
    // 親（または前の兄弟）から id の部分木を切り離す
    void cut(int id) {
        const int p = nd_[id].prev, nx = nd_[id].next;
        if (p < 0) return;
        if (nd_[p].child == id) nd_[p].child = nx;
        else nd_[p].next = nx;
        if (nx >= 0) nd_[nx].prev = p;
        nd_[id].next = nd_[id].prev = -1;
    }
    // 兄弟のリスト（先頭 c）を 2 つずつ結んでから、右から順に結ぶ
    int merge_pairs(int c) {
        if (c < 0) return -1;
        tmp_.clear();
        while (c >= 0) {
            const int a = c, b = nd_[a].next;
            if (b < 0) {
                tmp_.push_back(a);
                break;
            }
            c = nd_[b].next;
            tmp_.push_back(link(a, b));
        }
        int r = tmp_.back();
        for (int i = (int)tmp_.size() - 2; i >= 0; --i) r = link(tmp_[i], r);
        nd_[r].next = nd_[r].prev = -1;
        return r;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace ph_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define PH_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[ds_pairing_heap] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

using ll = long long;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 複数のヒープ（プール共有）を multiset と突き合わせる。Cmp が greater のときは最大ヒープ
template <class Cmp>
static long long test_pool(std::mt19937_64& rng, int mode) {
    long long cases = 0;
    const bool is_min = std::is_same<Cmp, std::less<ll>>::value;
    PairingHeap<ll, Cmp> H;
    const int K = 4;
    std::vector<int> root(K, -1);
    std::vector<std::multiset<std::pair<ll, int>>> ref(K);  // (値, ノード番号)
    std::vector<int> owner;                                    // ノード番号 → ヒープ番号（−1 は無効）
    const ll V = mode == 0 ? 5 : mode == 1 ? 1000 : 4000000000000000000LL;
    const int ops = (int)rnd(rng, 1, 300);
    size_t total = 0;
    auto best = [&](int k) -> ll { return is_min ? ref[k].begin()->first : ref[k].rbegin()->first; };
    for (int t = 0; t < ops; ++t) {
        const int k = (int)rnd(rng, 0, K - 1);
        const int op = (int)rnd(rng, 0, 9);
        if (op <= 3 || ref[k].empty()) {  // push（create + meld も混ぜる）
            const ll x = rnd(rng, -V, V);
            int id;
            if (op % 2 == 0) root[k] = H.push(root[k], x, &id);
            else id = H.create(x), root[k] = H.meld(root[k], id);
            if ((int)owner.size() <= id) owner.resize(id + 1, -1);
            PH_CHECK(owner[id] == -1);
            owner[id] = k;
            ref[k].insert({x, id});
            ++total;
            PH_CHECK(H.value(id) == x);
        } else if (op == 4) {  // pop
            const int id = H.top_id(root[k]);
            PH_CHECK(H.top(root[k]) == best(k));
            PH_CHECK(owner[id] == k);
            const ll x = H.value(id);
            ref[k].erase(ref[k].find({x, id}));
            owner[id] = -1;
            root[k] = H.pop(root[k]);
            --total;
        } else if (op == 5) {  // meld（別のヒープを k に併合）
            const int j = (k + (int)rnd(rng, 1, K - 1)) % K;
            for (auto& p : ref[j]) owner[p.second] = k, ref[k].insert(p);
            ref[j].clear();
            root[k] = H.meld(root[k], root[j]);
            root[j] = -1;
        } else if (op == 6 || op == 7) {  // decrease_key（同じ値のこともある）
            auto it = ref[k].begin();
            std::advance(it, rnd(rng, 0, (ll)ref[k].size() - 1));
            const int id = it->second;
            const ll old = it->first;
            ll x = old;
            if (rng() % 4) x = is_min ? std::max(old - rnd(rng, 0, V), -V) : std::min(old + rnd(rng, 0, V), V);
            ref[k].erase(it);
            ref[k].insert({x, id});
            root[k] = H.decrease_key(root[k], id, x);
            PH_CHECK(H.value(id) == x);
        } else if (op == 8) {  // erase（任意のノード）
            auto it = ref[k].begin();
            std::advance(it, rnd(rng, 0, (ll)ref[k].size() - 1));
            const int id = it->second;
            ref[k].erase(it);
            owner[id] = -1;
            root[k] = H.erase(root[k], id);
            --total;
        } else {  // 何もしない（確認だけ）
        }
        for (int j = 0; j < K; ++j) {
            PH_CHECK(PairingHeap<ll, Cmp>::empty(root[j]) == ref[j].empty());
            if (!ref[j].empty()) PH_CHECK(H.top(root[j]) == best(j));
        }
        PH_CHECK(H.live() == total);
        ++cases;
    }
    // 全部取り出して昇順（降順）か
    for (int k = 0; k < K; ++k) {
        while (!ref[k].empty()) {
            const int id = H.top_id(root[k]);
            const ll x = H.top(root[k]);
            PH_CHECK(x == best(k));
            auto f = ref[k].find({x, id});
            PH_CHECK(f != ref[k].end());
            ref[k].erase(f);
            root[k] = H.pop(root[k]);
            --total;
            ++cases;
        }
        PH_CHECK(root[k] == -1);
    }
    PH_CHECK(H.live() == 0 && total == 0);
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        cases += test_pool<std::less<ll>>(rng, it % 3);
        cases += test_pool<std::greater<ll>>(rng, it % 3);
    }
    // 1 要素・空
    {
        PairingHeap<int> H;
        int h = -1;
        PH_CHECK(PairingHeap<int>::empty(h) && H.live() == 0);
        h = H.push(h, 5);
        PH_CHECK(H.top(h) == 5 && !PairingHeap<int>::empty(h));
        h = H.pop(h);
        PH_CHECK(h == -1 && H.live() == 0);
        ++cases;
    }
    // 長い列（深い木）でスタックを使わないことの確認
    {
        PairingHeap<int> H;
        int h = -1;
        for (int i = 0; i < 300000; ++i) h = H.push(h, i);  // 後から入れるほど小さくないので 1 本の長い子リストになる
        PH_CHECK(H.top(h) == 0);
        h = H.pop(h);
        PH_CHECK(H.top(h) == 1);
        ++cases;
    }
    std::cout << "[ds_pairing_heap] random_test: OK (" << cases << " cases)\n";
}

// Dijkstra（decrease_key 版と priority_queue 版）
static std::vector<ll> dijkstra_ph(const std::vector<std::vector<std::pair<int, ll>>>& g, int s) {
    const int n = (int)g.size();
    std::vector<ll> dist(n, LLONG_MAX);
    std::vector<int> id(n, -1);
    PairingHeap<std::pair<ll, int>> H;
    H.reserve(n);
    int h = -1;
    dist[s] = 0;
    h = H.push(h, {0, s}, &id[s]);
    while (!PairingHeap<std::pair<ll, int>>::empty(h)) {
        const auto [d, v] = H.top(h);
        h = H.pop(h);
        id[v] = -2;  // 確定
        for (const auto& [to, w] : g[v]) {
            if (id[to] == -2 || d + w >= dist[to]) continue;
            dist[to] = d + w;
            if (id[to] == -1) h = H.push(h, {d + w, to}, &id[to]);
            else h = H.decrease_key(h, id[to], {d + w, to});
        }
    }
    return dist;
}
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
    if (TEST_SCALE == 1) std::cout << "[ds_pairing_heap] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    // (1) 全部 push してから全部 pop
    {
        const int N = TEST_SCALE == 1 ? 1000 : 1000000;
        std::vector<ll> xs(N);
        for (auto& x : xs) x = rnd(rng, 0, 1000000000);
        auto t0 = std::chrono::steady_clock::now();
        PairingHeap<ll> H;
        H.reserve(N);
        int h = -1;
        for (int i = 0; i < N; ++i) h = H.push(h, xs[i]);
        ll s1 = 0;
        while (!PairingHeap<ll>::empty(h)) s1 += H.top(h) % 1000, h = H.pop(h);
        const ll t_h = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        std::priority_queue<ll, std::vector<ll>, std::greater<>> pq;
        for (int i = 0; i < N; ++i) pq.push(xs[i]);
        ll s2 = 0;
        while (!pq.empty()) s2 += pq.top() % 1000, pq.pop();
        const ll t_p = elapsed_ms(t0);
        PH_CHECK(s1 == s2);
        std::cout << "[ds_pairing_heap] benchmark: push を " << N << " 回 → pop を " << N << " 回  PairingHeap " << t_h << " ms / priority_queue " << t_p << " ms\n";
    }
    // (2) 押して引いてを交互に（サイズは大きめを保つ）
    {
        const int N = TEST_SCALE == 1 ? 1000 : 1000000;
        std::vector<ll> xs(N);
        for (auto& x : xs) x = rnd(rng, 0, 1000000000);
        auto t0 = std::chrono::steady_clock::now();
        PairingHeap<ll> H;
        H.reserve(N);
        int h = -1;
        ll s1 = 0;
        for (int i = 0; i < N; ++i) {
            h = H.push(h, xs[i]);
            if (i % 3 == 2) s1 += H.top(h) % 1000, h = H.pop(h);
        }
        const ll t_h = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        std::priority_queue<ll, std::vector<ll>, std::greater<>> pq;
        ll s2 = 0;
        for (int i = 0; i < N; ++i) {
            pq.push(xs[i]);
            if (i % 3 == 2) s2 += pq.top() % 1000, pq.pop();
        }
        const ll t_p = elapsed_ms(t0);
        PH_CHECK(s1 == s2);
        std::cout << "[ds_pairing_heap] benchmark: push 3 回ごとに pop 1 回（計 " << N << " 回 push）  PairingHeap " << t_h << " ms / priority_queue " << t_p << " ms\n";
    }
    // (3) Dijkstra
    for (int dense = 0; dense < 2; ++dense) {
        const int N = TEST_SCALE == 1 ? 300 : (dense ? 2000 : 200000);
        const int M = TEST_SCALE == 1 ? 1500 : (dense ? 2000000 : 1000000);
        std::vector<std::vector<std::pair<int, ll>>> g(N);
        for (int i = 0; i < M; ++i) {
            const int a = (int)rnd(rng, 0, N - 1), b = (int)rnd(rng, 0, N - 1);
            g[a].push_back({b, rnd(rng, 1, 1000000000)});
        }
        auto t0 = std::chrono::steady_clock::now();
        const auto d1 = dijkstra_ph(g, 0);
        const ll t_h = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto d2 = dijkstra_pq(g, 0);
        const ll t_p = elapsed_ms(t0);
        PH_CHECK(d1 == d2);
        std::cout << "[ds_pairing_heap] benchmark: Dijkstra N = " << N << ", M = " << M << "  decrease_key 版 PairingHeap " << t_h
                  << " ms / priority_queue（遅延削除） " << t_p << " ms\n";
    }
    // (4) 併合
    {
        const int N = TEST_SCALE == 1 ? 1000 : 1000000;
        auto t0 = std::chrono::steady_clock::now();
        PairingHeap<ll> H;
        H.reserve(N);
        std::vector<int> r(N);
        for (int i = 0; i < N; ++i) r[i] = H.create(rnd(rng, 0, 1000000000));
        int h = -1;
        for (int i = 0; i < N; ++i) h = H.meld(h, r[i]);
        ll s = 0;
        for (int i = 0; i < 1000 && h >= 0; ++i) s += H.top(h) % 1000, h = H.pop(h);
        std::cout << "[ds_pairing_heap] benchmark: 1 要素のヒープ " << N << " 個を meld（O(1) ずつ）して先頭 1000 個を pop  " << elapsed_ms(t0) << " ms  (check " << s % 1000
                  << ")\n";
    }
}

}  // namespace ph_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace ph_demo {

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
#define SHOW(expr, comment) ph_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    ph_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Pairing Heap（ds_pairing_heap） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  PairingHeap<T, Cmp> H: push / create / meld / top / top_id / pop / decrease_key / erase / value / empty / live / reserve\n"
              << "  ヒープは根のノード番号（int、空は −1）で持つ。変更するたびに返り値で上書きする（h = H.push(h, x)）\n";

    api("【1】 push(h, x) / top(h) / pop(h) / empty(h)", "int / const T& / int / bool", "追加して新しい根 / 先頭の値 / 先頭を取り除いた新しい根 / 空か", "O(1) / O(1) / 償却 O(log N) / O(1)");
    RUN(PairingHeap<int> H; int h = -1);
    RUN(h = H.push(h, 5); h = H.push(h, 2); h = H.push(h, 8));
    SHOW(H.top(h), "最小");
    RUN(h = H.pop(h));
    SHOW(H.top(h), "次の最小");
    SHOW(PairingHeap<int>::empty(h), "");
    SHOW(H.live(), "プールの中の生きているノード数");

    api("【2】 push(h, x, &id) / value(id) / top_id(h)", "int", "追加したノードの番号を受け取る / その番号の現在の値 / 先頭のノード番号", "O(1)");
    RUN(int id9 = -1; h = H.push(h, 9, &id9));
    SHOW(H.value(id9), "ノード番号から値");
    SHOW(H.value(H.top_id(h)), "先頭の値");

    api("【3】 decrease_key(h, id, x)", "int", "ノード id の値を x にする（先に出る側へ。最小ヒープなら小さくする）。新しい根を返す", "償却 O(log N) 以下");
    RUN(h = H.decrease_key(h, id9, 1));
    SHOW(H.top(h), "9 を 1 に下げたので先頭になった");

    api("【4】 erase(h, id)", "int", "ノード id を（先頭でなくても）取り除く。新しい根を返す", "償却 O(log N)");
    RUN(h = H.erase(h, id9));
    SHOW(H.top(h), "9 → 1 のノードを消したので 5 と 8 が残る");
    SHOW(H.live(), "");

    api("【5】 create(x) / meld(a, b)", "int", "x だけのヒープ / 2 つのヒープの併合（a, b は使えなくなる）", "O(1)");
    RUN(int h2 = H.create(3); h2 = H.push(h2, 7));
    RUN(h = H.meld(h, h2));
    SHOW(H.top(h), "3, 5, 7, 8 の最小");

    api("【6】 最大ヒープ・比較関数・reserve", "—", "Cmp に std::greater を渡すと最大ヒープ。Cmp(x, y) が真なら x が先に出る。reserve で領域を先に確保", "—");
    RUN(PairingHeap<int, std::greater<int>> M; int m = -1; M.reserve(10));
    RUN(m = M.push(m, 3); m = M.push(m, 10); m = M.push(m, 6));
    SHOW(M.top(m), "最大");

    api("【7】 decrease_key を使う Dijkstra（T = pair<距離, 頂点>）", "—", "頂点ごとにノード番号を覚え、距離が縮んだら decrease_key", "O((N + M) log N)");
    {
        std::vector<std::vector<std::pair<int, long long>>> g(4);
        g[0] = {{1, 5}, {2, 1}};
        g[2] = {{1, 2}, {3, 9}};
        g[1] = {{3, 1}};
        const auto dist = ph_test::dijkstra_ph(g, 0);
        note("辺: 0→1 (5), 0→2 (1), 2→1 (2), 2→3 (9), 1→3 (1)");
        note("dist = " + to_s(dist));
    }
}

}  // namespace ph_demo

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
    ph_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    ph_test::benchmark();    // 速度計測
    ph_demo::demo();         // 使い方デモ
    return 0;
}
