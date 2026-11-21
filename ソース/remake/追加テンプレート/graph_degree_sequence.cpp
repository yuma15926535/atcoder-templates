// =============================================================================
//  次数列から作れるグラフ（単純無向グラフ・二部グラフ・有向グラフ）の判定と構成   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  「各頂点の次数が d_0, d_1, ... になる単純グラフ（自己ループ・多重辺なし）はあるか」と、あればその 1 つを作る
//    無向: Erdős–Gallai の条件（判定）／ Havel–Hakimi（次数が最大の頂点を、次に次数の大きい d 個の頂点につなぐ）
//    二部: Gale–Ryser の条件／ 左の頂点を 1 つずつ、残りの次数が大きい右の頂点につなぐ
//    有向: Fulkerson–Chen–Anstee の条件（辺 u → v と v → u は両方あってよい）／ Kleitman–Wang（出次数を、入次数の残りが大きい頂点へ）
//    例: 「次数の列が与えられて、条件を満たすグラフを 1 つ出力せよ」「この次数の列は何かのグラフの次数列か」
//
//  機能一覧（d, a, b, in, out は vector<int> でも vector<long long> でもよい。頂点は 0〜N−1。辺の一覧は vector<pair<int, int>>）   計算量
//    is_graphical(d)                       d が単純無向グラフの次数列か（Erdős–Gallai）                          O(N log N)
//    graph_from_degrees(d)                 そのグラフの辺の一覧 {u, v}（できなければ nullopt）                  O((N + M) log N)
//    is_bigraphical(a, b)                  左の次数 a・右の次数 b の二部グラフがあるか（Gale–Ryser）               O(N log N)
//    bipartite_from_degrees(a, b)          その辺の一覧 {左, 右}（できなければ nullopt）                        O((N + M) log N)
//    is_digraphical(in, out)               入次数 in・出次数 out の有向グラフがあるか（Fulkerson–Chen–Anstee）      O(N log N)
//    digraph_from_degrees(in, out)         その辺の一覧 {from, to}（できなければ nullopt）                       O((N + M) log N)
//
//  注意: 次数が負・N 以上（二部は相手側の頂点数を超える）なら「作れない」。合計が合わない（奇数・左右で違う）ときも作れない。
//        辺の本数 M は最大で N^2 / 2 本になる（構成の時間は M に比例する）。N = 0 の空の列は作れる（辺なし）
//  速さの目安: N = 2×10^5・次数 1〜20 のランダムな列（M 約 10^6）で is_graphical 約 0.015 秒・graph_from_degrees 約 0.2 秒、二部（左右 10^5・次数 10）判定 約 0.001 秒・構成 約 0.15 秒、有向（N = 10^5）判定 約 0.01 秒・構成 約 0.2 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    deg_test::random_test()  … 小さい N の全グラフ列挙との突き合わせ・構成した辺から次数を数え直す検査
//    deg_test::benchmark()    … 速度計測
//    deg_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace deg_internal {
using Edges = std::vector<std::pair<int, int>>;
template <class T>
std::vector<long long> to_ll(const std::vector<T>& d) {
    return std::vector<long long>(d.begin(), d.end());
}
inline bool in_range(const std::vector<long long>& d, long long lo, long long hi) {  // lo ≤ d_i ≤ hi か
    for (const long long x : d)
        if (x < lo || x > hi) return false;
    return true;
}
inline bool graphical(std::vector<long long> d) {
    const int n = (int)d.size();
    if (!in_range(d, 0, std::max(n - 1, 0))) return false;
    long long sum = 0;
    for (const long long x : d) sum += x;
    if (sum % 2) return false;
    std::sort(d.begin(), d.end(), std::greater<long long>());
    std::vector<long long> pre(n + 1, 0);
    for (int i = 0; i < n; ++i) pre[i + 1] = pre[i] + d[i];
    int p = n;  // d[0..p) が k 以上
    for (int k = 1; k <= n; ++k) {
        while (p > 0 && d[p - 1] < k) --p;
        const int q = std::max(p, k);                                   // 添字 k.. のうち d ≥ k なのは k..q−1
        const long long rhs = (long long)k * (k - 1) + (long long)k * (q - k) + (pre[n] - pre[q]);
        if (pre[k] > rhs) return false;
    }
    return true;
}
inline std::optional<Edges> graph_from(const std::vector<long long>& d) {
    const int n = (int)d.size();
    if (!in_range(d, 0, std::max(n - 1, 0))) return std::nullopt;
    long long sum = 0;
    for (const long long x : d) sum += x;
    if (sum % 2) return std::nullopt;
    std::priority_queue<std::pair<long long, int>> pq;
    for (int i = 0; i < n; ++i)
        if (d[i] > 0) pq.emplace(d[i], i);
    Edges es;
    es.reserve((size_t)(sum / 2));
    std::vector<std::pair<long long, int>> tmp;
    while (!pq.empty()) {
        const auto top = pq.top();
        pq.pop();
        if ((long long)pq.size() < top.first) return std::nullopt;
        tmp.clear();
        for (long long j = 0; j < top.first; ++j) {
            const auto x = pq.top();
            pq.pop();
            es.emplace_back(top.second, x.second);
            if (x.first > 1) tmp.emplace_back(x.first - 1, x.second);
        }
        for (const auto& x : tmp) pq.push(x);
    }
    return es;
}
inline bool bigraphical(const std::vector<long long>& a, const std::vector<long long>& b) {
    const int nl = (int)a.size(), nr = (int)b.size();
    if (!in_range(a, 0, nr) || !in_range(b, 0, nl)) return false;
    long long sa = 0, sb = 0;
    for (const long long x : a) sa += x;
    for (const long long x : b) sb += x;
    if (sa != sb) return false;
    std::vector<long long> ge(nl + 2, 0);  // ge[k] = #{j : b_j ≥ k}
    for (const long long x : b) ++ge[x];
    for (int k = nl - 1; k >= 0; --k) ge[k] += ge[k + 1];
    std::vector<long long> s = a;
    std::sort(s.begin(), s.end(), std::greater<long long>());
    long long lhs = 0, c = 0;  // c = Σ_j min(b_j, k)
    for (int k = 1; k <= nl; ++k) {
        lhs += s[k - 1];
        c += ge[k];
        if (lhs > c) return false;
    }
    return true;
}
inline std::optional<Edges> bigraph_from(const std::vector<long long>& a, const std::vector<long long>& b) {
    const int nl = (int)a.size(), nr = (int)b.size();
    if (!in_range(a, 0, nr) || !in_range(b, 0, nl)) return std::nullopt;
    long long sa = 0, sb = 0;
    for (const long long x : a) sa += x;
    for (const long long x : b) sb += x;
    if (sa != sb) return std::nullopt;
    std::priority_queue<std::pair<long long, int>> pq;
    for (int j = 0; j < nr; ++j)
        if (b[j] > 0) pq.emplace(b[j], j);
    Edges es;
    es.reserve((size_t)sa);
    std::vector<std::pair<long long, int>> tmp;
    for (int i = 0; i < nl; ++i) {
        if ((long long)pq.size() < a[i]) return std::nullopt;
        tmp.clear();
        for (long long j = 0; j < a[i]; ++j) {
            const auto x = pq.top();
            pq.pop();
            es.emplace_back(i, x.second);
            if (x.first > 1) tmp.emplace_back(x.first - 1, x.second);
        }
        for (const auto& x : tmp) pq.push(x);
    }
    return es;
}
inline bool digraphical(const std::vector<long long>& in, const std::vector<long long>& out) {
    const int n = (int)in.size();
    if ((int)out.size() != n || !in_range(in, 0, std::max(n - 1, 0)) || !in_range(out, 0, std::max(n - 1, 0))) return false;
    long long si = 0, so = 0;
    for (int i = 0; i < n; ++i) si += in[i], so += out[i];
    if (si != so) return false;
    std::vector<int> id(n);
    std::iota(id.begin(), id.end(), 0);
    std::sort(id.begin(), id.end(), [&](int x, int y) { return out[x] != out[y] ? out[x] > out[y] : in[x] > in[y]; });  // (out, in) の辞書順の降順
    std::vector<long long> ge(n + 2, 0);  // ge[k] = #{i : in_i ≥ k}
    for (const long long x : in) ++ge[x];
    for (int k = n - 1; k >= 0; --k) ge[k] += ge[k + 1];
    std::vector<int> bit(n + 2, 0);  // これまでに見た in の値の個数（Fenwick 木、値 v は v + 1 番目）
    auto add = [&](int v) {
        for (int i = v + 1; i <= n; i += i & -i) ++bit[i];
    };
    auto count_lt = [&](int v) {  // 値が v 未満の個数
        int s = 0;
        for (int i = v; i > 0; i -= i & -i) s += bit[i];
        return s;
    };
    long long lhs = 0, s_k = 0;  // s_k = Σ_i min(in_i, k)
    for (int k = 1; k <= n; ++k) {
        const int i = id[k - 1];
        lhs += out[i];
        add((int)in[i]);
        s_k += ge[k];
        const long long ge_k_prefix = k - count_lt(k);  // 先頭 k 個のうち in ≥ k のもの
        if (lhs > s_k - ge_k_prefix) return false;
    }
    return true;
}
inline std::optional<Edges> digraph_from(const std::vector<long long>& in, const std::vector<long long>& out) {
    const int n = (int)in.size();
    if ((int)out.size() != n || !in_range(in, 0, std::max(n - 1, 0)) || !in_range(out, 0, std::max(n - 1, 0))) return std::nullopt;
    long long si = 0, so = 0;
    for (int i = 0; i < n; ++i) si += in[i], so += out[i];
    if (si != so) return std::nullopt;
    std::vector<long long> inr = in;
    std::set<std::tuple<long long, long long, int>, std::greater<std::tuple<long long, long long, int>>> S;  // (残りの入次数, 残りの出次数, 頂点)
    for (int i = 0; i < n; ++i) S.emplace(in[i], out[i], i);
    Edges es;
    es.reserve((size_t)so);
    std::vector<std::tuple<long long, long long, int>> tmp;
    for (int v = 0; v < n; ++v) {
        S.erase(std::make_tuple(inr[v], out[v], v));
        tmp.clear();
        for (long long j = 0; j < out[v]; ++j) {
            if (S.empty() || std::get<0>(*S.begin()) == 0) return std::nullopt;
            const auto x = *S.begin();
            S.erase(S.begin());
            es.emplace_back(v, std::get<2>(x));
            --inr[std::get<2>(x)];
            tmp.emplace_back(std::get<0>(x) - 1, std::get<1>(x), std::get<2>(x));
        }
        for (const auto& x : tmp) S.insert(x);
        S.emplace(inr[v], 0, v);
    }
    return es;
}
}  // namespace deg_internal

// 単純無向グラフの次数列か（Erdős–Gallai）
template <class T>
bool is_graphical(const std::vector<T>& d) {
    return deg_internal::graphical(deg_internal::to_ll(d));
}
// 次数列 d の単純無向グラフの辺の一覧（できなければ nullopt）
template <class T>
std::optional<std::vector<std::pair<int, int>>> graph_from_degrees(const std::vector<T>& d) {
    return deg_internal::graph_from(deg_internal::to_ll(d));
}
// 二部グラフ（左の次数 a・右の次数 b）があるか（Gale–Ryser）
template <class T>
bool is_bigraphical(const std::vector<T>& a, const std::vector<T>& b) {
    return deg_internal::bigraphical(deg_internal::to_ll(a), deg_internal::to_ll(b));
}
// 二部グラフの辺の一覧 {左, 右}（できなければ nullopt）
template <class T>
std::optional<std::vector<std::pair<int, int>>> bipartite_from_degrees(const std::vector<T>& a, const std::vector<T>& b) {
    return deg_internal::bigraph_from(deg_internal::to_ll(a), deg_internal::to_ll(b));
}
// 入次数 in・出次数 out の単純有向グラフがあるか（Fulkerson–Chen–Anstee）
template <class T>
bool is_digraphical(const std::vector<T>& in, const std::vector<T>& out) {
    return deg_internal::digraphical(deg_internal::to_ll(in), deg_internal::to_ll(out));
}
// 有向グラフの辺の一覧 {from, to}（できなければ nullopt）
template <class T>
std::optional<std::vector<std::pair<int, int>>> digraph_from_degrees(const std::vector<T>& in, const std::vector<T>& out) {
    return deg_internal::digraph_from(deg_internal::to_ll(in), deg_internal::to_ll(out));
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace deg_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DEG_CHECK(...)                                                                                        \
    do {                                                                                                      \
        if (!(__VA_ARGS__)) {                                                                                 \
            std::cerr << "[graph_degree_sequence] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                     \
        }                                                                                                     \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using Edges = std::vector<std::pair<int, int>>;

// 構成した辺が単純グラフで、次数を数え直すと一致するか
static bool check_undirected(const std::vector<long long>& d, const Edges& es) {
    const int n = (int)d.size();
    std::vector<long long> deg(n, 0);
    std::set<std::pair<int, int>> seen;
    for (const auto& e : es) {
        if (e.first < 0 || e.first >= n || e.second < 0 || e.second >= n || e.first == e.second) return false;
        if (!seen.insert({std::min(e.first, e.second), std::max(e.first, e.second)}).second) return false;
        ++deg[e.first], ++deg[e.second];
    }
    return deg == d;
}
static bool check_bipartite(const std::vector<long long>& a, const std::vector<long long>& b, const Edges& es) {
    std::vector<long long> da(a.size(), 0), db(b.size(), 0);
    std::set<std::pair<int, int>> seen;
    for (const auto& e : es) {
        if (e.first < 0 || e.first >= (int)a.size() || e.second < 0 || e.second >= (int)b.size()) return false;
        if (!seen.insert(e).second) return false;
        ++da[e.first], ++db[e.second];
    }
    return da == a && db == b;
}
static bool check_directed(const std::vector<long long>& in, const std::vector<long long>& out, const Edges& es) {
    const int n = (int)in.size();
    std::vector<long long> di(n, 0), dout(n, 0);
    std::set<std::pair<int, int>> seen;
    for (const auto& e : es) {
        if (e.first < 0 || e.first >= n || e.second < 0 || e.second >= n || e.first == e.second) return false;
        if (!seen.insert(e).second) return false;
        ++dout[e.first], ++di[e.second];
    }
    return di == in && dout == out;
}

// 定義どおりの Erdős–Gallai / Gale–Ryser / Fulkerson–Chen–Anstee（O(N^2)、ソートして定義の式をそのまま計算）
static bool naive_graphical(std::vector<long long> d) {
    const int n = (int)d.size();
    long long sum = 0;
    for (const long long x : d) {
        if (x < 0) return false;
        sum += x;
    }
    if (sum % 2) return false;
    std::sort(d.begin(), d.end(), std::greater<long long>());
    for (int k = 1; k <= n; ++k) {
        long long l = 0, r = (long long)k * (k - 1);
        for (int i = 0; i < k; ++i) l += d[i];
        for (int i = k; i < n; ++i) r += std::min(d[i], (long long)k);
        if (l > r) return false;
    }
    return true;
}
static bool naive_bigraphical(std::vector<long long> a, const std::vector<long long>& b) {
    long long sa = 0, sb = 0;
    for (const long long x : a) {
        if (x < 0) return false;
        sa += x;
    }
    for (const long long x : b) {
        if (x < 0) return false;
        sb += x;
    }
    if (sa != sb) return false;
    std::sort(a.begin(), a.end(), std::greater<long long>());
    for (int k = 1; k <= (int)a.size(); ++k) {
        long long l = 0, r = 0;
        for (int i = 0; i < k; ++i) l += a[i];
        for (const long long x : b) r += std::min(x, (long long)k);
        if (l > r) return false;
    }
    return true;
}
static bool naive_digraphical(const std::vector<long long>& in, const std::vector<long long>& out) {
    const int n = (int)in.size();
    long long si = 0, so = 0;
    for (int i = 0; i < n; ++i) {
        if (in[i] < 0 || out[i] < 0) return false;
        si += in[i], so += out[i];
    }
    if (si != so) return false;
    std::vector<std::pair<long long, long long>> p(n);  // (out, in)
    for (int i = 0; i < n; ++i) p[i] = {out[i], in[i]};
    std::sort(p.begin(), p.end(), std::greater<std::pair<long long, long long>>());
    for (int k = 1; k <= n; ++k) {
        long long l = 0, r = 0;
        for (int i = 0; i < k; ++i) l += p[i].first, r += std::min(p[i].second, (long long)k - 1);
        for (int i = k; i < n; ++i) r += std::min(p[i].second, (long long)k);
        if (l > r) return false;
    }
    return true;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) 無向: N ≤ 6（デバッグでは 5）の全グラフを列挙して、次数列として作れるものを全部求め、全部の次数の組と照合
    for (int n = 0; n <= (TEST_SCALE > 1 ? 6 : 5); ++n) {  // デバッグビルドでは N ≤ 5
        std::vector<std::pair<int, int>> pairs;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) pairs.emplace_back(i, j);
        const int P = (int)pairs.size();
        int pw = 1;
        for (int i = 0; i < n; ++i) pw *= n + 1;  // 各次数を 0〜n（n は範囲外の値）
        std::vector<char> ok(pw, 0);
        for (int mask = 0; mask < (1 << P); ++mask) {
            std::vector<int> deg(n, 0);
            for (int e = 0; e < P; ++e)
                if (mask >> e & 1) ++deg[pairs[e].first], ++deg[pairs[e].second];
            int code = 0;
            for (int i = n - 1; i >= 0; --i) code = code * (n + 1) + deg[i];
            ok[code] = 1;
        }
        for (int code = 0; code < pw; ++code) {
            std::vector<long long> d(n);
            int c = code;
            for (int i = 0; i < n; ++i) d[i] = c % (n + 1), c /= n + 1;
            DEG_CHECK(is_graphical(d) == (bool)ok[code]);
            const auto g = graph_from_degrees(d);
            DEG_CHECK(g.has_value() == (bool)ok[code]);
            if (g) DEG_CHECK(check_undirected(d, *g));
            cases += 3;
        }
    }
    {  // 範囲外・負・int の列
        DEG_CHECK(!is_graphical(std::vector<int>{-1, 1}) && !is_graphical(std::vector<int>{2, 1, 1}) == false);
        DEG_CHECK(is_graphical(std::vector<int>{}) && graph_from_degrees(std::vector<int>{}).has_value() && graph_from_degrees(std::vector<int>{})->empty());
        DEG_CHECK(!is_graphical(std::vector<long long>{1}) && !graph_from_degrees(std::vector<long long>{1}).has_value());
        DEG_CHECK(!is_graphical(std::vector<int>{0, 3, 1, 1}) && !graph_from_degrees(std::vector<int>{0, 3, 1, 1}).has_value());
        cases += 4;
    }
    // (2) 二部: nl, nr ≤ 4（デバッグでは 3）の全グラフ
    const int BM = TEST_SCALE > 1 ? 4 : 3;  // デバッグビルドでは nl, nr ≤ 3
    for (int nl = 0; nl <= BM; ++nl)
        for (int nr = 0; nr <= BM; ++nr) {
            const int P = nl * nr;
            int pwl = 1, pwr = 1;
            for (int i = 0; i < nl; ++i) pwl *= nr + 2;  // 各次数を 0〜nr+1（範囲外の値も含む）
            for (int i = 0; i < nr; ++i) pwr *= nl + 2;
            std::vector<char> ok((size_t)pwl * pwr, 0);
            for (int mask = 0; mask < (1 << P); ++mask) {
                std::vector<int> da(nl, 0), db(nr, 0);
                for (int e = 0; e < P; ++e)
                    if (mask >> e & 1) ++da[e / nr], ++db[e % nr];
                int ca = 0, cb = 0;
                for (int i = nl - 1; i >= 0; --i) ca = ca * (nr + 2) + da[i];
                for (int j = nr - 1; j >= 0; --j) cb = cb * (nl + 2) + db[j];
                ok[(size_t)ca * pwr + cb] = 1;
            }
            for (int ca = 0; ca < pwl; ++ca)
                for (int cb = 0; cb < pwr; ++cb) {
                    std::vector<long long> a(nl), b(nr);
                    int c = ca;
                    for (int i = 0; i < nl; ++i) a[i] = c % (nr + 2), c /= nr + 2;
                    c = cb;
                    for (int j = 0; j < nr; ++j) b[j] = c % (nl + 2), c /= nl + 2;
                    const bool want = ok[(size_t)ca * pwr + cb];
                    DEG_CHECK(is_bigraphical(a, b) == want);
                    const auto g = bipartite_from_degrees(a, b);
                    DEG_CHECK(g.has_value() == want);
                    if (g) DEG_CHECK(check_bipartite(a, b, *g));
                    cases += 3;
                }
        }
    // (3) 有向: N ≤ 4（デバッグでは 3）の全有向グラフ（辺 u → v は N(N−1) 通り）
    for (int n = 0; n <= (TEST_SCALE > 1 ? 4 : 3); ++n) {  // デバッグビルドでは N ≤ 3
        std::vector<std::pair<int, int>> arcs;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (i != j) arcs.emplace_back(i, j);
        const int P = (int)arcs.size();
        int pw = 1;
        for (int i = 0; i < 2 * n; ++i) pw *= n + 1;
        std::vector<char> ok(pw, 0);
        for (int mask = 0; mask < (1 << P); ++mask) {
            std::vector<int> deg(2 * n, 0);  // 0..n−1: 入次数、n..2n−1: 出次数
            for (int e = 0; e < P; ++e)
                if (mask >> e & 1) ++deg[arcs[e].second], ++deg[n + arcs[e].first];
            int code = 0;
            for (int i = 2 * n - 1; i >= 0; --i) code = code * (n + 1) + deg[i];
            ok[code] = 1;
        }
        for (int code = 0; code < pw; ++code) {
            std::vector<long long> in(n), out(n);
            int c = code;
            for (int i = 0; i < n; ++i) in[i] = c % (n + 1), c /= n + 1;
            for (int i = 0; i < n; ++i) out[i] = c % (n + 1), c /= n + 1;
            const bool want = ok[code];
            DEG_CHECK(is_digraphical(in, out) == want);
            const auto g = digraph_from_degrees(in, out);
            DEG_CHECK(g.has_value() == want);
            if (g) DEG_CHECK(check_directed(in, out, *g));
            cases += 3;
        }
    }
    if (TEST_SCALE > 1) {  // N = 5 の有向グラフ（2^20 通り）は最適化ビルドのときだけ
        const int n = 5, P = 20;
        std::vector<std::pair<int, int>> arcs;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (i != j) arcs.emplace_back(i, j);
        int pw = 1;
        for (int i = 0; i < 2 * n; ++i) pw *= n + 1;
        std::vector<char> ok(pw, 0);
        for (int mask = 0; mask < (1 << P); ++mask) {
            std::vector<int> deg(2 * n, 0);
            for (int e = 0; e < P; ++e)
                if (mask >> e & 1) ++deg[arcs[e].second], ++deg[n + arcs[e].first];
            int code = 0;
            for (int i = 2 * n - 1; i >= 0; --i) code = code * (n + 1) + deg[i];
            ok[code] = 1;
        }
        for (int it = 0; it < 300000; ++it) {
            const int code = (int)rnd(rng, 0, pw - 1);
            std::vector<long long> in(n), out(n);
            int c = code;
            for (int i = 0; i < n; ++i) in[i] = c % (n + 1), c /= n + 1;
            for (int i = 0; i < n; ++i) out[i] = c % (n + 1), c /= n + 1;
            const bool want = ok[code];
            DEG_CHECK(is_digraphical(in, out) == want);
            const auto g = digraph_from_degrees(in, out);
            DEG_CHECK(g.has_value() == want);
            if (g) DEG_CHECK(check_directed(in, out, *g));
            cases += 3;
        }
    }
    // (4) 大きめ: 本物のグラフの次数列（必ず作れる）を少し変えたもの（作れたり作れなかったり）を、定義どおりの判定・構成の成否と照合
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, it % 10 == 0 ? 40 : 12);
        const int m = (int)rnd(rng, 0, n * (n - 1) / 2);
        std::vector<long long> d(n, 0), in(n, 0), out(n, 0), a(n, 0), b(n, 0);
        for (int i = 0; i < m; ++i) {
            const int u = (int)rnd(rng, 0, n - 1), v = (int)rnd(rng, 0, n - 1);
            if (u != v) ++d[u], ++d[v], ++out[u], ++in[v];  // 多重辺になることもある（多重グラフの次数列 → 作れないこともある）
            ++a[u], ++b[v];
        }
        for (int t = 0; t < 2; ++t) {
            auto d2 = d, in2 = in, out2 = out, a2 = a, b2 = b;
            if (t == 1) {
                d2[rnd(rng, 0, n - 1)] += rnd(rng, -1, 1), d2[rnd(rng, 0, n - 1)] += rnd(rng, -1, 1);
                in2[rnd(rng, 0, n - 1)] += rnd(rng, -1, 1), out2[rnd(rng, 0, n - 1)] += rnd(rng, -1, 1);
                a2[rnd(rng, 0, n - 1)] += rnd(rng, -1, 1), b2[rnd(rng, 0, n - 1)] += rnd(rng, -1, 1);
            }
            const bool g1 = naive_graphical(d2) && *std::max_element(d2.begin(), d2.end()) <= n - 1;
            DEG_CHECK(is_graphical(d2) == g1);
            const auto e1 = graph_from_degrees(d2);
            DEG_CHECK(e1.has_value() == g1);
            if (e1) DEG_CHECK(check_undirected(d2, *e1));
            const bool g2 = naive_bigraphical(a2, b2) && *std::max_element(a2.begin(), a2.end()) <= n && *std::max_element(b2.begin(), b2.end()) <= n;
            DEG_CHECK(is_bigraphical(a2, b2) == g2);
            const auto e2 = bipartite_from_degrees(a2, b2);
            DEG_CHECK(e2.has_value() == g2);
            if (e2) DEG_CHECK(check_bipartite(a2, b2, *e2));
            const bool g3 = naive_digraphical(in2, out2) && *std::max_element(in2.begin(), in2.end()) <= n - 1 && *std::max_element(out2.begin(), out2.end()) <= n - 1;
            DEG_CHECK(is_digraphical(in2, out2) == g3);
            const auto e3 = digraph_from_degrees(in2, out2);
            DEG_CHECK(e3.has_value() == g3);
            if (e3) DEG_CHECK(check_directed(in2, out2, *e3));
            cases += 9;
        }
    }
    // (5) 単純グラフから取った次数列は必ず作れる（作れるほうの検査を多めに）
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 30);
        std::vector<long long> d(n, 0), in(n, 0), out(n, 0), a(n, 0), b(n, 0);
        const int pr = (int)rnd(rng, 0, 100);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                if (i < j && rnd(rng, 0, 99) < pr) ++d[i], ++d[j];
                if (i != j && rnd(rng, 0, 99) < pr) ++out[i], ++in[j];
                if (rnd(rng, 0, 99) < pr) ++a[i], ++b[j];
            }
        DEG_CHECK(is_graphical(d));
        const auto e1 = graph_from_degrees(d);
        DEG_CHECK(e1.has_value() && check_undirected(d, *e1));
        DEG_CHECK(is_digraphical(in, out));
        const auto e3 = digraph_from_degrees(in, out);
        DEG_CHECK(e3.has_value() && check_directed(in, out, *e3));
        DEG_CHECK(is_bigraphical(a, b));
        const auto e2 = bipartite_from_degrees(a, b);
        DEG_CHECK(e2.has_value() && check_bipartite(a, b, *e2));
        cases += 6;
    }
    std::cout << "[graph_degree_sequence] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[graph_degree_sequence] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int n = TEST_SCALE == 1 ? 500 : 200000;  // デバッグビルドの priority_queue は操作ごとに O(サイズ) の検査をするので小さく
    {  // 次数 1〜20 のランダムな列（合計を偶数にする）
        std::vector<long long> d(n);
        long long sum = 0;
        for (auto& x : d) x = rnd(rng, 1, 20), sum += x;
        if (sum % 2) ++d[0];
        const auto t0 = std::chrono::steady_clock::now();
        const bool ok = is_graphical(d);
        const long long ms1 = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto g = graph_from_degrees(d);
        std::cout << "[graph_degree_sequence] benchmark: 無向 N = " << n << " (M = " << (g ? g->size() : 0) << ") is_graphical " << ms1 << " ms / graph_from_degrees " << elapsed_ms(t1) << " ms  (" << ok << ")\n";
    }
    {  // 二部（左右 N / 2、次数 10）
        const int h = n / 2;
        std::vector<long long> a(h, 10), b(h, 10);
        const auto t0 = std::chrono::steady_clock::now();
        const bool ok = is_bigraphical(a, b);
        const long long ms1 = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto g = bipartite_from_degrees(a, b);
        std::cout << "[graph_degree_sequence] benchmark: 二部 左右 " << h << " (M = " << (g ? g->size() : 0) << ") is_bigraphical " << ms1 << " ms / bipartite_from_degrees " << elapsed_ms(t1) << " ms  (" << ok << ")\n";
    }
    {  // 有向（入次数・出次数とも 1〜10 で合計を合わせる）
        const int h = n / 2;
        std::vector<long long> in(h), out(h);
        long long si = 0, so = 0;
        for (int i = 0; i < h; ++i) in[i] = rnd(rng, 1, 10), out[i] = rnd(rng, 1, 10), si += in[i], so += out[i];
        for (int i = 0; si < so; i = (i + 1) % h)
            if (in[i] < 10) ++in[i], ++si;
        for (int i = 0; so < si; i = (i + 1) % h)
            if (out[i] < 10) ++out[i], ++so;
        const auto t0 = std::chrono::steady_clock::now();
        const bool ok = is_digraphical(in, out);
        const long long ms1 = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        const auto g = digraph_from_degrees(in, out);
        std::cout << "[graph_degree_sequence] benchmark: 有向 N = " << h << " (M = " << (g ? g->size() : 0) << ") is_digraphical " << ms1 << " ms / digraph_from_degrees " << elapsed_ms(t1) << " ms  (" << ok << ")\n";
    }
}

}  // namespace deg_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace deg_demo {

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
#define SHOW(expr, comment) deg_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    deg_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("次数列から作れるグラフ（graph_degree_sequence） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  is_graphical(d) / graph_from_degrees(d) / is_bigraphical(a, b) / bipartite_from_degrees(a, b)\n"
              << "  is_digraphical(in, out) / digraph_from_degrees(in, out)\n";

    api("【1】 is_graphical(d) / graph_from_degrees(d)", "bool / optional<vector<pair<int,int>>>", "d が単純無向グラフの次数列か（Erdős–Gallai）/ そのグラフの辺の一覧（Havel–Hakimi）", "O(N log N) / O((N + M) log N)");
    RUN(std::vector<int> d1 = {3, 3, 2, 2, 2});
    SHOW(is_graphical(d1), "作れる");
    SHOW(graph_from_degrees(d1), "辺の一覧");
    RUN(std::vector<int> d2 = {3, 3, 3, 1});
    SHOW(is_graphical(d2), "3 本ずつの 3 点が互いにつながると残り 1 点に 3 本つながらない");
    SHOW(graph_from_degrees(d2), "作れなければ nullopt");
    RUN(std::vector<int> d3 = {1, 1, 1});
    SHOW(is_graphical(d3), "合計が奇数");

    api("【2】 is_bigraphical(a, b) / bipartite_from_degrees(a, b)", "bool / optional<vector<pair<int,int>>>", "左の次数 a・右の次数 b の二部グラフがあるか（Gale–Ryser）/ その辺の一覧 {左, 右}", "O(N log N) / O((N + M) log N)");
    RUN(std::vector<int> a = {2, 2, 1}; std::vector<int> b = {3, 1, 1});
    SHOW(is_bigraphical(a, b), "左 3 点・右 3 点");
    SHOW(bipartite_from_degrees(a, b), "辺の一覧 {左, 右}");
    RUN(std::vector<int> b2 = {2, 2, 1});
    SHOW(is_bigraphical(a, b2), "a = [2,2,1], b = [2,2,1] も作れる");
    RUN(std::vector<int> a3 = {3, 3}; std::vector<int> b3 = {2, 2, 1, 1});
    SHOW(is_bigraphical(a3, b3), "右の次数 2 の頂点が 2 つ、左は 2 点しかなく 3 本ずつ出す → 作れない");

    api("【3】 is_digraphical(in, out) / digraph_from_degrees(in, out)", "bool / optional<vector<pair<int,int>>>", "入次数 in・出次数 out の単純有向グラフがあるか（Fulkerson–Chen–Anstee）/ その辺の一覧 {from, to}", "O(N log N) / O((N + M) log N)");
    RUN(std::vector<int> in = {1, 2, 1}; std::vector<int> out = {2, 1, 1});
    SHOW(is_digraphical(in, out), "作れる");
    SHOW(digraph_from_degrees(in, out), "辺の一覧 {from, to}");
    RUN(std::vector<int> in2 = {2, 0, 0}; std::vector<int> out2 = {0, 1, 1});
    SHOW(is_digraphical(in2, out2), "頂点 0 に 2 本入る");
    RUN(std::vector<int> in3 = {2, 0, 0}; std::vector<int> out3 = {2, 0, 0});
    SHOW(is_digraphical(in3, out3), "頂点 0 から出て頂点 0 に入る（自己ループ）しかない → 作れない");
}

}  // namespace deg_demo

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
    deg_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    deg_test::benchmark();    // 速度計測
    deg_demo::demo();         // 使い方デモ
    return 0;
}

