// =============================================================================
//  分数計画法（Σa / Σb の最大・最小：二分探索版・Dinkelbach 法・K 個選ぶ・DAG 上のパス・全域木）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  「選び方 x を決めて Σa(x) / Σb(x) を最大（最小）にしたい（b > 0）」を扱う。比 λ を決めると
//  「Σ(a − λ b) を最大にする選び方」が簡単に解ける（上位 K 個・DAG の最長路・最小全域木など）ことが多いので、それを使う。
//    ・二分探索版 : 「比が x 以上にできるか」を判定する関数 check(x) を渡す。実数で答える（反復回数 100 で十分）
//    ・Dinkelbach 版 : λ を決めたときの最適解 (Σa, Σb) を返す関数 solve(λ) を渡す。λ ← Σa/Σb と更新して繰り返す。
//      通常 数回〜十数回で止まる。答えは整数の分数 num/den（約分なし）で正確に返る（比べるのは __int128 の掛け算）
//    例: ABC034 D（食塩水：N 個から K 個選んで濃度最大）、ABC324 F（DAG の 1 → N パスで Σb / Σc 最大）
//
//  機能一覧（FractionalResult: num, den, ids, value() = num/den を double で / value_ld() は long double）  計算量
//    fractional_max_binary<T>(lo, hi, check, iter = 100)  比 ≥ x にできるか check(x) → 最大の比（T = double / long double）  O(iter × check)
//    fractional_min_binary<T>(lo, hi, check, iter = 100)  比 ≤ x にできるか check(x) → 最小の比                          O(iter × check)
//    fractional_max_dinkelbach(solve, λ0 = 0)             solve(long double λ) が Σ(a − λb) を最大にする解の (Σa, Σb) を返す → 最大の比  O(反復 × solve)
//    fractional_min_dinkelbach(solve, λ0 = 0)             solve(λ) が Σ(a − λb) を最小にする解の (Σa, Σb) を返す → 最小の比
//    fractional_max_dinkelbach_frac(solve, p0 = 0, q0 = 1)  solve(p, q) が Σ(a q − b p)（λ = p/q）を最大にする解の (Σa, Σb) を返す（λ を整数の分数で受け取る。誤差なし）
//    fractional_min_dinkelbach_frac(solve, p0 = 0, q0 = 1)  同じく最小にする解を返す
//    max_ratio_select_k(a, b, k) / min_ratio_select_k     N 個から K 個選んで Σa/Σb 最大 / 最小（整数。b[i] ≥ 1）。ids = 選んだ添字（昇順）  O(N × 反復)
//    max_ratio_select_k_real<T>(a, b, k) / min_..._real   実数（T = double / long double）版。比の値 T を返す（b[i] > 0）               O(N × 反復)
//    max_ratio_path_dag(n, edges, s, t) / min_ratio_path_dag   DAG 上の s → t パスで Σb / Σc 最大 / 最小。edges = (u, v, b, c)（c ≥ 1）。
//                                                         ids = 使った辺の添字（s から順）。t に着けない・s == t なら nullopt。DAG でなければ例外   O((n + m) × 反復)
//    max_ratio_spanning_tree(n, edges) / min_ratio_spanning_tree   全域木で Σa / Σb 最大 / 最小。edges = (u, v, a, b)（b ≥ 1）。
//                                                         ids = 使った辺の添字（昇順）。連結でない・n < 2 なら nullopt                  O(m log m × 反復)
//
//  注意: 二分探索版は lo ≤ 答え ≤ hi になる範囲を渡す（精度は double で相対 1e-12 程度。check の中の計算誤差がそのまま乗る）。
//        Dinkelbach 版・応用版は a, b, c の和が long long に収まること（掛け算は __int128）。b（分母側）は正にする。
//        反復回数の上限は 200（超えたらそこまでの最良を返す）。ids は solve が返さない generic 版では空
//  速さの目安: N = 2×10^5 で max_ratio_select_k（K = N/2）約 0.05 秒（実数版は 約 0.03 秒）、二分探索 100 回（check は K 個選ぶ）約 0.3 秒、
//              max_ratio_path_dag（m = 2N）約 0.5 秒、min_ratio_spanning_tree（n = 2×10^5・m = 4×10^5）約 1.0 秒（辺を毎回ソートするため遅め）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    frac_test::random_test()  … 全探索（部分集合・全パス・全部の全域木）との突き合わせ
//    frac_test::benchmark()    … 速度計測
//    frac_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct FractionalResult {
    long long num = 0, den = 1;  // 比 = num / den（約分しない）
    std::vector<int> ids;        // 選んだもの（応用版のみ）
    double value() const { return (double)num / (double)den; }
    long double value_ld() const { return (long double)num / (long double)den; }
};

// ---------- 二分探索版 ----------
// check(x) = 「比 ≥ x にできるか」（単調）。最大の比を返す
template <class T, class F>
T fractional_max_binary(T lo, T hi, F check, int iter = 100) {
    for (int i = 0; i < iter; ++i) {
        const T mid = lo + (hi - lo) / 2;
        if (!(mid > lo) || !(mid < hi)) break;
        if (check(mid)) lo = mid;
        else hi = mid;
    }
    return lo + (hi - lo) / 2;
}
// check(x) = 「比 ≤ x にできるか」（単調）。最小の比を返す
template <class T, class F>
T fractional_min_binary(T lo, T hi, F check, int iter = 100) {
    for (int i = 0; i < iter; ++i) {
        const T mid = lo + (hi - lo) / 2;
        if (!(mid > lo) || !(mid < hi)) break;
        if (check(mid)) hi = mid;
        else lo = mid;
    }
    return lo + (hi - lo) / 2;
}

namespace frac_internal {
using ll = long long;
using i128 = __int128;

// 新しい比が今より良い（最大化なら大きい）か。分母は正
inline bool better(ll n2, ll d2, ll n1, ll d1, bool maximize) {
    const i128 l = (i128)n2 * d1, r = (i128)n1 * d2;
    return maximize ? l > r : l < r;
}
// 今の解 cur から、next(cur) = 「λ = cur の比 のときの最適解」を繰り返し、改善しなくなったら止める
template <class Next>
FractionalResult dinkelbach(FractionalResult cur, Next next, bool maximize, int max_iter) {
    if (cur.den <= 0) throw std::invalid_argument("fractional: denominator must be positive");
    for (int it = 0; it < max_iter; ++it) {
        FractionalResult nx = next(cur);
        if (nx.den <= 0) throw std::invalid_argument("fractional: denominator must be positive");
        if (!better(nx.num, nx.den, cur.num, cur.den, maximize)) break;
        cur = std::move(nx);
    }
    return cur;
}
template <class P>
FractionalResult from_pair(const P& p) {
    FractionalResult r;
    r.num = (ll)p.first, r.den = (ll)p.second;
    return r;
}
struct Dsu {
    std::vector<int> p;
    explicit Dsu(int n) : p((size_t)n) { std::iota(p.begin(), p.end(), 0); }
    void reset() { std::iota(p.begin(), p.end(), 0); }
    int find(int x) {
        while (p[(size_t)x] != x) p[(size_t)x] = p[(size_t)p[(size_t)x]], x = p[(size_t)x];
        return x;
    }
    bool unite(int a, int b) {
        a = find(a), b = find(b);
        if (a == b) return false;
        p[(size_t)a] = b;
        return true;
    }
};
}  // namespace frac_internal

// ---------- Dinkelbach 法 ----------
// solve(λ) → (Σa, Σb)：Σ(a − λb) を最大にする解の値。λ0 は最初の λ（どんな値でも可）
template <class F>
FractionalResult fractional_max_dinkelbach(F solve, long double lambda0 = 0, int max_iter = 200) {
    return frac_internal::dinkelbach(
        frac_internal::from_pair(solve(lambda0)),
        [&](const FractionalResult& c) { return frac_internal::from_pair(solve((long double)c.num / (long double)c.den)); }, true, max_iter);
}
template <class F>
FractionalResult fractional_min_dinkelbach(F solve, long double lambda0 = 0, int max_iter = 200) {
    return frac_internal::dinkelbach(
        frac_internal::from_pair(solve(lambda0)),
        [&](const FractionalResult& c) { return frac_internal::from_pair(solve((long double)c.num / (long double)c.den)); }, false, max_iter);
}
// solve(p, q) → (Σa, Σb)：λ = p/q として Σ(a q − b p) を最大（最小）にする解。λ を整数の分数で受け取るので誤差がない
template <class F>
FractionalResult fractional_max_dinkelbach_frac(F solve, long long p0 = 0, long long q0 = 1, int max_iter = 200) {
    return frac_internal::dinkelbach(
        frac_internal::from_pair(solve(p0, q0)), [&](const FractionalResult& c) { return frac_internal::from_pair(solve(c.num, c.den)); }, true, max_iter);
}
template <class F>
FractionalResult fractional_min_dinkelbach_frac(F solve, long long p0 = 0, long long q0 = 1, int max_iter = 200) {
    return frac_internal::dinkelbach(
        frac_internal::from_pair(solve(p0, q0)), [&](const FractionalResult& c) { return frac_internal::from_pair(solve(c.num, c.den)); }, false, max_iter);
}

// ---------- N 個から K 個選んで Σa / Σb ----------
namespace frac_internal {
inline FractionalResult select_k(const std::vector<ll>& a, const std::vector<ll>& b, int k, bool maximize) {
    const int n = (int)a.size();
    if ((int)b.size() != n || k < 1 || k > n) throw std::invalid_argument("select_k: need 1 <= k <= n and |a| == |b|");
    for (ll x : b)
        if (x <= 0) throw std::invalid_argument("select_k: b[i] >= 1 required");
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::vector<i128> key((size_t)n);
    auto solve = [&](ll p, ll q) {  // key = a q − b p（最小化のときは符号を反転）が大きい上位 k 個
        for (int i = 0; i < n; ++i) {
            const i128 v = (i128)a[(size_t)i] * q - (i128)b[(size_t)i] * p;
            key[(size_t)i] = maximize ? v : -v;
        }
        if (k < n) std::nth_element(idx.begin(), idx.begin() + k, idx.end(), [&](int x, int y) { return key[(size_t)x] > key[(size_t)y]; });
        ll sa = 0, sb = 0;
        for (int i = 0; i < k; ++i) sa += a[(size_t)idx[(size_t)i]], sb += b[(size_t)idx[(size_t)i]];
        FractionalResult r;
        r.num = sa, r.den = sb;
        r.ids.assign(idx.begin(), idx.begin() + k);
        return r;
    };
    FractionalResult res = dinkelbach(solve(0, 1), [&](const FractionalResult& c) { return solve(c.num, c.den); }, maximize, 200);
    std::sort(res.ids.begin(), res.ids.end());
    return res;
}
template <class T>
T select_k_real(const std::vector<T>& a, const std::vector<T>& b, int k, bool maximize, int max_iter) {
    const int n = (int)a.size();
    if ((int)b.size() != n || k < 1 || k > n) throw std::invalid_argument("select_k_real: need 1 <= k <= n and |a| == |b|");
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::vector<T> key((size_t)n);
    auto solve = [&](T lam) {
        for (int i = 0; i < n; ++i) key[(size_t)i] = maximize ? a[(size_t)i] - lam * b[(size_t)i] : lam * b[(size_t)i] - a[(size_t)i];
        if (k < n) std::nth_element(idx.begin(), idx.begin() + k, idx.end(), [&](int x, int y) { return key[(size_t)x] > key[(size_t)y]; });
        T sa = 0, sb = 0;
        for (int i = 0; i < k; ++i) sa += a[(size_t)idx[(size_t)i]], sb += b[(size_t)idx[(size_t)i]];
        return sa / sb;
    };
    T lam = solve(0);
    for (int it = 0; it < max_iter; ++it) {
        const T nx = solve(lam);
        if (!(maximize ? nx > lam : nx < lam)) break;
        lam = nx;
    }
    return lam;
}
}  // namespace frac_internal
inline FractionalResult max_ratio_select_k(const std::vector<long long>& a, const std::vector<long long>& b, int k) { return frac_internal::select_k(a, b, k, true); }
inline FractionalResult min_ratio_select_k(const std::vector<long long>& a, const std::vector<long long>& b, int k) { return frac_internal::select_k(a, b, k, false); }
template <class T>
T max_ratio_select_k_real(const std::vector<T>& a, const std::vector<T>& b, int k, int max_iter = 100) { return frac_internal::select_k_real<T>(a, b, k, true, max_iter); }
template <class T>
T min_ratio_select_k_real(const std::vector<T>& a, const std::vector<T>& b, int k, int max_iter = 100) { return frac_internal::select_k_real<T>(a, b, k, false, max_iter); }

// ---------- DAG 上の s → t パスで Σb / Σc ----------
namespace frac_internal {
inline std::optional<FractionalResult> path_dag(int n, const std::vector<std::tuple<int, int, ll, ll>>& edges, int s, int t, bool maximize) {
    const int m = (int)edges.size();
    if (n < 1 || s < 0 || s >= n || t < 0 || t >= n) throw std::invalid_argument("path_dag: vertex out of range");
    std::vector<int> start((size_t)n + 1, 0), eid((size_t)m);
    for (int i = 0; i < m; ++i) {
        const int u = std::get<0>(edges[(size_t)i]), v = std::get<1>(edges[(size_t)i]);
        if (u < 0 || u >= n || v < 0 || v >= n) throw std::invalid_argument("path_dag: vertex out of range");
        if (std::get<3>(edges[(size_t)i]) <= 0) throw std::invalid_argument("path_dag: c >= 1 required");
        ++start[(size_t)u + 1];
    }
    for (int i = 0; i < n; ++i) start[(size_t)i + 1] += start[(size_t)i];
    {
        std::vector<int> pos(start.begin(), start.end() - 1);
        for (int i = 0; i < m; ++i) eid[(size_t)pos[(size_t)std::get<0>(edges[(size_t)i])]++] = i;
    }
    std::vector<int> order, indeg((size_t)n, 0);  // トポロジカル順
    order.reserve((size_t)n);
    for (int i = 0; i < m; ++i) ++indeg[(size_t)std::get<1>(edges[(size_t)i])];
    for (int v = 0; v < n; ++v)
        if (indeg[(size_t)v] == 0) order.push_back(v);
    for (size_t h = 0; h < order.size(); ++h) {
        const int v = order[h];
        for (int j = start[(size_t)v]; j < start[(size_t)v + 1]; ++j)
            if (--indeg[(size_t)std::get<1>(edges[(size_t)eid[(size_t)j]])] == 0) order.push_back(std::get<1>(edges[(size_t)eid[(size_t)j]]));
    }
    if ((int)order.size() != n) throw std::invalid_argument("path_dag: graph is not a DAG");
    if (s == t) return std::nullopt;
    std::vector<char> reach((size_t)n, 0);  // s から行ける頂点だけをトポロジカル順に並べる
    reach[(size_t)s] = 1;
    std::vector<int> ord;
    for (int v : order) {
        if (!reach[(size_t)v]) continue;
        ord.push_back(v);
        for (int j = start[(size_t)v]; j < start[(size_t)v + 1]; ++j) reach[(size_t)std::get<1>(edges[(size_t)eid[(size_t)j]])] = 1;
    }
    if (!reach[(size_t)t]) return std::nullopt;
    std::vector<i128> val((size_t)n);
    std::vector<ll> sb((size_t)n), sc((size_t)n);
    std::vector<int> pe((size_t)n);
    std::vector<char> has((size_t)n);
    auto solve = [&](ll p, ll q) {
        for (int v : ord) has[(size_t)v] = 0;
        has[(size_t)s] = 1, val[(size_t)s] = 0, sb[(size_t)s] = sc[(size_t)s] = 0;
        for (int v : ord) {
            if (!has[(size_t)v]) continue;
            for (int j = start[(size_t)v]; j < start[(size_t)v + 1]; ++j) {
                const int e = eid[(size_t)j];
                const int to = std::get<1>(edges[(size_t)e]);
                const ll b = std::get<2>(edges[(size_t)e]), c = std::get<3>(edges[(size_t)e]);
                const i128 w = (i128)b * q - (i128)c * p;
                const i128 cand = val[(size_t)v] + (maximize ? w : -w);
                if (!has[(size_t)to] || cand > val[(size_t)to]) has[(size_t)to] = 1, val[(size_t)to] = cand, sb[(size_t)to] = sb[(size_t)v] + b, sc[(size_t)to] = sc[(size_t)v] + c, pe[(size_t)to] = e;
            }
        }
        FractionalResult r;
        r.num = sb[(size_t)t], r.den = sc[(size_t)t];
        r.ids.clear();
        for (int v = t; v != s; v = std::get<0>(edges[(size_t)pe[(size_t)v]])) r.ids.push_back(pe[(size_t)v]);
        std::reverse(r.ids.begin(), r.ids.end());
        return r;
    };
    return dinkelbach(solve(0, 1), [&](const FractionalResult& c) { return solve(c.num, c.den); }, maximize, 200);
}
}  // namespace frac_internal
inline std::optional<FractionalResult> max_ratio_path_dag(int n, const std::vector<std::tuple<int, int, long long, long long>>& edges, int s, int t) {
    return frac_internal::path_dag(n, edges, s, t, true);
}
inline std::optional<FractionalResult> min_ratio_path_dag(int n, const std::vector<std::tuple<int, int, long long, long long>>& edges, int s, int t) {
    return frac_internal::path_dag(n, edges, s, t, false);
}

// ---------- 全域木で Σa / Σb ----------
namespace frac_internal {
inline std::optional<FractionalResult> spanning_tree(int n, const std::vector<std::tuple<int, int, ll, ll>>& edges, bool maximize) {
    const int m = (int)edges.size();
    if (n < 2) return std::nullopt;
    Dsu d(n);
    int comps = n;
    for (int i = 0; i < m; ++i) {
        const int u = std::get<0>(edges[(size_t)i]), v = std::get<1>(edges[(size_t)i]);
        if (u < 0 || u >= n || v < 0 || v >= n) throw std::invalid_argument("spanning_tree: vertex out of range");
        if (std::get<3>(edges[(size_t)i]) <= 0) throw std::invalid_argument("spanning_tree: b >= 1 required");
        if (d.unite(u, v)) --comps;
    }
    if (comps != 1) return std::nullopt;
    std::vector<int> idx((size_t)m);
    std::iota(idx.begin(), idx.end(), 0);
    std::vector<i128> key((size_t)m);
    auto solve = [&](ll p, ll q) {  // key = a q − b p が小さい（最大化のときは大きい）順に Kruskal
        for (int i = 0; i < m; ++i) {
            const i128 v = (i128)std::get<2>(edges[(size_t)i]) * q - (i128)std::get<3>(edges[(size_t)i]) * p;
            key[(size_t)i] = maximize ? -v : v;
        }
        std::sort(idx.begin(), idx.end(), [&](int x, int y) { return key[(size_t)x] < key[(size_t)y]; });
        d.reset();
        FractionalResult r;
        r.num = 0, r.den = 0;
        for (int i : idx) {
            if (!d.unite(std::get<0>(edges[(size_t)i]), std::get<1>(edges[(size_t)i]))) continue;
            r.num += std::get<2>(edges[(size_t)i]), r.den += std::get<3>(edges[(size_t)i]), r.ids.push_back(i);
            if ((int)r.ids.size() == n - 1) break;
        }
        return r;
    };
    FractionalResult res = dinkelbach(solve(0, 1), [&](const FractionalResult& c) { return solve(c.num, c.den); }, maximize, 200);
    std::sort(res.ids.begin(), res.ids.end());
    return res;
}
}  // namespace frac_internal
inline std::optional<FractionalResult> max_ratio_spanning_tree(int n, const std::vector<std::tuple<int, int, long long, long long>>& edges) {
    return frac_internal::spanning_tree(n, edges, true);
}
inline std::optional<FractionalResult> min_ratio_spanning_tree(int n, const std::vector<std::tuple<int, int, long long, long long>>& edges) {
    return frac_internal::spanning_tree(n, edges, false);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace frac_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define FR_CHECK(...)                                                                                          \
    do {                                                                                                       \
        if (!(__VA_ARGS__)) {                                                                                  \
            std::cerr << "[search_fractional_programming] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                      \
        }                                                                                                      \
    } while (0)

using ll = long long;
using i128 = __int128;
using Edges4 = std::vector<std::tuple<int, int, ll, ll>>;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}
static long long g_cases = 0;

template <class F>
static bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}
// 分数 n1/d1 と n2/d2 が等しいか（分母は正）
static bool same_frac(ll n1, ll d1, ll n2, ll d2) { return (i128)n1 * d2 == (i128)n2 * d1; }
static bool frac_less(ll n1, ll d1, ll n2, ll d2) { return (i128)n1 * d2 < (i128)n2 * d1; }

// ---- 愚直解 ----
struct Best {
    bool found = false;
    ll num = 0, den = 1;
    void update(ll n, ll d, bool maximize) {
        if (!found || (maximize ? frac_less(num, den, n, d) : frac_less(n, d, num, den))) found = true, num = n, den = d;
    }
};
// N 個から K 個: 全部の部分集合
static Best brute_select_k(const std::vector<ll>& a, const std::vector<ll>& b, int k, bool maximize) {
    const int n = (int)a.size();
    Best best;
    for (int mask = 0; mask < (1 << n); ++mask) {
        if (__builtin_popcount((unsigned)mask) != k) continue;
        ll sa = 0, sb = 0;
        for (int i = 0; i < n; ++i)
            if (mask >> i & 1) sa += a[(size_t)i], sb += b[(size_t)i];
        best.update(sa, sb, maximize);
    }
    return best;
}
// DAG: s → t の全パスを DFS で列挙
static void brute_dfs(int v, int t, const Edges4& e, std::vector<char>& used_v, ll sb, ll sc, bool maximize, Best& best, int depth) {
    if (v == t) {
        if (depth > 0) best.update(sb, sc, maximize);
        return;
    }
    for (const auto& x : e)
        if (std::get<0>(x) == v) brute_dfs(std::get<1>(x), t, e, used_v, sb + std::get<2>(x), sc + std::get<3>(x), maximize, best, depth + 1);
}
// 全域木: 辺の (n−1) 個の組を全部試す
static Best brute_spanning(int n, const Edges4& e, bool maximize) {
    const int m = (int)e.size();
    Best best;
    for (int mask = 0; mask < (1 << m); ++mask) {
        if (__builtin_popcount((unsigned)mask) != n - 1) continue;
        std::vector<int> p((size_t)n);
        std::iota(p.begin(), p.end(), 0);
        auto find = [&](int x) {
            while (p[(size_t)x] != x) x = p[(size_t)x];
            return x;
        };
        bool ok = true;
        ll sa = 0, sb = 0;
        for (int i = 0; i < m && ok; ++i) {
            if (!(mask >> i & 1)) continue;
            const int x = find(std::get<0>(e[(size_t)i])), y = find(std::get<1>(e[(size_t)i]));
            if (x == y) ok = false;
            else p[(size_t)x] = y, sa += std::get<2>(e[(size_t)i]), sb += std::get<3>(e[(size_t)i]);
        }
        if (ok) best.update(sa, sb, maximize);
    }
    return best;
}

static void random_test() {
    const int S = TEST_SCALE;
    std::mt19937_64 rng(20261118);

    // ---- N 個から K 個（整数・正確）、二分探索版、Dinkelbach 版（generic）----
    for (int it = 0; it < 300 * S; ++it) {
        const int n = (int)rnd(rng, 1, 9);
        const ll amax = it % 3 == 0 ? 1 : 10;  // 全部同じ値の境界も
        std::vector<ll> a((size_t)n), b((size_t)n);
        for (int i = 0; i < n; ++i) a[(size_t)i] = rnd(rng, -amax, amax), b[(size_t)i] = it % 5 == 0 ? 3 : rnd(rng, 1, 10);
        const int k = (int)rnd(rng, 1, n);
        for (bool maximize : {true, false}) {
            const Best br = brute_select_k(a, b, k, maximize);
            const FractionalResult r = maximize ? max_ratio_select_k(a, b, k) : min_ratio_select_k(a, b, k);
            FR_CHECK(same_frac(r.num, r.den, br.num, br.den));
            FR_CHECK((int)r.ids.size() == k && std::is_sorted(r.ids.begin(), r.ids.end()) && std::adjacent_find(r.ids.begin(), r.ids.end()) == r.ids.end());
            ll sa = 0, sb = 0;
            for (int i : r.ids) {
                FR_CHECK(0 <= i && i < n);
                sa += a[(size_t)i], sb += b[(size_t)i];
            }
            FR_CHECK(sa == r.num && sb == r.den);
            FR_CHECK(std::abs(r.value() - (double)br.num / (double)br.den) < 1e-12);
            const double truth = (double)br.num / (double)br.den;

            // 二分探索版（double / long double）
            auto check = [&](auto x) {  // 比 ≥ x（最小化なら ≤ x）にできるか
                std::vector<decltype(x)> key((size_t)n);
                for (int i = 0; i < n; ++i) key[(size_t)i] = (decltype(x))a[(size_t)i] - x * (decltype(x))b[(size_t)i];
                std::sort(key.begin(), key.end());
                decltype(x) s = 0;
                if (maximize) {
                    for (int i = 0; i < k; ++i) s += key[(size_t)(n - 1 - i)];
                    return s >= 0;
                }
                for (int i = 0; i < k; ++i) s += key[(size_t)i];
                return s <= 0;
            };
            const double bd = maximize ? fractional_max_binary<double>(-20, 20, [&](double x) { return check(x); }) : fractional_min_binary<double>(-20, 20, [&](double x) { return check(x); });
            FR_CHECK(std::abs(bd - truth) < 1e-9);
            const long double bl = maximize ? fractional_max_binary<long double>(-20, 20, [&](long double x) { return check(x); }, 200)
                                            : fractional_min_binary<long double>(-20, 20, [&](long double x) { return check(x); }, 200);
            FR_CHECK(std::abs((double)bl - truth) < 1e-12);

            // Dinkelbach 版 generic（double の λ）
            auto solve_d = [&](long double lam) {
                std::vector<std::pair<long double, int>> key;
                for (int i = 0; i < n; ++i) key.push_back({(maximize ? 1 : -1) * ((long double)a[(size_t)i] - lam * (long double)b[(size_t)i]), i});
                std::sort(key.rbegin(), key.rend());
                ll x = 0, y = 0;
                for (int i = 0; i < k; ++i) x += a[(size_t)key[(size_t)i].second], y += b[(size_t)key[(size_t)i].second];
                return std::make_pair(x, y);
            };
            const FractionalResult gd = maximize ? fractional_max_dinkelbach(solve_d) : fractional_min_dinkelbach(solve_d, 5);
            FR_CHECK(same_frac(gd.num, gd.den, br.num, br.den) && gd.ids.empty());
            // Dinkelbach 版 generic（分数の λ）
            auto solve_f = [&](ll p, ll q) {
                std::vector<std::pair<i128, int>> key;
                for (int i = 0; i < n; ++i) key.push_back({(maximize ? 1 : -1) * ((i128)a[(size_t)i] * q - (i128)b[(size_t)i] * p), i});
                std::sort(key.rbegin(), key.rend());
                ll x = 0, y = 0;
                for (int i = 0; i < k; ++i) x += a[(size_t)key[(size_t)i].second], y += b[(size_t)key[(size_t)i].second];
                return std::make_pair(x, y);
            };
            const FractionalResult gf = maximize ? fractional_max_dinkelbach_frac(solve_f) : fractional_min_dinkelbach_frac(solve_f, 7, 2);
            FR_CHECK(same_frac(gf.num, gf.den, br.num, br.den));
            g_cases += 6;
        }
        // 実数版
        std::vector<double> ra((size_t)n), rb((size_t)n);
        std::vector<long double> la((size_t)n), lb((size_t)n);
        std::vector<ll> ia((size_t)n), ib((size_t)n);
        for (int i = 0; i < n; ++i) {
            ra[(size_t)i] = (double)rnd(rng, -1000, 1000) / 100.0, rb[(size_t)i] = (double)rnd(rng, 1, 1000) / 100.0;
            la[(size_t)i] = ra[(size_t)i], lb[(size_t)i] = rb[(size_t)i];
        }
        for (bool maximize : {true, false}) {
            double best = 0;
            bool found = false;
            for (int mask = 0; mask < (1 << n); ++mask) {
                if (__builtin_popcount((unsigned)mask) != k) continue;
                double x = 0, y = 0;
                for (int i = 0; i < n; ++i)
                    if (mask >> i & 1) x += ra[(size_t)i], y += rb[(size_t)i];
                if (!found || (maximize ? x / y > best : x / y < best)) found = true, best = x / y;
            }
            const double got = maximize ? max_ratio_select_k_real(ra, rb, k) : min_ratio_select_k_real(ra, rb, k);
            FR_CHECK(std::abs(got - best) < 1e-9);
            const long double gotl = maximize ? max_ratio_select_k_real(la, lb, k) : min_ratio_select_k_real(la, lb, k);
            FR_CHECK(std::abs((double)gotl - best) < 1e-9);
            g_cases += 2;
        }
    }
    {  // 境界・例外
        FR_CHECK(throws([&] { max_ratio_select_k({1, 2}, {1, 2}, 3); }) && throws([&] { max_ratio_select_k({1, 2}, {1, 2}, 0); }));
        FR_CHECK(throws([&] { max_ratio_select_k({1, 2}, {1, 0}, 1); }) && throws([&] { min_ratio_select_k({1}, {1, 2}, 1); }));
        FR_CHECK(throws([&] { max_ratio_select_k_real(std::vector<double>{1}, std::vector<double>{1}, 2); }));
        const auto one = max_ratio_select_k({-7}, {3}, 1);
        FR_CHECK(one.num == -7 && one.den == 3 && one.ids == std::vector<int>({0}));
        g_cases += 5;
    }
    // 値が大きいとき: 愚直全探索はできないので「答えより良い選び方がない」を定義どおりに確かめる
    for (int it = 0; it < 40 * S; ++it) {
        const int n = (int)rnd(rng, 1, 60);
        std::vector<ll> a((size_t)n), b((size_t)n);
        for (int i = 0; i < n; ++i) a[(size_t)i] = rnd(rng, -1000000000, 1000000000), b[(size_t)i] = rnd(rng, 1, 1000000000);
        const int k = (int)rnd(rng, 1, n);
        for (bool maximize : {true, false}) {
            const auto r = maximize ? max_ratio_select_k(a, b, k) : min_ratio_select_k(a, b, k);
            // 比 p/q の最適性: max なら 上位 k 個の Σ(a q − b p) が ちょうど 0、min なら 下位 k 個が 0
            std::vector<i128> key;
            for (int i = 0; i < n; ++i) key.push_back((i128)a[(size_t)i] * r.den - (i128)b[(size_t)i] * r.num);
            std::sort(key.begin(), key.end());
            i128 s = 0;
            for (int i = 0; i < k; ++i) s += maximize ? key[(size_t)(n - 1 - i)] : key[(size_t)i];
            FR_CHECK(s == 0);
            ll sa = 0, sb = 0;
            for (int i : r.ids) sa += a[(size_t)i], sb += b[(size_t)i];
            FR_CHECK(sa == r.num && sb == r.den && (int)r.ids.size() == k);
            ++g_cases;
        }
    }

    // ---- DAG 上のパス ----
    for (int it = 0; it < 400 * S; ++it) {
        const int n = (int)rnd(rng, 1, 7);
        std::vector<int> perm((size_t)n);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        Edges4 e;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                for (int c = (int)rnd(rng, 0, 2) * (int)rnd(rng, 0, 1) + (int)rnd(rng, 0, 1); c > 0; --c)
                    e.emplace_back(perm[(size_t)i], perm[(size_t)j], rnd(rng, -5, 10), rnd(rng, 1, 10));
        std::shuffle(e.begin(), e.end(), rng);
        const int s = (int)rnd(rng, 0, n - 1), t = (int)rnd(rng, 0, n - 1);
        for (bool maximize : {true, false}) {
            Best br;
            std::vector<char> dummy((size_t)n, 0);
            if (s != t) brute_dfs(s, t, e, dummy, 0, 0, maximize, br, 0);
            const auto r = maximize ? max_ratio_path_dag(n, e, s, t) : min_ratio_path_dag(n, e, s, t);
            FR_CHECK(r.has_value() == br.found);
            if (r) {
                FR_CHECK(same_frac(r->num, r->den, br.num, br.den));
                int cur = s;  // ids が s → t の道で、和が一致する
                ll sb = 0, sc = 0;
                for (int id : r->ids) {
                    FR_CHECK(0 <= id && id < (int)e.size() && std::get<0>(e[(size_t)id]) == cur);
                    cur = std::get<1>(e[(size_t)id]), sb += std::get<2>(e[(size_t)id]), sc += std::get<3>(e[(size_t)id]);
                }
                FR_CHECK(cur == t && sb == r->num && sc == r->den);
            }
            g_cases += 2;
        }
    }
    {  // 例外: 閉路・範囲外・c ≤ 0
        Edges4 cyc = {{0, 1, 1, 1}, {1, 2, 1, 1}, {2, 0, 1, 1}};
        FR_CHECK(throws([&] { max_ratio_path_dag(3, cyc, 0, 2); }));
        FR_CHECK(throws([&] { max_ratio_path_dag(3, Edges4{{0, 3, 1, 1}}, 0, 2); }) && throws([&] { max_ratio_path_dag(3, Edges4{{0, 1, 1, 0}}, 0, 1); }));
        FR_CHECK(throws([&] { min_ratio_path_dag(3, Edges4{}, 0, 5); }));
        FR_CHECK(!max_ratio_path_dag(3, Edges4{{0, 1, 1, 1}}, 0, 2).has_value() && !max_ratio_path_dag(3, Edges4{{0, 1, 1, 1}}, 1, 1).has_value());
        const auto two = max_ratio_path_dag(2, Edges4{{0, 1, 5, 2}, {0, 1, 7, 3}}, 0, 1);  // 5/2 = 2.5 > 7/3
        FR_CHECK(two && two->num == 5 && two->den == 2 && two->ids == std::vector<int>({0}));
        g_cases += 6;
    }
    // 大きい値: Bellman–Ford 型の愚直な緩和（頂点数回）で「最適比で Σ(b q − c p) の最大がちょうど 0」を確かめる
    for (int it = 0; it < 30 * S; ++it) {
        const int n = (int)rnd(rng, 2, 40);
        Edges4 e;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (rnd(rng, 0, 3) == 0) e.emplace_back(i, j, rnd(rng, -1000000000, 1000000000), rnd(rng, 1, 1000000000));
        for (int i = 0; i + 1 < n; ++i) e.emplace_back(i, i + 1, rnd(rng, -1000000000, 1000000000), rnd(rng, 1, 1000000000));  // 0 → n−1 に必ず行ける
        for (bool maximize : {true, false}) {
            const auto r = maximize ? max_ratio_path_dag(n, e, 0, n - 1) : min_ratio_path_dag(n, e, 0, n - 1);
            FR_CHECK(r.has_value());
            std::vector<i128> best((size_t)n);
            std::vector<char> ok((size_t)n, 0);
            ok[0] = 1, best[0] = 0;
            for (int round = 0; round < n; ++round)
                for (const auto& x : e) {
                    const int u = std::get<0>(x), v = std::get<1>(x);
                    if (!ok[(size_t)u]) continue;
                    i128 w = (i128)std::get<2>(x) * r->den - (i128)std::get<3>(x) * r->num;
                    if (!maximize) w = -w;
                    if (!ok[(size_t)v] || best[(size_t)u] + w > best[(size_t)v]) ok[(size_t)v] = 1, best[(size_t)v] = best[(size_t)u] + w;
                }
            FR_CHECK(best[(size_t)(n - 1)] == 0);
            ++g_cases;
        }
    }

    // ---- 全域木 ----
    for (int it = 0; it < 500 * S; ++it) {
        const int n = (int)rnd(rng, 1, 6);
        const int m = (int)rnd(rng, 0, 9);
        Edges4 e;
        for (int i = 0; i < m; ++i) e.emplace_back((int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, -6, 10), it % 4 == 0 ? 2 : rnd(rng, 1, 8));  // 自己ループ・多重辺も入る
        for (bool maximize : {true, false}) {
            const Best br = n >= 2 ? brute_spanning(n, e, maximize) : Best();
            const auto r = maximize ? max_ratio_spanning_tree(n, e) : min_ratio_spanning_tree(n, e);
            FR_CHECK(r.has_value() == br.found);
            if (r) {
                FR_CHECK(same_frac(r->num, r->den, br.num, br.den));
                FR_CHECK((int)r->ids.size() == n - 1 && std::is_sorted(r->ids.begin(), r->ids.end()));
                std::vector<int> p((size_t)n);
                std::iota(p.begin(), p.end(), 0);
                auto find = [&](int x) {
                    while (p[(size_t)x] != x) x = p[(size_t)x];
                    return x;
                };
                ll sa = 0, sb = 0;
                for (int id : r->ids) {
                    const int x = find(std::get<0>(e[(size_t)id])), y = find(std::get<1>(e[(size_t)id]));
                    FR_CHECK(x != y);
                    p[(size_t)x] = y, sa += std::get<2>(e[(size_t)id]), sb += std::get<3>(e[(size_t)id]);
                }
                FR_CHECK(sa == r->num && sb == r->den);
            }
            g_cases += 2;
        }
    }
    FR_CHECK(throws([&] { min_ratio_spanning_tree(3, Edges4{{0, 1, 1, 0}, {1, 2, 1, 1}}); }) && throws([&] { min_ratio_spanning_tree(2, Edges4{{0, 2, 1, 1}}); }));
    FR_CHECK(!min_ratio_spanning_tree(1, Edges4{}).has_value() && !min_ratio_spanning_tree(0, Edges4{}).has_value());
    g_cases += 3;
    // 大きい値: Prim 法（愚直）で最適比のもとの最小全域木の重みがちょうど 0
    for (int it = 0; it < 30 * S; ++it) {
        const int n = (int)rnd(rng, 2, 40);
        Edges4 e;
        for (int i = 1; i < n; ++i) e.emplace_back((int)rnd(rng, 0, i - 1), i, rnd(rng, -1000000000, 1000000000), rnd(rng, 1, 1000000000));
        const int extra = (int)rnd(rng, 0, 3 * n);
        for (int i = 0; i < extra; ++i) e.emplace_back((int)rnd(rng, 0, n - 1), (int)rnd(rng, 0, n - 1), rnd(rng, -1000000000, 1000000000), rnd(rng, 1, 1000000000));
        for (bool maximize : {true, false}) {
            const auto r = maximize ? max_ratio_spanning_tree(n, e) : min_ratio_spanning_tree(n, e);
            FR_CHECK(r.has_value());
            std::vector<std::vector<i128>> w((size_t)n, std::vector<i128>((size_t)n, 0));
            std::vector<std::vector<char>> has((size_t)n, std::vector<char>((size_t)n, 0));
            for (const auto& x : e) {
                const int u = std::get<0>(x), v = std::get<1>(x);
                if (u == v) continue;
                i128 c = (i128)std::get<2>(x) * r->den - (i128)std::get<3>(x) * r->num;
                if (maximize) c = -c;  // 最小全域木に直す
                if (!has[(size_t)u][(size_t)v] || c < w[(size_t)u][(size_t)v]) has[(size_t)u][(size_t)v] = has[(size_t)v][(size_t)u] = 1, w[(size_t)u][(size_t)v] = w[(size_t)v][(size_t)u] = c;
            }
            std::vector<char> in((size_t)n, 0);
            std::vector<i128> dist((size_t)n);
            std::vector<char> seen((size_t)n, 0);
            i128 total = 0;
            in[0] = 1;
            for (int v = 0; v < n; ++v) seen[(size_t)v] = has[0][(size_t)v], dist[(size_t)v] = w[0][(size_t)v];
            for (int step = 1; step < n; ++step) {
                int bi = -1;
                for (int v = 0; v < n; ++v)
                    if (!in[(size_t)v] && seen[(size_t)v] && (bi < 0 || dist[(size_t)v] < dist[(size_t)bi])) bi = v;
                FR_CHECK(bi >= 0);
                total += dist[(size_t)bi], in[(size_t)bi] = 1;
                for (int v = 0; v < n; ++v)
                    if (!in[(size_t)v] && has[(size_t)bi][(size_t)v] && (!seen[(size_t)v] || w[(size_t)bi][(size_t)v] < dist[(size_t)v])) seen[(size_t)v] = 1, dist[(size_t)v] = w[(size_t)bi][(size_t)v];
            }
            FR_CHECK(total == 0);
            ++g_cases;
        }
    }
    std::cout << "[search_fractional_programming] random_test: OK (" << g_cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[search_fractional_programming] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    std::ostringstream os;
    ll sink = 0;
    std::vector<ll> a((size_t)N), b((size_t)N);
    for (int i = 0; i < N; ++i) a[(size_t)i] = rnd(rng, 1, 1000000000), b[(size_t)i] = rnd(rng, 1, 1000000000);
    {
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = max_ratio_select_k(a, b, N / 2);
        os << " select_k(K=N/2) " << elapsed_ms(t0) << "ms";
        sink += r.num % 1000;
    }
    {
        std::vector<double> ra(a.begin(), a.end()), rb(b.begin(), b.end());
        const auto t0 = std::chrono::steady_clock::now();
        const double r = max_ratio_select_k_real(ra, rb, N / 2);
        os << " select_k_real " << elapsed_ms(t0) << "ms";
        sink += (ll)r % 1000;
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<double> ra(a.begin(), a.end()), rb(b.begin(), b.end()), key((size_t)N);
        const int k = N / 2;
        const double r = fractional_max_binary<double>(0, 2, [&](double x) {
            for (int i = 0; i < N; ++i) key[(size_t)i] = ra[(size_t)i] - x * rb[(size_t)i];
            std::nth_element(key.begin(), key.begin() + k, key.end(), std::greater<double>());
            double s = 0;
            for (int i = 0; i < k; ++i) s += key[(size_t)i];
            return s >= 0;
        });
        os << " 二分探索100回 " << elapsed_ms(t0) << "ms";
        sink += (ll)(r * 1000);
    }
    {
        Edges4 e;
        for (int i = 0; i + 1 < N; ++i) e.emplace_back(i, i + 1, rnd(rng, 1, 1000000000), rnd(rng, 1, 1000000000));
        for (int i = 0; i < N; ++i) {
            const int u = (int)rnd(rng, 0, N - 2);
            e.emplace_back(u, (int)rnd(rng, u + 1, N - 1), rnd(rng, 1, 1000000000), rnd(rng, 1, 1000000000));
        }
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = max_ratio_path_dag(N, e, 0, N - 1);
        os << " path_dag(m=2N) " << elapsed_ms(t0) << "ms";
        sink += r->num % 1000;
    }
    {
        Edges4 e;
        for (int i = 1; i < N; ++i) e.emplace_back((int)rnd(rng, 0, i - 1), i, rnd(rng, 1, 1000000000), rnd(rng, 1, 1000000000));
        for (int i = 0; i < N; ++i) e.emplace_back((int)rnd(rng, 0, N - 1), (int)rnd(rng, 0, N - 1), rnd(rng, 1, 1000000000), rnd(rng, 1, 1000000000));
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = min_ratio_spanning_tree(N, e);
        os << " spanning_tree(m=2N) " << elapsed_ms(t0) << "ms";
        sink += r->num % 1000;
    }
    std::cout << "[search_fractional_programming] benchmark: N = " << N << " :" << os.str() << "  (check " << sink % 1000 << ")\n";
}

}  // namespace frac_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace frac_demo {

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
[[maybe_unused]] static std::string to_s(const FractionalResult& r) {
    std::string s = std::to_string(r.num) + "/" + std::to_string(r.den) + " = " + to_s(r.value());
    if (!r.ids.empty()) s += "  ids=" + to_s(r.ids);
    return s;
}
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
#define SHOW(expr, comment) frac_demo::show(#expr, (expr), comment)
#define RUN(...)                   \
    frac_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("分数計画法（search_fractional_programming） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  fractional_max_binary / fractional_min_binary / fractional_max_dinkelbach / fractional_min_dinkelbach\n"
              << "  fractional_max_dinkelbach_frac / fractional_min_dinkelbach_frac\n"
              << "  max_ratio_select_k / min_ratio_select_k / max_ratio_select_k_real / min_ratio_select_k_real\n"
              << "  max_ratio_path_dag / min_ratio_path_dag / max_ratio_spanning_tree / min_ratio_spanning_tree\n";

    RUN(const std::vector<long long> a = {10, 30, 20, 50, 40});  // 食塩水の「濃さ × 重さ」
    RUN(const std::vector<long long> b = {1, 3, 4, 5, 2});       // 重さ
    api("【1】 max_ratio_select_k(a, b, k) / min_ratio_select_k(a, b, k)", "FractionalResult（num, den, ids, value()）", "k 個選んで Σa / Σb を最大 / 最小（b ≥ 1）。ABC034 D 型", "O(N × 反復)");
    SHOW(max_ratio_select_k(a, b, 2), "最大: ids は選んだ添字");
    SHOW(min_ratio_select_k(a, b, 2), "最小");
    SHOW(max_ratio_select_k(a, b, 5).value(), "全部選ぶなら (Σa) / (Σb)");

    api("【2】 max_ratio_select_k_real<T>(a, b, k) / min_ratio_select_k_real<T>(a, b, k)", "T（double / long double）", "実数の a, b で k 個選んだときの比の最大 / 最小", "O(N × 反復)");
    RUN(const std::vector<double> ra = {1.5, -0.5, 2.25, 4}; const std::vector<double> rb = {1, 0.5, 2, 3});
    SHOW(max_ratio_select_k_real(ra, rb, 2), "実数版");
    SHOW(min_ratio_select_k_real(ra, rb, 3), "");

    api("【3】 fractional_max_binary<T>(lo, hi, check, iter) / fractional_min_binary", "T", "check(x) = 「比 ≥ x にできるか」（min 版は「≤ x にできるか」）で二分探索", "O(iter × check)");
    note("例: 長さ 2 以上の連続部分列の平均の最大。check(x) = 「a[i] − x の長さ 2 以上の部分列の和が 0 以上になるものがあるか」");
    {
        const std::vector<double> v = {1, 5, 2, 9, 3};
        auto check = [&](double x) {
            std::vector<double> p(v.size() + 1, 0);
            for (size_t i = 0; i < v.size(); ++i) p[i + 1] = p[i] + v[i] - x;
            double best = -1e18, mn = 1e18;
            for (size_t r = 2; r <= v.size(); ++r) mn = std::min(mn, p[r - 2]), best = std::max(best, p[r] - mn);
            return best >= 0;
        };
        SHOW(fractional_max_binary<double>(0, 100, check), "{9, 3} の平均 6");
        SHOW(fractional_min_binary<double>(0, 100, [&](double x) { return x >= 2.5; }), "check が x ≥ 2.5 で真になる単調な例 → 2.5");
    }

    api("【4】 fractional_max_dinkelbach(solve, λ0) / fractional_min_dinkelbach", "FractionalResult", "solve(λ) が Σ(a − λb) を最大（最小）にする解の (Σa, Σb) を返す。λ を更新して繰り返す", "O(反復 × solve)");
    {
        auto solve = [&](long double lam) {  // 2 個選ぶ
            std::vector<std::pair<long double, int>> key;
            for (int i = 0; i < 5; ++i) key.push_back({(long double)a[(size_t)i] - lam * (long double)b[(size_t)i], i});
            std::sort(key.rbegin(), key.rend());
            long long x = 0, y = 0;
            for (int i = 0; i < 2; ++i) x += a[(size_t)key[(size_t)i].second], y += b[(size_t)key[(size_t)i].second];
            return std::make_pair(x, y);
        };
        SHOW(fractional_max_dinkelbach(solve), "【1】と同じ答え（ids は空）");
    }
    api("【5】 fractional_max_dinkelbach_frac(solve, p0, q0) / fractional_min_dinkelbach_frac", "FractionalResult", "solve(p, q) が λ = p/q で Σ(a q − b p) を最大（最小）にする解の (Σa, Σb) を返す（整数だけで正確）", "O(反復 × solve)");
    {
        auto solve = [&](long long p, long long q) {
            std::vector<std::pair<__int128, int>> key;
            for (int i = 0; i < 5; ++i) key.push_back({(__int128)a[(size_t)i] * q - (__int128)b[(size_t)i] * p, i});
            std::sort(key.rbegin(), key.rend());
            long long x = 0, y = 0;
            for (int i = 0; i < 2; ++i) x += a[(size_t)key[(size_t)i].second], y += b[(size_t)key[(size_t)i].second];
            return std::make_pair(x, y);
        };
        SHOW(fractional_max_dinkelbach_frac(solve), "同じ");
        auto solve_min = [&](long long p, long long q) {  // Σ(a q − b p) を最小にする 2 個
            std::vector<std::pair<__int128, int>> key;
            for (int i = 0; i < 5; ++i) key.push_back({(__int128)a[(size_t)i] * q - (__int128)b[(size_t)i] * p, i});
            std::sort(key.begin(), key.end());
            long long x = 0, y = 0;
            for (int i = 0; i < 2; ++i) x += a[(size_t)key[(size_t)i].second], y += b[(size_t)key[(size_t)i].second];
            return std::make_pair(x, y);
        };
        SHOW(fractional_min_dinkelbach_frac(solve_min), "最小版（solve は小さい方から選ぶ）");
    }

    api("【6】 max_ratio_path_dag(n, edges, s, t) / min_ratio_path_dag", "optional<FractionalResult>", "DAG の s → t パスで Σb / Σc の最大 / 最小。edges = (u, v, b, c)、ids = 辺の添字（s から順）。ABC324 F 型", "O((n + m) × 反復)");
    RUN(const std::vector<std::tuple<int, int, long long, long long>> es = {{0, 1, 3, 1}, {1, 3, 4, 2}, {0, 2, 1, 1}, {2, 3, 9, 2}, {0, 3, 5, 3}});
    SHOW(max_ratio_path_dag(4, es, 0, 3), "0→2→3: (1+9)/(1+2) = 3.33");
    SHOW(min_ratio_path_dag(4, es, 0, 3), "0→3 直: 5/3 = 1.67");
    SHOW(max_ratio_path_dag(4, es, 3, 0), "行けないので nullopt");

    api("【7】 max_ratio_spanning_tree(n, edges) / min_ratio_spanning_tree", "optional<FractionalResult>", "全域木の Σa / Σb の最大 / 最小。edges = (u, v, a, b)、ids = 辺の添字（昇順）。連結でなければ nullopt", "O(m log m × 反復)");
    RUN(const std::vector<std::tuple<int, int, long long, long long>> ts = {{0, 1, 4, 2}, {1, 2, 6, 1}, {0, 2, 3, 3}, {2, 3, 2, 4}, {1, 3, 9, 3}});
    SHOW(min_ratio_spanning_tree(4, ts), "最小比の全域木");
    SHOW(max_ratio_spanning_tree(4, ts), "最大比の全域木");
    SHOW(min_ratio_spanning_tree(5, ts), "頂点 4 に辺がない → nullopt");
}

}  // namespace frac_demo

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
    frac_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    frac_test::benchmark();    // 速度計測
    frac_demo::demo();         // 使い方デモ
    return 0;
}
