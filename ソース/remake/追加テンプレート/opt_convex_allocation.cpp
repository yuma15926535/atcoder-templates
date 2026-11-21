// =============================================================================
//  凸関数の配分問題（Σx_i = K のもとで下に凸な Σf_i(x_i) を最小化。しきい値の二分探索・貪欲・上に凸の最大化）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  整数 x_i（l[i] ≤ x_i ≤ u[i]）を Σx_i = K になるように選び、Σ f_i(x_i) を最小にする。f_i は x について下に凸（限界値
//  f_i(x+1) − f_i(x) が x について単調増加）で、`f(i, x)`（i 番目の関数の x での値を返すラムダ）で渡す。
//  限界値のしきい値 λ を二分探索して「λ 以下の限界値を全部取る」を作り、λ ちょうどの分は端数として割り当てる
//    例: ABC216 E（Amusement Park: 楽しさ a_i から 1 ずつ減る、K 回まで乗って最大）、
//        「K 個の品物を N 種類に配る・i 番目の費用が個数の凸関数」
//
//  機能一覧（l, u は vector<long long>。f / g は (int i, long long x) → long long。戻りは ConvexAllocation）   計算量
//    ConvexAllocation{ ok, value, x }    ok = false なら実行不可能（Σl > K、Σu < K、l[i] > u[i] のどれか。at_most 版は Σl > K か l[i] > u[i]）。
//                                        value = 最小値（最大化版は最大値）、x = 各 x_i
//    convex_allocation_min(l, u, K, f)             Σx = K で Σf_i(x_i) 最小                      O(N log(幅) log u)
//    convex_allocation_min_at_most(l, u, K, f)     Σx ≤ K（ちょうどでなくてよい）で最小
//    concave_allocation_max(l, u, K, g)            g_i が上に凸。Σx = K で Σg_i(x_i) 最大
//    concave_allocation_max_at_most(l, u, K, g)    g_i が上に凸。Σx ≤ K で最大
//    convex_allocation_min_greedy(l, u, K, f, at_most = false)
//                                                  K − Σl が小さいときの貪欲（限界値の最小から 1 つずつ）   O((N + K) log N)
//    concave_allocation_max_greedy(l, u, K, g, at_most = false)    同上の最大化
//    decreasing_gain_max(a, K)                     ABC216 E 型。a[i] から 1 ずつ減る楽しさを最大 K 回まで取る最大値（long long）O(N log max a)
//
//  注意: f_i の凸性は呼ぶ側が保証する（凸でないと誤答）。値・限界値 f(i, x+1) − f(i, x) が long long に収まること
//        （value の合計は内部で __int128、返すとき long long に切る）。λ の探索範囲は実際の限界値の最小〜最大なので
//        f の値の幅が大きくても 約 60 回で収まる。同点（限界値が λ と等しいもの）は添字の小さい i から多く割り当てる。
//        |l|, |u| は 10^18 以下に（u[i] − l[i] を long long で持つ）
//  速さの目安: N = 2×10^5・u = 10^5・f が 2 次関数のとき convex_allocation_min 約 0.5 秒（K = 10^10）/ 約 0.2 秒（K = 4×10^5）、
//        min_at_most 約 0.1 秒、貪欲（K = 4×10^5）約 0.16 秒、decreasing_gain_max 約 0.04 秒（f の呼び出しが重いと二分探索版は遅くなる）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    oc_test::random_test()  … 全探索 DP との突き合わせ・二分探索版と貪欲版の相互比較
//    oc_test::benchmark()    … 速度計測
//    oc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct ConvexAllocation {
    bool ok = false;         // 実行不可能なら false
    long long value = 0;     // 目的関数の値
    std::vector<long long> x;  // 各 x_i
};

namespace opt_convex_allocation_internal {
// 関数 i の限界値 f(i, t+1) − f(i, t)
template <class F>
inline long long marginal(F& f, int i, long long t) {
    return f(i, t + 1) - f(i, t);
}
// x ∈ [l, u) のうち限界値が lam 以下のものの個数。答えが [a, b] にあると分かっているとき、その中で二分探索
template <class F>
long long count_le(F& f, int i, long long l, long long lam, long long a, long long b) {
    while (a < b) {
        const long long mid = a + (b - a + 1) / 2;
        if (marginal(f, i, l + mid - 1) <= lam)
            a = mid;
        else
            b = mid - 1;
    }
    return a;
}
template <class F>
long long total_value(F& f, const std::vector<long long>& x) {
    __int128 s = 0;
    for (int i = 0; i < (int)x.size(); ++i) s += f(i, x[i]);
    return (long long)s;
}
// 事前条件: 0 ≤ R ≤ Σ(u − l)。x_i = l_i から限界値の小さい順に R 個増やす。at_most なら限界値が負のものだけ（最大 R 個）
template <class F>
std::vector<long long> solve(F& f, const std::vector<long long>& l, const std::vector<long long>& u, long long R, bool at_most) {
    const int n = (int)l.size();
    std::vector<long long> x(l);
    if (R <= 0) return x;
    long long lo = LLONG_MAX, hi = LLONG_MIN;
    for (int i = 0; i < n; ++i)
        if (l[i] < u[i]) {
            lo = std::min(lo, marginal(f, i, l[i]));      // 凸なので最小の限界値は x = l のところ
            hi = std::max(hi, marginal(f, i, u[i] - 1));  // 最大の限界値は x = u − 1 のところ
        }
    if (lo == LLONG_MAX) return x;
    // clo[i] = 限界値が lo − 1 以下の個数、chi[i] = 限界値が hi 以下の個数（探索の途中も保つ）
    std::vector<long long> clo(n, 0), chi(n), tmp(n);
    for (int i = 0; i < n; ++i) chi[i] = u[i] - l[i];
    if (at_most) {
        if (lo >= 0) return x;
        if (hi > -1) {
            hi = -1;
            __int128 tot = 0;
            for (int i = 0; i < n; ++i) tot += (chi[i] = count_le(f, i, l[i], -1, 0, chi[i]));
            if (tot <= R) {
                for (int i = 0; i < n; ++i) x[i] = l[i] + chi[i];
                return x;
            }
        }
    }
    while (lo < hi) {  // 限界値が λ 以下のものの個数が R 以上になる最小の λ
        const long long mid = (long long)(((__int128)lo + hi) >> 1);
        __int128 sum = 0;
        for (int i = 0; i < n; ++i) sum += (tmp[i] = count_le(f, i, l[i], mid, clo[i], chi[i]));
        if (sum >= R) {
            hi = mid;
            chi.swap(tmp);
        } else {
            lo = mid + 1;
            clo.swap(tmp);
        }
    }
    long long rest = R;
    for (int i = 0; i < n; ++i) x[i] += clo[i], rest -= clo[i];  // 限界値が λ* 未満のものは全部取る
    for (int i = 0; i < n && rest > 0; ++i) {                      // 限界値がちょうど λ* のものを端数として割り当てる
        const long long take = std::min(chi[i] - clo[i], rest);
        x[i] += take, rest -= take;
    }
    return x;
}
inline bool bounds_ok(const std::vector<long long>& l, const std::vector<long long>& u, __int128& sl, __int128& su) {
    sl = su = 0;
    bool ok = l.size() == u.size();
    for (size_t i = 0; ok && i < l.size(); ++i) {
        if (l[i] > u[i]) ok = false;
        sl += l[i], su += u[i];
    }
    return ok;
}
}  // namespace opt_convex_allocation_internal

// Σx = K で Σ f(i, x_i) を最小化（f(i, ·) は下に凸）
template <class F>
ConvexAllocation convex_allocation_min(const std::vector<long long>& l, const std::vector<long long>& u, long long K, F f) {
    ConvexAllocation res;
    __int128 sl, su;
    if (!opt_convex_allocation_internal::bounds_ok(l, u, sl, su) || sl > K || su < K) return res;
    res.x = opt_convex_allocation_internal::solve(f, l, u, (long long)(K - sl), false);
    res.value = opt_convex_allocation_internal::total_value(f, res.x);
    res.ok = true;
    return res;
}
// Σx ≤ K で最小化
template <class F>
ConvexAllocation convex_allocation_min_at_most(const std::vector<long long>& l, const std::vector<long long>& u, long long K, F f) {
    ConvexAllocation res;
    __int128 sl, su;
    if (!opt_convex_allocation_internal::bounds_ok(l, u, sl, su) || sl > K) return res;
    const __int128 R = std::min<__int128>(K - sl, su - sl);
    res.x = opt_convex_allocation_internal::solve(f, l, u, (long long)R, true);
    res.value = opt_convex_allocation_internal::total_value(f, res.x);
    res.ok = true;
    return res;
}
// g(i, ·) が上に凸のとき Σx = K で最大化
template <class G>
ConvexAllocation concave_allocation_max(const std::vector<long long>& l, const std::vector<long long>& u, long long K, G g) {
    auto res = convex_allocation_min(l, u, K, [&](int i, long long x) { return -g(i, x); });
    res.value = -res.value;
    return res;
}
template <class G>
ConvexAllocation concave_allocation_max_at_most(const std::vector<long long>& l, const std::vector<long long>& u, long long K, G g) {
    auto res = convex_allocation_min_at_most(l, u, K, [&](int i, long long x) { return -g(i, x); });
    res.value = -res.value;
    return res;
}

// K − Σl が小さいとき用の貪欲：限界値が最小のものから 1 つずつ（優先度付きキュー）
template <class F>
ConvexAllocation convex_allocation_min_greedy(const std::vector<long long>& l, const std::vector<long long>& u, long long K, F f, bool at_most = false) {
    using namespace opt_convex_allocation_internal;
    ConvexAllocation res;
    __int128 sl, su;
    if (!bounds_ok(l, u, sl, su) || sl > K || (!at_most && su < K)) return res;
    long long rest = (long long)std::min<__int128>(K - sl, su - sl);
    const int n = (int)l.size();
    res.x = l;
    std::priority_queue<std::pair<long long, int>, std::vector<std::pair<long long, int>>, std::greater<std::pair<long long, int>>> pq;
    for (int i = 0; i < n; ++i)
        if (l[i] < u[i]) pq.push({marginal(f, i, l[i]), i});
    while (rest > 0 && !pq.empty()) {
        const auto [m, i] = pq.top();
        if (at_most && m >= 0) break;
        pq.pop();
        --rest;
        if (++res.x[i] < u[i]) pq.push({marginal(f, i, res.x[i]), i});
    }
    res.value = total_value(f, res.x);
    res.ok = true;
    return res;
}
template <class G>
ConvexAllocation concave_allocation_max_greedy(const std::vector<long long>& l, const std::vector<long long>& u, long long K, G g, bool at_most = false) {
    auto res = convex_allocation_min_greedy(l, u, K, [&](int i, long long x) { return -g(i, x); }, at_most);
    res.value = -res.value;
    return res;
}

// ABC216 E 型：a[i] から 1 ずつ減る楽しさ（a[i], a[i]−1, …、正の分だけ）を全体で最大 K 回まで取ったときの合計の最大
template <class T>
long long decreasing_gain_max(const std::vector<T>& a, long long K) {
    long long mx = 0;
    for (const T& v : a) mx = std::max<long long>(mx, (long long)v);
    if (K <= 0 || mx <= 0) return 0;
    auto cnt = [&](long long th) {  // 楽しさが th 以上の回数の合計
        __int128 s = 0;
        for (const T& v : a)
            if ((long long)v >= th) s += (long long)v - th + 1;
        return s;
    };
    long long lo = 1, hi = mx + 1;  // cnt(th) ≤ K となる最小の th
    while (lo < hi) {
        const long long mid = lo + (hi - lo) / 2;
        if (cnt(mid) <= K)
            hi = mid;
        else
            lo = mid + 1;
    }
    __int128 sum = 0;
    for (const T& v : a)
        if ((long long)v >= lo) sum += (__int128)((long long)v + lo) * ((long long)v - lo + 1) / 2;
    if (lo > 1) sum += (K - cnt(lo)) * (lo - 1);  // 楽しさ lo − 1 のものを残りの回数ぶん
    return (long long)sum;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace oc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define OC_CHECK(...)                                                                                    \
    do {                                                                                                 \
        if (!(__VA_ARGS__)) {                                                                            \
            std::cerr << "[opt_convex_allocation] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                \
        }                                                                                                \
    } while (0)

using ll = long long;

// [lo, hi] の一様乱数
[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 下に凸な関数のランダム生成：種類ごとにパラメータを持つ（同点・線形・定数も混ぜて端数割り当てを試す）
struct RandFuncs {
    std::vector<int> type;
    std::vector<ll> a, b, c, e;
    void gen(std::mt19937_64& rng, int n, ll mag) {
        type.resize(n), a.resize(n), b.resize(n), c.resize(n), e.resize(n);
        for (int i = 0; i < n; ++i) {
            type[i] = (int)rnd(rng, 0, 4);
            a[i] = rnd(rng, 0, 3), b[i] = rnd(rng, -mag, mag), c[i] = rnd(rng, -mag, mag), e[i] = rnd(rng, -3, 3);
        }
    }
    ll operator()(int i, ll x) const {
        switch (type[i]) {
            case 0: return a[i] * (x - c[i]) * (x - c[i]) + b[i];              // 2 次
            case 1: return a[i] * (x > c[i] ? x - c[i] : c[i] - x) + e[i] * x;  // |x − c| + 線形（a ≥ |e| でなくても凸）
            case 2: return e[i] * x + b[i];                                    // 線形（限界値が一定）
            case 3: return std::max(a[i] * (x - c[i]), e[i] * (x - c[i]) + b[i]);  // 2 本の直線の max（傾き a と e が違えば凸）
            default: return b[i];                                              // 定数
        }
    }
};
// type 3 の max(a·t, e·t + b) は t の傾きが a, e の 2 本の max なので常に凸

// 愚直解：i を順に見て「合計 s にしたときの最小値」を map で持つ全探索 DP
static std::map<ll, ll> brute(const RandFuncs& f, const std::vector<ll>& l, const std::vector<ll>& u) {
    std::map<ll, ll> cur = {{0, 0}};
    for (size_t i = 0; i < l.size(); ++i) {
        std::map<ll, ll> nx;
        for (const auto& [s, v] : cur)
            for (ll x = l[i]; x <= u[i]; ++x) {
                const ll val = v + f((int)i, x);
                auto it = nx.find(s + x);
                if (it == nx.end() || it->second > val) nx[s + x] = val;
            }
        cur = nx;
    }
    return cur;
}

static void check_result(const ConvexAllocation& r, const RandFuncs& f, const std::vector<ll>& l, const std::vector<ll>& u, ll K, bool exact, bool feasible, ll best, bool sign_flip = false) {
    OC_CHECK(r.ok == feasible);
    if (!feasible) return;
    OC_CHECK(r.x.size() == l.size());
    ll s = 0, val = 0;
    for (size_t i = 0; i < l.size(); ++i) {
        OC_CHECK(l[i] <= r.x[i] && r.x[i] <= u[i]);
        s += r.x[i];
        val += f((int)i, r.x[i]);
    }
    if (exact) OC_CHECK(s == K);
    else OC_CHECK(s <= K);
    if (sign_flip) val = -val;
    OC_CHECK(val == r.value);
    OC_CHECK(r.value == best);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll cases = 0;
    // ---- 全探索 DP との比較（最小化・最大化・ちょうど・以下・貪欲）----
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 5);
        RandFuncs f;
        f.gen(rng, n, rng() % 2 ? 4 : 30);
        std::vector<ll> l(n), u(n);
        for (int i = 0; i < n; ++i) l[i] = rnd(rng, -3, 2), u[i] = rng() % 12 == 0 ? l[i] - 1 : l[i] + rnd(rng, 0, 5);
        bool bad = false;
        ll sl = 0, su = 0;
        for (int i = 0; i < n; ++i) bad |= l[i] > u[i], sl += l[i], su += u[i];
        std::map<ll, ll> dp;
        if (!bad) dp = brute(f, l, u);
        const ll K = rnd(rng, sl - 1, su + 1);
        const bool feas_exact = !bad && dp.count(K);
        const ll best_exact = feas_exact ? dp[K] : 0;
        const bool feas_most = !bad && sl <= K;
        ll best_most = LLONG_MAX, best_most_max = LLONG_MIN;
        if (feas_most)
            for (const auto& [s, v] : dp)
                if (s <= K) best_most = std::min(best_most, v);
        // 最大化版（g = −f）の最大値 = −（f の最小値）
        auto g = [&](int i, ll x) { return -f(i, x); };
        const auto rmin = convex_allocation_min(l, u, K, std::cref(f));
        check_result(rmin, f, l, u, K, true, feas_exact, best_exact);
        const auto rmin_most = convex_allocation_min_at_most(l, u, K, std::cref(f));
        check_result(rmin_most, f, l, u, K, false, feas_most, feas_most ? best_most : 0);
        const auto rmax = concave_allocation_max(l, u, K, g);
        check_result(rmax, f, l, u, K, true, feas_exact, -best_exact, true);
        const auto rmax_most = concave_allocation_max_at_most(l, u, K, g);
        check_result(rmax_most, f, l, u, K, false, feas_most, feas_most ? -best_most : 0, true);
        const auto gr = convex_allocation_min_greedy(l, u, K, std::cref(f));
        check_result(gr, f, l, u, K, true, feas_exact, best_exact);
        const auto gr_most = convex_allocation_min_greedy(l, u, K, std::cref(f), true);
        check_result(gr_most, f, l, u, K, false, feas_most, feas_most ? best_most : 0);
        const auto grmax = concave_allocation_max_greedy(l, u, K, g);
        check_result(grmax, f, l, u, K, true, feas_exact, -best_exact, true);
        const auto grmax_most = concave_allocation_max_greedy(l, u, K, g, true);
        check_result(grmax_most, f, l, u, K, false, feas_most, feas_most ? -best_most : 0, true);
        (void)best_most_max;
        cases += 8;
    }
    // ---- 中くらいの入力：二分探索版と貪欲版を比較（値が一致するか）----
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 30);
        RandFuncs f;
        f.gen(rng, n, 40);
        std::vector<ll> l(n), u(n);
        ll sl = 0, su = 0;
        for (int i = 0; i < n; ++i) l[i] = rnd(rng, -10, 10), u[i] = l[i] + rnd(rng, 0, 40), sl += l[i], su += u[i];
        const ll K = rnd(rng, sl, su);
        const auto r1 = convex_allocation_min(l, u, K, std::cref(f));
        const auto r2 = convex_allocation_min_greedy(l, u, K, std::cref(f));
        OC_CHECK(r1.ok && r2.ok && r1.value == r2.value);
        ll s = 0;
        for (int i = 0; i < n; ++i) s += r1.x[i];
        OC_CHECK(s == K);
        const auto m1 = convex_allocation_min_at_most(l, u, K, std::cref(f));
        const auto m2 = convex_allocation_min_greedy(l, u, K, std::cref(f), true);
        OC_CHECK(m1.ok && m2.ok && m1.value == m2.value && m1.value <= r1.value);
        cases += 4;
    }
    // ---- 値が大きい場合（2 次関数・u が大きい）：貪欲と比較できる範囲で ----
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 8);
        std::vector<ll> A(n), C(n), l(n, 0), u(n);
        for (int i = 0; i < n; ++i) A[i] = rnd(rng, 1, 1000000), C[i] = rnd(rng, 0, 1000000000), u[i] = rnd(rng, 1, 2000);
        auto f = [&](int i, ll x) { return A[i] * (x - C[i] % 2000) * (x - C[i] % 2000); };
        ll su = 0;
        for (int i = 0; i < n; ++i) su += u[i];
        const ll K = rnd(rng, 0, su);
        const auto r1 = convex_allocation_min(l, u, K, f);
        const auto r2 = convex_allocation_min_greedy(l, u, K, f);
        OC_CHECK(r1.ok && r2.ok && r1.value == r2.value);
        cases += 1;
    }
    // ---- ABC216 E 型：全探索 DP と、一般版（上に凸の最大化）との比較 ----
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 5);
        std::vector<ll> a(n);
        for (auto& x : a) x = rnd(rng, -2, 7);
        const ll K = rnd(rng, -1, 20);
        // best[k] = ちょうど k 回乗って得られる最大（乗る回数は a[i] + 2 まで許す。非正の楽しさも含めて全部試す）
        std::vector<ll> best(21, LLONG_MIN);
        best[0] = 0;
        for (int i = 0; i < n; ++i) {
            std::vector<ll> nb(21, LLONG_MIN);
            for (int k = 0; k <= 20; ++k) {
                if (best[k] == LLONG_MIN) continue;
                ll gain = 0;
                for (int x = 0; x <= 10 && k + x <= 20; ++x) {
                    nb[k + x] = std::max(nb[k + x], best[k] + gain);
                    gain += a[i] - x;
                }
            }
            best = nb;
        }
        ll ref = 0;
        for (int k = 0; k <= std::min<ll>(K, 20); ++k)
            if (best[k] != LLONG_MIN) ref = std::max(ref, best[k]);
        OC_CHECK(decreasing_gain_max(a, K) == ref);
        const std::vector<int> a32(a.begin(), a.end());
        OC_CHECK(decreasing_gain_max(a32, K) == ref);
        cases += 2;
    }
    for (int it = 0; it < 200 * TEST_SCALE; ++it) {  // 大きい値：一般版（g(i, x) = x·a − x(x−1)/2、x ≤ a）と比較
        const int n = (int)rnd(rng, 1, 6);
        std::vector<ll> a(n), l(n, 0);
        for (auto& x : a) x = rnd(rng, 1, 1000000);
        const ll K = rnd(rng, 0, 3000000);
        auto g = [&](int i, ll x) { return x * a[i] - x * (x - 1) / 2; };
        const auto r = concave_allocation_max_at_most(l, a, K, g);
        OC_CHECK(r.ok && r.value == decreasing_gain_max(a, K));
        cases += 1;
    }
    std::cout << "[opt_convex_allocation] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[opt_convex_allocation] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 2000 : 200000;
    std::vector<ll> A(N), C(N), l(N, 0), u(N, 100000);
    for (int i = 0; i < N; ++i) A[i] = rnd(rng, 1, 100), C[i] = rnd(rng, 0, 100000);
    auto f = [&](int i, ll x) { return A[i] * (x - C[i]) * (x - C[i]); };
    const ll K = (ll)N * 50000;
    ll chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    const auto r1 = convex_allocation_min(l, u, K, f);
    chk += r1.value % 1000;
    std::cout << "[opt_convex_allocation] benchmark: convex_allocation_min N=" << N << " u=1e5 K=" << K << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    const auto r2 = convex_allocation_min_at_most(l, u, K, f);
    chk += r2.value % 1000;
    std::cout << "[opt_convex_allocation] benchmark: convex_allocation_min_at_most N=" << N << " " << elapsed_ms(t0) << " ms\n";
    const ll K2 = 2LL * N;
    t0 = std::chrono::steady_clock::now();
    const auto r3 = convex_allocation_min_greedy(l, u, K2, f);
    chk += r3.value % 1000;
    std::cout << "[opt_convex_allocation] benchmark: convex_allocation_min_greedy N=" << N << " K=" << K2 << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    const auto r4 = convex_allocation_min(l, u, K2, f);
    chk += r4.value % 1000 + (r3.value == r4.value);
    std::cout << "[opt_convex_allocation] benchmark: convex_allocation_min N=" << N << " K=" << K2 << " " << elapsed_ms(t0) << " ms\n";
    std::vector<ll> a(N);
    for (auto& x : a) x = rnd(rng, 1, 1000000000);
    t0 = std::chrono::steady_clock::now();
    chk += decreasing_gain_max(a, 1000000000000LL) % 1000;
    std::cout << "[opt_convex_allocation] benchmark: decreasing_gain_max N=" << N << " " << elapsed_ms(t0) << " ms  (check " << chk % 7 << ")\n";
}

}  // namespace oc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace oc_demo {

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
#define SHOW(expr, comment) oc_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    oc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("凸関数の配分問題（opt_convex_allocation） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  ConvexAllocation{ok, value, x}\n"
              << "  convex_allocation_min / convex_allocation_min_at_most / concave_allocation_max / concave_allocation_max_at_most\n"
              << "  convex_allocation_min_greedy / concave_allocation_max_greedy / decreasing_gain_max\n";

    api("【1】 convex_allocation_min(l, u, K, f)", "ConvexAllocation{ok, value, x}",
        "Σx_i = K・l[i] ≤ x_i ≤ u[i] で Σ f(i, x_i) を最小。f(i, ·) は下に凸。実行不可能なら ok = false", "O(N log(幅) log u)");
    RUN(const std::vector<long long> c = {1, 5, 9}, lo(3, 0), hi(3, 10));
    RUN(auto f = [&](int i, long long x) { return (x - c[i]) * (x - c[i]); });  // 目標位置 c[i] からのずれの 2 乗
    RUN(const auto r = convex_allocation_min(lo, hi, 9, f));
    SHOW(r.value, "合計 9 にして Σ(x_i − c_i)^2 を最小");
    SHOW(r.x, "各 x_i");
    SHOW(convex_allocation_min(lo, hi, 31, f).ok, "上限の合計 30 を超えるので実行不可能");

    api("【2】 convex_allocation_min_at_most(l, u, K, f)", "ConvexAllocation", "Σx_i ≤ K（ちょうどでなくてよい）で最小", "O(N log(幅) log u)");
    SHOW(convex_allocation_min_at_most(lo, hi, 9, f).value, "K を使い切らなくてもよい（ここでは Σc = 15 なので 9 を使い切る）");
    SHOW(convex_allocation_min_at_most(lo, hi, 100, f).x, "K が大きいなら Σ(x−c)^2 が 0 になる x = c");

    api("【3】 concave_allocation_max(l, u, K, g) / concave_allocation_max_at_most", "ConvexAllocation",
        "g(i, ·) が上に凸のとき Σ g(i, x_i) を最大（ちょうど K / K 以下）", "O(N log(幅) log u)");
    RUN(auto g = [&](int i, long long x) { return 2 * c[i] * x - x * x; });  // 上に凸
    SHOW(concave_allocation_max(lo, hi, 9, g).value, "g = −(x−c)^2 + c^2 なので最大 = c^2 の合計 − 最小のずれ");
    SHOW(concave_allocation_max_at_most(lo, hi, 9, g).x, "");

    api("【4】 convex_allocation_min_greedy / concave_allocation_max_greedy (l, u, K, f, at_most = false)", "ConvexAllocation",
        "K − Σl が小さいときの貪欲。限界値が最小のものから 1 つずつ（優先度付きキュー）", "O((N + K) log N)");
    SHOW(convex_allocation_min_greedy(lo, hi, 9, f).value, "【1】と同じ答え");
    SHOW(concave_allocation_max_greedy(lo, hi, 9, g, true).value, "最大化・Σx ≤ 9");

    api("【5】 decreasing_gain_max(a, K)", "long long",
        "ABC216 E 型。a[i] から 1 ずつ減る楽しさ（正の分だけ）を全体で最大 K 回まで取る最大値", "O(N log max a)");
    RUN(const std::vector<long long> a = {5, 3, 2});
    SHOW(decreasing_gain_max(a, 4), "5 + 4 + 3 + 3");
    SHOW(decreasing_gain_max(a, 100), "全部取って 15 + 6 + 3");
}

}  // namespace oc_demo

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
    oc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    oc_test::benchmark();    // 速度計測
    oc_demo::demo();         // 使い方デモ
    return 0;
}
