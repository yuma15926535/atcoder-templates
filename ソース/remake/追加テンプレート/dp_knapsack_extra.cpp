// =============================================================================
//  ナップサック追加分（個数無制限・個数制限付きの価値最大／価値上限版／部分和の復元）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  品物 i は重さ w[i]（1 以上）・価値 v[i]。dp[x] = 「重さの合計が x 以下」で作れる価値の最大（dp[0] = 0、全部 0 以上から始める）。
//  0-1 ナップサックの復元は既存の knapsackTemplateTest.txt にあるのでここには無い
//    例: 個数無制限（完全ナップサック）、個数制限付き（各品物 c 個まで）、
//        部分和の復元（ABC271 D（Flip and Adjust）: 各カードの表か裏を選んで合計をちょうど S にする）
//
//  機能一覧（w, v, c は int / long long どちらの vector でもよい。戻りの dp は long long）                計算量
//    knapsack_unbounded_max_dp(w, v, W)            個数無制限。dp[x]（x = 0..W）の vector                  O(NW)
//    knapsack_unbounded_max(w, v, W)               個数無制限。dp[W] だけ（最大価値）                      O(NW)
//    knapsack_unbounded_min_weight_by_value(w, v, Vsum)
//                                                  個数無制限。価値ちょうど x を作る最小の重さ（x = 0..Vsum。
//                                                  作れなければ LLONG_MAX）。v[i] は 1 以上               O(N·Vsum)
//    knapsack_bounded_binary_dp(w, v, c, W)        個数制限付き（二進分割）。dp[x] の vector               O(NW log c)
//    knapsack_bounded_binary_max(w, v, c, W)       同上。dp[W] だけ                                      O(NW log c)
//    knapsack_bounded_deque_dp(w, v, c, W)         個数制限付き（スライド最大値）。dp[x] の vector          O(NW)
//    knapsack_bounded_deque_max(w, v, c, W)        同上。dp[W] だけ                                      O(NW)
//    subset_sum_restore(a, S)                      a の部分集合で合計ちょうど S になる添字（昇順）の
//                                                  optional<vector<int>>。無ければ nullopt                O(N·S/64)
//    subset_sum_choose_restore(cand, S)            品物 i ごとに候補 cand[i][j] から 1 つ選んで合計ちょうど S。
//                                                  選んだ候補の番号 j（i ごと）の optional<vector<int>>。無ければ nullopt
//                                                                                                      O(Σ|cand[i]|·S/64)
//
//  注意: w[i] は 1 以上（0 以下の品物は無視する）。個数制限 c[i] は 0 以上（W / w[i] 個を超える分は意味がないので自動で切る）。
//        価値の合計が long long に収まること。v[i] が負でもよい（dp は「重さ x 以下で最大」なので負の品物は選ばれない）が、
//        min_weight_by_value は v[i] ≥ 1 のみ。部分和の a[i]・cand は 0 以上。
//        部分和の復元はビット列を (N + 1) 層ぶん持つので メモリ ≈ N·S/8 バイト（N = 2000, S = 2×10^5 で約 50MB）
//  速さの目安: N = 1000, W = 10^5 で 個数無制限 約 0.03 秒・価値上限版 約 0.05 秒・個数制限付き（c ≤ 100）二進分割 約 0.19 秒 / スライド最大値 約 0.17 秒。
//        部分和の復元は N = 2000, S = 2×10^5 で約 0.03 秒（c がもっと大きい・W が大きいときはスライド最大値の方が有利）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    kx_test::random_test()  … 全探索・定義どおりの DP・全部分集合との突き合わせ
//    kx_test::benchmark()    … 速度計測
//    kx_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
namespace dp_knapsack_extra_internal {
using u64 = unsigned long long;
// dst |= src << k（ビット数 words*64 の範囲。はみ出した分は捨てる。src と dst は別の領域）
inline void or_shift(const u64* src, u64* dst, int words, long long k) {
    if (k >= (long long)words * 64) return;
    const int ws = (int)(k >> 6), bs = (int)(k & 63);
    if (bs == 0) {
        for (int i = words - 1; i >= ws; --i) dst[i] |= src[i - ws];
    } else {
        for (int i = words - 1; i > ws; --i) dst[i] |= (src[i - ws] << bs) | (src[i - ws - 1] >> (64 - bs));
        dst[ws] |= src[0] << bs;
    }
}
inline bool get_bit(const u64* p, long long i) { return (p[i >> 6] >> (i & 63)) & 1ULL; }
}  // namespace dp_knapsack_extra_internal

// 個数無制限：dp[x] = 重さ x 以下の最大価値（x = 0..W）
template <class Wt, class Vt>
std::vector<long long> knapsack_unbounded_max_dp(const std::vector<Wt>& w, const std::vector<Vt>& v, long long W) {
    std::vector<long long> dp(W + 1, 0);
    for (size_t i = 0; i < w.size(); ++i) {
        const long long wi = w[i], vi = v[i];
        if (wi < 1 || wi > W) continue;
        for (long long x = wi; x <= W; ++x) {
            const long long c = dp[x - wi] + vi;
            if (c > dp[x]) dp[x] = c;
        }
    }
    return dp;
}
template <class Wt, class Vt>
long long knapsack_unbounded_max(const std::vector<Wt>& w, const std::vector<Vt>& v, long long W) {
    return knapsack_unbounded_max_dp(w, v, W)[W];
}

// 個数無制限：dp[x] = 価値ちょうど x を作る最小の重さ（作れなければ LLONG_MAX）。v[i] ≥ 1
template <class Wt, class Vt>
std::vector<long long> knapsack_unbounded_min_weight_by_value(const std::vector<Wt>& w, const std::vector<Vt>& v, long long Vsum) {
    std::vector<long long> dp(Vsum + 1, LLONG_MAX);
    dp[0] = 0;
    for (size_t i = 0; i < w.size(); ++i) {
        const long long wi = w[i], vi = v[i];
        if (vi < 1 || vi > Vsum) continue;
        for (long long x = vi; x <= Vsum; ++x) {
            if (dp[x - vi] == LLONG_MAX) continue;
            const long long c = dp[x - vi] + wi;
            if (c < dp[x]) dp[x] = c;
        }
    }
    return dp;
}

// 個数制限付き（二進分割）：dp[x] = 重さ x 以下の最大価値
template <class Wt, class Vt, class Ct>
std::vector<long long> knapsack_bounded_binary_dp(const std::vector<Wt>& w, const std::vector<Vt>& v, const std::vector<Ct>& c, long long W) {
    std::vector<long long> dp(W + 1, 0);
    for (size_t i = 0; i < w.size(); ++i) {
        const long long wi = w[i], vi = v[i];
        if (wi < 1 || wi > W) continue;
        long long rest = std::min<long long>(c[i], W / wi);
        for (long long k = 1; rest > 0; k <<= 1) {
            const long long take = std::min(k, rest);
            rest -= take;
            const long long ww = wi * take, vv = vi * take;
            for (long long x = W; x >= ww; --x) {
                const long long cand = dp[x - ww] + vv;
                if (cand > dp[x]) dp[x] = cand;
            }
        }
    }
    return dp;
}
template <class Wt, class Vt, class Ct>
long long knapsack_bounded_binary_max(const std::vector<Wt>& w, const std::vector<Vt>& v, const std::vector<Ct>& c, long long W) {
    return knapsack_bounded_binary_dp(w, v, c, W)[W];
}

// 個数制限付き（重さ mod w[i] ごとにスライド最大値）：dp[x] = 重さ x 以下の最大価値
template <class Wt, class Vt, class Ct>
std::vector<long long> knapsack_bounded_deque_dp(const std::vector<Wt>& w, const std::vector<Vt>& v, const std::vector<Ct>& c, long long W) {
    std::vector<long long> dp(W + 1, 0), qj(W + 1), qv(W + 1);  // qj: 個数 j、qv: dp[r + j·w] − j·v（単調デック）
    for (size_t i = 0; i < w.size(); ++i) {
        const long long wi = w[i], vi = v[i];
        if (wi < 1 || wi > W) continue;
        const long long ci = std::min<long long>(c[i], W / wi);
        if (ci <= 0) continue;
        for (long long r = 0; r < wi; ++r) {
            long long head = 0, tail = 0, j = 0;
            for (long long x = r; x <= W; x += wi, ++j) {
                const long long val = dp[x] - j * vi;
                while (tail > head && qv[tail - 1] <= val) --tail;
                qj[tail] = j, qv[tail] = val, ++tail;
                while (qj[head] < j - ci) ++head;
                dp[x] = qv[head] + j * vi;
            }
        }
    }
    return dp;
}
template <class Wt, class Vt, class Ct>
long long knapsack_bounded_deque_max(const std::vector<Wt>& w, const std::vector<Vt>& v, const std::vector<Ct>& c, long long W) {
    return knapsack_bounded_deque_dp(w, v, c, W)[W];
}

// 部分和の復元：a[i] ≥ 0 から合計ちょうど S になる添字（昇順）。無ければ nullopt
template <class T>
std::optional<std::vector<int>> subset_sum_restore(const std::vector<T>& a, long long S) {
    using namespace dp_knapsack_extra_internal;
    if (S < 0) return std::nullopt;
    const int n = (int)a.size(), words = (int)(S >> 6) + 1;
    std::vector<u64> dp((size_t)(n + 1) * words, 0);  // 第 i 層 = 先頭 i 個で作れる合計の集合
    dp[0] = 1;
    for (int i = 0; i < n; ++i) {
        u64* cur = &dp[(size_t)i * words];
        u64* nxt = cur + words;
        std::copy(cur, cur + words, nxt);
        or_shift(cur, nxt, words, (long long)a[i]);
    }
    if (!get_bit(&dp[(size_t)n * words], S)) return std::nullopt;
    std::vector<int> res;
    long long s = S;
    for (int i = n - 1; i >= 0; --i) {
        if (get_bit(&dp[(size_t)i * words], s)) continue;  // i 番目を使わなくても作れる
        res.push_back(i);
        s -= (long long)a[i];
    }
    std::reverse(res.begin(), res.end());
    return res;
}

// 品物 i ごとに候補 cand[i][j]（0 以上）から 1 つ選んで合計ちょうど S。選んだ候補の番号 j を i ごとに返す
template <class T>
std::optional<std::vector<int>> subset_sum_choose_restore(const std::vector<std::vector<T>>& cand, long long S) {
    using namespace dp_knapsack_extra_internal;
    if (S < 0) return std::nullopt;
    const int n = (int)cand.size(), words = (int)(S >> 6) + 1;
    std::vector<u64> dp((size_t)(n + 1) * words, 0);
    dp[0] = 1;
    for (int i = 0; i < n; ++i) {
        const u64* cur = &dp[(size_t)i * words];
        u64* nxt = &dp[(size_t)(i + 1) * words];
        for (const T& x : cand[i]) or_shift(cur, nxt, words, (long long)x);
    }
    if (!get_bit(&dp[(size_t)n * words], S)) return std::nullopt;
    std::vector<int> res(n, -1);
    long long s = S;
    for (int i = n - 1; i >= 0; --i) {
        const u64* cur = &dp[(size_t)i * words];
        for (int j = 0; j < (int)cand[i].size(); ++j) {
            const long long x = (long long)cand[i][j];
            if (x <= s && get_bit(cur, s - x)) {
                res[i] = j, s -= x;
                break;
            }
        }
    }
    return res;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace kx_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define KX_CHECK(...)                                                                                  \
    do {                                                                                               \
        if (!(__VA_ARGS__)) {                                                                          \
            std::cerr << "[dp_knapsack_extra] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                              \
        }                                                                                              \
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

// 愚直解：個数の組を全部列挙して「使った重さ → 最大価値」を作り、prefix max で dp にする
static std::vector<ll> brute_dp(const std::vector<ll>& w, const std::vector<ll>& v, const std::vector<ll>& c, ll W) {
    const ll NEG = LLONG_MIN;
    std::vector<ll> best(W + 1, NEG);
    const int n = (int)w.size();
    std::function<void(int, ll, ll)> rec = [&](int i, ll wt, ll val) {
        if (i == n) {
            best[wt] = std::max(best[wt], val);
            return;
        }
        for (ll k = 0; k <= c[i] && wt + k * w[i] <= W; ++k) rec(i + 1, wt + k * w[i], val + k * v[i]);
    };
    rec(0, 0, 0);
    for (ll x = 1; x <= W; ++x) best[x] = std::max(best[x], best[x - 1]);
    return best;
}

// 定義どおりの DP：dp'[x] = max_k dp[x − k·w] + k·v（k ≤ c）
static std::vector<ll> def_dp(const std::vector<ll>& w, const std::vector<ll>& v, const std::vector<ll>& c, ll W) {
    std::vector<ll> dp(W + 1, 0);
    for (size_t i = 0; i < w.size(); ++i) {
        std::vector<ll> nd = dp;
        for (ll x = 0; x <= W; ++x)
            for (ll k = 1; k <= c[i] && k * w[i] <= x; ++k) nd[x] = std::max(nd[x], dp[x - k * w[i]] + k * v[i]);
        dp = nd;
    }
    return dp;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll cases = 0;
    const ll BIG = 1000000000000000000LL;
    // 小さい入力：全探索と比較
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 4);
        const ll W = rnd(rng, 0, 18);
        std::vector<ll> w(n), v(n), c(n), inf(n, BIG);
        for (int i = 0; i < n; ++i) w[i] = rnd(rng, 1, 9), v[i] = rnd(rng, -3, 9), c[i] = rnd(rng, 0, 4);
        const std::vector<int> wi(w.begin(), w.end()), vi(v.begin(), v.end()), ci(c.begin(), c.end());  // int 版も通す
        {  // 個数無制限
            std::vector<ll> cc(n, W);  // W 個あれば無制限と同じ
            const auto ref = brute_dp(w, v, cc, W);
            KX_CHECK(knapsack_unbounded_max_dp(w, v, W) == ref);
            KX_CHECK(knapsack_unbounded_max_dp(wi, vi, W) == ref);
            KX_CHECK(knapsack_unbounded_max(w, v, W) == ref[W]);
            KX_CHECK(knapsack_unbounded_max(wi, vi, W) == ref[W]);
            KX_CHECK(knapsack_bounded_binary_dp(w, v, inf, W) == ref);  // c が極端に大きくても無制限と同じ
            KX_CHECK(knapsack_bounded_deque_dp(w, v, inf, W) == ref);
            cases += 6;
        }
        {  // 個数制限付き
            const auto ref = brute_dp(w, v, c, W);
            KX_CHECK(knapsack_bounded_binary_dp(w, v, c, W) == ref);
            KX_CHECK(knapsack_bounded_deque_dp(w, v, c, W) == ref);
            KX_CHECK(knapsack_bounded_binary_dp(wi, vi, ci, W) == ref);
            KX_CHECK(knapsack_bounded_deque_dp(wi, vi, ci, W) == ref);
            KX_CHECK(knapsack_bounded_binary_max(w, v, c, W) == ref[W]);
            KX_CHECK(knapsack_bounded_deque_max(w, v, c, W) == ref[W]);
            cases += 6;
        }
        {  // 価値ちょうど → 最小の重さ
            const ll Vs = rnd(rng, 0, 25);
            std::vector<ll> vv(n);
            for (int i = 0; i < n; ++i) vv[i] = rnd(rng, 1, 9);
            std::vector<ll> minw(Vs + 1, LLONG_MAX);
            std::function<void(int, ll, ll)> rec = [&](int i, ll wt, ll val) {
                if (i == n) {
                    minw[val] = std::min(minw[val], wt);
                    return;
                }
                for (ll k = 0; val + k * vv[i] <= Vs; ++k) rec(i + 1, wt + k * w[i], val + k * vv[i]);
            };
            rec(0, 0, 0);
            KX_CHECK(knapsack_unbounded_min_weight_by_value(w, vv, Vs) == minw);
            cases += 1;
        }
    }
    // 中くらいの入力：定義どおりの DP と比較（c が大きい場合・W 未満の重さ・w が W より大きい品物も）
    for (int it = 0; it < 40 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 10);
        const ll W = rnd(rng, 0, 130);
        std::vector<ll> w(n), v(n), c(n);
        for (int i = 0; i < n; ++i) {
            w[i] = rnd(rng, 1, rng() % 4 == 0 ? 200 : 30), v[i] = rnd(rng, -5, 50);
            c[i] = rng() % 5 == 0 ? rnd(rng, 100, 100000) : rnd(rng, 0, 12);
        }
        const auto ref = def_dp(w, v, c, W);
        KX_CHECK(knapsack_bounded_binary_dp(w, v, c, W) == ref);
        KX_CHECK(knapsack_bounded_deque_dp(w, v, c, W) == ref);
        cases += 2;
    }
    // 部分和の復元（S が 64 をまたぐ大きさも）
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 12);
        const ll S = rng() % 3 == 0 ? rnd(rng, 0, 260) : rnd(rng, 0, 40);
        const ll amax = rng() % 2 ? 10 : 70;
        std::vector<ll> a(n);
        for (auto& x : a) x = rnd(rng, 0, amax);
        std::vector<char> reach(S + 1, 0);
        for (int m = 0; m < (1 << n); ++m) {
            ll s = 0;
            for (int i = 0; i < n; ++i)
                if (m >> i & 1) s += a[i];
            if (s <= S) reach[s] = 1;
        }
        const auto res = subset_sum_restore(a, S);
        KX_CHECK(res.has_value() == (bool)reach[S]);
        if (res) {
            ll s = 0;
            int prev = -1;
            for (int i : *res) {
                KX_CHECK(i > prev && i < n);
                prev = i, s += a[i];
            }
            KX_CHECK(s == S);
        }
        const std::vector<int> a32(a.begin(), a.end());
        KX_CHECK(subset_sum_restore(a32, S).has_value() == (bool)reach[S]);
        cases += 3;
    }
    KX_CHECK(!subset_sum_restore(std::vector<ll>{1, 2}, -1).has_value());
    // 候補から 1 つずつ選ぶ版
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 5);
        const ll S = rng() % 3 == 0 ? rnd(rng, 0, 260) : rnd(rng, 0, 25);
        const ll vmax = rng() % 2 ? 9 : 90;
        std::vector<std::vector<ll>> cand(n);
        for (auto& cs : cand) {
            cs.resize(rng() % 8 == 0 ? 0 : (size_t)rnd(rng, 1, 3));
            for (auto& x : cs) x = rnd(rng, 0, vmax);
        }
        bool ok = false;
        std::function<void(int, ll)> rec = [&](int i, ll s) {
            if (s > S) return;
            if (i == n) {
                if (s == S) ok = true;
                return;
            }
            for (ll x : cand[i]) rec(i + 1, s + x);
        };
        rec(0, 0);
        const auto res = subset_sum_choose_restore(cand, S);
        KX_CHECK(res.has_value() == ok);
        if (res) {
            KX_CHECK((int)res->size() == n);
            ll s = 0;
            for (int i = 0; i < n; ++i) {
                KX_CHECK((*res)[i] >= 0 && (*res)[i] < (int)cand[i].size());
                s += cand[i][(*res)[i]];
            }
            KX_CHECK(s == S);
        }
        cases += 2;
    }
    std::cout << "[dp_knapsack_extra] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[dp_knapsack_extra] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 50 : 1000;
    const ll W = TEST_SCALE == 1 ? 2000 : 100000;
    std::vector<ll> w(N), v(N), c(N);
    for (int i = 0; i < N; ++i) w[i] = rnd(rng, 1, 1000), v[i] = rnd(rng, 1, 1000000000), c[i] = rnd(rng, 1, 100);
    ll chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    chk += knapsack_unbounded_max(w, v, W) % 1000;
    std::cout << "[dp_knapsack_extra] benchmark: unbounded_max N=" << N << " W=" << W << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    std::vector<ll> sv(N);
    for (auto& x : sv) x = rnd(rng, 1, 1000);
    t0 = std::chrono::steady_clock::now();
    chk += knapsack_unbounded_min_weight_by_value(w, sv, W)[W / 2] % 1000;
    std::cout << "[dp_knapsack_extra] benchmark: unbounded_min_weight_by_value N=" << N << " Vsum=" << W << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += knapsack_bounded_binary_max(w, v, c, W) % 1000;
    std::cout << "[dp_knapsack_extra] benchmark: bounded_binary_max N=" << N << " W=" << W << " c<=100 " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += knapsack_bounded_deque_max(w, v, c, W) % 1000;
    std::cout << "[dp_knapsack_extra] benchmark: bounded_deque_max N=" << N << " W=" << W << " c<=100 " << elapsed_ms(t0) << " ms\n";
    const int M = TEST_SCALE == 1 ? 100 : 2000;
    const ll S = TEST_SCALE == 1 ? 1000 : 200000;
    std::vector<ll> a(M);
    for (auto& x : a) x = rnd(rng, 1, 200000);
    t0 = std::chrono::steady_clock::now();
    const auto r = subset_sum_restore(a, S);
    std::cout << "[dp_knapsack_extra] benchmark: subset_sum_restore N=" << M << " S=" << S << " " << elapsed_ms(t0) << " ms  (check " << (r ? (ll)r->size() : -1) << ", " << chk % 7 << ")\n";
}

}  // namespace kx_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace kx_demo {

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
#define SHOW(expr, comment) kx_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    kx_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("ナップサック追加分（dp_knapsack_extra） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  knapsack_unbounded_max_dp / knapsack_unbounded_max / knapsack_unbounded_min_weight_by_value\n"
              << "  knapsack_bounded_binary_dp / knapsack_bounded_binary_max / knapsack_bounded_deque_dp / knapsack_bounded_deque_max\n"
              << "  subset_sum_restore / subset_sum_choose_restore\n";

    api("【1】 knapsack_unbounded_max_dp(w, v, W) / knapsack_unbounded_max(w, v, W)", "vector<long long> / long long",
        "個数無制限。dp[x] = 重さ x 以下の最大価値 / dp[W]", "O(NW)");
    RUN(const std::vector<long long> w = {3, 4, 5}, v = {4, 5, 7});
    SHOW(knapsack_unbounded_max_dp(w, v, 10), "x = 0..10");
    SHOW(knapsack_unbounded_max(w, v, 10), "5 + 5 で重さ 10 → 価値 14");

    api("【2】 knapsack_unbounded_min_weight_by_value(w, v, Vsum)", "vector<long long>",
        "個数無制限。価値ちょうど x を作る最小の重さ（作れなければ LLONG_MAX）。v[i] ≥ 1。重さが大きく価値が小さいナップサックで使う", "O(N·Vsum)");
    SHOW(knapsack_unbounded_min_weight_by_value(w, v, 12), "x = 0..12（価値 1, 2, 3 は作れない）");

    api("【3】 knapsack_bounded_binary_dp / _max (w, v, c, W)", "vector<long long> / long long",
        "個数制限付き（品物 i は c[i] 個まで）。二進分割", "O(NW log c)");
    RUN(const std::vector<long long> c = {1, 2, 1});
    SHOW(knapsack_bounded_binary_dp(w, v, c, 10), "c が小さいので無制限より小さくなりうる");
    SHOW(knapsack_bounded_binary_max(w, v, c, 10), "");

    api("【4】 knapsack_bounded_deque_dp / _max (w, v, c, W)", "vector<long long> / long long",
        "個数制限付き。重さの mod ごとにスライド最大値（c が大きいときはこちらが速い）", "O(NW)");
    SHOW(knapsack_bounded_deque_dp(w, v, c, 10), "二進分割と同じ答え");
    SHOW(knapsack_bounded_deque_max(w, v, c, 10), "");

    api("【5】 subset_sum_restore(a, S)", "optional<vector<int>>", "a の部分集合で合計ちょうど S になる添字（昇順）。無ければ nullopt", "O(N·S/64)");
    RUN(const std::vector<long long> a = {3, 34, 4, 12, 5, 2});
    SHOW(subset_sum_restore(a, 9), "a[2] + a[4] = 4 + 5（添字を返す）");
    SHOW(subset_sum_restore(a, 30), "作れない");

    api("【6】 subset_sum_choose_restore(cand, S)", "optional<vector<int>>",
        "ABC271 D 型。品物 i ごとに候補 cand[i] から 1 つ選んで合計ちょうど S。選んだ候補の番号を返す", "O(Σ|cand[i]|·S/64)");
    RUN(const std::vector<std::vector<long long>> cand = {{1, 9}, {5, 2}, {4, 6}});  // カード i は表 / 裏
    SHOW(subset_sum_choose_restore(cand, 12), "1 + 5 + 6 → 番号 {0, 0, 1}");
    SHOW(subset_sum_choose_restore(cand, 100), "作れない");
}

}  // namespace kx_demo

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
    kx_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    kx_test::benchmark();    // 速度計測
    kx_demo::demo();         // 使い方デモ
    return 0;
}
