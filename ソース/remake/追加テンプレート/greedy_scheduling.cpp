// =============================================================================
//  スケジューリングの貪欲（締切付き利益最大・Moore-Hodgson・Smith 則・Johnson 法・交換論法の並び替え）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  仕事を「どの順に・どれを選んで」処理するかを O(N log N) で決める。返す order / chosen は 0 始まりの仕事の番号で、
//  実行する順（先頭から順に処理する）
//    例: ABC137 D（Summer Vacation: 仕事を受けると A_i 日後に B_i 円。M 日以内に受け取れる最大報酬）
//
//  機能一覧（t, d, p, a, b, w は int / long long どちらの vector でもよい）                          計算量
//    deadline_profit_max(d, p)         各仕事は 1 単位時間・締切 d[i]（時刻 1..d[i] のどれかの枠で行う）・利益 p[i]。
//                                      DeadlineProfitResult{profit（最大利益）, chosen（選んだ仕事。k 番目が時刻 k の枠）}   O(N log N)
//                                      （利益が 0 以下・締切が 0 以下の仕事は選ばない）
//    summer_vacation_max(A, B, M)      ABC137 D 型。仕事 i は受けると A[i] 日後に B[i] 円。1 日 1 つまで・今日から M 日以内に
//                                      受け取れるものだけ。最大報酬（long long）                              O(N log N)
//    moore_hodgson(t, d)               処理時間 t[i]・締切 d[i]（時刻 d[i] までに終える）の仕事を 1 台で。間に合う最大個数と
//                                      その仕事を実行する順 MooreHodgsonResult{count, order}                O(N log N)
//    smith_order(t, w)                 Σ w[i]·（仕事 i の完了時刻）の最小化。t[i]/w[i] の小さい順（Smith 則）。
//                                      WeightedCompletionResult{value, order}（t[i] ≥ 0, w[i] ≥ 1）          O(N log N)
//    johnson_order(a, b)               2 機械フローショップ（各仕事を機械 1 で a[i]、続けて機械 2 で b[i] 処理）。
//                                      最小の makespan と順番 JohnsonResult{makespan, order}               O(N log N)
//    sort_by_exchange(v, better)       v をその場で並べ替える。better(x, y) = 「x を y より先にした方がよい」     O(N log N)
//    order_by_exchange(n, better)      添字 0..n−1 を better(i, j)（i を j より先にした方がよい）で並べた vector<int>   O(N log N)
//
//  注意: 締切付き利益の枠は時刻 1, 2, …（締切 d は「d 番目の枠まで」）。Moore-Hodgson・Smith・Johnson の時刻は 0 から始まる
//        t・w・利益の合計が long long に収まること（Smith の値だけは内部で __int128、返すとき long long に切る）。
//        better は「x と y が同じくらい良いとき両方 false」にする（better(x, x) が true だと std の並べ替えが壊れる）。
//        さらに推移的（x が y より先、y が z より先なら x が z より先）でなければならない。
//        例: Smith 則なら better(i, j) = t[i]·w[j] < t[j]·w[i]（隣り合う 2 つを入れ替えて得になる条件が「ある値の大小」で書けるとき使える）
//  速さの目安: N = 2×10^5 で どれも 約 0.02〜0.3 秒（deadline_profit_max・summer_vacation_max が重めで約 0.1〜0.3 秒、smith_order・johnson_order は約 0.03〜0.1 秒。実行環境の混み具合で変わる）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    gs_test::random_test()  … 全順列・全部分集合・別実装との突き合わせ
//    gs_test::benchmark()    … 速度計測
//    gs_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
// 締切付き利益最大の結果。chosen は実行する順（k 番目の仕事は時刻 k の枠）
struct DeadlineProfitResult {
    long long profit = 0;
    std::vector<int> chosen;
};
struct MooreHodgsonResult {
    int count = 0;
    std::vector<int> order;
};
struct WeightedCompletionResult {
    long long value = 0;
    std::vector<int> order;
};
struct JohnsonResult {
    long long makespan = 0;
    std::vector<int> order;
};

// 各仕事 1 単位時間・締切 d[i]（時刻 1..d[i] の枠）・利益 p[i]。利益が 0 以下・締切が 0 以下の仕事は選ばない
template <class Dt, class Pt>
DeadlineProfitResult deadline_profit_max(const std::vector<Dt>& d, const std::vector<Pt>& p) {
    const int n = (int)d.size();
    std::vector<int> idx;
    idx.reserve(n);
    for (int i = 0; i < n; ++i)
        if ((long long)d[i] >= 1 && (long long)p[i] > 0) idx.push_back(i);
    std::stable_sort(idx.begin(), idx.end(), [&](int x, int y) { return (long long)d[x] < (long long)d[y]; });
    std::priority_queue<std::pair<long long, int>, std::vector<std::pair<long long, int>>, std::greater<std::pair<long long, int>>> pq;
    for (int i : idx) {
        pq.push({(long long)p[i], i});
        if ((long long)pq.size() > (long long)d[i]) pq.pop();  // 枠が足りない → 利益最小のものを諦める
    }
    DeadlineProfitResult res;
    __int128 sum = 0;
    while (!pq.empty()) {
        res.chosen.push_back(pq.top().second);
        sum += pq.top().first;
        pq.pop();
    }
    res.profit = (long long)sum;
    std::stable_sort(res.chosen.begin(), res.chosen.end(), [&](int x, int y) { return (long long)d[x] != (long long)d[y] ? (long long)d[x] < (long long)d[y] : x < y; });
    return res;
}

// ABC137 D 型：仕事 i は受けると A[i] 日後に B[i] 円。1 日 1 つ・今日から M 日以内に受け取れるものだけ → 最大報酬
template <class At, class Bt>
long long summer_vacation_max(const std::vector<At>& A, const std::vector<Bt>& B, long long M) {
    std::vector<long long> d(A.size());
    for (size_t i = 0; i < A.size(); ++i) d[i] = M - (long long)A[i] + 1;  // 受けられる日が 0..M−A[i] の M−A[i]+1 枠
    return deadline_profit_max(d, B).profit;
}

// Moore-Hodgson：処理時間 t[i]・締切 d[i]（時刻 d[i] までに終える）。間に合う最大個数とその仕事の実行順（締切の昇順）
template <class Tt, class Dt>
MooreHodgsonResult moore_hodgson(const std::vector<Tt>& t, const std::vector<Dt>& d) {
    const int n = (int)t.size();
    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::stable_sort(idx.begin(), idx.end(), [&](int x, int y) { return (long long)d[x] < (long long)d[y]; });
    std::priority_queue<std::pair<long long, int>> pq;  // 処理時間の最大ヒープ
    long long total = 0;
    for (int i : idx) {
        pq.push({(long long)t[i], i});
        total += (long long)t[i];
        if (total > (long long)d[i]) {  // 間に合わない → 処理時間が最長の仕事を諦める
            total -= pq.top().first;
            pq.pop();
        }
    }
    MooreHodgsonResult res;
    while (!pq.empty()) res.order.push_back(pq.top().second), pq.pop();
    std::stable_sort(res.order.begin(), res.order.end(), [&](int x, int y) { return (long long)d[x] != (long long)d[y] ? (long long)d[x] < (long long)d[y] : x < y; });
    res.count = (int)res.order.size();
    return res;
}

// Smith 則：Σ w[i]·C[i]（C[i] = 仕事 i の完了時刻）を最小にする。t[i]/w[i] の小さい順。t[i] ≥ 0, w[i] ≥ 1
template <class Tt, class Wt>
WeightedCompletionResult smith_order(const std::vector<Tt>& t, const std::vector<Wt>& w) {
    const int n = (int)t.size();
    WeightedCompletionResult res;
    res.order.resize(n);
    for (int i = 0; i < n; ++i) res.order[i] = i;
    std::stable_sort(res.order.begin(), res.order.end(), [&](int x, int y) { return (__int128)(long long)t[x] * (long long)w[y] < (__int128)(long long)t[y] * (long long)w[x]; });
    __int128 sum = 0, c = 0;
    for (int i : res.order) c += (long long)t[i], sum += c * (long long)w[i];
    res.value = (long long)sum;
    return res;
}

// Johnson 法：2 機械フローショップ（機械 1 で a[i]、続けて機械 2 で b[i]）の最小 makespan と順番
template <class At, class Bt>
JohnsonResult johnson_order(const std::vector<At>& a, const std::vector<Bt>& b) {
    const int n = (int)a.size();
    std::vector<int> first, second;
    for (int i = 0; i < n; ++i) ((long long)a[i] <= (long long)b[i] ? first : second).push_back(i);
    std::stable_sort(first.begin(), first.end(), [&](int x, int y) { return (long long)a[x] < (long long)a[y]; });    // a が小さい順
    std::stable_sort(second.begin(), second.end(), [&](int x, int y) { return (long long)b[x] > (long long)b[y]; });  // b が大きい順
    JohnsonResult res;
    res.order = first;
    res.order.insert(res.order.end(), second.begin(), second.end());
    long long c1 = 0, c2 = 0;
    for (int i : res.order) {
        c1 += (long long)a[i];
        c2 = std::max(c2, c1) + (long long)b[i];
    }
    res.makespan = c2;
    return res;
}

// 交換論法の並び替え：better(x, y) = 「x を y より先にした方がよい」。同じくらいなら両方 false、推移的であること
template <class T, class Better>
void sort_by_exchange(std::vector<T>& v, Better better) {
    std::stable_sort(v.begin(), v.end(), better);
}
template <class Better>
std::vector<int> order_by_exchange(int n, Better better) {
    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::stable_sort(idx.begin(), idx.end(), better);
    return idx;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace gs_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define GS_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[greedy_scheduling] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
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

// 並べた順 ord で k 番目（1 始まり）の仕事が d ≥ k か
static bool slots_ok(const std::vector<ll>& d, const std::vector<int>& ord) {
    for (size_t k = 0; k < ord.size(); ++k)
        if (d[ord[k]] < (ll)k + 1) return false;
    return true;
}
// 順に処理して全部が締切に間に合うか
static bool in_time(const std::vector<ll>& t, const std::vector<ll>& d, const std::vector<int>& ord) {
    ll c = 0;
    for (int i : ord) {
        c += t[i];
        if (c > d[i]) return false;
    }
    return true;
}
static bool is_distinct_in_range(const std::vector<int>& ord, int n) {
    std::vector<char> seen(n, 0);
    for (int i : ord) {
        if (i < 0 || i >= n || seen[i]) return false;
        seen[i] = 1;
    }
    return true;
}
static ll wsum(const std::vector<ll>& t, const std::vector<ll>& w, const std::vector<int>& ord) {
    ll c = 0, s = 0;
    for (int i : ord) c += t[i], s += w[i] * c;
    return s;
}
static ll makespan(const std::vector<ll>& a, const std::vector<ll>& b, const std::vector<int>& ord) {
    ll c1 = 0, c2 = 0;
    for (int i : ord) c1 += a[i], c2 = std::max(c2, c1) + b[i];
    return c2;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll cases = 0;
    // ---- 締切付き利益最大：全部分集合（締切の昇順に並べて d[k] ≥ k か）----
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 8);
        std::vector<ll> d(n), p(n);
        for (int i = 0; i < n; ++i) d[i] = rnd(rng, -1, 6), p[i] = rnd(rng, -2, 9);
        ll best = 0;
        for (int m = 0; m < (1 << n); ++m) {
            std::vector<int> ord;
            ll s = 0;
            for (int i = 0; i < n; ++i)
                if (m >> i & 1) ord.push_back(i), s += p[i];
            std::stable_sort(ord.begin(), ord.end(), [&](int x, int y) { return d[x] < d[y]; });
            if (slots_ok(d, ord)) best = std::max(best, s);
        }
        const auto r = deadline_profit_max(d, p);
        GS_CHECK(r.profit == best);
        GS_CHECK(is_distinct_in_range(r.chosen, n) && slots_ok(d, r.chosen));
        ll s = 0;
        for (int i : r.chosen) s += p[i];
        GS_CHECK(s == r.profit);
        const std::vector<int> di(d.begin(), d.end()), pi(p.begin(), p.end());
        GS_CHECK(deadline_profit_max(di, pi).profit == best);
        cases += 4;
    }
    // 別実装（利益の大きい順に、空いている最も遅い枠へ）と比較
    for (int it = 0; it < 100 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 150);
        const ll D = rnd(rng, 1, 60);
        std::vector<ll> d(n), p(n);
        for (int i = 0; i < n; ++i) d[i] = rnd(rng, 0, D), p[i] = rnd(rng, 0, 1000);
        std::vector<int> idx(n);
        for (int i = 0; i < n; ++i) idx[i] = i;
        std::sort(idx.begin(), idx.end(), [&](int x, int y) { return p[x] > p[y]; });
        std::vector<char> used(D + 2, 0);
        ll best = 0;
        for (int i : idx) {
            for (ll s = d[i]; s >= 1; --s)
                if (!used[s]) {
                    used[s] = 1, best += p[i];
                    break;
                }
        }
        GS_CHECK(deadline_profit_max(d, p).profit == best);
        cases += 1;
    }
    // ---- Summer Vacation：日ごとにどの仕事を受けるかの全探索 ----
    for (int it = 0; it < 800 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 6);
        const int M = (int)rnd(rng, 0, 6);
        std::vector<ll> A(n), B(n);
        for (int i = 0; i < n; ++i) A[i] = rnd(rng, 1, 7), B[i] = rnd(rng, 0, 9);
        std::function<ll(int, int)> rec = [&](int day, int mask) -> ll {
            if (day == M) return 0;
            ll r = rec(day + 1, mask);  // 何も受けない
            for (int i = 0; i < n; ++i)
                if (!(mask >> i & 1) && day + A[i] <= M) r = std::max(r, B[i] + rec(day + 1, mask | 1 << i));
            return r;
        };
        GS_CHECK(summer_vacation_max(A, B, M) == rec(0, 0));
        cases += 1;
    }
    // ---- Moore-Hodgson：全部分集合 ----
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 8);
        std::vector<ll> t(n), d(n);
        for (int i = 0; i < n; ++i) t[i] = rnd(rng, 0, 6), d[i] = rnd(rng, -1, 16);
        int best = 0;
        for (int m = 0; m < (1 << n); ++m) {
            std::vector<int> ord;
            for (int i = 0; i < n; ++i)
                if (m >> i & 1) ord.push_back(i);
            std::stable_sort(ord.begin(), ord.end(), [&](int x, int y) { return d[x] < d[y]; });
            if (in_time(t, d, ord)) best = std::max(best, (int)ord.size());
        }
        const auto r = moore_hodgson(t, d);
        GS_CHECK(r.count == best);
        GS_CHECK((int)r.order.size() == r.count && is_distinct_in_range(r.order, n) && in_time(t, d, r.order));
        const std::vector<int> ti(t.begin(), t.end()), di(d.begin(), d.end());
        GS_CHECK(moore_hodgson(ti, di).count == best);
        cases += 4;
    }
    // 別実装（締切順に並べて「j 個終えるのに必要な最小の時間」を持つ DP）と比較
    for (int it = 0; it < 100 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 80);
        std::vector<ll> t(n), d(n);
        for (int i = 0; i < n; ++i) t[i] = rnd(rng, 0, 20), d[i] = rnd(rng, -2, 300);
        std::vector<int> idx(n);
        for (int i = 0; i < n; ++i) idx[i] = i;
        std::stable_sort(idx.begin(), idx.end(), [&](int x, int y) { return d[x] < d[y]; });
        std::vector<ll> dp(n + 1, LLONG_MAX);
        dp[0] = 0;
        for (int i : idx)
            for (int j = n; j >= 1; --j)
                if (dp[j - 1] != LLONG_MAX && dp[j - 1] + t[i] <= d[i]) dp[j] = std::min(dp[j], dp[j - 1] + t[i]);
        int best = 0;
        for (int j = 0; j <= n; ++j)
            if (dp[j] != LLONG_MAX) best = j;
        const auto r = moore_hodgson(t, d);
        GS_CHECK(r.count == best && in_time(t, d, r.order));
        cases += 1;
    }
    // ---- Smith 則・Johnson 法・sort_by_exchange：全順列 ----
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 6);
        std::vector<ll> t(n), w(n), a(n), b(n);
        for (int i = 0; i < n; ++i) t[i] = rnd(rng, 0, 6), w[i] = rnd(rng, 1, 6), a[i] = rnd(rng, 0, 7), b[i] = rnd(rng, 0, 7);
        std::vector<int> perm(n);
        for (int i = 0; i < n; ++i) perm[i] = i;
        ll bw = LLONG_MAX, bm = LLONG_MAX;
        do {
            bw = std::min(bw, wsum(t, w, perm));
            bm = std::min(bm, makespan(a, b, perm));
        } while (std::next_permutation(perm.begin(), perm.end()));
        const auto s = smith_order(t, w);
        GS_CHECK(s.value == bw && is_distinct_in_range(s.order, n) && (int)s.order.size() == n && wsum(t, w, s.order) == bw);
        const auto j = johnson_order(a, b);
        GS_CHECK(j.makespan == bm && is_distinct_in_range(j.order, n) && (int)j.order.size() == n && makespan(a, b, j.order) == bm);
        const std::vector<int> ti(t.begin(), t.end()), wi(w.begin(), w.end());
        GS_CHECK(smith_order(ti, wi).value == bw);
        // 交換論法：better(i, j) = t[i]·w[j] < t[j]·w[i]
        const auto o = order_by_exchange(n, [&](int x, int y) { return t[x] * w[y] < t[y] * w[x]; });
        GS_CHECK(is_distinct_in_range(o, n) && wsum(t, w, o) == bw);
        std::vector<std::pair<ll, ll>> v(n);
        for (int i = 0; i < n; ++i) v[i] = {t[i], w[i]};
        sort_by_exchange(v, [](const std::pair<ll, ll>& x, const std::pair<ll, ll>& y) { return x.first * y.second < y.first * x.second; });
        ll c = 0, sum = 0;
        for (const auto& pr : v) c += pr.first, sum += pr.second * c;
        GS_CHECK(sum == bw);
        cases += 8;
    }
    std::cout << "[greedy_scheduling] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[greedy_scheduling] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 1500 : 200000;  // _GLIBCXX_DEBUG ではヒープ操作が O(N) になるので小さく
    std::vector<ll> d(N), p(N), t(N), w(N), a(N), b(N);
    for (int i = 0; i < N; ++i) {
        d[i] = rnd(rng, 1, 1000000000), p[i] = rnd(rng, 1, 1000000000);
        t[i] = rnd(rng, 1, 1000000), w[i] = rnd(rng, 1, 1000000), a[i] = rnd(rng, 1, 1000000000), b[i] = rnd(rng, 1, 1000000000);
    }
    std::vector<ll> d2(N);
    for (int i = 0; i < N; ++i) d2[i] = rnd(rng, 1, 100000000);  // 締切が厳しめ（t の合計は約 10^11）
    ll chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    chk += deadline_profit_max(d, p).profit % 1000;
    std::cout << "[greedy_scheduling] benchmark: deadline_profit_max N=" << N << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += summer_vacation_max(a, b, 1000000000) % 1000;
    std::cout << "[greedy_scheduling] benchmark: summer_vacation_max N=" << N << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += moore_hodgson(t, d2).count;
    std::cout << "[greedy_scheduling] benchmark: moore_hodgson N=" << N << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += smith_order(t, w).value % 1000;
    std::cout << "[greedy_scheduling] benchmark: smith_order N=" << N << " " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    chk += johnson_order(a, b).makespan % 1000;
    std::cout << "[greedy_scheduling] benchmark: johnson_order N=" << N << " " << elapsed_ms(t0) << " ms  (check " << chk % 7 << ")\n";
}

}  // namespace gs_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace gs_demo {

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
#define SHOW(expr, comment) gs_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    gs_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("スケジューリングの貪欲（greedy_scheduling） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  deadline_profit_max / summer_vacation_max / moore_hodgson / smith_order / johnson_order\n"
              << "  sort_by_exchange / order_by_exchange\n"
              << "  結果の型: DeadlineProfitResult{profit, chosen} / MooreHodgsonResult{count, order} / WeightedCompletionResult{value, order} / JohnsonResult{makespan, order}\n";

    api("【1】 deadline_profit_max(d, p)", "DeadlineProfitResult{profit, chosen}",
        "各仕事 1 単位時間・締切 d[i]（時刻 1..d[i] の枠）・利益 p[i]。最大利益と選んだ仕事（実行順）", "O(N log N)");
    RUN(const std::vector<long long> d = {2, 1, 2, 1, 3}, p = {100, 19, 27, 25, 15});
    RUN(const auto r = deadline_profit_max(d, p));
    SHOW(r.profit, "100 + 27 + 15（締切 2 以下の仕事は 2 つまでしか入らない）");
    SHOW(r.chosen, "選んだ仕事の番号（k 番目が時刻 k の枠）");

    api("【2】 summer_vacation_max(A, B, M)", "long long",
        "ABC137 D 型。仕事 i は受けると A[i] 日後に B[i] 円。1 日 1 つ・今日から M 日以内に受け取れるものだけ → 最大報酬", "O(N log N)");
    RUN(const std::vector<long long> A = {4, 1, 2, 2, 2}, B = {3, 2, 4, 1, 2});
    SHOW(summer_vacation_max(A, B, 4), "M = 4 日のとき");

    api("【3】 moore_hodgson(t, d)", "MooreHodgsonResult{count, order}",
        "処理時間 t[i]・締切 d[i]。間に合う最大個数と、その仕事を実行する順", "O(N log N)");
    RUN(const std::vector<long long> t = {4, 2, 1, 3}, dl = {5, 4, 3, 9});
    RUN(const auto m = moore_hodgson(t, dl));
    SHOW(m.count, "最大個数");
    SHOW(m.order, "実行順（締切の昇順）");

    api("【4】 smith_order(t, w)", "WeightedCompletionResult{value, order}",
        "Σ w[i]·完了時刻 を最小にする順（t[i]/w[i] の小さい順）と、その値", "O(N log N)");
    RUN(const std::vector<long long> ts = {3, 1, 2}, ws = {1, 4, 1});
    RUN(const auto sm = smith_order(ts, ws));
    SHOW(sm.order, "t/w = 3, 0.25, 2 の小さい順");
    SHOW(sm.value, "w·完了時刻の合計の最小");

    api("【5】 johnson_order(a, b)", "JohnsonResult{makespan, order}",
        "2 機械フローショップ（機械 1 で a[i]、続けて機械 2 で b[i]）。最小の makespan と順番", "O(N log N)");
    RUN(const std::vector<long long> a = {3, 5, 1, 6}, b = {2, 4, 5, 2});
    RUN(const auto jo = johnson_order(a, b));
    SHOW(jo.order, "a ≤ b の仕事を a の昇順、残りを b の降順");
    SHOW(jo.makespan, "全部終わる時刻の最小");

    api("【6】 sort_by_exchange(v, better) / order_by_exchange(n, better)", "void / vector<int>",
        "better(x, y) = x を y より先にした方がよい、で並べる。同じくらいなら両方 false にする・推移的であること", "O(N log N)");
    RUN(std::vector<std::pair<long long, long long>> v = {{3, 1}, {1, 4}, {2, 1}});  // (処理時間, 重み)
    RUN(sort_by_exchange(v, [](const std::pair<long long, long long>& x, const std::pair<long long, long long>& y) { return x.first * y.second < y.first * x.second; }));
    SHOW(v, "t/w の小さい順（Smith 則と同じ）");
    SHOW(order_by_exchange(3, [&](int x, int y) { return ts[x] * ws[y] < ts[y] * ws[x]; }), "添字で並べる版");
}

}  // namespace gs_demo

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
    gs_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    gs_test::benchmark();    // 速度計測
    gs_demo::demo();         // 使い方デモ
    return 0;
}
