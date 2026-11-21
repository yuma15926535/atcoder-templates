// =============================================================================
//  ソート済みの列・行列・X + Y の k 番目（値の二分探索で数える。位置を返す版・小さい順に k 個の列挙つき）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  「全部並べると大きすぎる」ものの k 番目（0 始まり）を、値で二分探索して「v 以下がいくつあるか」を数えて求める。
//    ・複数のソート済み列をマージした順の k 番目                     … 列ごとに upper_bound
//    ・各行・各列がソート済みの H×W 行列（f(i, j) で与えてよい）の k 番目 … 階段状に数えて O(H + W)
//    ・X + Y（2 つの配列から 1 つずつ取った和）の k 番目と、和が小さい順の上位 k 個
//    例: 「N^2 個の積 A_i × B_j（A, B ソート済み・正）の中央値」は kth_sorted_matrix に f(i, j) = A[i] * B[j] を渡す
//        「ペアの和の k 番目」「k 番目に小さい距離」系の値の二分探索の中身
//
//  機能一覧（T は整数型。k は 0 始まり。範囲外（k < 0 か k ≥ 全体の個数）なら numeric_limits<T>::max() / {−1, −1} / 空）   計算量
//    kth_sorted_lists(lists, k)            vector<vector<T>>（各列は昇順）をマージした順の k 番目の値        O(m log n log V)（m 列・各 n 個・V = 値の幅）
//    kth_sorted_lists_pos(lists, k)        その k 番目の位置 {列の番号, 列の中の添字}。同じ値は 列の番号 → 添字 の順  O(m log n log V)
//    count_le_sorted_matrix(H, W, f, v)    f(i, j) ≤ v の個数（行列は行も列も昇順）                          O(H + W)
//    kth_sorted_matrix(H, W, f, k)         行も列も昇順の H×W 行列の k 番目の値                              O((H + W) log V)
//    kth_sorted_matrix(a, k)               同上（a は vector<vector<T>>）                                    O((H + W) log V)
//    kth_sum_xy(X, Y, k)                   {X[i] + Y[j]} の k 番目の値（X, Y は昇順でなくてよい。コピーして整列）   O(N log N + (N + M) log V)
//    smallest_sums_xy(X, Y, k)             和が小さい順に k 個（k が N×M を超えれば全部）の和の列             O(N log N + k log min(N, k))
//    smallest_sum_pairs_xy(X, Y, k)        同上で tuple<和, i, j>（i, j は元の X, Y の添字。和が同じなら i → j の順は不定） 同上
//
//  注意: f は昇順（f(i, j) ≤ f(i+1, j), f(i, j+1)）であること。和・積は T の範囲に収まること（途中の中点は __int128 で計算するので
//        値の範囲が T の端近くでも二分探索自体はあふれない）。範囲外の k は上のとおり
//  速さの目安: N = 2×10^5 で kth_sum_xy（N×N 個の中央値）約 0.2 秒、kth_sorted_matrix（N×N の中央値）約 0.03 秒、kth_sorted_lists（1000 列×200 個）1 ミリ秒未満、smallest_sums_xy（k = N）約 0.15 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    kths_test::random_test()  … 全部並べてソートする愚直解との突き合わせ
//    kths_test::benchmark()    … 速度計測
//    kths_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace kth_internal {
template <class T>
T mid_floor(T lo, T hi) {
    return (T)(((__int128)lo + (__int128)hi) >> 1);
}
// v 以下の個数が k より大きくなる最小の v（lo ≤ 答え ≤ hi が分かっているとき）
template <class T, class Count>
T lower_search(T lo, T hi, long long k, Count&& count_le) {
    while (lo < hi) {
        const T mid = mid_floor(lo, hi);
        if (count_le(mid) > k) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}
}  // namespace kth_internal

template <class T>
T kth_sorted_lists(const std::vector<std::vector<T>>& lists, long long k) {
    long long total = 0;
    bool any = false;
    T lo{}, hi{};
    for (const auto& v : lists) {
        total += (long long)v.size();
        if (v.empty()) continue;
        if (!any) lo = v.front(), hi = v.back(), any = true;
        else lo = std::min(lo, v.front()), hi = std::max(hi, v.back());
    }
    if (k < 0 || k >= total) return std::numeric_limits<T>::max();
    return kth_internal::lower_search<T>(lo, hi, k, [&](T mid) {
        long long c = 0;
        for (const auto& v : lists) c += std::upper_bound(v.begin(), v.end(), mid) - v.begin();
        return c;
    });
}

template <class T>
std::pair<int, int> kth_sorted_lists_pos(const std::vector<std::vector<T>>& lists, long long k) {
    long long total = 0;
    for (const auto& v : lists) total += (long long)v.size();
    if (k < 0 || k >= total) return {-1, -1};
    const T val = kth_sorted_lists(lists, k);
    long long less = 0;  // val 未満の個数
    for (const auto& v : lists) less += std::lower_bound(v.begin(), v.end(), val) - v.begin();
    long long r = k - less;  // val のうち何番目か
    for (int i = 0; i < (int)lists.size(); ++i) {
        const auto& v = lists[i];
        const auto lb = std::lower_bound(v.begin(), v.end(), val);
        const long long c = std::upper_bound(lb, v.end(), val) - lb;
        if (r < c) return {i, (int)(lb - v.begin() + r)};
        r -= c;
    }
    return {-1, -1};  // ここには来ない
}

template <class F, class T = std::decay_t<decltype(std::declval<F&>()(0, 0))>>
long long count_le_sorted_matrix(int H, int W, F&& f, T v) {
    long long c = 0;
    int j = W - 1;
    for (int i = 0; i < H && j >= 0; ++i) {
        while (j >= 0 && f(i, j) > v) --j;
        c += j + 1;
    }
    return c;
}

template <class F, class T = std::decay_t<decltype(std::declval<F&>()(0, 0))>>
T kth_sorted_matrix(int H, int W, F&& f, long long k) {
    if (H <= 0 || W <= 0 || k < 0 || k >= (long long)H * W) return std::numeric_limits<T>::max();
    return kth_internal::lower_search<T>(f(0, 0), f(H - 1, W - 1), k, [&](T mid) { return count_le_sorted_matrix(H, W, f, mid); });
}

template <class T>
T kth_sorted_matrix(const std::vector<std::vector<T>>& a, long long k) {
    const int H = (int)a.size(), W = H ? (int)a[0].size() : 0;
    return kth_sorted_matrix(H, W, [&](int i, int j) { return a[i][j]; }, k);
}

template <class T>
T kth_sum_xy(std::vector<T> X, std::vector<T> Y, long long k) {
    std::sort(X.begin(), X.end());
    std::sort(Y.begin(), Y.end());
    return kth_sorted_matrix((int)X.size(), (int)Y.size(), [&](int i, int j) { return (T)(X[i] + Y[j]); }, k);
}

template <class T>
std::vector<std::tuple<T, int, int>> smallest_sum_pairs_xy(const std::vector<T>& X, const std::vector<T>& Y, long long k) {
    std::vector<std::tuple<T, int, int>> res;
    const int n = (int)X.size(), m = (int)Y.size();
    if (n == 0 || m == 0 || k <= 0) return res;
    k = std::min<long long>(k, (long long)n * m);
    std::vector<int> ix(n), iy(m);
    for (int i = 0; i < n; ++i) ix[i] = i;
    for (int j = 0; j < m; ++j) iy[j] = j;
    std::sort(ix.begin(), ix.end(), [&](int a, int b) { return X[a] < X[b]; });
    std::sort(iy.begin(), iy.end(), [&](int a, int b) { return Y[a] < Y[b]; });
    using Item = std::tuple<T, int, int>;  // 和, ix の位置, iy の位置
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
    for (int i = 0; i < n && i < k; ++i) pq.emplace((T)(X[ix[i]] + Y[iy[0]]), i, 0);
    res.reserve((size_t)k);
    while ((long long)res.size() < k) {
        const auto [s, i, j] = pq.top();
        pq.pop();
        res.emplace_back(s, ix[i], iy[j]);
        if (j + 1 < m) pq.emplace((T)(X[ix[i]] + Y[iy[j + 1]]), i, j + 1);
    }
    return res;
}

template <class T>
std::vector<T> smallest_sums_xy(const std::vector<T>& X, const std::vector<T>& Y, long long k) {
    std::vector<T> res;
    for (const auto& p : smallest_sum_pairs_xy(X, Y, k)) res.push_back(std::get<0>(p));
    return res;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace kths_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define KS_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[search_kth_sorted] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
    } while (0)

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    const ll BIG = 4000000000000000000LL;
    // (1) ソート済み列のマージ
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int m = (int)rnd(rng, 0, 5);
        const int mode = it % 4;  // 0: 小さい値（重複多め） 1: 負を含む 2: LLONG の端近く 3: 全部同じ
        std::vector<std::vector<ll>> L(m);
        std::vector<std::tuple<ll, int, int>> all;
        for (int i = 0; i < m; ++i) {
            const int len = (int)rnd(rng, 0, 6);
            for (int j = 0; j < len; ++j) {
                ll v = mode == 0 ? rnd(rng, 0, 4) : mode == 1 ? rnd(rng, -6, 6) : mode == 2 ? (rng() % 2 ? BIG - rnd(rng, 0, 3) : -BIG + rnd(rng, 0, 3)) : 7;
                L[i].push_back(v);
            }
            std::sort(L[i].begin(), L[i].end());
            for (int j = 0; j < len; ++j) all.emplace_back(L[i][j], i, j);
        }
        std::sort(all.begin(), all.end());
        const ll total = (ll)all.size();
        for (ll k = -1; k <= total; ++k) {
            const ll want = (k < 0 || k >= total) ? std::numeric_limits<ll>::max() : std::get<0>(all[k]);
            KS_CHECK(kth_sorted_lists(L, k) == want);
            const auto p = kth_sorted_lists_pos(L, k);
            if (k < 0 || k >= total) KS_CHECK(p == std::make_pair(-1, -1));
            else KS_CHECK(p == std::make_pair(std::get<1>(all[k]), std::get<2>(all[k])));
            ++cases;
        }
        // int 型でも
        std::vector<std::vector<int>> Li(m);
        for (int i = 0; i < m; ++i)
            for (ll v : L[i]) Li[i].push_back((int)std::max<ll>(-1000, std::min<ll>(1000, v)));
        std::vector<int> flat;
        for (auto& v : Li) flat.insert(flat.end(), v.begin(), v.end());
        std::sort(flat.begin(), flat.end());
        for (ll k = 0; k < (ll)flat.size(); ++k) KS_CHECK(kth_sorted_lists(Li, k) == flat[k]);
        cases += (ll)flat.size();
    }
    // (2) 行も列も昇順の行列
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int H = (int)rnd(rng, 1, 6), W = (int)rnd(rng, 1, 6);
        const ll off = it % 3 == 0 ? -3000000000000000000LL : it % 3 == 1 ? -5 : 0;
        const int step = it % 2 ? 1 : 3;
        std::vector<std::vector<ll>> a(H, std::vector<ll>(W));
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j) {
                ll base = off;
                if (i > 0) base = std::max(base, a[i - 1][j]);
                if (j > 0) base = std::max(base, a[i][j - 1]);
                a[i][j] = base + rnd(rng, 0, step) * (it % 5 == 0 ? 0 : 1);  // it % 5 == 0 は全部同じ値
            }
        std::vector<ll> flat;
        for (auto& r : a) flat.insert(flat.end(), r.begin(), r.end());
        std::sort(flat.begin(), flat.end());
        for (ll k = -1; k <= (ll)flat.size(); ++k) {
            const ll want = (k < 0 || k >= (ll)flat.size()) ? std::numeric_limits<ll>::max() : flat[k];
            KS_CHECK(kth_sorted_matrix(a, k) == want);
            KS_CHECK(kth_sorted_matrix(H, W, [&](int i, int j) { return a[i][j]; }, k) == want);
            ++cases;
        }
        for (int q = 0; q < 5; ++q) {
            const ll v = flat[rng() % flat.size()] + rnd(rng, -1, 1);
            const ll want = std::upper_bound(flat.begin(), flat.end(), v) - flat.begin();
            KS_CHECK(count_le_sorted_matrix(H, W, [&](int i, int j) { return a[i][j]; }, v) == want);
            ++cases;
        }
    }
    KS_CHECK(kth_sorted_matrix(0, 5, [](int, int) { return 0LL; }, 0) == std::numeric_limits<ll>::max());
    KS_CHECK(kth_sorted_matrix(std::vector<std::vector<ll>>{}, 0) == std::numeric_limits<ll>::max());
    // 積の行列: (i + 1) * (j + 1)
    {
        const int H = 7, W = 9;
        std::vector<ll> flat;
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j) flat.push_back((ll)(i + 1) * (j + 1));
        std::sort(flat.begin(), flat.end());
        for (ll k = 0; k < (ll)flat.size(); ++k) KS_CHECK(kth_sorted_matrix(H, W, [](int i, int j) { return (ll)(i + 1) * (j + 1); }, k) == flat[k]);
        cases += (ll)flat.size();
    }
    // (3) X + Y
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 6), m = (int)rnd(rng, 0, 6);
        const int mode = it % 4;
        std::vector<ll> X(n), Y(m);
        auto gen = [&]() { return mode == 0 ? rnd(rng, 0, 3) : mode == 1 ? rnd(rng, -20, 20) : mode == 2 ? rnd(rng, -BIG / 2, BIG / 2) : 5LL; };
        for (auto& v : X) v = gen();
        for (auto& v : Y) v = gen();
        std::vector<ll> sums;
        for (ll x : X)
            for (ll y : Y) sums.push_back(x + y);
        std::sort(sums.begin(), sums.end());
        const ll total = (ll)sums.size();
        for (ll k = -1; k <= total + 2; ++k) {
            const ll want = (k < 0 || k >= total) ? std::numeric_limits<ll>::max() : sums[k];
            KS_CHECK(kth_sum_xy(X, Y, k) == want);
            const auto S = smallest_sums_xy(X, Y, k);
            const ll cnt = std::max<ll>(0, std::min(k, total));
            KS_CHECK((ll)S.size() == cnt);
            for (ll i = 0; i < cnt; ++i) KS_CHECK(S[i] == sums[i]);
            const auto P = smallest_sum_pairs_xy(X, Y, k);
            KS_CHECK((ll)P.size() == cnt);
            std::vector<std::vector<char>> used(n, std::vector<char>(m, 0));
            for (ll i = 0; i < cnt; ++i) {
                const auto [s, a, b] = P[i];
                KS_CHECK(s == sums[i] && a >= 0 && a < n && b >= 0 && b < m && X[a] + Y[b] == s && !used[a][b]);
                used[a][b] = 1;
            }
            cases += 3;
        }
    }
    std::cout << "[search_kth_sorted] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[search_kth_sorted] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    long long chk = 0;
    std::vector<ll> X(N), Y(N);
    for (int i = 0; i < N; ++i) X[i] = rnd(rng, 0, 1000000000), Y[i] = rnd(rng, 0, 1000000000);
    auto t0 = std::chrono::steady_clock::now();
    chk += kth_sum_xy(X, Y, (ll)N * N / 2) % 1000;
    const long long t_xy = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    chk += kth_sorted_matrix(N, N, [](int i, int j) { return (ll)(i + 1) * (j + 1); }, (ll)N * N / 2) % 1000;
    const long long t_mat = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const int M = 1000, len = N / M;
    std::vector<std::vector<ll>> L(M);
    for (auto& v : L) {
        v.resize(len);
        for (auto& x : v) x = rnd(rng, 0, 1000000000);
        std::sort(v.begin(), v.end());
    }
    const long long t_gen = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    chk += kth_sorted_lists(L, N / 2) % 1000;
    const long long t_lists = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto S = smallest_sums_xy(X, Y, N);
    chk += S.back() % 1000;
    const long long t_small = elapsed_ms(t0);
    (void)t_gen;
    std::cout << "[search_kth_sorted] benchmark: N = " << N << "  kth_sum_xy（N×N の中央値） " << t_xy << " ms / kth_sorted_matrix（N×N の中央値） " << t_mat << " ms / kth_sorted_lists（"
              << M << " 列×" << len << " 個） " << t_lists << " ms / smallest_sums_xy（k = N） " << t_small << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace kths_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace kths_demo {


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
#define SHOW(expr, comment) kths_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    kths_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("ソート済みの k 番目（search_kth_sorted） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  kth_sorted_lists / kth_sorted_lists_pos\n"
              << "  count_le_sorted_matrix / kth_sorted_matrix（f(i, j) 版・vector 版）\n"
              << "  kth_sum_xy / smallest_sums_xy / smallest_sum_pairs_xy\n";

    api("【1】 kth_sorted_lists(lists, k) / kth_sorted_lists_pos(lists, k)", "T / pair<int, int>", "複数のソート済み列をマージした順の k 番目（0 始まり）の値 / その位置 {列の番号, 列の中の添字}。範囲外は max / {−1, −1}", "O(m log n log V)");
    RUN(std::vector<std::vector<long long>> L = {{1, 4, 4, 9}, {2, 4, 10}, {}, {0, 4}});
    note("マージすると 0 1 2 4 4 4 4 9 10");
    SHOW(kth_sorted_lists(L, 0), "最小");
    SHOW(kth_sorted_lists(L, 5), "4 が 4 つ並ぶ（3〜6 番目）");
    SHOW(kth_sorted_lists(L, 8), "最大");
    SHOW(kth_sorted_lists(L, 9), "範囲外（LLONG_MAX）");
    SHOW(kth_sorted_lists_pos(L, 3), "4 の 1 つ目: 列 0 の添字 1");
    SHOW(kth_sorted_lists_pos(L, 5), "4 の 3 つ目: 列 1 の添字 1（同じ値は 列の番号 → 添字の順）");
    SHOW(kth_sorted_lists_pos(L, 6), "4 の 4 つ目: 列 3 の添字 1");
    SHOW(kth_sorted_lists_pos(L, 99), "範囲外");

    api("【2】 kth_sorted_matrix(H, W, f, k) / kth_sorted_matrix(a, k)", "T", "各行・各列が昇順の H×W 行列の k 番目（0 始まり）の値。f(i, j) は関数で与える（行列を作らなくてよい）", "O((H + W) log V)");
    RUN(std::vector<std::vector<long long>> a = {{1, 3, 5}, {2, 4, 8}, {6, 7, 9}});
    SHOW(kth_sorted_matrix(a, 4), "1 2 3 4 5 6 7 8 9 の 4 番目");
    SHOW(kth_sorted_matrix(3, 3, [&](int i, int j) { return a[i][j]; }, 7), "関数で渡す版");
    SHOW(kth_sorted_matrix(1000000, 1000000, [](int i, int j) { return (long long)(i + 1) * (j + 1); }, 499999999999LL), "1000000^2 個の積 (i+1)(j+1) の中央値");

    api("【3】 count_le_sorted_matrix(H, W, f, v)", "long long", "f(i, j) ≤ v の個数（階段状に数える）", "O(H + W)");
    SHOW(count_le_sorted_matrix(3, 3, [&](int i, int j) { return a[i][j]; }, 5), "1 2 3 4 5 の 5 個");

    api("【4】 kth_sum_xy(X, Y, k)", "T", "X[i] + Y[j] 全部の k 番目（0 始まり）の値。X, Y は昇順でなくてよい", "O(N log N + (N + M) log V)");
    RUN(std::vector<long long> X = {3, 1, 2});
    RUN(std::vector<long long> Y = {10, 30, 20});
    note("和は 11 12 13 21 22 23 31 32 33");
    SHOW(kth_sum_xy(X, Y, 0), "最小");
    SHOW(kth_sum_xy(X, Y, 4), "");
    SHOW(kth_sum_xy(X, Y, 9), "範囲外");

    api("【5】 smallest_sums_xy(X, Y, k) / smallest_sum_pairs_xy(X, Y, k)", "vector<T> / vector<tuple<T, int, int>>", "和が小さい順に k 個。pairs 版は {和, X の添字, Y の添字}", "O(N log N + k log min(N, k))");
    SHOW(smallest_sums_xy(X, Y, 5), "小さい順の上位 5 個");
    SHOW(smallest_sums_xy(X, Y, 100), "k が多すぎれば全部（9 個）");
    {
        const auto P = smallest_sum_pairs_xy(X, Y, 3);
        std::string s;
        for (const auto& [sm, i, j] : P) s += "(" + to_s(sm) + ": X[" + to_s(i) + "] + Y[" + to_s(j) + "]) ";
        note("smallest_sum_pairs_xy(X, Y, 3) -> " + s);
    }
}

}  // namespace kths_demo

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
    kths_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    kths_test::benchmark();    // 速度計測
    kths_demo::demo();         // 使い方デモ
    return 0;
}
