// =============================================================================
//  SMAWK と (min, +) 畳み込み（Monge 行列の各行の最小・凸な列の畳み込み・Monge 行列どうしの積）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  Monge 行列（i < i'、j < j' で f(i, j) + f(i', j') ≤ f(i, j') + f(i', j)）は、各行の最小の位置が行とともに右へずれる
//  （全単調）。この性質を使って、全部の組を調べずに速く解く
//    例: dp[j] = min_i (dp[i] + c(i, j)) の遷移の 1 層分（c が Monge）→ smawk
//        c[k] = min_{i + j = k} (a[i] + b[j])（(min, +) 畳み込み）で a・b が下に凸 → 傾きを小さい順に並べるだけ（O(N + M)）
//        a だけ下に凸で b は何でもよい → smawk で O(N + M)
//
//  機能一覧（値は long long。列は vector<long long>。計算量の N・M は列の長さ）                       計算量
//   SMAWK
//    smawk(H, W, f)                   f(i, j)（i = 0〜H−1、j = 0〜W−1）が全単調（Monge など）のとき、各行で f が最小になる列      O(H + W)
//                                     を vector<int>（長さ H）で返す。同じ値が複数あるときはそのうちの 1 つ（W ≥ 1。H = 0 なら空）
//    smawk_max(H, W, f)               各行で f が最大になる列（f が「最大化向きの全単調」= −f が Monge のとき）                  O(H + W)
//   (min, +) 畳み込み  c[k] = min_{i + j = k} a[i] + b[j]（長さ N + M − 1。a・b のどちらかが空なら空）
//    min_plus_convex(a, b)            a・b がどちらも下に凸（隣り合う差が単調に増える）                                   O(N + M)
//    min_plus_convex_arbitrary(a, b)  a は下に凸、b は何でもよい（smawk を使う）                                          O(N + M)
//    min_plus_naive(a, b)             どちらも何でもよい（定義どおり）                                                  O(NM)
//   (max, +) 畳み込み  c[k] = max_{i + j = k} a[i] + b[j]
//    max_plus_concave(a, b)           a・b がどちらも上に凸（差が単調に減る）                                            O(N + M)
//    max_plus_concave_arbitrary(a, b) a は上に凸、b は何でもよい                                                         O(N + M)
//    max_plus_naive(a, b)             どちらも何でもよい                                                                O(NM)
//    is_convex_seq(a) / is_concave_seq(a)   下に凸 / 上に凸か（長さ 2 以下は常に true）                                 O(N)
//   Monge 行列どうしの (min, +) 積
//    monge_min_plus_product(A, B)     A（R × S）・B（S × T）がどちらも Monge のとき、C[i][k] = min_j A[i][j] + B[j][k]（R × T。
//                                     C も Monge）。vector<vector<long long>>。R・S・T ≥ 1                               O(S(R + T) + RT)（正方形 N × N で O(N^2)）
//
//  注意
//    smawk は f が全単調でないと正しくない（止まらないことはないが答えが正しくない）。迷ったら小さい入力で愚直解と比べる
//    smawk の f は 1 回の処理で O(H + W) の何倍か（約 6 倍）呼ばれる。f が重いなら値を持ってから渡す
//    値の絶対値は、足し算・引き算（max_plus は符号反転も）であふれない大きさにする（目安: 絶対値 ≤ 約 2×10^18 の半分以下）
//    min_plus_convex_arbitrary は a を下に凸にする側（b が下に凸で a が任意なら引数を入れ替える。c は a・b の入れ替えで変わらない）
//  速さの目安: smawk（2×10^5 × 2×10^5）約 0.01 秒、min_plus_convex（N = M = 2×10^5）約 0.003 秒、
//             min_plus_convex_arbitrary（N = M = 2×10^5）約 0.01 秒、monge_min_plus_product（1500 × 1500）約 0.04 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dme_test::random_test()  … 全部の組を調べる愚直解との突き合わせ
//    dme_test::benchmark()    … 速度計測
//    dme_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace dme_internal {
// SMAWK の本体。better(i, j, k)（j < k）は「行 i で列 k が列 j より真によい」。better は全単調（better(i, j, k) なら、それより下の行 i' でも better(i', j, k)）
template <class Better>
void smawk_rec(const std::vector<int>& rows, const std::vector<int>& cols, Better& better, std::vector<int>& ans) {
    const int h = (int)rows.size();
    if (h == 0) return;
    std::vector<int> st;  // 不要な列を捨てた残り（高々 h 本）
    st.reserve(std::min<size_t>(h, cols.size()));
    for (const int c : cols) {
        while (!st.empty() && better(rows[st.size() - 1], st.back(), c)) st.pop_back();
        if ((int)st.size() < h) st.push_back(c);
    }
    std::vector<int> odd;  // 奇数番目の行を再帰で解いてから、偶数番目の行を両隣の答えの間で探す
    odd.reserve(h / 2);
    for (int i = 1; i < h; i += 2) odd.push_back(rows[i]);
    smawk_rec(odd, st, better, ans);
    size_t p = 0;
    for (int i = 0; i < h; i += 2) {
        const int r = rows[i];
        const int end = i + 1 < h ? ans[rows[i + 1]] : st.back();
        int best = st[p];
        while (st[p] != end) {
            ++p;
            if (better(r, best, st[p])) best = st[p];
        }
        ans[r] = best;
    }
}
template <class Better>
std::vector<int> smawk_run(int H, int W, Better better) {
    std::vector<int> ans(H, 0);
    if (H <= 0 || W <= 0) return ans;
    std::vector<int> rows(H), cols(W);
    std::iota(rows.begin(), rows.end(), 0);
    std::iota(cols.begin(), cols.end(), 0);
    smawk_rec(rows, cols, better, ans);
    return ans;
}
inline std::vector<long long> negated(const std::vector<long long>& a) {
    std::vector<long long> r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = -a[i];
    return r;
}
}  // namespace dme_internal

// 各行 i で f(i, j) が最小になる列 j（f は全単調。Monge ならよい）
template <class F>
std::vector<int> smawk(int H, int W, F f) {
    return dme_internal::smawk_run(H, W, [&](int i, int j, int k) { return f(i, j) > f(i, k); });
}
// 各行 i で f(i, j) が最大になる列 j（−f が全単調）
template <class F>
std::vector<int> smawk_max(int H, int W, F f) {
    return dme_internal::smawk_run(H, W, [&](int i, int j, int k) { return f(i, j) < f(i, k); });
}

inline bool is_convex_seq(const std::vector<long long>& a) {
    for (size_t i = 2; i < a.size(); ++i)
        if (a[i] - a[i - 1] < a[i - 1] - a[i - 2]) return false;
    return true;
}
inline bool is_concave_seq(const std::vector<long long>& a) {
    for (size_t i = 2; i < a.size(); ++i)
        if (a[i] - a[i - 1] > a[i - 1] - a[i - 2]) return false;
    return true;
}

// 下に凸 × 下に凸：傾き（隣り合う差）の小さい方から進む
inline std::vector<long long> min_plus_convex(const std::vector<long long>& a, const std::vector<long long>& b) {
    if (a.empty() || b.empty()) return {};
    const int n = (int)a.size(), m = (int)b.size();
    std::vector<long long> c(n + m - 1);
    c[0] = a[0] + b[0];
    int i = 0, j = 0;
    for (int k = 1; k < n + m - 1; ++k) {
        if (j == m - 1 || (i < n - 1 && a[i + 1] - a[i] <= b[j + 1] - b[j])) ++i;
        else ++j;
        c[k] = a[i] + b[j];
    }
    return c;
}
// 下に凸 a × 任意 b：行 k（= i + j）の最小を取る j（b の添字）が k とともに右へずれる
inline std::vector<long long> min_plus_convex_arbitrary(const std::vector<long long>& a, const std::vector<long long>& b) {
    if (a.empty() || b.empty()) return {};
    const int n = (int)a.size(), m = (int)b.size();
    // 列 j が a の範囲外（k − j が負・n 以上）のときは「使えない」として、左は使えない列を捨て、右の使えない列には替えない
    const std::vector<int> arg = dme_internal::smawk_run(n + m - 1, m, [&](int k, int j, int l) {
        if (k < l) return false;
        if (k - j >= n) return true;
        return a[k - j] + b[j] > a[k - l] + b[l];
    });
    std::vector<long long> c(n + m - 1);
    for (int k = 0; k < n + m - 1; ++k) c[k] = a[k - arg[k]] + b[arg[k]];
    return c;
}
inline std::vector<long long> min_plus_naive(const std::vector<long long>& a, const std::vector<long long>& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<long long> c(a.size() + b.size() - 1, std::numeric_limits<long long>::max());
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) c[i + j] = std::min(c[i + j], a[i] + b[j]);
    return c;
}

// (max, +)：符号を反転して (min, +) にする
inline std::vector<long long> max_plus_concave(const std::vector<long long>& a, const std::vector<long long>& b) {
    std::vector<long long> c = min_plus_convex(dme_internal::negated(a), dme_internal::negated(b));
    for (auto& x : c) x = -x;
    return c;
}
inline std::vector<long long> max_plus_concave_arbitrary(const std::vector<long long>& a, const std::vector<long long>& b) {
    std::vector<long long> c = min_plus_convex_arbitrary(dme_internal::negated(a), dme_internal::negated(b));
    for (auto& x : c) x = -x;
    return c;
}
inline std::vector<long long> max_plus_naive(const std::vector<long long>& a, const std::vector<long long>& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<long long> c(a.size() + b.size() - 1, std::numeric_limits<long long>::min());
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) c[i + j] = std::max(c[i + j], a[i] + b[j]);
    return c;
}

// Monge 行列 A（R × S）・B（S × T）の (min, +) 積。最小を取る j が i・k について単調なので、(i, k − 1) と (i + 1, k) の答えの間だけ調べる
inline std::vector<std::vector<long long>> monge_min_plus_product(const std::vector<std::vector<long long>>& A, const std::vector<std::vector<long long>>& B) {
    const int R = (int)A.size();
    if (R == 0 || B.empty()) return std::vector<std::vector<long long>>(R);
    const int S = (int)B.size(), T = (int)B[0].size();
    std::vector<std::vector<long long>> C(R, std::vector<long long>(T, 0));
    std::vector<int> opt((size_t)R * T, 0);
    for (int d = -(R - 1); d <= T - 1; ++d) {  // k − i = d の斜めの順に（前の斜めの答えを使う）
        for (int i = std::max(0, -d); i <= std::min(R - 1, T - 1 - d); ++i) {
            const int k = i + d;
            const int lo = k > 0 ? opt[(size_t)i * T + k - 1] : 0;
            const int hi = i + 1 < R ? opt[(size_t)(i + 1) * T + k] : S - 1;
            long long best = std::numeric_limits<long long>::max();
            int arg = lo;
            for (int j = lo; j <= hi; ++j) {
                const long long v = A[i][j] + B[j][k];
                if (v < best) best = v, arg = j;
            }
            C[i][k] = best;
            opt[(size_t)i * T + k] = arg;
        }
    }
    return C;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dme_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DME_CHECK(...)                                                                               \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[dp_monge_extra] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
using Mat = std::vector<std::vector<ll>>;

// ランダムな Monge 行列：A[i][j] = u[i] + v[j] − Σ_{p<i, q<j} D[p][q]（D ≥ 0）
// style 0: D が 0〜3（0 が多い＝同じ値が多い）、1: D = 0（全部足し算の形）、2: 大きな値、3: D が 0 か 1
static Mat rand_monge(std::mt19937_64& rng, int H, int W, int style) {
    Mat A(H, std::vector<ll>(W, 0));
    const ll big = style == 2 ? 1000000 : 1;
    std::vector<ll> u(H), v(W);
    for (auto& x : u) x = style == 2 ? rnd(rng, -1000000000, 1000000000) : rnd(rng, -4, 4);
    for (auto& x : v) x = style == 2 ? rnd(rng, -1000000000, 1000000000) : rnd(rng, -4, 4);
    std::vector<std::vector<ll>> pre(H + 1, std::vector<ll>(W + 1, 0));  // pre[i][j] = Σ_{p<i, q<j} D
    for (int i = 0; i < H; ++i)
        for (int j = 0; j < W; ++j) {
            ll d = 0;
            if (i + 1 < H && j + 1 < W) {
                if (style == 0) d = rnd(rng, 0, 1) ? 0 : rnd(rng, 0, 3);
                else if (style == 2) d = rnd(rng, 0, 1000) * big;
                else if (style == 3) d = rnd(rng, 0, 1);
            }
            pre[i + 1][j + 1] = pre[i][j + 1] + pre[i + 1][j] - pre[i][j] + d;
            A[i][j] = u[i] + v[j] - pre[i][j];
        }
    return A;
}
static bool is_monge_mat(const Mat& A) {
    for (size_t i = 0; i + 1 < A.size(); ++i)
        for (size_t j = 0; j + 1 < A[i].size(); ++j)
            if (A[i][j] + A[i + 1][j + 1] > A[i][j + 1] + A[i + 1][j]) return false;
    return true;
}
// 下に凸な列（差を昇順に並べる。同じ差が多い）
static std::vector<ll> rand_convex(std::mt19937_64& rng, int n, int style) {
    std::vector<ll> d(n > 0 ? n - 1 : 0);
    for (auto& x : d) x = style == 0 ? rnd(rng, -3, 3) : style == 1 ? rnd(rng, -1000000000, 1000000000) : rnd(rng, 0, 1);
    std::sort(d.begin(), d.end());
    std::vector<ll> a(n);
    ll cur = style == 1 ? rnd(rng, -1000000000, 1000000000) : rnd(rng, -5, 5);
    for (int i = 0; i < n; ++i) {
        a[i] = cur;
        if (i + 1 < n) cur += d[i];
    }
    return a;
}
static std::vector<ll> rand_any(std::mt19937_64& rng, int n, int style) {
    std::vector<ll> a(n);
    for (auto& x : a) x = style == 0 ? rnd(rng, -3, 3) : style == 1 ? rnd(rng, -1000000000000LL, 1000000000000LL) : rnd(rng, 0, 1);
    return a;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) SMAWK：各行の最小・最大の「値」が全部の列を調べた結果と同じ
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const int H = (int)rnd(rng, 0, it % 5 == 0 ? 120 : 12), W = (int)rnd(rng, 1, it % 5 == 0 ? 120 : 12);
        const int style = (int)rnd(rng, 0, 4);
        Mat A;
        if (style == 4) {  // f(i, j) = (y_j − x_i)^2（x・y は昇順）
            std::vector<ll> x(H), y(W);
            for (auto& t : x) t = rnd(rng, -20, 20);
            for (auto& t : y) t = rnd(rng, -20, 20);
            std::sort(x.begin(), x.end()), std::sort(y.begin(), y.end());
            A.assign(H, std::vector<ll>(W));
            for (int i = 0; i < H; ++i)
                for (int j = 0; j < W; ++j) A[i][j] = (y[j] - x[i]) * (y[j] - x[i]);
        } else {
            A = rand_monge(rng, H, W, style);
        }
        DME_CHECK(is_monge_mat(A));
        const auto res = smawk(H, W, [&](int i, int j) { return A[i][j]; });
        DME_CHECK((int)res.size() == H);
        for (int i = 0; i < H; ++i) {
            DME_CHECK(0 <= res[i] && res[i] < W);
            DME_CHECK(A[i][res[i]] == *std::min_element(A[i].begin(), A[i].end()));
        }
        Mat N(H, std::vector<ll>(W));  // −A は最大化向き
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j) N[i][j] = -A[i][j];
        const auto resmax = smawk_max(H, W, [&](int i, int j) { return N[i][j]; });
        for (int i = 0; i < H; ++i) DME_CHECK(N[i][resmax[i]] == *std::max_element(N[i].begin(), N[i].end()));
        cases += 2;
    }
    // (2) (min, +)・(max, +) 畳み込み
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, it % 6 == 0 ? 60 : 9), m = (int)rnd(rng, 0, it % 6 == 0 ? 60 : 9);
        const int sa = (int)rnd(rng, 0, 2), sb = (int)rnd(rng, 0, 2);
        const auto a = rand_convex(rng, n, sa), b = rand_convex(rng, m, sb), any = rand_any(rng, m, sb);
        DME_CHECK(is_convex_seq(a) && is_convex_seq(b));
        const auto ex = min_plus_naive(a, b);
        DME_CHECK(min_plus_convex(a, b) == ex);
        DME_CHECK(min_plus_convex_arbitrary(a, b) == ex);
        DME_CHECK(min_plus_convex_arbitrary(b, a) == ex);
        const auto ex2 = min_plus_naive(a, any);
        DME_CHECK(min_plus_convex_arbitrary(a, any) == ex2);
        DME_CHECK(min_plus_naive(any, a) == ex2);
        // (max, +)：符号を反転した列は上に凸
        std::vector<ll> na(n), nb(m);
        for (int i = 0; i < n; ++i) na[i] = -a[i];
        for (int i = 0; i < m; ++i) nb[i] = -b[i];
        DME_CHECK(is_concave_seq(na) && is_concave_seq(nb));
        const auto exm = max_plus_naive(na, nb);
        DME_CHECK(max_plus_concave(na, nb) == exm);
        DME_CHECK(max_plus_concave_arbitrary(na, nb) == exm);
        DME_CHECK(max_plus_concave_arbitrary(nb, na) == exm);
        std::vector<ll> nany(m);
        for (int i = 0; i < m; ++i) nany[i] = -any[i];
        DME_CHECK(max_plus_concave_arbitrary(na, nany) == max_plus_naive(na, nany));
        // 定義どおりに別の書き方で（max は min の符号反転）
        const auto ex3 = min_plus_naive(na, nany);
        const auto ex4 = max_plus_naive(a, any);
        DME_CHECK(ex3.size() == ex4.size());
        for (size_t k = 0; k < ex3.size(); ++k) DME_CHECK(ex3[k] == -ex4[k]);
        cases += 8;
    }
    DME_CHECK(!is_convex_seq({0, 2, 3}) && is_concave_seq({0, 2, 3}) && is_convex_seq({5}) && is_concave_seq({}));
    // (3) Monge 行列どうしの積
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int R = (int)rnd(rng, 1, it % 5 == 0 ? 25 : 8), S = (int)rnd(rng, 1, it % 5 == 0 ? 25 : 8), T = (int)rnd(rng, 1, it % 5 == 0 ? 25 : 8);
        const Mat A = rand_monge(rng, R, S, (int)rnd(rng, 0, 3)), B = rand_monge(rng, S, T, (int)rnd(rng, 0, 3));
        const Mat C = monge_min_plus_product(A, B);
        DME_CHECK((int)C.size() == R);
        for (int i = 0; i < R; ++i) {
            DME_CHECK((int)C[i].size() == T);
            for (int k = 0; k < T; ++k) {
                ll best = std::numeric_limits<ll>::max();
                for (int j = 0; j < S; ++j) best = std::min(best, A[i][j] + B[j][k]);
                DME_CHECK(C[i][k] == best);
            }
        }
        DME_CHECK(is_monge_mat(C));  // 積も Monge
        cases += 2;
    }
    std::cout << "[dp_monge_extra] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[dp_monge_extra] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    {  // SMAWK：f(i, j) = (y_j − x_i)^2
        std::vector<ll> x(N), y(N);
        for (auto& t : x) t = rnd(rng, 0, 1000000000);
        for (auto& t : y) t = rnd(rng, 0, 1000000000);
        std::sort(x.begin(), x.end()), std::sort(y.begin(), y.end());
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = smawk(N, N, [&](int i, int j) { return (y[j] - x[i]) * (y[j] - x[i]); });
        std::cout << "[dp_monge_extra] benchmark: smawk " << N << " × " << N << " " << elapsed_ms(t0) << " ms  (check " << r[N / 2] % 1000 << ")\n";
    }
    {
        const auto a = rand_convex(rng, N, 1), b = rand_convex(rng, N, 1), any = rand_any(rng, N, 1);
        auto t0 = std::chrono::steady_clock::now();
        auto c = min_plus_convex(a, b);
        std::cout << "[dp_monge_extra] benchmark: min_plus_convex N = M = " << N << " " << elapsed_ms(t0) << " ms  (check " << c[N] % 1000 << ")\n";
        t0 = std::chrono::steady_clock::now();
        c = min_plus_convex_arbitrary(a, any);
        std::cout << "[dp_monge_extra] benchmark: min_plus_convex_arbitrary N = M = " << N << " " << elapsed_ms(t0) << " ms  (check " << c[N] % 1000 << ")\n";
        const int n2 = TEST_SCALE == 1 ? 500 : 5000;
        const std::vector<ll> a2(a.begin(), a.begin() + n2), any2(any.begin(), any.begin() + n2);
        t0 = std::chrono::steady_clock::now();
        c = min_plus_naive(a2, any2);
        std::cout << "[dp_monge_extra] benchmark: min_plus_naive N = M = " << n2 << " " << elapsed_ms(t0) << " ms  (check " << c[n2] % 1000 << ")\n";
    }
    {
        const int n = TEST_SCALE == 1 ? 120 : 1500;
        const Mat A = rand_monge(rng, n, n, 2), B = rand_monge(rng, n, n, 2);
        const auto t0 = std::chrono::steady_clock::now();
        const Mat C = monge_min_plus_product(A, B);
        std::cout << "[dp_monge_extra] benchmark: monge_min_plus_product " << n << " × " << n << " " << elapsed_ms(t0) << " ms  (check " << C[n / 2][n / 3] % 1000 << ")\n";
    }
}

}  // namespace dme_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dme_demo {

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
#define SHOW(expr, comment) dme_demo::show(#expr, (expr), comment)
#define RUN(...)                   \
    dme_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("SMAWK と (min, +) 畳み込み（dp_monge_extra） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  smawk / smawk_max\n"
              << "  min_plus_convex / min_plus_convex_arbitrary / min_plus_naive\n"
              << "  max_plus_concave / max_plus_concave_arbitrary / max_plus_naive\n"
              << "  is_convex_seq / is_concave_seq\n"
              << "  monge_min_plus_product\n";

    api("【1】 smawk(H, W, f) / smawk_max(H, W, f)", "vector<int>",
        "f(i, j) が全単調（Monge など）のとき、各行 i で f が最小（最大）になる列 j。同じ値が複数あるときはそのうちの 1 つ", "O(H + W)");
    RUN(std::vector<long long> x = {1, 4, 6, 10});
    RUN(std::vector<long long> y = {0, 3, 5, 8, 9});
    RUN(auto sq = [&](int i, int j) { return (y[j] - x[i]) * (y[j] - x[i]); });
    SHOW(smawk(4, 5, sq), "x[i] に最も近い y[j]（(y − x)^2 は Monge）");
    SHOW(smawk_max(4, 5, [&](int i, int j) { return -sq(i, j); }), "−f の最大 = f の最小");
    note("dp[j] = min_i (dp[i] + c(i, j)) のように c が Monge のときの 1 層分にも使える");

    api("【2】 min_plus_convex(a, b) / min_plus_naive(a, b)", "vector<long long>",
        "c[k] = min_{i + j = k} a[i] + b[j]（長さ N + M − 1）。a・b がどちらも下に凸なら傾きのマージ。naive は定義どおり", "O(N + M) / O(NM)");
    RUN(std::vector<long long> a = {0, 1, 3, 6});
    RUN(std::vector<long long> b = {2, 2, 5});
    SHOW(is_convex_seq(a), "差 1, 2, 3 が増えるので下に凸");
    SHOW(min_plus_convex(a, b), "");
    SHOW(min_plus_naive(a, b), "愚直な結果と同じ");

    api("【3】 min_plus_convex_arbitrary(a, b)", "vector<long long>", "a だけ下に凸で、b は何でもよい（smawk を使う）", "O(N + M)");
    RUN(std::vector<long long> any = {5, 0, 7, 1});
    SHOW(min_plus_convex_arbitrary(a, any), "");
    SHOW(min_plus_naive(a, any), "愚直な結果と同じ");

    api("【4】 max_plus_concave(a, b) / max_plus_concave_arbitrary(a, b) / max_plus_naive(a, b)", "vector<long long>",
        "(max, +) 畳み込み。上に凸（差が減る）な列どうし / 片方だけ上に凸 / 定義どおり", "O(N + M) / O(N + M) / O(NM)");
    RUN(std::vector<long long> p = {0, 5, 8, 9});
    RUN(std::vector<long long> q = {0, 4, 6});
    SHOW(is_concave_seq(p), "差 5, 3, 1 が減るので上に凸");
    SHOW(max_plus_concave(p, q), "（ナップサックで、種類ごとに個数を選ぶ価値の合成など）");
    SHOW(max_plus_concave_arbitrary(p, any), "");
    SHOW(max_plus_naive(p, q), "愚直な結果と同じ");

    api("【5】 monge_min_plus_product(A, B)", "vector<vector<long long>>",
        "Monge 行列 A（R × S）・B（S × T）の (min, +) 積 C[i][k] = min_j A[i][j] + B[j][k]。C も Monge", "O(S(R + T) + RT)");
    RUN(std::vector<std::vector<long long>> A = {{0, 1, 3}, {1, 1, 2}, {3, 2, 2}});
    RUN(std::vector<std::vector<long long>> B = {{0, 2}, {1, 1}, {3, 0}});
    SHOW(monge_min_plus_product(A, B), "3 × 3 と 3 × 2 の積");
}

}  // namespace dme_demo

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
    dme_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dme_test::benchmark();    // 速度計測
    dme_demo::demo();         // 使い方デモ
    return 0;
}

