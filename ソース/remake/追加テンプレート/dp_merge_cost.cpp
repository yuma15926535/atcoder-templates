// =============================================================================
//  併合コストの最小化（Huffman・隣り合う 2 つの併合（Garsia–Wachs）・区間 DP の Knuth 最適化）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  山の列 a（0 以上の整数）を 1 つにまとめていく。2 つ（k 個）を併合するたびに「併合した山の大きさの和」だけコストがかかる
//    ・どの山どうしを併合してもよい → Huffman 符号。小さい 2 つ（k 個）を貪欲に併合する
//    ・隣り合う 2 つしか併合できない（スライム・石の併合） → Garsia–Wachs。区間 DP を O(N^3) → O(N^2) → ほぼ O(N log N) に
//    例: Huffman … 文字ごとの出現回数から最短の符号長の和を求める、「複数の山を 1 つにまとめる最小コスト」
//        隣り合う … EDPC N（Slimes）。区間 DP（dp_interval の split / split_knuth）と同じ答え
//
//  機能一覧（a は vector<long long>。要素は 0 以上。要素が 0 個・1 個なら 0 を返す）               計算量
//   隣り合っていなくてよい併合（Huffman）
//    huffman_cost(a)                 総併合コストの最小                                              O(N log N)（整列が主）
//    huffman_cost_kary(a, k)         k 個ずつ併合してよいとき（2 ≤ k。k 個に足りない分は大きさ 0 の山で埋める。
//                                    最後の併合は 2〜k 個になってもよいのと同じ）                    O(N log N)
//    huffman_depths(a, k = 2)        コストを最小にする併合の木での、各要素の深さ（符号長）。a[i] × depth[i] の和が最小コスト   O(N log N)
//                                    （n = 1 のとき {0}。同じコストの木が複数あるときはそのうちの 1 つ）
//   隣り合う 2 つだけ併合できる
//    merge_adjacent_cost(a)          総併合コストの最小（Garsia–Wachs）                                最悪 O(N^2)（配列をずらすだけなので定数は小さい）
//    merge_adjacent_cost_knuth(a)    同じ値を区間 DP + Knuth 最適化で（照合用・N ≤ 3000）            O(N^2)
//
//  注意
//    要素は 0 以上（負だと正しくない）。総和・総コストが long long（約 9.2×10^18）に収まること
//    merge_adjacent_cost は O(N log N) ではなく最悪 O(N^2)（併合してできた山を入れる位置より右の要素をずらす）。昇順・降順・山型の列で遅めになる
//    （N = 2×10^5 でも 2 秒前後。N = 5×10^4 なら 0.15 秒以下）。同じ値が多い列・大小が交互の列は速い
//    merge_adjacent_cost_knuth のメモリは (N + 1)^2 × 12 バイト（N = 3000 で約 110 MB）
//  速さの目安: huffman_cost（N = 2×10^5）約 0.02 秒、huffman_depths 約 0.03 秒、
//             merge_adjacent_cost（N = 2×10^5）ランダム 約 0.5 秒・昇順 約 1 秒・降順 約 2 秒・全部同じ 約 0.01 秒、merge_adjacent_cost_knuth（N = 3000）約 0.14 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dpmc_test::random_test()  … 併合を全部試す愚直解（Huffman）・区間 DP O(N^3)（隣り合う併合）との突き合わせ
//    dpmc_test::benchmark()    … 速度計測
//    dpmc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace dpmc_internal {
// 昇順の v（先頭に 0 を詰めて (size − 1) が (k − 1) の倍数）を 2 つの待ち行列で併合する。parent が非 null なら、
// 葉（v の番号）と内部ノード（番号 v.size() 以降）の親を入れる。総コストを返す
inline long long huffman_run(const std::vector<long long>& v, int k, std::vector<int>* parent) {
    const int total = (int)v.size();
    const int merges = (total - 1) / (k - 1);
    std::vector<long long> q2;  // 併合でできた山（できた順 = 昇順）
    q2.reserve(merges);
    if (parent) parent->assign(total + merges, -1);
    long long cost = 0;
    int i = 0, j = 0;
    for (int t = 0; t < merges; ++t) {
        long long sum = 0;
        for (int c = 0; c < k; ++c) {
            int id;
            if (i < total && (j >= (int)q2.size() || v[i] <= q2[j])) {
                sum += v[i], id = i++;
            } else {
                sum += q2[j], id = total + j++;
            }
            if (parent) (*parent)[id] = total + t;
        }
        cost += sum;
        q2.push_back(sum);
    }
    return cost;
}
}  // namespace dpmc_internal

// k 個ずつ併合してよいときの総併合コストの最小（Huffman）。a は 0 以上、k ≥ 2
inline long long huffman_cost_kary(std::vector<long long> a, int k) {
    const int n = (int)a.size();
    if (n <= 1) return 0;
    std::sort(a.begin(), a.end());
    a.insert(a.begin(), (size_t)((k - 1 - (n - 1) % (k - 1)) % (k - 1)), 0LL);
    return dpmc_internal::huffman_run(a, k, nullptr);
}
inline long long huffman_cost(const std::vector<long long>& a) { return huffman_cost_kary(a, 2); }

// コストを最小にする併合の木での各要素の深さ（符号長）。a[i] × depth[i] の和が最小コストになる
inline std::vector<int> huffman_depths(const std::vector<long long>& a, int k = 2) {
    const int n = (int)a.size();
    std::vector<int> depth(n, 0);
    if (n <= 1) return depth;
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](int x, int y) { return a[x] < a[y]; });
    const int pad = (k - 1 - (n - 1) % (k - 1)) % (k - 1);
    std::vector<long long> v(pad, 0LL);
    for (const int x : idx) v.push_back(a[x]);
    std::vector<int> parent;
    dpmc_internal::huffman_run(v, k, &parent);
    std::vector<int> d(parent.size(), 0);  // 親の番号は子より大きいので、後ろから決められる
    for (int id = (int)parent.size() - 2; id >= 0; --id) d[id] = d[parent[id]] + 1;
    for (int p = pad; p < (int)v.size(); ++p) depth[idx[p - pad]] = d[p];
    return depth;
}

// 隣り合う 2 つだけ併合できるときの総併合コストの最小（Garsia–Wachs）。
// 列を左から見て「左隣 ≤ 右隣」になる最初の位置 t を探し、S[t−1] と S[t] を併合して、和 s 以上の要素のうち最も右のものの右に入れる
// （処理済みの列 S は、1 つおきに見ると狭義の減少なので、入れる位置は二分探索。ずらすのは入れた位置より右だけ）
inline long long merge_adjacent_cost(const std::vector<long long>& a) {
    const int n = (int)a.size();
    if (n <= 1) return 0;
    const long long BIG = std::numeric_limits<long long>::max();  // 左端の番兵（右端は BIG とみなす）
    std::vector<long long> S{BIG};  // 処理済みの列（左から見て、a[i] より左）
    S.reserve(n + 1);
    std::vector<int> dirty, next_dirty;  // 「左隣 ≤ 右隣」になったかもしれない位置（S の添字。これ以外は違反なし）
    long long cost = 0;
    int i = 0;
    auto bad = [&](int pos) {  // S[pos] の左隣 ≤ 右隣（S の外の右隣は a[i]、なければ番兵）
        const long long right = pos + 1 < (int)S.size() ? S[pos + 1] : (i < n ? a[i] : BIG);
        return S[pos - 1] <= right;
    };
    while ((int)S.size() - 1 + (n - i) > 1) {
        std::sort(dirty.begin(), dirty.end());
        int t = -1;
        size_t di = 0;
        for (; di < dirty.size(); ++di)
            if (dirty[di] >= 1 && dirty[di] < (int)S.size() && bad(dirty[di])) {
                t = dirty[di];
                break;
            }
        if (t < 0) {  // 違反なし → 次の要素を読む
            if (i >= n) break;
            dirty.clear();
            S.push_back(a[i++]);
            dirty.push_back((int)S.size() - 1);
            continue;
        }
        const long long s = S[t - 1] + S[t];
        cost += s;
        int j = 0;  // 位置 t − 2 以下で S[j] ≥ s のいちばん右（S[0] = BIG なので必ずある）
        for (int par = 0; par < 2; ++par) {
            int lo = 0, hi = t - 2 - par >= 0 ? (t - 2 - par) / 2 + 1 : 0;
            while (lo < hi) {
                const int mid = (lo + hi) / 2;
                if (S[par + 2 * mid] >= s) lo = mid + 1;
                else hi = mid;
            }
            if (lo > 0) j = std::max(j, par + 2 * (lo - 1));
        }
        const int q = j + 1;
        std::move_backward(S.begin() + q, S.begin() + (t - 1), S.begin() + t);  // q 〜 t − 2 を 1 つ右へ
        S[q] = s;
        std::move(S.begin() + t + 1, S.end(), S.begin() + t);  // t より右を 1 つ左へ
        S.pop_back();
        next_dirty.clear();
        for (size_t d = di + 1; d < dirty.size(); ++d)
            if (dirty[d] > t) next_dirty.push_back(dirty[d] - 1);
        const int lpos = q <= t - 2 ? t - 1 : t - 2;  // 取り除いた跡の左隣・右隣と、入れた位置の周り
        for (const int c : {q - 1, q, q + 1, lpos, t})
            if (c >= 1 && c < (int)S.size()) next_dirty.push_back(c);
        dirty.swap(next_dirty);
    }
    return cost;
}

// 同じ値を区間 DP + Knuth 最適化で求める。dp[l][r] = min_{l<m<r} dp[l][m] + dp[m][r] + (a[l] + … + a[r−1])。O(N^2)
inline long long merge_adjacent_cost_knuth(const std::vector<long long>& a) {
    const int n = (int)a.size();
    if (n <= 1) return 0;
    const size_t S = (size_t)n + 1;
    std::vector<long long> pre(S, 0);
    for (int i = 0; i < n; ++i) pre[i + 1] = pre[i] + a[i];
    std::vector<long long> dp(S * S, 0);
    std::vector<int> opt(S * S, 0);
    for (int l = 0; l < n; ++l) opt[l * S + l + 1] = l + 1;
    for (int len = 2; len <= n; ++len) {
        for (int l = 0; l + len <= n; ++l) {
            const int r = l + len;
            const int lo = std::max(opt[l * S + r - 1], l + 1), hi = std::min(opt[(l + 1) * S + r], r - 1);
            long long best = std::numeric_limits<long long>::max();
            int arg = lo;
            for (int m = lo; m <= hi; ++m) {
                const long long c = dp[l * S + m] + dp[(size_t)m * S + r];
                if (c < best) best = c, arg = m;
            }
            dp[l * S + r] = best + pre[r] - pre[l];
            opt[l * S + r] = arg;
        }
    }
    return dp[n];
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dpmc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DPMC_CHECK(...)                                                                               \
    do {                                                                                              \
        if (!(__VA_ARGS__)) {                                                                         \
            std::cerr << "[dp_merge_cost] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                             \
        }                                                                                             \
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

// 愚直解（Huffman）：2〜k 個の山を選んで併合する全部の手を調べる
static ll brute_merge(std::vector<ll> v, int k, std::map<std::vector<ll>, ll>& memo) {
    if (v.size() <= 1) return 0;
    std::sort(v.begin(), v.end());
    const auto it = memo.find(v);
    if (it != memo.end()) return it->second;
    const int n = (int)v.size();
    ll best = std::numeric_limits<ll>::max();
    for (unsigned mask = 1; mask < (1u << n); ++mask) {
        const int pc = __builtin_popcount(mask);
        if (pc < 2 || pc > k) continue;
        ll sum = 0;
        std::vector<ll> rest;
        for (int i = 0; i < n; ++i) (mask >> i & 1) ? (void)(sum += v[i]) : rest.push_back(v[i]);
        rest.push_back(sum);
        best = std::min(best, sum + brute_merge(rest, k, memo));
    }
    return memo[v] = best;
}
// 愚直解（隣り合う併合）：区間 DP O(N^3)
static ll brute_adjacent(const std::vector<ll>& a) {
    const int n = (int)a.size();
    if (n <= 1) return 0;
    std::vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; ++i) pre[i + 1] = pre[i] + a[i];
    std::vector<std::vector<ll>> dp(n + 1, std::vector<ll>(n + 1, 0));
    for (int len = 2; len <= n; ++len)
        for (int l = 0; l + len <= n; ++l) {
            const int r = l + len;
            ll best = std::numeric_limits<ll>::max();
            for (int m = l + 1; m < r; ++m) best = std::min(best, dp[l][m] + dp[m][r]);
            dp[l][r] = best + pre[r] - pre[l];
        }
    return dp[0][n];
}

static std::vector<ll> make_values(std::mt19937_64& rng, int n, int style) {
    std::vector<ll> a(n);
    const ll same = rnd(rng, 0, 5);
    for (int i = 0; i < n; ++i) {
        if (style == 0) a[i] = rnd(rng, 0, 3);                        // 同じ値が多い（0 を含む）
        else if (style == 1) a[i] = rnd(rng, 0, 20);
        else if (style == 2) a[i] = rnd(rng, 0, 1000000000000LL);     // 大きい値
        else if (style == 3) a[i] = same;                              // 全部同じ
        else if (style == 4) a[i] = i < n / 2 ? i : n - i;             // 山型
        else if (style == 5) a[i] = (ll)1 << std::min(i, 40);          // 等比（増加）
        else if (style == 6) a[i] = (ll)1 << std::min(n - i, 40);      // 等比（減少）
        else a[i] = rnd(rng, 1, 2) * rnd(rng, 1, 1000);
    }
    return a;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // (1) Huffman：併合の全部の手を調べる愚直解
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 7);
        const int k = (int)rnd(rng, 2, 5);
        const auto a = make_values(rng, n, (int)rnd(rng, 0, 3));
        std::map<std::vector<ll>, ll> memo2, memok;
        DPMC_CHECK(huffman_cost(a) == brute_merge(a, 2, memo2));
        DPMC_CHECK(huffman_cost_kary(a, k) == brute_merge(a, k, memok));
        DPMC_CHECK(huffman_cost_kary(a, 2) == huffman_cost(a));
        // 深さ：Σ a × depth = 最小コスト、クラフトの不等式（Σ k^(−depth) ≤ 1）、a が大きいほど浅い（同じ値は除く）
        for (int kk : {2, k}) {
            const auto d = huffman_depths(a, kk);
            DPMC_CHECK((int)d.size() == n);
            ll s = 0;
            int mx = 0;
            for (int i = 0; i < n; ++i) s += a[i] * d[i], mx = std::max(mx, d[i]);
            DPMC_CHECK(s == (kk == 2 ? huffman_cost(a) : huffman_cost_kary(a, kk)));
            if (n >= 1) {
                unsigned __int128 kraft = 0, full = 1;
                for (int i = 0; i < mx; ++i) full *= kk;
                for (int i = 0; i < n; ++i) {
                    unsigned __int128 t = 1;
                    for (int e = d[i]; e < mx; ++e) t *= kk;
                    kraft += t;
                }
                DPMC_CHECK(kraft <= full);
            }
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    if (a[i] > a[j]) DPMC_CHECK(d[i] <= d[j]);
            DPMC_CHECK(n != 1 || d[0] == 0);
            DPMC_CHECK(n != 2 || (d[0] == 1 && d[1] == 1));
        }
        cases += 3;
    }
    // (2) 隣り合う併合：区間 DP O(N^3)・Knuth 最適化
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, it % 4 == 0 ? 40 : 14);
        const auto a = make_values(rng, n, (int)rnd(rng, 0, 7));
        const ll ex = brute_adjacent(a);
        DPMC_CHECK(merge_adjacent_cost(a) == ex);
        DPMC_CHECK(merge_adjacent_cost_knuth(a) == ex);
        DPMC_CHECK(huffman_cost(a) <= ex);
        cases += 3;
    }
    // (3) 少し大きい列：Knuth 最適化（O(N^2)）と Garsia–Wachs、Huffman（並べ替えて隣り合う形にしても下限）
    for (int it = 0; it < 12 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 100, 300);
        const auto a = make_values(rng, n, (int)rnd(rng, 0, 7));
        DPMC_CHECK(merge_adjacent_cost(a) == merge_adjacent_cost_knuth(a));
        auto b = a;
        std::sort(b.begin(), b.end());
        DPMC_CHECK(merge_adjacent_cost(b) == huffman_cost(a));  // 昇順に並べれば隣り合う制約は効かない
        cases += 2;
    }
    std::cout << "[dp_merge_cost] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[dp_merge_cost] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    const int Nk = TEST_SCALE == 1 ? 300 : 3000;
    std::vector<ll> r(N);
    for (auto& x : r) x = rnd(rng, 1, 1000000000);
    auto t0 = std::chrono::steady_clock::now();
    ll c = huffman_cost(r);
    std::cout << "[dp_merge_cost] benchmark: huffman_cost N = " << N << " " << elapsed_ms(t0) << " ms  (check " << c % 1000 << ")\n";
    t0 = std::chrono::steady_clock::now();
    c = huffman_cost_kary(r, 3);
    std::cout << "[dp_merge_cost] benchmark: huffman_cost_kary k = 3 N = " << N << " " << elapsed_ms(t0) << " ms  (check " << c % 1000 << ")\n";
    t0 = std::chrono::steady_clock::now();
    const auto d = huffman_depths(r);
    std::cout << "[dp_merge_cost] benchmark: huffman_depths N = " << N << " " << elapsed_ms(t0) << " ms  (check " << d[0] << ")\n";
    const char* nm[] = {"ランダム", "昇順", "降順", "全部同じ", "山型", "ジグザグ（大小交互）", "0 〜 1 の 2 値"};
    for (int style = 0; style < 7; ++style) {
        std::vector<ll> a(N);
        for (int i = 0; i < N; ++i) {
            if (style == 0) a[i] = rnd(rng, 1, 1000000000);
            else if (style == 1) a[i] = i + 1;
            else if (style == 2) a[i] = N - i;
            else if (style == 3) a[i] = 7;
            else if (style == 4) a[i] = std::min(i, N - i) + 1;
            else if (style == 5) a[i] = i % 2 ? rnd(rng, 1, 100) : rnd(rng, 1000000, 100000000);
            else a[i] = rnd(rng, 0, 1);
        }
        t0 = std::chrono::steady_clock::now();
        c = merge_adjacent_cost(a);
        std::cout << "[dp_merge_cost] benchmark: merge_adjacent_cost N = " << N << "（" << nm[style] << "） " << elapsed_ms(t0) << " ms  (check " << c % 1000 << ")\n";
    }
    std::vector<ll> a(Nk);
    for (auto& x : a) x = rnd(rng, 1, 1000000);
    t0 = std::chrono::steady_clock::now();
    c = merge_adjacent_cost_knuth(a);
    std::cout << "[dp_merge_cost] benchmark: merge_adjacent_cost_knuth N = " << Nk << " " << elapsed_ms(t0) << " ms  (check " << c % 1000 << ")\n";
}

}  // namespace dpmc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dpmc_demo {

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
#define SHOW(expr, comment) dpmc_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    dpmc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("併合コストの最小化（dp_merge_cost） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  huffman_cost / huffman_cost_kary / huffman_depths\n"
              << "  merge_adjacent_cost / merge_adjacent_cost_knuth\n";

    api("【1】 huffman_cost(a) / huffman_cost_kary(a, k)", "long long",
        "どの山どうしを併合してもよいときの、総併合コスト（併合した山の大きさの和の合計）の最小。k 個ずつ併合してよい版も", "O(N log N)");
    RUN(std::vector<long long> a = {1, 2, 3, 4, 5});
    SHOW(huffman_cost(a), "1 + 2 = 3、3 + 3 = 6、4 + 5 = 9、6 + 9 = 15 → 3 + 6 + 9 + 15");
    SHOW(huffman_cost_kary(a, 3), "3 個ずつ。足りない分は大きさ 0 の山で埋める");
    SHOW(huffman_cost(std::vector<long long>{7}), "山が 1 つなら 0");

    api("【2】 huffman_depths(a, k = 2)", "vector<int>", "コストを最小にする併合の木での各要素の深さ（符号長）。Σ a[i] × depth[i] が最小コスト", "O(N log N)");
    SHOW(huffman_depths(a), "大きい山ほど浅い");
    SHOW(huffman_depths(std::vector<long long>{45, 13, 12, 16, 9, 5}), "文字の出現回数 → 符号長");
    SHOW(huffman_depths(a, 3), "3 分木");

    api("【3】 merge_adjacent_cost(a)", "long long", "隣り合う 2 つだけ併合できるときの総併合コストの最小（Garsia–Wachs）", "ふつう O(N log N)、最悪 O(N^2)");
    RUN(std::vector<long long> b = {4, 1, 2, 7, 3, 5});
    SHOW(merge_adjacent_cost(b), "EDPC N（Slimes）と同じ");
    SHOW(merge_adjacent_cost(std::vector<long long>{1, 2, 3, 4, 5}), "昇順に並んでいるので Huffman と同じ 15 + 9 + 6 + 3");
    SHOW(merge_adjacent_cost(std::vector<long long>{5, 1, 1, 5}), "Huffman より大きくなることがある");
    SHOW(huffman_cost(std::vector<long long>{5, 1, 1, 5}), "（比べる）隣り合わなくてよいなら");

    api("【4】 merge_adjacent_cost_knuth(a)", "long long", "同じ値を区間 DP + Knuth 最適化で求める（照合用・N ≤ 3000）", "O(N^2)");
    SHOW(merge_adjacent_cost_knuth(b), "merge_adjacent_cost と同じ値になる");
    note("併合の順番や途中の山も欲しいときは dp_interval の split_knuth（merge_order）を使う");
}

}  // namespace dpmc_demo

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
    dpmc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dpmc_test::benchmark();    // 速度計測
    dpmc_demo::demo();         // 使い方デモ
    return 0;
}

