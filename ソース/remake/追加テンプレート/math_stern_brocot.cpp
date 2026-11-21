// =============================================================================
//  Stern–Brocot 木とファレイ数列（既約分数のパス・LCA・祖先・部分木の区間、ファレイ数列の個数と k 番目、分母が N 以下の最良近似）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  Stern–Brocot 木は、正の既約分数 p/q を 1 回ずつ、根 1/1 から「左（小さい方）・右（大きい方）の子」へ置いた 2 分木。
//  p/q へのパスは Euclid の互除法で作れて、L/R の連長圧縮（O(log) 個の run）で持てる。
//  ファレイ数列 F_N は、分母が N 以下の既約分数 p/q（0 ≤ p/q ≤ 1）を小さい順に並べたもの（0/1 と 1/1 を含む）
//    例: 「分母が N 以下の分数で x にいちばん近いもの」「a/b < p/q < c/d の中で分母が最小の分数」（隣り合うものの探索）、
//        「F_N の k 番目」「x 以下の既約分数の個数」。有理数の二分探索（分母を抑えて探す）もこの木で
//
//  分数は SBFrac = pair<long long, long long>（分子 p, 分母 q）。p ≥ 1, q ≥ 1（約分していなくてよい）。パスは SBPath =
//  vector<pair<char, long long>>（{'L' か 'R', 連続する回数}の列。根 1/1 は空）。区間の端の 1/0 は「∞」（q = 0）、0/1 は 0
//
//  機能一覧                                                                                    計算量
//    sb_path(p, q)                    p/q へのパス（run の列）                                           O(log)
//    sb_from_path(path)               パスの終点の分数（optional。分子・分母が long long に入らなければ nullopt）   O(run の数)
//    sb_depth(p, q)                   根からの深さ（1/1 が 0。n/1 は n − 1）                              O(log)
//    sb_ancestor(p, q, d)             深さ d の祖先（0 ≤ d ≤ depth。自分自身も。範囲外は nullopt）              O(log)
//    sb_parent(p, q)                  親（根は nullopt）                                                   O(log)
//    sb_children(p, q)                {左の子, 右の子}（分子・分母が long long を超える場合は使わない）            O(log)
//    sb_lca(p1, q1, p2, q2)           2 つの分数の LCA（共通の祖先で最も深いもの）                            O(log)
//    sb_is_ancestor(a, b, p, q)       a/b は p/q の祖先か（自分自身も真）                                    O(log)
//    sb_interval(p, q)                部分木が表す開区間 {下の端, 上の端}（p/q の部分木 = この開区間の分数すべて）   O(log)
//    sb_bounds(pred, N)               単調な条件 pred(p, q)（p/q ≤ x の形：小さい方で真）で、分母 ≤ N の分数のうち
//                                     pred が真の最大 lo と偽の最小 hi を {lo, hi} で返す（pred(0, 1) は真であること。hi = 1/0 なら無い）
//                                                                                                 pred を O(log² N) 回呼ぶ
//    sb_bounds_rational(p, q, N)      x = p/q（p ≥ 0）の lo ≤ x < hi（分母 ≤ N の分数のうち x 以下で最大 / x より大きくて最小）
//    sb_best_approx(p, q, N)          x = p/q（p ≥ 0）にいちばん近い、分母が N 以下の分数（同じ近さなら分母、値の小さい方）   O(log² N)
//    sb_best_approx_real(x, N)        実数（long double）x ≥ 0 にいちばん近い、分母が N 以下の分数（x の誤差で入れ替わりうる）
//    farey_next(p, q, N) / farey_prev(p, q, N)   F_N で p/q（0 ≤ p/q ≤ 1）のすぐ後ろ・前（無ければ nullopt）
//    FareySequence fs(N)              F_N の表（μ の累積和。N ≤ 5×10^7 くらい。メモリ 4N バイト）          構築 O(N)
//      fs.size()                      |F_N| = 1 + Σ_{q ≤ N} φ(q)                                                O(1)
//      fs.count_le(a, b)              x = a/b（a ≥ 0, b ≥ 1）以下の F_N の要素の個数（a ≥ b なら全部）        O(√N log N)
//      fs.index_of(p, q)              p/q（約分前でもよい）が F_N の何番目か（0 始まり。F_N に入っていなければ −1）    O(√N log N)
//      fs.kth(k)                      F_N の k 番目（0 始まり。範囲外は nullopt）                              count_le を O(log² N) 回
//
//  注意: 値は long long（途中の積は __int128）。sb_bounds 系は x の分子 ≲ x·N が long long に入る範囲で。pred は x に対して単調（p/q が大きくなると真→偽）
//  速さの目安: p, q ≤ 10^9 で LCA・深さ・祖先を 1 組あたり約 2 μs（20 万組で約 0.4 秒）。最良近似（分母 ≤ 10^9）は 1 回約 2 μs、√2 の sb_bounds も同程度。
//              FareySequence は N = 10^7 で構築 約 0.3 秒・count_le 1 回 約 1 ms・kth 1 回 約 50 ms
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    sbt_test::random_test()  … 木を 1 歩ずつ辿る愚直解・F_N の全列挙との突き合わせ
//    sbt_test::benchmark()    … 速度計測
//    sbt_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
using SBFrac = std::pair<long long, long long>;
using SBPath = std::vector<std::pair<char, long long>>;

namespace sbt_internal {
__extension__ typedef __int128 I128;
__extension__ typedef unsigned __int128 U128;

// ok(1) が真・ok は k について真→偽と単調として、ok(k) が真の最大の k（1 ≤ k ≤ kmax）
template <class Ok>
long long max_run(Ok ok, long long kmax) {
    long long good = 1, bad = kmax + 1;
    while (good < kmax) {  // 倍々で探す
        const long long nk = good > kmax / 2 ? kmax : good * 2;
        if (ok(nk)) good = nk;
        else { bad = nk; break; }
    }
    while (bad - good > 1) {
        const long long mid = good + (bad - good) / 2;
        if (ok(mid)) good = mid;
        else bad = mid;
    }
    return good;
}

// パスの先頭 steps 歩だけ進んだ点の両側（lo = {lp, lq}, hi = {hp, hq}）。その点は lo + hi（mediant）
// （途中が 128 ビットを超えたら false）
inline bool walk(const SBPath& path, long long steps, I128& lp, I128& lq, I128& hp, I128& hq) {
    lp = 0, lq = 1, hp = 1, hq = 0;
    for (const auto& run : path) {
        const long long m = std::min(run.second, steps);
        if (m <= 0) break;
        I128 a, b;
        if (run.first == 'R') {
            if (__builtin_mul_overflow((I128)m, hp, &a) || __builtin_mul_overflow((I128)m, hq, &b) || __builtin_add_overflow(lp, a, &lp) ||
                __builtin_add_overflow(lq, b, &lq))
                return false;
        } else {
            if (__builtin_mul_overflow((I128)m, lp, &a) || __builtin_mul_overflow((I128)m, lq, &b) || __builtin_add_overflow(hp, a, &hp) ||
                __builtin_add_overflow(hq, b, &hq))
                return false;
        }
        steps -= m;
    }
    return true;
}

// Σ_{i=0}^{n−1} ⌊(a i + b) / m⌋（a, b ≥ 0。ACL の floor_sum と同じ）。U が 64 ビットなら n, m < 2^32 で使う
template <class U>
U floor_sum_u(U n, U m, U a, U b) {
    U ans = 0;
    while (true) {
        if (a >= m) ans += n * (n - 1) / 2 * (a / m), a %= m;
        if (b >= m) ans += n * (b / m), b %= m;
        const U y_max = a * n + b;
        if (y_max < m) break;
        n = y_max / m, b = y_max % m;
        std::swap(m, a);
    }
    return ans;
}
}  // namespace sbt_internal

inline SBPath sb_path(long long p, long long q) {
    SBPath path;
    while (p != q) {
        if (p > q) {
            const long long k = (p - 1) / q;
            path.push_back({'R', k}), p -= k * q;
        } else {
            const long long k = (q - 1) / p;
            path.push_back({'L', k}), q -= k * p;
        }
    }
    return path;
}

inline std::optional<SBFrac> sb_from_path(const SBPath& path) {
    sbt_internal::I128 lp, lq, hp, hq;
    if (!sbt_internal::walk(path, LLONG_MAX, lp, lq, hp, hq)) return std::nullopt;
    sbt_internal::I128 p, q;
    if (__builtin_add_overflow(lp, hp, &p) || __builtin_add_overflow(lq, hq, &q) || p > LLONG_MAX || q > LLONG_MAX) return std::nullopt;
    return SBFrac((long long)p, (long long)q);
}

inline long long sb_depth(long long p, long long q) {
    long long d = 0;
    for (const auto& run : sb_path(p, q)) d += run.second;
    return d;
}

inline std::optional<SBFrac> sb_ancestor(long long p, long long q, long long d) {
    const SBPath path = sb_path(p, q);
    long long depth = 0;
    for (const auto& run : path) depth += run.second;
    if (d < 0 || d > depth) return std::nullopt;
    sbt_internal::I128 lp, lq, hp, hq;
    sbt_internal::walk(path, d, lp, lq, hp, hq);
    return SBFrac((long long)(lp + hp), (long long)(lq + hq));
}

inline std::optional<SBFrac> sb_parent(long long p, long long q) {
    const long long d = sb_depth(p, q);
    if (d == 0) return std::nullopt;
    return sb_ancestor(p, q, d - 1);
}

// 部分木が表す開区間 {下の端, 上の端}（上の端が {1, 0} なら ∞、下の端 {0, 1} は 0）
inline std::pair<SBFrac, SBFrac> sb_interval(long long p, long long q) {
    sbt_internal::I128 lp, lq, hp, hq;
    sbt_internal::walk(sb_path(p, q), LLONG_MAX, lp, lq, hp, hq);
    return {SBFrac((long long)lp, (long long)lq), SBFrac((long long)hp, (long long)hq)};
}

// {左の子, 右の子}
inline std::pair<SBFrac, SBFrac> sb_children(long long p, long long q) {
    const auto iv = sb_interval(p, q);
    const long long lp = iv.first.first, lq = iv.first.second, hp = iv.second.first, hq = iv.second.second;
    return {SBFrac(2 * lp + hp, 2 * lq + hq), SBFrac(lp + 2 * hp, lq + 2 * hq)};
}

inline SBFrac sb_lca(long long p1, long long q1, long long p2, long long q2) {
    const SBPath a = sb_path(p1, q1), b = sb_path(p2, q2);
    SBPath c;
    for (size_t i = 0; i < a.size() && i < b.size(); ++i) {
        if (a[i].first != b[i].first) break;
        c.push_back({a[i].first, std::min(a[i].second, b[i].second)});
        if (a[i].second != b[i].second) break;
    }
    return *sb_from_path(c);
}

inline bool sb_is_ancestor(long long a, long long b, long long p, long long q) {
    using sbt_internal::I128;
    const auto iv = sb_interval(a, b);
    const I128 lo_p = iv.first.first, lo_q = iv.first.second, hi_p = iv.second.first, hi_q = iv.second.second;
    return lo_p * q < (I128)p * lo_q && (I128)p * hi_q < hi_p * q;  // lo < p/q < hi（自分自身は区間の中にある）
}

// pred(p, q)：p/q ≤ x の形（小さい方で真・大きい方で偽）。pred(0, 1) は真であること。分母が N 以下の分数のうち
// 真の最大 lo と偽の最小 hi を返す（hi の分母が 0 のときは偽になる分数がない）
template <class Pred>
std::pair<SBFrac, SBFrac> sb_bounds(Pred pred, long long N) {
    using sbt_internal::I128;
    long long lp = 0, lq = 1, hp = 1, hq = 0;
    while (lq + hq <= N) {
        const I128 mp = (I128)lp + hp;
        if (mp > LLONG_MAX) break;
        if (pred((long long)mp, lq + hq)) {  // 右へ進む（lo ← lo + k hi）を k 回まとめて
            const long long kmax = hq == 0 ? 4000000000000000000LL : (N - lq) / hq;
            const long long k = sbt_internal::max_run(
                [&](long long k) {
                    const I128 p = lp + (I128)k * hp, q = lq + (I128)k * hq;
                    return p <= LLONG_MAX && q <= N && pred((long long)p, (long long)q);
                },
                kmax);
            lp += k * hp, lq += k * hq;
        } else {  // 左へ進む（hi ← hi + k lo）
            const long long kmax = (N - hq) / lq;
            const long long k = sbt_internal::max_run(
                [&](long long k) {
                    const I128 p = hp + (I128)k * lp, q = hq + (I128)k * lq;
                    return p <= LLONG_MAX && q <= N && !pred((long long)p, (long long)q);
                },
                kmax);
            hp += k * lp, hq += k * lq;
        }
    }
    return {SBFrac(lp, lq), SBFrac(hp, hq)};
}

// x = p/q（p ≥ 0, q ≥ 1）について、分母 ≤ N の分数の lo ≤ x < hi
inline std::pair<SBFrac, SBFrac> sb_bounds_rational(long long p, long long q, long long N) {
    using sbt_internal::I128;
    return sb_bounds([&](long long a, long long b) { return (I128)a * q <= (I128)p * b; }, N);
}

// x = p/q（p ≥ 0, q ≥ 1）にいちばん近い、分母が N 以下の分数（同じ近さなら分母、値の小さい方）
inline SBFrac sb_best_approx(long long p, long long q, long long N) {
    using sbt_internal::I128;
    const auto bd = sb_bounds_rational(p, q, N);
    const long long lp = bd.first.first, lq = bd.first.second, hp = bd.second.first, hq = bd.second.second;
    const I128 a = (I128)p * lq - (I128)lp * q;  // x − lo = a / (q lq)
    if (a == 0) return bd.first;
    if (hq == 0) return bd.first;
    const I128 b = (I128)hp * q - (I128)p * hq;  // hi − x = b / (q hq)
    const I128 da = a * hq, db = b * lq;         // a hq と b lq（a hq + b lq = q）を比べる
    if (da != db) return da < db ? bd.first : bd.second;
    return lq <= hq ? bd.first : bd.second;
}

inline SBFrac sb_best_approx_real(long double x, long long N) {
    const auto bd = sb_bounds([&](long long a, long long b) { return (long double)a / (long double)b <= x; }, N);
    if (bd.second.second == 0) return bd.first;
    const long double dl = x - (long double)bd.first.first / (long double)bd.first.second;
    const long double dh = (long double)bd.second.first / (long double)bd.second.second - x;
    if (dl != dh) return dl < dh ? bd.first : bd.second;
    return bd.first.second <= bd.second.second ? bd.first : bd.second;
}

// F_N で p/q（0 ≤ p/q < 1）のすぐ後ろ
inline std::optional<SBFrac> farey_next(long long p, long long q, long long N) {
    if (p >= q) return std::nullopt;
    return sb_bounds_rational(p, q, N).second;
}
// F_N で p/q（0 < p/q ≤ 1）のすぐ前
inline std::optional<SBFrac> farey_prev(long long p, long long q, long long N) {
    using sbt_internal::I128;
    if (p <= 0 || p > q) return std::nullopt;
    return sb_bounds([&](long long a, long long b) { return (I128)a * q < (I128)p * b; }, N).first;  // p/q 未満で最大
}

// ファレイ数列 F_N（分母 ≤ N の既約分数 0 ≤ p/q ≤ 1 を小さい順に。0/1 と 1/1 を含む）
struct FareySequence {
    long long N;
    explicit FareySequence(long long n) : N(n < 1 ? 1 : n) {
        std::vector<signed char> mu((size_t)N + 1, 0);
        std::vector<char> comp((size_t)N + 1, 0);
        std::vector<int> primes;
        mu[1] = 1;
        for (long long i = 2; i <= N; ++i) {
            if (!comp[i]) mu[i] = -1, primes.push_back((int)i);
            for (const int p : primes) {
                if (i * p > N) break;
                comp[i * p] = 1;
                if (i % p == 0) { mu[i * p] = 0; break; }
                mu[i * p] = (signed char)-mu[i];
            }
        }
        mert_.assign((size_t)N + 1, 0);
        for (long long i = 1; i <= N; ++i) mert_[i] = mert_[i - 1] + mu[i];
        size_ = count_raw(1, 1);
    }
    long long size() const { return size_; }  // 1 + Σφ(q)
    long long count_le(long long a, long long b) const {  // a/b 以下の要素の個数（a ≥ 0, b ≥ 1）
        if (a >= b) return size_;
        if (a <= 0) return 1;
        return count_raw(a, b);
    }
    long long index_of(long long p, long long q) const {
        const long long g = std::gcd(p, q);
        p /= g, q /= g;
        if (p < 0 || q > N || p > q) return -1;
        return count_le(p, q) - 1;
    }
    std::optional<SBFrac> kth(long long k) const {
        if (k < 0 || k >= size_) return std::nullopt;
        if (k == 0) return SBFrac(0, 1);
        // p/q < (k 番目) の形の条件 → 偽になる最小の分数が k 番目
        return sb_bounds([&](long long p, long long q) { return p <= q && count_le(p, q) <= k; }, N).second;
    }

   private:
    std::vector<int> mert_;  // μ の累積和
    long long size_ = 0;
    // 0 < a ≤ b のとき: 1 + Σ_{d ≤ N} μ(d) Σ_{m ≤ N/d} ⌊m a / b⌋（約数 d で割って互いに素な p だけ数える）
    long long count_raw(long long a, long long b) const {
        long long ans = 1;  // 0/1
        const bool fast = b < (1LL << 32) && N < (1LL << 32);
        for (long long l = 1, r; l <= N; l = r + 1) {
            const long long v = N / l;
            r = N / v;
            const int coef = mert_[r] - mert_[l - 1];
            if (coef == 0) continue;
            long long s;  // Σ_{m=1}^{v} ⌊m a / b⌋ = floor_sum(v + 1, b, a, 0)
            if (fast) s = (long long)sbt_internal::floor_sum_u<unsigned long long>(v + 1, b, a, 0);
            else s = (long long)sbt_internal::floor_sum_u<sbt_internal::U128>(v + 1, b, a, 0);
            ans += coef * s;
        }
        return ans;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace sbt_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define SBT_CHECK(...)                                                                                          \
    do {                                                                                                        \
        if (!(__VA_ARGS__)) {                                                                                   \
            std::cerr << "[math_stern_brocot] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";       \
            std::exit(1);                                                                                       \
        }                                                                                                       \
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
using I128 = __int128;
static ll g_cases = 0;

// ---- 愚直: 木を 1 歩ずつ辿る（約分済みの p/q） ----
struct Walk {
    std::string path;  // "LRR..."
    ll lp = 0, lq = 1, hp = 1, hq = 0;
};
static Walk naive_walk(ll p, ll q) {
    Walk w;
    for (;;) {
        const ll mp = w.lp + w.hp, mq = w.lq + w.hq;
        if (mp == p && mq == q) break;
        if ((I128)p * mq < (I128)mp * q) w.path += 'L', w.hp = mp, w.hq = mq;
        else w.path += 'R', w.lp = mp, w.lq = mq;
    }
    return w;
}
static SBPath compress(const std::string& s) {
    SBPath r;
    for (const char c : s) {
        if (!r.empty() && r.back().first == c) ++r.back().second;
        else r.push_back({c, 1});
    }
    return r;
}
// path 文字列の先頭 d 歩の点
static SBFrac naive_at(const std::string& s, size_t d) {
    ll lp = 0, lq = 1, hp = 1, hq = 0;
    for (size_t i = 0; i < d; ++i) {
        const ll mp = lp + hp, mq = lq + hq;
        if (s[i] == 'L') hp = mp, hq = mq;
        else lp = mp, lq = mq;
    }
    return SBFrac(lp + hp, lq + hq);
}

static bool less_frac(const SBFrac& a, const SBFrac& b) { return (I128)a.first * b.second < (I128)b.first * a.second; }

static void test_tree_small(int P) {
    std::vector<SBFrac> all;
    for (ll p = 1; p <= P; ++p)
        for (ll q = 1; q <= P; ++q)
            if (std::gcd(p, q) == 1) all.push_back({p, q});
    std::vector<std::string> paths;
    for (const auto& f : all) {
        const ll p = f.first, q = f.second;
        const Walk w = naive_walk(p, q);
        paths.push_back(w.path);
        const SBPath sp = sb_path(p, q);
        SBT_CHECK(sp == compress(w.path));
        SBT_CHECK(sb_depth(p, q) == (ll)w.path.size());
        SBT_CHECK(sb_from_path(sp) == std::optional<SBFrac>(f));
        SBT_CHECK(sb_path(p * 3, q * 3) == sp);  // 約分前でもよい
        SBT_CHECK(sb_interval(p, q) == std::make_pair(SBFrac(w.lp, w.lq), SBFrac(w.hp, w.hq)));
        for (ll d = 0; d <= (ll)w.path.size(); ++d) SBT_CHECK(sb_ancestor(p, q, d) == std::optional<SBFrac>(naive_at(w.path, (size_t)d)));
        SBT_CHECK(!sb_ancestor(p, q, -1) && !sb_ancestor(p, q, (ll)w.path.size() + 1));
        if (w.path.empty()) SBT_CHECK(!sb_parent(p, q));
        else SBT_CHECK(sb_parent(p, q) == std::optional<SBFrac>(naive_at(w.path, w.path.size() - 1)));
        const auto ch = sb_children(p, q);
        SBT_CHECK(ch.first == naive_at(w.path + "L", w.path.size() + 1) && ch.second == naive_at(w.path + "R", w.path.size() + 1));
        SBT_CHECK(sb_parent(ch.first.first, ch.first.second) == std::optional<SBFrac>(f));
        SBT_CHECK(sb_parent(ch.second.first, ch.second.second) == std::optional<SBFrac>(f));
        g_cases += 8;
    }
    // 2 つの組: LCA・祖先判定（愚直は文字列の共通接頭辞・接頭辞判定）
    const size_t lim = std::min<size_t>(all.size(), TEST_SCALE == 1 ? 90 : 300);
    for (size_t i = 0; i < lim; ++i) {
        for (size_t j = 0; j < lim; ++j) {
            const std::string &a = paths[i], &b = paths[j];
            size_t c = 0;
            while (c < a.size() && c < b.size() && a[c] == b[c]) ++c;
            SBT_CHECK(sb_lca(all[i].first, all[i].second, all[j].first, all[j].second) == naive_at(a, c));
            SBT_CHECK(sb_is_ancestor(all[i].first, all[i].second, all[j].first, all[j].second) == (c == a.size()));
            g_cases += 2;
        }
    }
    // 小さい順に並べたとき、部分木の区間が「(lo, hi) の分数すべて」になっていること
    std::vector<SBFrac> sorted = all;
    std::sort(sorted.begin(), sorted.end(), less_frac);
    for (size_t i = 0; i < std::min<size_t>(all.size(), 200); ++i) {
        const auto iv = sb_interval(all[i].first, all[i].second);
        for (const auto& g : sorted) {
            const bool inside = (iv.second.second == 0 || less_frac(g, iv.second)) && less_frac(iv.first, g);
            SBT_CHECK(inside == sb_is_ancestor(all[i].first, all[i].second, g.first, g.second) ||
                      (g == all[i]));  // 自分自身は区間の中にある
            ++g_cases;
        }
    }
}

// 大きい値: Fibonacci・n/1・ランダム
static void test_tree_big(std::mt19937_64& rng, int rounds) {
    {  // n/1 と 1/n は 1 つの run
        const ll n = 1000000000000000000LL;
        SBT_CHECK(sb_path(n, 1) == (SBPath{{'R', n - 1}}));
        SBT_CHECK(sb_path(1, n) == (SBPath{{'L', n - 1}}));
        SBT_CHECK(sb_depth(n, 1) == n - 1);
        SBT_CHECK(sb_from_path(SBPath{{'R', n - 1}}) == std::optional<SBFrac>(SBFrac(n, 1)));
        SBT_CHECK(sb_ancestor(n, 1, 5) == std::optional<SBFrac>(SBFrac(6, 1)));
        SBT_CHECK(sb_lca(n, 1, n - 1, 1) == SBFrac(n - 1, 1));
        SBT_CHECK(sb_lca(n, 1, 1, n) == SBFrac(1, 1));
        SBT_CHECK(sb_interval(n, 1) == std::make_pair(SBFrac(n - 1, 1), SBFrac(1, 0)));
        SBT_CHECK(sb_from_path(SBPath{{'R', n}, {'L', n}, {'R', n}}) == std::nullopt);  // long long を超える
        g_cases += 9;
    }
    {  // Fibonacci の比（run がすべて 1）
        std::vector<ll> fib = {1, 1};
        while (fib.back() <= LLONG_MAX - fib[fib.size() - 2]) fib.push_back(fib.back() + fib[fib.size() - 2]);
        for (size_t i = 2; i < fib.size(); ++i) {
            const SBPath sp = sb_path(fib[i], fib[i - 1]);
            SBT_CHECK((ll)sp.size() == (ll)i - 1 && sb_depth(fib[i], fib[i - 1]) == (ll)i - 1);
            for (const auto& run : sp) SBT_CHECK(run.second == 1);
            SBT_CHECK(sb_from_path(sp) == std::optional<SBFrac>(SBFrac(fib[i], fib[i - 1])));
            g_cases += 3;
        }
    }
    for (int it = 0; it < rounds; ++it) {
        auto rf = [&]() {
            const int bits = (int)rnd(rng, 1, 62);
            ll p = rnd(rng, 1, (1LL << bits)), q = rnd(rng, 1, (1LL << (int)rnd(rng, 1, 62)));
            const ll g = std::gcd(p, q);
            return SBFrac(p / g, q / g);
        };
        const SBFrac a = rf(), b = rf();
        const SBPath pa = sb_path(a.first, a.second);
        SBT_CHECK(sb_from_path(pa) == std::optional<SBFrac>(a));
        ll depth = 0;
        for (const auto& run : pa) depth += run.second;
        SBT_CHECK(sb_depth(a.first, a.second) == depth);
        // 祖先: 深さが合う・祖先である・パスが先頭一致
        const ll d = rnd(rng, 0, depth);
        const auto anc = sb_ancestor(a.first, a.second, d);
        SBT_CHECK(anc && sb_depth(anc->first, anc->second) == d && sb_is_ancestor(anc->first, anc->second, a.first, a.second));
        // LCA: 両方の祖先で、その 1 つ下は a と b で別（どちらかが LCA 自身なら省く）
        const SBFrac c = sb_lca(a.first, a.second, b.first, b.second);
        SBT_CHECK(sb_is_ancestor(c.first, c.second, a.first, a.second) && sb_is_ancestor(c.first, c.second, b.first, b.second));
        const ll dc = sb_depth(c.first, c.second);
        if (dc < sb_depth(a.first, a.second) && dc < sb_depth(b.first, b.second)) {
            SBT_CHECK(sb_ancestor(a.first, a.second, dc + 1) != sb_ancestor(b.first, b.second, dc + 1));
        }
        // 親子
        if (depth > 0) {
            const auto par = sb_parent(a.first, a.second);
            const auto ch = sb_children(par->first, par->second);
            SBT_CHECK(ch.first == a || ch.second == a);
        }
        g_cases += 7;
    }
}

// ---- ファレイ数列 ----
static std::vector<SBFrac> enum_farey(ll N) {
    std::vector<SBFrac> v;
    for (ll q = 1; q <= N; ++q)
        for (ll p = 0; p <= q; ++p)
            if (std::gcd(p, q) == 1) v.push_back({p, q});
    std::sort(v.begin(), v.end(), less_frac);
    return v;
}
// 愚直: 分母 ≤ N の分数 p/q のうち、条件 pred(p, q) の真の最大・偽の最小（p ≥ 0）。上限 pmax まで探す
template <class Pred>
static std::pair<SBFrac, SBFrac> naive_bounds(Pred pred, ll N, ll pmax) {
    SBFrac lo(0, 1), hi(1, 0);
    for (ll q = 1; q <= N; ++q)
        for (ll p = 0; p <= pmax; ++p) {
            if (pred(p, q)) {
                if (less_frac(lo, SBFrac(p, q))) lo = SBFrac(p, q);
            } else if (hi.second == 0 || less_frac(SBFrac(p, q), hi)) {
                hi = SBFrac(p, q);
            }
        }
    return {lo, hi};
}
static bool same_value(const SBFrac& a, const SBFrac& b) { return (I128)a.first * b.second == (I128)b.first * a.second; }

static void test_farey(ll N, std::mt19937_64& rng, int xs) {
    const std::vector<SBFrac> F = enum_farey(N);
    const FareySequence fs(N);
    SBT_CHECK(fs.size() == (ll)F.size());
    for (ll k = 0; k < (ll)F.size(); ++k) {
        SBT_CHECK(fs.kth(k) == std::optional<SBFrac>(F[k]));
        SBT_CHECK(fs.index_of(F[k].first, F[k].second) == k);
        if (F[k].second * 2 <= N) SBT_CHECK(fs.index_of(F[k].first * 2, F[k].second * 2) == k);  // 約分前
        if (k + 1 < (ll)F.size()) SBT_CHECK(farey_next(F[k].first, F[k].second, N) == std::optional<SBFrac>(F[k + 1]));
        else SBT_CHECK(!farey_next(F[k].first, F[k].second, N));
        if (k > 0) SBT_CHECK(farey_prev(F[k].first, F[k].second, N) == std::optional<SBFrac>(F[k - 1]));
        else SBT_CHECK(!farey_prev(F[k].first, F[k].second, N));
        g_cases += 6;
    }
    SBT_CHECK(!fs.kth(-1) && !fs.kth((ll)F.size()));
    SBT_CHECK(fs.index_of(1, N + 1) == -1 && fs.index_of(N + 1, N + 2) == -1 && fs.index_of(2, 1) == -1);
    // x 以下の個数・x の周りの分数・最良近似（x = a/b は F_N に入らないものも）
    auto test_x = [&](ll a, ll b) {
        ll cnt = 0;
        for (const auto& f : F) cnt += (I128)f.first * b <= (I128)a * f.second;
        SBT_CHECK(fs.count_le(a, b) == cnt);
        const auto bd = sb_bounds_rational(a, b, N);
        const auto nb = naive_bounds([&](ll p, ll q) { return (I128)p * b <= (I128)a * q; }, N, a * N / b + 2);
        SBT_CHECK(same_value(bd.first, nb.first) && same_value(bd.second, nb.second));
        SBT_CHECK(std::gcd(bd.first.first, bd.first.second) <= 1 || bd.first.first == 0);
        // 最良近似: 分母ごとに floor・floor+1 を比べる
        SBFrac best(-1, 1);
        for (ll q = 1; q <= N; ++q) {
            for (ll p = a * q / b; p <= a * q / b + 1; ++p) {
                const SBFrac c(p, q);
                if (best.first < 0) { best = c; continue; }
                // |c − x| と |best − x| を比べる: |p b − a q| / (q b)
                const I128 dc = (I128)std::llabs((ll)((I128)p * b - (I128)a * q)) * best.second;
                const I128 db = (I128)std::llabs((ll)((I128)best.first * b - (I128)a * best.second)) * q;
                if (dc < db || (dc == db && (q < best.second || (q == best.second && p < best.first)))) best = c;
            }
        }
        const SBFrac got = sb_best_approx(a, b, N);
        SBT_CHECK(got == SBFrac(best.first / std::gcd(best.first, best.second), best.second / std::gcd(best.first, best.second)) || same_value(got, best));
        g_cases += 4;
    };
    for (ll a = 0; a <= 2 * N; ++a)
        for (ll b = std::max<ll>(1, a / 3); b <= std::min<ll>(a * 2 + 1, 2 * N + 1) && b <= 3 * N; b += (N > 20 ? 7 : 1)) test_x(a, b);
    for (int it = 0; it < xs; ++it) {
        const ll b = rnd(rng, 1, 4 * N), a = rnd(rng, 0, 3 * b);
        test_x(a, b);
    }
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    test_tree_small(TEST_SCALE == 1 ? 14 : 24);
    test_tree_big(rng, 300 * TEST_SCALE);
    for (ll N = 1; N <= (TEST_SCALE == 1 ? 14 : 30); ++N) test_farey(N, rng, 60);
    const int rounds = 6 * TEST_SCALE;
    for (int it = 0; it < rounds; ++it) test_farey(rnd(rng, 31, TEST_SCALE == 1 ? 45 : 90), rng, 40);
    // 一般の条件 pred: √2 と π（整数で書ける形）で愚直（全探索）と
    for (ll N = 1; N <= (TEST_SCALE == 1 ? 40 : 120); N += (N < 20 ? 1 : 7)) {
        const auto bd = sb_bounds([](ll p, ll q) { return p * p <= 2 * q * q; }, N);
        const auto nb = naive_bounds([](ll p, ll q) { return p * p <= 2 * q * q; }, N, 2 * N);
        SBT_CHECK(same_value(bd.first, nb.first) && same_value(bd.second, nb.second));
        const SBFrac r = sb_best_approx_real(std::sqrt(2.0L), N);
        SBT_CHECK(r.second <= N && (bd.first == r || bd.second == r));
        // 実数版の最良近似を全探索と（√2 は有理数と一致しないので引き分けはない）
        SBFrac best(1, 1);
        long double bd_err = 1e9L;
        for (ll q = 1; q <= N; ++q)
            for (ll p = 0; p <= 2 * q; ++p) {
                const long double e = std::fabs((long double)p / q - std::sqrt(2.0L));
                if (e < bd_err) bd_err = e, best = SBFrac(p, q);
            }
        SBT_CHECK(same_value(best, r));
        g_cases += 4;
    }
    // 大きい N: 不変条件（lo と hi は隣り合う・lo ≤ x < hi・mediant の分母が N 超え）と、最良近似が lo か hi
    for (int it = 0; it < 200 * TEST_SCALE; ++it) {
        const ll N = rnd(rng, 1, it % 2 ? 1000000000LL : 1000000LL);
        const ll b = rnd(rng, 1, 3000000000000LL), a = rnd(rng, 0, std::min<ll>(b * 3, 3000000000000000000LL / N));
        const auto bd = sb_bounds_rational(a, b, N);
        const ll lp = bd.first.first, lq = bd.first.second, hp = bd.second.first, hq = bd.second.second;
        SBT_CHECK((I128)hp * lq - (I128)lp * hq == 1);                           // 隣り合う
        SBT_CHECK((I128)lp * b <= (I128)a * lq && (I128)a * hq < (I128)hp * b);  // lo ≤ x < hi
        SBT_CHECK(lq <= N && hq <= N && lq + hq > N);
        const SBFrac best = sb_best_approx(a, b, N);
        SBT_CHECK(best == bd.first || best == bd.second);
        // x の隣の分母 N 以下の分数どうしの差は 1/(lq hq) なので、最良近似の誤差は半分以下
        const I128 e1 = (I128)std::llabs((ll)((I128)best.first * b - (I128)a * best.second));  // |best − x| = e1 / (b q)
        SBT_CHECK(e1 * lq * hq * 2 <= (I128)b * best.second);
        g_cases += 5;
    }
    // 大きめの N: 既知の |F_N|、k 番目 ↔ 番号の往復、隣の要素が farey_next / farey_prev と一致
    {
        const ll N = TEST_SCALE == 1 ? 30000 : 1000000;
        const FareySequence fs(N);
        if (N == 1000000) SBT_CHECK(fs.size() == 303963552393LL);  // 1 + Σ_{n ≤ 10^6} φ(n)
        for (int it = 0; it < 30 * TEST_SCALE; ++it) {
            const ll k = rnd(rng, 1, fs.size() - 2);
            const SBFrac f = *fs.kth(k);
            SBT_CHECK(f.second <= N && std::gcd(f.first, f.second) == 1 && f.first <= f.second);
            SBT_CHECK(fs.index_of(f.first, f.second) == k);
            SBT_CHECK(fs.kth(k + 1) == farey_next(f.first, f.second, N));
            SBT_CHECK(fs.kth(k - 1) == farey_prev(f.first, f.second, N));
            g_cases += 4;
        }
        SBT_CHECK(fs.kth(0) == std::optional<SBFrac>(SBFrac(0, 1)) && fs.kth(fs.size() - 1) == std::optional<SBFrac>(SBFrac(1, 1)));
        SBT_CHECK(fs.count_le(1, 2) == fs.size() / 2 + 1 && fs.count_le(0, 1) == 1 && fs.count_le(5, 3) == fs.size());
        g_cases += 4;
    }
    std::cout << "[math_stern_brocot] random_test: OK (" << g_cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_stern_brocot] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    {
        const int M = TEST_SCALE == 1 ? 20000 : 200000;
        std::vector<SBFrac> fr;
        for (int i = 0; i < M; ++i) {
            ll p = rnd(rng, 1, 1000000000), q = rnd(rng, 1, 1000000000);
            const ll g = std::gcd(p, q);
            fr.push_back({p / g, q / g});
        }
        const auto t0 = std::chrono::steady_clock::now();
        ll chk = 0;
        for (int i = 0; i + 1 < M; ++i) {
            const SBFrac c = sb_lca(fr[i].first, fr[i].second, fr[i + 1].first, fr[i + 1].second);
            chk += c.first + sb_depth(fr[i].first, fr[i].second) + sb_ancestor(fr[i].first, fr[i].second, 3)->second;
        }
        std::cout << "[math_stern_brocot] benchmark: p, q ≤ 10^9 の " << M << " 組で LCA・深さ・祖先 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
    {
        const int M = TEST_SCALE == 1 ? 20000 : 200000;
        const auto t0 = std::chrono::steady_clock::now();
        ll chk = 0;
        for (int i = 0; i < M; ++i) {
            const ll b = rnd(rng, 1, 1000000000), a = rnd(rng, 0, 3 * b);
            chk += sb_best_approx(a, b, 1000000000LL).second;
        }
        std::cout << "[math_stern_brocot] benchmark: 最良近似（分母 ≤ 10^9）を " << M << " 回 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
        const auto t1 = std::chrono::steady_clock::now();
        for (int i = 0; i < M; ++i) chk += sb_bounds([](ll p, ll q) { return (I128)p * p <= (I128)2 * q * q; }, 1000000000LL).second.second;
        std::cout << "[math_stern_brocot] benchmark: √2 の sb_bounds（N = 10^9）を " << M << " 回 " << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
    }
    {
        const ll N = TEST_SCALE == 1 ? 200000 : 10000000;
        const auto t0 = std::chrono::steady_clock::now();
        const FareySequence fs(N);
        const long long t_build = elapsed_ms(t0);
        const auto t1 = std::chrono::steady_clock::now();
        ll chk = 0;
        const int K = 20;
        for (int i = 0; i < K; ++i) chk += fs.kth(rnd(rng, 0, fs.size() - 1))->second;
        const long long t_kth = elapsed_ms(t1);
        const auto t2 = std::chrono::steady_clock::now();
        for (int i = 0; i < K; ++i) chk += fs.count_le(rnd(rng, 1, 1000), 1000);
        std::cout << "[math_stern_brocot] benchmark: N = " << N << " で構築 " << t_build << " ms / kth " << K << " 回 " << t_kth << " ms / count_le " << K << " 回 "
                  << elapsed_ms(t2) << " ms  (|F_N| = " << fs.size() << ", check " << chk % 1000 << ")\n";
    }
}

}  // namespace sbt_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace sbt_demo {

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
#define SHOW(expr, comment) sbt_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    sbt_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Stern–Brocot 木とファレイ数列（math_stern_brocot） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  sb_path / sb_from_path / sb_depth / sb_ancestor / sb_parent / sb_children / sb_lca / sb_is_ancestor / sb_interval\n"
              << "  sb_bounds / sb_bounds_rational / sb_best_approx / sb_best_approx_real / farey_next / farey_prev\n"
              << "  FareySequence fs(N): size / count_le / index_of / kth\n";

    api("【1】 sb_path(p, q) / sb_from_path(path) / sb_depth(p, q)", "SBPath / optional<SBFrac> / long long",
        "p/q へのパス（L/R の連長圧縮）/ パスの終点 / 根からの深さ", "O(log)");
    SHOW(sb_path(13, 8), "1/1 → R → 2/1 → L → 3/2 → R → 5/3 → L → 8/5 → R → 13/8");
    SHOW(sb_path(1000000000000000000LL, 1), "n/1 は R が n − 1 回の 1 つの run");
    SHOW(sb_from_path(sb_path(13, 8)), "往復");
    SHOW(sb_from_path(SBPath{{'R', 2}, {'L', 3}}), "R2 L3 の終点");
    SHOW(sb_depth(13, 8), "深さ");

    api("【2】 sb_ancestor(p, q, d) / sb_parent(p, q) / sb_children(p, q)", "optional<SBFrac> / optional<SBFrac> / pair<SBFrac, SBFrac>",
        "深さ d の祖先（0 ≤ d ≤ depth）/ 親（根は nullopt）/ {左の子, 右の子}", "O(log)");
    SHOW(sb_ancestor(13, 8, 2), "深さ 2 の祖先");
    SHOW(sb_ancestor(13, 8, 9), "深さを超えたら nullopt");
    SHOW(sb_parent(13, 8), "親");
    SHOW(sb_parent(1, 1), "根に親はない");
    SHOW(sb_children(13, 8), "左の子は 13/8 より小さい方");

    api("【3】 sb_lca(p1, q1, p2, q2) / sb_is_ancestor(a, b, p, q)", "SBFrac / bool", "2 つの分数の LCA / a/b は p/q の祖先か（自分自身も真）", "O(log)");
    SHOW(sb_lca(13, 8, 5, 3), "13/8 のパスは 5/3 を通る");
    SHOW(sb_lca(13, 8, 7, 5), "別の枝に分かれる手前");
    SHOW(sb_is_ancestor(5, 3, 13, 8), "5/3 は 13/8 の祖先");
    SHOW(sb_is_ancestor(13, 8, 5, 3), "逆は偽");

    api("【4】 sb_interval(p, q)", "pair<SBFrac, SBFrac>", "p/q の部分木が表す開区間（この区間の分数すべてが部分木に入る。{1, 0} は ∞）", "O(log)");
    SHOW(sb_interval(13, 8), "13/8 の部分木 = 8/5 より大きく 5/3 より小さい分数");
    SHOW(sb_interval(1, 1), "根の部分木は全部");

    api("【5】 sb_bounds_rational(p, q, N) / sb_bounds(pred, N)", "pair<SBFrac, SBFrac>",
        "分母 ≤ N の分数のうち、x 以下で最大の lo と x より大きくて最小の hi。pred(p, q) は「p/q ≤ x」の形の条件", "O(log² N)");
    SHOW(sb_bounds_rational(355, 113, 50), "355/113 の分母 ≤ 50 での下と上");
    SHOW(sb_bounds([](long long p, long long q) { return p * p <= 2 * q * q; }, 1000), "√2 を挟む（分母 ≤ 1000）。pred に p² ≤ 2q² を渡す");

    api("【6】 sb_best_approx(p, q, N) / sb_best_approx_real(x, N)", "SBFrac", "x にいちばん近い、分母が N 以下の分数（同じ近さなら分母、値の小さい方）", "O(log² N)");
    SHOW(sb_best_approx(355, 113, 50), "355/113 に近い分母 ≤ 50 の分数");
    SHOW(sb_best_approx_real(3.14159265358979323846L, 100), "π の分母 ≤ 100 の最良近似");
    SHOW(sb_best_approx_real(2.718281828459045L, 1000), "e の分母 ≤ 1000 の最良近似");

    api("【7】 farey_next(p, q, N) / farey_prev(p, q, N)", "optional<SBFrac>", "ファレイ数列 F_N で p/q のすぐ後ろ・前（無ければ nullopt）", "O(log² N)");
    SHOW(farey_next(1, 3, 5), "F_5 = 0/1 1/5 1/4 1/3 2/5 1/2 3/5 2/3 3/4 4/5 1/1");
    SHOW(farey_prev(1, 3, 5), "");
    SHOW(farey_next(1, 1, 5), "1/1 の後ろは無い");
    SHOW(farey_prev(0, 1, 5), "0/1 の前は無い");

    api("【8】 FareySequence fs(N)：size() / count_le(a, b) / index_of(p, q) / kth(k)", "long long / long long / long long / optional<SBFrac>",
        "|F_N| / a/b 以下の要素の個数 / p/q が何番目か（無ければ −1）/ k 番目（0 始まり）", "構築 O(N)、他は O(√N log N)〜");
    RUN(FareySequence fs(5));
    SHOW(fs.size(), "0/1 と 1/1 を含めて 11 個（1 + φ(1) + … + φ(5)）");
    SHOW(fs.count_le(1, 2), "1/2 以下は 6 個");
    SHOW(fs.count_le(3, 10), "0.3 以下は 1/5, 1/4 と 0/1 の 3 個");
    SHOW(fs.index_of(2, 3), "2/3 は 7 番目（0 始まり）");
    SHOW(fs.index_of(4, 6), "約分前でもよい");
    SHOW(fs.index_of(1, 7), "分母が N を超えるので −1");
    SHOW(fs.kth(4), "4 番目");
    RUN(FareySequence big(10000000));
    SHOW(big.size(), "N = 10^7 の個数（0.3 秒で構築）");
    SHOW(big.kth(big.size() / 3), "N = 10^7 の 1/3 番目あたり（1/3 に近い）");
}

}  // namespace sbt_demo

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
    sbt_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    sbt_test::benchmark();    // 速度計測
    sbt_demo::demo();         // 使い方デモ
    return 0;
}
