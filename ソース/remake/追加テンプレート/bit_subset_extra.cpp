// =============================================================================
//  ビット追加（部分集合を大きい順・小さい順に列挙、上位集合、popcount = k の数、xor の区間分解、3^n 列挙）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  集合 {0, …, n−1} を n ビットの数（i ビット目が 1 ⇔ i を含む）で表す。mask は 0 以上の long long
//    例: bit DP で「mask の部分集合 s を全部試す」（全 mask で合計 3^n）、popcount がちょうど k の状態だけ回す（Gosper の方法）、
//        「x xor a が [L, R) に入る x」を区間の和集合として数える・列挙する
//
//  機能一覧（mask・x は long long。f は f(long long) の形で呼ばれる）                           計算量
//   部分集合 s ⊆ mask の列挙（include_zero = 空集合を含むか、include_self = mask 自身を含むか。どちらも既定は含む）
//    for_each_submask_desc(mask, f, include_zero, include_self)   大きい順に f(s)               O(2^|mask|)
//    for_each_submask_asc (mask, f, include_zero, include_self)   小さい順に f(s)
//    list_submasks_desc(mask, include_zero, include_self)         同じものを vector<long long> で返す
//    list_submasks_asc (mask, include_zero, include_self)
//      （mask = 0 のときの唯一の s = 0 は「空集合」かつ「mask 自身」なので、どちらかを false にすると空になる）
//   上位集合（mask ⊆ s ⊆ {0, …, n−1}。0 ≤ mask < 2^n、n ≤ 62。小さい順）
//    for_each_superset_mask(mask, n, f) / list_supersets(mask, n)                                   O(2^(n − |mask|))
//   popcount がちょうど k の n ビットの数（0 ≤ n ≤ 63、小さい順。k < 0 や k > n なら何もない。k = 0 は {0}）
//    for_each_popcount_k(n, k, f) / list_popcount_k(n, k)                                           O(C(n, k))
//    next_same_popcount(x)              x より大きい最小の「popcount が x と同じ数」。無ければ −1（x ≤ 0 や long long に収まらないとき）  O(1)
//    prev_same_popcount(x)              x より小さい最大の「popcount が x と同じ数」。無ければ −1                                       O(1)
//   xor と区間（0 ≤ a < 2^62、0 ≤ L ≤ R ≤ 2^62）
//    xor_range_to_intervals(a, L, R)    L ≤ (x xor a) < R となる x の集合を、半開区間 [l, r) の vector<pair> で返す
//                                       （l の小さい順・重ならない・隣り合うものは 1 つにまとめる。L = R なら空）  O(log R)
//    xor_range_interval_count(a, L, R)  上の区間の個数（x の個数は R − L に等しい）                                  O(log R)
//   3^n 列挙
//    for_each_mask_and_submask(n, f)    すべての mask（小さい順）とその部分集合 s（大きい順）の組に f(mask, s)    O(3^n)
//
//  注意: popcount = k の列挙で n = 63 まで、next/prev は 2^63 − 1 以下の範囲で考える。f の中で列挙中の mask を変えない
//  速さの目安: Release（-O2）で、popcount = 13 の 26 ビット（約 1040 万個）の列挙 約 0.07 秒、
//              24 ビットの mask の部分集合（約 1680 万個）の列挙 約 0.04 秒、3^15（約 1430 万組）約 0.02 秒、
//              xor_range_to_intervals を 20 万回 約 1.0 秒（L, R が 62 ビットのランダムで 1 回に約 100 区間できる重い場合。区間が少なければもっと速い）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    bitsub_test::random_test()  … 全部の数を調べる愚直解との突き合わせ
//    bitsub_test::benchmark()    … 速度計測
//    bitsub_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace bitsub_internal {
// x（0 < x < 2^63）と同じ popcount の次に大きい数（Gosper の方法）
inline unsigned long long gosper_next(unsigned long long x) {
    const unsigned long long c = x & (~x + 1);  // 最下位の 1
    const unsigned long long r = x + c;
    return (((r ^ x) >> 2) >> __builtin_ctzll(x)) | r;
}
}  // namespace bitsub_internal

// ---- 部分集合 s ⊆ mask の列挙 ----
template <class F>
void for_each_submask_desc(long long mask, F&& f, bool include_zero = true, bool include_self = true) {
    const unsigned long long m = (unsigned long long)mask;
    unsigned long long s = m;
    while (true) {
        if ((include_zero || s != 0) && (include_self || s != m)) f((long long)s);
        if (s == 0) break;
        s = (s - 1) & m;
    }
}
template <class F>
void for_each_submask_asc(long long mask, F&& f, bool include_zero = true, bool include_self = true) {
    const unsigned long long m = (unsigned long long)mask;
    unsigned long long s = 0;
    while (true) {
        if ((include_zero || s != 0) && (include_self || s != m)) f((long long)s);
        if (s == m) break;
        s = (s - m) & m;
    }
}
inline std::vector<long long> list_submasks_desc(long long mask, bool include_zero = true, bool include_self = true) {
    std::vector<long long> v;
    const int pc = __builtin_popcountll((unsigned long long)mask);
    if (pc <= 26) v.reserve(1ULL << pc);
    for_each_submask_desc(mask, [&](long long s) { v.push_back(s); }, include_zero, include_self);
    return v;
}
inline std::vector<long long> list_submasks_asc(long long mask, bool include_zero = true, bool include_self = true) {
    std::vector<long long> v;
    const int pc = __builtin_popcountll((unsigned long long)mask);
    if (pc <= 26) v.reserve(1ULL << pc);
    for_each_submask_asc(mask, [&](long long s) { v.push_back(s); }, include_zero, include_self);
    return v;
}

// ---- 上位集合 mask ⊆ s ⊆ {0, …, n−1}（小さい順）----
template <class F>
void for_each_superset_mask(long long mask, int n, F&& f) {
    if (n < 0 || n > 62 || mask < 0) return;
    const unsigned long long full = 1ULL << n, m = (unsigned long long)mask;
    for (unsigned long long s = m; s < full; s = (s + 1) | m) f((long long)s);
}
inline std::vector<long long> list_supersets(long long mask, int n) {
    std::vector<long long> v;
    for_each_superset_mask(mask, n, [&](long long s) { v.push_back(s); });
    return v;
}

// ---- popcount がちょうど k の n ビットの数（小さい順）----
template <class F>
void for_each_popcount_k(int n, int k, F&& f) {
    if (n < 0 || n > 63 || k < 0 || k > n) return;
    if (k == 0) {
        f(0LL);
        return;
    }
    const unsigned long long limit = 1ULL << n;
    for (unsigned long long x = (1ULL << k) - 1; x < limit; x = bitsub_internal::gosper_next(x)) f((long long)x);
}
inline std::vector<long long> list_popcount_k(int n, int k) {
    std::vector<long long> v;
    for_each_popcount_k(n, k, [&](long long x) { v.push_back(x); });
    return v;
}
// x より大きい最小の「同じ popcount の数」。無ければ −1
inline long long next_same_popcount(long long x) {
    if (x <= 0) return -1;
    const unsigned long long r = bitsub_internal::gosper_next((unsigned long long)x);
    return r > (unsigned long long)LLONG_MAX ? -1 : (long long)r;
}
// x より小さい最大の「同じ popcount の数」。無ければ −1（63 ビットでの補数を取って next を使う）
inline long long prev_same_popcount(long long x) {
    if (x <= 0) return -1;
    const unsigned long long M = (1ULL << 63) - 1, y = M ^ (unsigned long long)x;
    if (y == 0) return -1;
    const unsigned long long ny = bitsub_internal::gosper_next(y);
    return ny > M ? -1 : (long long)(M ^ ny);
}

// ---- L ≤ (x xor a) < R となる x の集合を区間にして返す ----
inline std::vector<std::pair<long long, long long>> xor_range_to_intervals(long long a, long long L, long long R) {
    std::vector<std::pair<long long, long long>> res;
    if (L >= R) return res;
    res.reserve(128);
    typedef unsigned long long ull;
    const ull A = (ull)a;
    ull l = (ull)L;
    const ull r = (ull)R;
    while (l < r) {  // [l, r) を 2 べきに揃ったブロックに分ける。ブロックの xor a は同じ大きさの揃ったブロック
        int k = l ? __builtin_ctzll(l) : 62;
        while (l + (1ULL << k) > r) --k;
        const ull st = (l ^ A) & ~((1ULL << k) - 1);
        res.push_back({(long long)st, (long long)(st + (1ULL << k))});
        l += 1ULL << k;
    }
    std::sort(res.begin(), res.end());
    size_t m = 0;
    for (size_t i = 0; i < res.size(); ++i) {  // 隣り合う区間を 1 つにまとめる
        if (m > 0 && res[m - 1].second == res[i].first) res[m - 1].second = res[i].second;
        else res[m++] = res[i];
    }
    res.resize(m);
    return res;
}
inline int xor_range_interval_count(long long a, long long L, long long R) { return (int)xor_range_to_intervals(a, L, R).size(); }

// ---- 3^n 列挙 ----
template <class F>
void for_each_mask_and_submask(int n, F&& f) {
    if (n < 0 || n > 62) return;
    const unsigned long long full = 1ULL << n;
    for (unsigned long long mask = 0; mask < full; ++mask) {
        unsigned long long s = mask;
        while (true) {
            f((long long)mask, (long long)s);
            if (s == 0) break;
            s = (s - 1) & mask;
        }
    }
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace bitsub_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define BSX_CHECK(...)                                                                                  \
    do {                                                                                                \
        if (!(__VA_ARGS__)) {                                                                           \
            std::cerr << "[bit_subset_extra] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                               \
        }                                                                                               \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
using ull = unsigned long long;

static int pc(ll x) { return __builtin_popcountll((ull)x); }

// 愚直な next / prev（ビットを 1 つずつ見る）
static ll naive_next(ll x) {
    if (x <= 0) return -1;
    int i = 0;
    while (i < 62 && !(((x >> i) & 1) && !((x >> (i + 1)) & 1))) ++i;  // 下から見て最初の「…01 の 1」(下の桁が 1 で上が 0)
    if (!(((x >> i) & 1) && !((x >> (i + 1)) & 1)) || i == 62) return -1;  // i = 62 なら答えは 2^63 以上
    ll low = x & ((1LL << i) - 1);
    ll high = x >> (i + 1);  // i + 1 ビット目以上
    const int c = pc(low);   // 下の 1 を最下位に詰め直す（x の i ビット目の 1 は 1 つ上へ移る）
    return ((high << (i + 1)) | (1LL << (i + 1))) | ((1LL << c) - 1);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // --- 部分集合（全 mask × 4 通りのフラグ）---
    for (int n = 0; n <= 9; ++n) {
        for (ll mask = 0; mask < (1LL << n); ++mask) {
            for (int fl = 0; fl < 4; ++fl) {
                const bool iz = fl & 1, is = fl & 2;
                std::vector<ll> exp;  // 小さい順
                for (ll s = 0; s < (1LL << n); ++s)
                    if ((s & mask) == s && (iz || s != 0) && (is || s != mask)) exp.push_back(s);
                std::vector<ll> got;
                for_each_submask_asc(mask, [&](ll s) { got.push_back(s); }, iz, is);
                BSX_CHECK(got == exp);
                BSX_CHECK(list_submasks_asc(mask, iz, is) == exp);
                std::reverse(exp.begin(), exp.end());
                got.clear();
                for_each_submask_desc(mask, [&](ll s) { got.push_back(s); }, iz, is);
                BSX_CHECK(got == exp);
                BSX_CHECK(list_submasks_desc(mask, iz, is) == exp);
                cases += 4;
            }
        }
    }
    // 上位ビットが立った疎な mask（ビットの位置を並べて 2^k 通りを作る）
    for (int it = 0; it < 200 * TEST_SCALE; ++it) {
        const int k = (int)rnd(rng, 0, 8);
        std::vector<int> pos;
        ll mask = 0;
        while ((int)pos.size() < k) {
            const int p = (int)rnd(rng, 0, 62);
            if (!((mask >> p) & 1)) mask |= 1LL << p, pos.push_back(p);
        }
        std::vector<ll> exp;
        for (int t = 0; t < (1 << k); ++t) {
            ll s = 0;
            for (int j = 0; j < k; ++j)
                if ((t >> j) & 1) s |= 1LL << pos[j];
            exp.push_back(s);
        }
        std::sort(exp.begin(), exp.end());
        BSX_CHECK(list_submasks_asc(mask) == exp);
        std::reverse(exp.begin(), exp.end());
        BSX_CHECK(list_submasks_desc(mask) == exp);
        cases += 2;
    }
    {   // mask = 0 の特別扱い
        BSX_CHECK(list_submasks_asc(0) == std::vector<ll>({0}));
        BSX_CHECK(list_submasks_desc(0, false, true).empty());
        BSX_CHECK(list_submasks_desc(0, true, false).empty());
        BSX_CHECK(list_submasks_asc(0, false, false).empty());
        cases += 4;
    }

    // --- 上位集合 ---
    for (int n = 0; n <= 10; ++n) {
        for (ll mask = 0; mask < (1LL << n); ++mask) {
            std::vector<ll> exp;
            for (ll s = 0; s < (1LL << n); ++s)
                if ((s & mask) == mask) exp.push_back(s);
            std::vector<ll> got;
            for_each_superset_mask(mask, n, [&](ll s) { got.push_back(s); });
            BSX_CHECK(got == exp);
            BSX_CHECK(list_supersets(mask, n) == exp);
            cases += 2;
        }
    }
    BSX_CHECK(list_supersets(8, 3).empty());  // mask が n ビットに収まらない
    ++cases;

    // --- popcount = k ---
    for (int n = 0; n <= 14; ++n) {
        for (int k = -1; k <= n + 1; ++k) {
            std::vector<ll> exp;
            for (ll s = 0; s < (1LL << n); ++s)
                if (pc(s) == k) exp.push_back(s);
            std::vector<ll> got;
            for_each_popcount_k(n, k, [&](ll s) { got.push_back(s); });
            BSX_CHECK(got == exp);
            BSX_CHECK(list_popcount_k(n, k) == exp);
            cases += 2;
        }
    }
    {   // 63 ビット
        auto v1 = list_popcount_k(63, 1);
        BSX_CHECK(v1.size() == 63 && v1.front() == 1 && v1.back() == (1LL << 62));
        auto v2 = list_popcount_k(63, 2);
        BSX_CHECK(v2.size() == 63 * 62 / 2);
        for (size_t i = 0; i < v2.size(); ++i) {
            BSX_CHECK(v2[i] > 0 && pc(v2[i]) == 2);
            if (i) BSX_CHECK(v2[i - 1] < v2[i]);
        }
        auto v3 = list_popcount_k(63, 62);
        BSX_CHECK(v3.size() == 63 && v3.back() == LLONG_MAX - 1 && v3.front() == (1LL << 62) - 1);
        auto v4 = list_popcount_k(63, 63);
        BSX_CHECK(v4.size() == 1 && v4[0] == LLONG_MAX);
        BSX_CHECK(list_popcount_k(0, 0) == std::vector<ll>({0}));
        BSX_CHECK(list_popcount_k(64, 1).empty());
        cases += 8;
    }

    // --- next / prev ---
    for (ll x = -3; x < 5000; ++x) {
        ll en = -1;
        if (x > 0)
            for (ll y = x + 1; y < (1LL << 14); ++y)
                if (pc(y) == pc(x)) {
                    en = y;
                    break;
                }
        ll ep = -1;
        if (x > 0)
            for (ll y = x - 1; y >= 0; --y)
                if (pc(y) == pc(x)) {
                    ep = y;
                    break;
                }
        BSX_CHECK(next_same_popcount(x) == en);
        BSX_CHECK(prev_same_popcount(x) == ep);
        BSX_CHECK(naive_next(x) == en);
        cases += 3;
    }
    for (int it = 0; it < 20000 * TEST_SCALE; ++it) {
        const int bits = (int)rnd(rng, 1, 63);
        ll x = rnd(rng, 1, bits == 63 ? LLONG_MAX : (1LL << bits) - 1);
        if (it % 5 == 0) x = LLONG_MAX - rnd(rng, 0, 40);
        const ll r = next_same_popcount(x), p = prev_same_popcount(x);
        BSX_CHECK(r == naive_next(x));
        if (r != -1) {
            BSX_CHECK(r > x && pc(r) == pc(x));
            BSX_CHECK(prev_same_popcount(r) == x);
        }
        if (p != -1) {
            BSX_CHECK(p < x && p > 0 && pc(p) == pc(x));
            BSX_CHECK(next_same_popcount(p) == x);
        }
        cases += 3;
    }
    BSX_CHECK(next_same_popcount(LLONG_MAX) == -1 && prev_same_popcount(LLONG_MAX) == -1);
    BSX_CHECK(next_same_popcount(1LL << 62) == -1 && prev_same_popcount(1LL << 62) == (1LL << 61));
    BSX_CHECK(prev_same_popcount(1) == -1 && next_same_popcount(0) == -1 && prev_same_popcount(0) == -1);
    cases += 5;

    // --- xor と区間 ---
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {  // 小さい範囲 [0, 256) は全部調べる
        const ll a = rnd(rng, 0, 255);
        ll L = rnd(rng, 0, 256), R = rnd(rng, 0, 256);
        if (it % 7 == 0) R = L;
        if (L > R) std::swap(L, R);
        std::vector<char> exp(256, 0);
        for (ll x = 0; x < 256; ++x) exp[x] = (L <= (x ^ a) && (x ^ a) < R);
        const auto iv = xor_range_to_intervals(a, L, R);
        std::vector<char> got(256, 0);
        for (size_t i = 0; i < iv.size(); ++i) {
            BSX_CHECK(0 <= iv[i].first && iv[i].first < iv[i].second && iv[i].second <= 256);
            if (i) BSX_CHECK(iv[i - 1].second < iv[i].first);  // 重ならず、隣り合ってもいない
            for (ll x = iv[i].first; x < iv[i].second; ++x) got[x] = 1;
        }
        BSX_CHECK(got == exp);
        BSX_CHECK(xor_range_interval_count(a, L, R) == (int)iv.size());
        cases += 3;
    }
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {  // 大きい値（確率的に調べる）
        const ll LIM = 1LL << 62;
        ll a = rnd(rng, 0, LIM - 1), L = rnd(rng, 0, LIM), R = rnd(rng, 0, LIM);
        if (it % 11 == 0) L = 0;
        if (it % 13 == 0) R = LIM;
        if (it % 17 == 0) a = 0;
        if (L > R) std::swap(L, R);
        const auto iv = xor_range_to_intervals(a, L, R);
        BSX_CHECK(iv.size() <= 2 * 62);
        ll total = 0;
        for (size_t i = 0; i < iv.size(); ++i) {
            BSX_CHECK(0 <= iv[i].first && iv[i].first < iv[i].second && iv[i].second <= LIM);
            if (i) BSX_CHECK(iv[i - 1].second < iv[i].first);
            total += iv[i].second - iv[i].first;
        }
        BSX_CHECK(total == R - L);
        for (int q = 0; q < 6; ++q) {
            ll x;
            if (q < 3 && L < R) x = rnd(rng, L, R - 1) ^ a;  // 入るはずのもの
            else x = rnd(rng, 0, LIM - 1);
            const bool in_set = (L <= (x ^ a) && (x ^ a) < R);
            auto itv = std::upper_bound(iv.begin(), iv.end(), std::make_pair(x, LLONG_MAX));
            bool in_iv = false;
            if (itv != iv.begin()) {
                --itv;
                in_iv = (itv->first <= x && x < itv->second);
            }
            BSX_CHECK(in_set == in_iv);
        }
        cases += 4;
    }
    BSX_CHECK(xor_range_to_intervals(5, 3, 3).empty());
    BSX_CHECK(xor_range_to_intervals(0, 0, 1LL << 62) == (std::vector<std::pair<ll, ll>>{{0, 1LL << 62}}));
    cases += 2;

    // --- 3^n ---
    for (int n = 0; n <= 9; ++n) {
        std::vector<std::pair<ll, ll>> exp, got;
        for (ll mask = 0; mask < (1LL << n); ++mask)
            for (ll s = (1LL << n) - 1; s >= 0; --s)
                if ((s & mask) == s) exp.push_back({mask, s});
        for_each_mask_and_submask(n, [&](ll mask, ll s) { got.push_back({mask, s}); });
        BSX_CHECK(got == exp);
        ll p3 = 1;
        for (int i = 0; i < n; ++i) p3 *= 3;
        BSX_CHECK((ll)got.size() == p3);
        cases += 2;
    }
    std::cout << "[bit_subset_extra] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[bit_subset_extra] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const bool big = TEST_SCALE != 1;
    unsigned long long sink = 0;
    {
        const int n = big ? 26 : 16, k = n / 2;
        const auto t0 = std::chrono::steady_clock::now();
        long long cnt = 0;
        for_each_popcount_k(n, k, [&](ll x) { sink += (ull)x, ++cnt; });
        std::cout << "[bit_subset_extra] benchmark: popcount = " << k << " の " << n << " ビット (" << cnt << " 個) " << elapsed_ms(t0) << " ms\n";
    }
    {
        const int n = big ? 24 : 14;
        const ll mask = (1LL << n) - 1;
        auto t0 = std::chrono::steady_clock::now();
        long long cnt = 0;
        for_each_submask_desc(mask, [&](ll s) { sink = sink * 31 + (ull)s, ++cnt; });
        std::cout << "[bit_subset_extra] benchmark: " << n << " ビットの部分集合 大きい順 (" << cnt << " 個) " << elapsed_ms(t0) << " ms\n";
        t0 = std::chrono::steady_clock::now();
        for_each_submask_asc(mask, [&](ll s) { sink = sink * 31 + (ull)s, ++cnt; });
        std::cout << "[bit_subset_extra] benchmark: 同 小さい順 " << elapsed_ms(t0) << " ms\n";
    }
    {
        const int n = big ? 15 : 9;
        const auto t0 = std::chrono::steady_clock::now();
        long long cnt = 0;
        for_each_mask_and_submask(n, [&](ll m, ll s) { sink += (ull)(m ^ s), ++cnt; });
        std::cout << "[bit_subset_extra] benchmark: 3^" << n << " 列挙 (" << cnt << " 組) " << elapsed_ms(t0) << " ms\n";
    }
    {
        const int Q = big ? 200000 : 20000;
        const ll LIM = 1LL << 62;
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < Q; ++i) {
            ll L = rnd(rng, 0, LIM), R = rnd(rng, 0, LIM);
            if (L > R) std::swap(L, R);
            sink += xor_range_interval_count(rnd(rng, 0, LIM - 1), L, R);
        }
        std::cout << "[bit_subset_extra] benchmark: xor_range_to_intervals を " << Q << " 回 " << elapsed_ms(t0) << " ms  (check " << sink % 1000 << ")\n";
    }
}

}  // namespace bitsub_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace bitsub_demo {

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
#define SHOW(expr, comment) bitsub_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    bitsub_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("ビット追加（bit_subset_extra） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  for_each_submask_desc / for_each_submask_asc / list_submasks_desc / list_submasks_asc\n"
              << "  for_each_superset_mask / list_supersets\n"
              << "  for_each_popcount_k / list_popcount_k / next_same_popcount / prev_same_popcount\n"
              << "  xor_range_to_intervals / xor_range_interval_count / for_each_mask_and_submask\n";

    api("list_submasks_desc(mask, include_zero, include_self) / list_submasks_asc(...)", "vector<long long>",
        "mask の部分集合を大きい順（小さい順）に返す。空集合・mask 自身を含めるかを指定できる", "O(2^|mask|)");
    SHOW(list_submasks_desc(0b1011), "大きい順。0 も 1011 自身も含む");
    SHOW(list_submasks_asc(0b1011), "小さい順");
    SHOW(list_submasks_desc(0b1011, false, false), "空集合と自身を除く（真部分集合）");
    SHOW(list_submasks_asc(0b1011, false, true), "空集合だけ除く");
    note("n 個の要素の bit DP で「mask の空でない真部分集合 s を全部試す」は 3^n。for_each の形なら vector を作らない:");
    RUN(long long total = 0);
    RUN(for_each_submask_desc(0b1011, [&](long long s) { total += s; }, false, true));
    SHOW(total, "11 + 10 + 9 + 8 + 3 + 2 + 1");

    api("for_each_superset_mask(mask, n, f) / list_supersets(mask, n)", "void / vector<long long>", "mask を含み n ビットに収まる数を小さい順に", "O(2^(n − |mask|))");
    SHOW(list_supersets(0b0101, 4), "{0,1,2,3} のうち 0 と 2 を含む集合");

    api("for_each_popcount_k(n, k, f) / list_popcount_k(n, k)", "void / vector<long long>", "n ビットで 1 がちょうど k 個の数を小さい順に（Gosper の方法）", "O(C(n, k))");
    SHOW(list_popcount_k(4, 2), "6 個");
    SHOW(list_popcount_k(3, 0), "k = 0 は {0}");
    SHOW(list_popcount_k(3, 4), "k > n は空");

    api("next_same_popcount(x) / prev_same_popcount(x)", "long long", "x と 1 の数が同じで、x より大きい最小の数 / 小さい最大の数。無ければ −1", "O(1)");
    SHOW(next_same_popcount(0b0110), "0b1001");
    SHOW(prev_same_popcount(0b0110), "0b0101");
    SHOW(prev_same_popcount(0b0111), "1 が 3 個で 7 より小さい数は無い");
    SHOW(next_same_popcount(LLONG_MAX), "long long に収まらない");

    api("xor_range_to_intervals(a, L, R) / xor_range_interval_count(a, L, R)", "vector<pair<long long,long long>> / int",
        "L ≤ (x xor a) < R を満たす x の集合を、半開区間 [l, r) の和で返す（個数 O(log R)）", "O(log R)");
    SHOW(xor_range_to_intervals(5, 2, 7), "x xor 5 ∈ {2,…,6} ⇔ x ∈ {7,4,3,2,1}");
    SHOW(xor_range_to_intervals(0, 3, 3), "L = R は空");
    SHOW(xor_range_interval_count(0b101010, 1, 100), "区間の個数");
    note("使い方: x の上限 X まで数えるなら、各区間を [0, X) で切って長さを足す（a_i xor x が範囲に入る x を数える問題など）");

    api("for_each_mask_and_submask(n, f)", "void", "全部の mask（小さい順）と、その部分集合 s（大きい順）の組に f(mask, s)", "O(3^n)");
    RUN(long long pairs = 0);
    RUN(for_each_mask_and_submask(4, [&](long long, long long) { ++pairs; }));
    SHOW(pairs, "3^4");
}

}  // namespace bitsub_demo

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
    bitsub_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    bitsub_test::benchmark();    // 速度計測
    bitsub_demo::demo();         // 使い方デモ
    return 0;
}
