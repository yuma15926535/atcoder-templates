// =============================================================================
//  矩形加算・矩形和（2 次元 BIT 4 本の密な版と、座標が大きいときのオフライン版）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  H×W の格子に「長方形に値 v を足す」「長方形の和を聞く」を行う。矩形はすべて半開区間 [r1, r2) × [c1, c2)
//    例: 区間加算・区間和の 2 次元版、「長方形を何枚も塗って、ある範囲に塗られたマスの数・合計を聞く」
//        （座標が大きいなら offline 版。塗る長方形 N 枚と、聞く長方形 Q 個を先にぜんぶ与える形）
//
//  機能一覧（値・和は long long）                                                           計算量
//   RectAddRectSum bit(H, W)             H×W の格子（全部 0）。メモリは 32 バイト × (H+1)(W+1)
//    bit.add(r1, c1, r2, c2, v)          [r1, r2) × [c1, c2) の全マスに v を足す（空の矩形なら何もしない）   O(log H log W)
//    bit.add_point(r, c, v)              1 マスに v を足す                                              O(log H log W)
//    bit.sum(r1, c1, r2, c2)             [r1, r2) × [c1, c2) の和（空なら 0）                            O(log H log W)
//    bit.get(r, c)                       1 マスの値                                                     O(log H log W)
//    bit.height() / bit.width()          H / W
//   RectAddRectSumOffline off            座標が大きいとき用。矩形加算を全部与えてから、矩形和を聞く（途中で交互にはできない）
//    off.add_rect(x1, y1, x2, y2, v)     [x1, x2) × [y1, y2) に v を足す（座標は long long・負も可。空なら無視）
//    off.add_query(x1, y1, x2, y2)       矩形和の問い合わせを 1 つ登録して番号（0 から）を返す（空なら答えは 0）
//    off.solve()                         全問い合わせの答え（vector<long long>）                          O((N + Q) log (N + Q))
//    off.solve_int128()                  同じ答えを 128 ビット整数で（vector<__int128>）。和が long long に収まらないとき
//    off.add_count() / off.query_count() 登録済みの個数
//
//  注意: 範囲は 0 ≤ r1 ≤ r2 ≤ H、0 ≤ c1 ≤ c2 ≤ W（違反は未定義）。内部は mod 2^64（offline の solve_int128 は mod 2^128）で
//  計算するので、答えの真の値が long long（int128）に収まるならあふれの途中経過があっても正しい。答え自身があふれるなら不正
//  速さの目安: Release（-O2）で、1000×1000 の格子に add と sum を 20 万回ずつ（矩形はランダム）約 1.3 秒、
//              offline で矩形加算 20 万枚・問い合わせ 20 万個（座標は ±10^9）約 1.9 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    rectsum_test::random_test()  … 2 次元配列の愚直解との突き合わせ
//    rectsum_test::benchmark()    … 速度計測
//    rectsum_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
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
namespace rectsum_internal {
__extension__ typedef unsigned __int128 U128;
__extension__ typedef __int128 I128;
}  // namespace rectsum_internal

// ---- 密な版：D = 2 次元の差分配列とし、D, D·x, D·y, D·x·y の 4 本の BIT で [0, i) × [0, j) の和を出す ----
struct RectAddRectSum {
    RectAddRectSum() = default;
    RectAddRectSum(int h, int w) : h_(h), w_(w), d_((size_t)(h + 1) * (size_t)(w + 1)) {}
    int height() const { return h_; }
    int width() const { return w_; }
    void add(int r1, int c1, int r2, int c2, long long v) {  // [r1, r2) × [c1, c2) に v
        if (r1 >= r2 || c1 >= c2) return;
        upd(r1, c1, v), upd(r1, c2, -v), upd(r2, c1, -v), upd(r2, c2, v);
    }
    void add_point(int r, int c, long long v) { add(r, c, r + 1, c + 1, v); }
    long long sum(int r1, int c1, int r2, int c2) const {
        if (r1 >= r2 || c1 >= c2) return 0;
        return (long long)(pre(r2, c2) - pre(r1, c2) - pre(r2, c1) + pre(r1, c1));
    }
    long long get(int r, int c) const {  // 差分の和 Σ_{x ≤ r, y ≤ c} D
        unsigned long long s = 0;
        for (int a = r + 1; a > 0; a -= a & -a)
            for (int b = c + 1; b > 0; b -= b & -b) s += d_[(size_t)a * (w_ + 1) + b][0];
        return (long long)s;
    }

   private:
    typedef unsigned long long ull;
    int h_ = 0, w_ = 0;
    std::vector<std::array<ull, 4>> d_;  // 1 始まりの BIT。4 本を 1 つにまとめて持つ
    void upd(int x, int y, long long v) {
        if (x >= h_ || y >= w_) return;  // 端の外は後の問い合わせに影響しない
        const ull a0 = (ull)v, a1 = a0 * (ull)x, a2 = a0 * (ull)y, a3 = a1 * (ull)y;
        for (int a = x + 1; a <= h_; a += a & -a)
            for (int b = y + 1; b <= w_; b += b & -b) {
                auto& e = d_[(size_t)a * (w_ + 1) + b];
                e[0] += a0, e[1] += a1, e[2] += a2, e[3] += a3;
            }
    }
    ull pre(int i, int j) const {  // [0, i) × [0, j) の和 = ij ΣD − j ΣDx − i ΣDy + ΣDxy （x < i, y < j）
        ull s0 = 0, s1 = 0, s2 = 0, s3 = 0;
        for (int a = i; a > 0; a -= a & -a)
            for (int b = j; b > 0; b -= b & -b) {
                const auto& e = d_[(size_t)a * (w_ + 1) + b];
                s0 += e[0], s1 += e[1], s2 += e[2], s3 += e[3];
            }
        return (ull)i * (ull)j * s0 - (ull)j * s1 - (ull)i * s2 + s3;
    }
};

// ---- 座標が大きい版（オフライン）：F(X, Y) = 4 隅の（符号付き）重み w による Σ w · (X − xc)(Y − yc)（xc < X, yc < Y）----
struct RectAddRectSumOffline {
    void add_rect(long long x1, long long y1, long long x2, long long y2, long long v) {
        if (x1 >= x2 || y1 >= y2) return;
        adds_.push_back({x1, y1, x2, y2, v});
    }
    int add_query(long long x1, long long y1, long long x2, long long y2) {
        qs_.push_back({x1, y1, x2, y2, 0});
        return (int)qs_.size() - 1;
    }
    int add_count() const { return (int)adds_.size(); }
    int query_count() const { return (int)qs_.size(); }
    std::vector<long long> solve() const {
        const auto r = run<unsigned long long>();
        std::vector<long long> res(r.size());
        for (size_t i = 0; i < r.size(); ++i) res[i] = (long long)r[i];
        return res;
    }
    std::vector<rectsum_internal::I128> solve_int128() const {
        const auto r = run<rectsum_internal::U128>();
        std::vector<rectsum_internal::I128> res(r.size());
        for (size_t i = 0; i < r.size(); ++i) res[i] = (rectsum_internal::I128)r[i];
        return res;
    }

   private:
    struct Rect {
        long long x1, y1, x2, y2, v;
    };
    std::vector<Rect> adds_, qs_;
    template <class Acc>
    std::vector<Acc> run() const {
        struct Corner {
            long long x, y;
            int yi;
            long long w;
        };
        struct Pre {
            long long X, Y;
            int id, sign;
        };
        std::vector<Acc> res(qs_.size(), Acc(0));
        std::vector<long long> ys;
        ys.reserve(adds_.size() * 2);
        for (const auto& a : adds_) ys.push_back(a.y1), ys.push_back(a.y2);
        std::sort(ys.begin(), ys.end());
        ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        auto yidx = [&](long long y) { return (int)(std::lower_bound(ys.begin(), ys.end(), y) - ys.begin()); };
        std::vector<Corner> cs;
        cs.reserve(adds_.size() * 4);
        for (const auto& a : adds_) {
            const int i1 = yidx(a.y1), i2 = yidx(a.y2);
            cs.push_back({a.x1, a.y1, i1, a.v}), cs.push_back({a.x1, a.y2, i2, -a.v});
            cs.push_back({a.x2, a.y1, i1, -a.v}), cs.push_back({a.x2, a.y2, i2, a.v});
        }
        std::sort(cs.begin(), cs.end(), [](const Corner& p, const Corner& q) { return p.x < q.x; });
        std::vector<Pre> ps;
        ps.reserve(qs_.size() * 4);
        for (size_t i = 0; i < qs_.size(); ++i) {
            const auto& q = qs_[i];
            if (q.x1 >= q.x2 || q.y1 >= q.y2) continue;
            const int id = (int)i;
            ps.push_back({q.x2, q.y2, id, 1}), ps.push_back({q.x1, q.y2, id, -1});
            ps.push_back({q.x2, q.y1, id, -1}), ps.push_back({q.x1, q.y1, id, 1});
        }
        std::sort(ps.begin(), ps.end(), [](const Pre& p, const Pre& q) { return p.X < q.X; });
        const int m = (int)ys.size();
        std::vector<std::array<Acc, 4>> bit(m + 1);
        size_t ptr = 0;
        for (const auto& p : ps) {
            while (ptr < cs.size() && cs[ptr].x < p.X) {  // x が X より小さい隅だけを入れる
                const auto& c = cs[ptr++];
                const Acc w = (Acc)c.w, wx = w * (Acc)c.x, wy = w * (Acc)c.y, wxy = wx * (Acc)c.y;
                for (int a = c.yi + 1; a <= m; a += a & -a) bit[a][0] += w, bit[a][1] += wx, bit[a][2] += wy, bit[a][3] += wxy;
            }
            Acc s0 = 0, s1 = 0, s2 = 0, s3 = 0;
            for (int a = yidx(p.Y); a > 0; a -= a & -a) s0 += bit[a][0], s1 += bit[a][1], s2 += bit[a][2], s3 += bit[a][3];
            const Acc X = (Acc)p.X, Y = (Acc)p.Y;
            const Acc F = X * Y * s0 - X * s2 - Y * s1 + s3;
            if (p.sign > 0) res[p.id] += F;
            else res[p.id] -= F;
        }
        return res;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace rectsum_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define RAR_CHECK(...)                                                                                    \
    do {                                                                                                  \
        if (!(__VA_ARGS__)) {                                                                             \
            std::cerr << "[ds_rect_add_rect_sum] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                 \
        }                                                                                                 \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
typedef rectsum_internal::I128 I128;

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // --- 密な版 ---
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int H = (int)rnd(rng, it % 40 == 0 ? 0 : 1, it % 5 == 0 ? 30 : 7);
        const int W = (int)rnd(rng, it % 41 == 0 ? 0 : 1, it % 5 == 0 ? 30 : 7);
        RectAddRectSum bit(H, W);
        RAR_CHECK(bit.height() == H && bit.width() == W);
        std::vector<std::vector<ll>> g(H, std::vector<ll>(W, 0));
        const int ops = (int)rnd(rng, 1, 30);
        for (int t = 0; t < ops; ++t) {
            int r1 = (int)rnd(rng, 0, H), r2 = (int)rnd(rng, 0, H), c1 = (int)rnd(rng, 0, W), c2 = (int)rnd(rng, 0, W);
            if (r1 > r2 && t % 3) std::swap(r1, r2);  // たまに空（r1 > r2）のまま
            if (c1 > c2 && t % 3) std::swap(c1, c2);
            const ll v = (t % 9 == 0) ? rnd(rng, -1000000000, 1000000000) : rnd(rng, -5, 5);
            const int k = (int)rnd(rng, 0, 4);
            if (k <= 1) {
                bit.add(r1, c1, r2, c2, v);
                for (int i = r1; i < r2; ++i)
                    for (int j = c1; j < c2; ++j) g[i][j] += v;
            } else if (k == 2 && H > 0 && W > 0) {
                const int r = (int)rnd(rng, 0, H - 1), c = (int)rnd(rng, 0, W - 1);
                bit.add_point(r, c, v);
                g[r][c] += v;
            } else if (k == 3) {
                ll e = 0;
                for (int i = r1; i < r2; ++i)
                    for (int j = c1; j < c2; ++j) e += g[i][j];
                RAR_CHECK(bit.sum(r1, c1, r2, c2) == e);
                ++cases;
            } else if (H > 0 && W > 0) {
                const int r = (int)rnd(rng, 0, H - 1), c = (int)rnd(rng, 0, W - 1);
                RAR_CHECK(bit.get(r, c) == g[r][c]);
                ++cases;
            }
        }
        // 最後に全部のマスと、ランダムな矩形を調べる
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j) {
                RAR_CHECK(bit.get(i, j) == g[i][j]);
                ++cases;
            }
        for (int q = 0; q < 10; ++q) {
            const int r1 = (int)rnd(rng, 0, H), r2 = (int)rnd(rng, r1, H), c1 = (int)rnd(rng, 0, W), c2 = (int)rnd(rng, c1, W);
            ll e = 0;
            for (int i = r1; i < r2; ++i)
                for (int j = c1; j < c2; ++j) e += g[i][j];
            RAR_CHECK(bit.sum(r1, c1, r2, c2) == e);
            ++cases;
        }
    }
    {   // 途中の値があふれても、答えが long long に収まれば正しい（mod 2^64）
        const int N = 1000;
        RectAddRectSum bit(N, N);
        bit.add(0, 0, N, N, 3000000000000LL);
        RAR_CHECK(bit.sum(0, 0, N, N) == 3000000000000LL * N * N);
        RAR_CHECK(bit.sum(1, 1, N - 1, N - 1) == 3000000000000LL * (N - 2) * (N - 2));
        bit.add(10, 20, 900, 800, -3000000000000LL);
        RAR_CHECK(bit.sum(0, 0, N, N) == 3000000000000LL * ((ll)N * N - 890LL * 780));
        RAR_CHECK(bit.get(500, 500) == 0 && bit.get(5, 5) == 3000000000000LL);
        cases += 4;
    }

    // --- オフライン版（小さい座標。全マスで愚直に）---
    for (int it = 0; it < 1500 * TEST_SCALE; ++it) {
        const int LO = -6, HI = 6;
        RectAddRectSumOffline off;
        const int N = (int)rnd(rng, 0, 8), Q = (int)rnd(rng, 0, 8);
        std::vector<std::vector<ll>> g(HI - LO + 2, std::vector<ll>(HI - LO + 2, 0));  // 添字は座標 − LO
        for (int i = 0; i < N; ++i) {
            ll x1 = rnd(rng, LO, HI), x2 = rnd(rng, LO, HI), y1 = rnd(rng, LO, HI), y2 = rnd(rng, LO, HI);
            if (x1 > x2 && i % 4) std::swap(x1, x2);
            if (y1 > y2 && i % 4) std::swap(y1, y2);
            const ll v = rnd(rng, -4, 4);
            off.add_rect(x1, y1, x2, y2, v);
            for (ll x = x1; x < x2; ++x)
                for (ll y = y1; y < y2; ++y) g[x - LO][y - LO] += v;
        }
        std::vector<ll> exp;
        for (int i = 0; i < Q; ++i) {
            ll x1 = rnd(rng, LO, HI), x2 = rnd(rng, LO, HI), y1 = rnd(rng, LO, HI), y2 = rnd(rng, LO, HI);
            if (x1 > x2 && i % 4) std::swap(x1, x2);
            if (y1 > y2 && i % 4) std::swap(y1, y2);
            RAR_CHECK(off.add_query(x1, y1, x2, y2) == i);
            ll e = 0;
            for (ll x = x1; x < x2; ++x)
                for (ll y = y1; y < y2; ++y) e += g[x - LO][y - LO];
            exp.push_back(e);
        }
        const auto got = off.solve();
        RAR_CHECK(got == exp);
        const auto got128 = off.solve_int128();
        RAR_CHECK(got128.size() == exp.size());
        for (size_t i = 0; i < exp.size(); ++i) RAR_CHECK(got128[i] == (I128)exp[i]);
        RAR_CHECK(off.query_count() == Q && off.add_count() <= N);
        cases += 3;
    }
    // --- オフライン版（大きい座標。矩形どうしの重なる面積で愚直に）---
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        RectAddRectSumOffline off;
        struct R {
            ll x1, y1, x2, y2, v;
        };
        std::vector<R> as, qs;
        const ll B = it % 3 == 0 ? 1000000000LL : 50;
        const int N = (int)rnd(rng, 0, 30), Q = (int)rnd(rng, 0, 30);
        for (int i = 0; i < N; ++i) {
            R r{rnd(rng, -B, B), rnd(rng, -B, B), rnd(rng, -B, B), rnd(rng, -B, B), rnd(rng, -1000000000, 1000000000)};
            if (i % 5) {
                if (r.x1 > r.x2) std::swap(r.x1, r.x2);
                if (r.y1 > r.y2) std::swap(r.y1, r.y2);
            }
            as.push_back(r);
            off.add_rect(r.x1, r.y1, r.x2, r.y2, r.v);
        }
        for (int i = 0; i < Q; ++i) {
            R r{rnd(rng, -B, B), rnd(rng, -B, B), rnd(rng, -B, B), rnd(rng, -B, B), 0};
            if (i % 5) {
                if (r.x1 > r.x2) std::swap(r.x1, r.x2);
                if (r.y1 > r.y2) std::swap(r.y1, r.y2);
            }
            qs.push_back(r);
            off.add_query(r.x1, r.y1, r.x2, r.y2);
        }
        const auto got = off.solve();
        const auto got128 = off.solve_int128();
        for (int i = 0; i < Q; ++i) {
            I128 e = 0;
            const R& q = qs[i];
            if (q.x1 < q.x2 && q.y1 < q.y2)
                for (const R& a : as) {
                    if (!(a.x1 < a.x2 && a.y1 < a.y2)) continue;
                    const ll lx = std::min(a.x2, q.x2) - std::max(a.x1, q.x1), ly = std::min(a.y2, q.y2) - std::max(a.y1, q.y1);
                    if (lx > 0 && ly > 0) e += (I128)a.v * lx * ly;
                }
            RAR_CHECK(got128[i] == e);
            RAR_CHECK(got[i] == (ll)e);  // mod 2^64 で一致（収まるなら普通に一致）
            cases += 2;
        }
    }
    {   // 空
        RectAddRectSumOffline off;
        RAR_CHECK(off.solve().empty());
        off.add_rect(0, 0, 5, 5, 3);
        RAR_CHECK(off.solve().empty());
        RectAddRectSumOffline o2;
        o2.add_query(0, 0, 5, 5);
        RAR_CHECK(o2.solve() == std::vector<ll>({0}));
        cases += 3;
    }
    std::cout << "[ds_rect_add_rect_sum] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_rect_add_rect_sum] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    unsigned long long sink = 0;
    {
        const int S = TEST_SCALE == 1 ? 200 : 1000;
        RectAddRectSum bit(S, S);
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; ++i) {
            int r1 = (int)rnd(rng, 0, S), r2 = (int)rnd(rng, 0, S), c1 = (int)rnd(rng, 0, S), c2 = (int)rnd(rng, 0, S);
            if (r1 > r2) std::swap(r1, r2);
            if (c1 > c2) std::swap(c1, c2);
            bit.add(r1, c1, r2, c2, rnd(rng, -1000, 1000));
            int q1 = (int)rnd(rng, 0, S), q2 = (int)rnd(rng, 0, S), d1 = (int)rnd(rng, 0, S), d2 = (int)rnd(rng, 0, S);
            if (q1 > q2) std::swap(q1, q2);
            if (d1 > d2) std::swap(d1, d2);
            sink += (unsigned long long)bit.sum(q1, d1, q2, d2);
        }
        std::cout << "[ds_rect_add_rect_sum] benchmark: " << S << "×" << S << " の格子で add と sum を " << N << " 回ずつ " << elapsed_ms(t0) << " ms\n";
    }
    {
        RectAddRectSumOffline off;
        const ll B = 1000000000;
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; ++i) {
            ll x1 = rnd(rng, -B, B), x2 = rnd(rng, -B, B), y1 = rnd(rng, -B, B), y2 = rnd(rng, -B, B);
            if (x1 > x2) std::swap(x1, x2);
            if (y1 > y2) std::swap(y1, y2);
            off.add_rect(x1, y1, x2, y2, rnd(rng, -1000, 1000));
            x1 = rnd(rng, -B, B), x2 = rnd(rng, -B, B), y1 = rnd(rng, -B, B), y2 = rnd(rng, -B, B);
            if (x1 > x2) std::swap(x1, x2);
            if (y1 > y2) std::swap(y1, y2);
            off.add_query(x1, y1, x2, y2);
        }
        const auto r = off.solve();
        for (ll v : r) sink += (unsigned long long)v;
        std::cout << "[ds_rect_add_rect_sum] benchmark: offline で矩形加算 " << N << " 枚・問い合わせ " << N << " 個 " << elapsed_ms(t0) << " ms  (check " << sink % 1000 << ")\n";
    }
}

}  // namespace rectsum_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace rectsum_demo {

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
#define SHOW(expr, comment) rectsum_demo::show(#expr, (expr), comment)
#define RUN(...)                      \
    rectsum_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("矩形加算・矩形和（ds_rect_add_rect_sum） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  RectAddRectSum bit(H, W): add / add_point / sum / get / height / width\n"
              << "  RectAddRectSumOffline off: add_rect / add_query / solve / solve_int128 / add_count / query_count\n";

    api("RectAddRectSum bit(H, W) / bit.add(r1, c1, r2, c2, v) / bit.sum(r1, c1, r2, c2)", "void / long long",
        "H×W の格子（全部 0）。[r1, r2) × [c1, c2) に v を足す / その範囲の和", "O(log H log W)");
    RUN(RectAddRectSum bit(4, 5));
    RUN(bit.add(0, 0, 3, 3, 2));
    RUN(bit.add(1, 1, 4, 5, 10));
    SHOW(bit.sum(0, 0, 4, 5), "2×9 + 10×12 = 138");
    SHOW(bit.sum(1, 1, 3, 3), "重なる 2×2 のマスは 12 ずつ → 48");
    SHOW(bit.sum(2, 2, 2, 5), "空の範囲は 0");

    api("bit.add_point(r, c, v) / bit.get(r, c) / bit.height() / bit.width()", "void / long long / int", "1 マスに足す / 1 マスの値 / 大きさ", "O(log H log W)");
    RUN(bit.add_point(0, 0, 100));
    SHOW(bit.get(0, 0), "2 + 100");
    SHOW(bit.get(3, 4), "10");
    SHOW(bit.height(), "");
    SHOW(bit.width(), "");

    api("RectAddRectSumOffline off / off.add_rect(x1, y1, x2, y2, v) / off.add_query(x1, y1, x2, y2)", "void / int",
        "座標が大きいときの版。矩形加算を全部登録してから、矩形和の問い合わせを登録する（問い合わせの番号を返す）", "O(1)");
    RUN(RectAddRectSumOffline off);
    RUN(off.add_rect(0, 0, 1000000000, 1000000000, 3));
    RUN(off.add_rect(-5, -5, 5, 5, 7));
    RUN(int q0 = off.add_query(-1000000000, -1000000000, 1000000000, 1000000000));
    RUN(int q1 = off.add_query(0, 0, 2, 3));
    SHOW(q0, "問い合わせの番号");
    SHOW(q1, "");

    api("off.solve() / off.solve_int128()", "vector<long long> / vector<__int128>", "登録した順の答え。和が long long に収まらないなら solve_int128 を使う", "O((N + Q) log (N + Q))");
    RUN(const auto ans = off.solve());
    SHOW(ans[0], "3 × 10^18 + 7 × 100（全体の 10^18 マスに 3、100 マスに 7）");
    SHOW(ans[1], "(3 + 7) × 6");
    SHOW((long long)off.solve_int128()[1], "128 ビット版も同じ答え");
    SHOW(off.add_count(), "登録した矩形加算の数");
    SHOW(off.query_count(), "登録した問い合わせの数");
}

}  // namespace rectsum_demo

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
    rectsum_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    rectsum_test::benchmark();    // 速度計測
    rectsum_demo::demo();         // 使い方デモ
    return 0;
}
