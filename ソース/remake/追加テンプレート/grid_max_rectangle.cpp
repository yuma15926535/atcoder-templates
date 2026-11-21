// =============================================================================
//  グリッドの最大長方形・最大正方形・長方形の個数（使えるマスだけからなる部分長方形）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  H×W のグリッドで、「使えるマス」だけからなる長方形・正方形を O(HW) で求める。各行で
//  「上へ何マス続けて使えるか」をヒストグラムの高さにして、スタックで最大長方形を求める（個数も同じ形で数える）
//    例: 「. だけからなる最大面積の長方形」「# を含まない最大の正方形」「全部が . の部分長方形は何個か」
//        （使えるマスは '.' や '0'、bool の true など。壁を置く・置かない系の問題の下請けにも使える）
//
//  機能一覧（行・列は 0 始まり、長方形は半開区間 [r1, r2) × [c1, c2)）                              計算量
//    GridRect  { area, r1, c1, r2, c2 }    長方形（area は面積。1 つも無ければ全部 0）
//    GridSquare{ side, r, c }              正方形 [r, r+side) × [c, c+side)（1 つも無ければ side = 0）
//    grid_max_rectangle(g, ok)             最大面積の長方形（GridRect）。g は vector<string>、使えるマスの文字は ok（既定 '.'）   O(HW)
//    grid_max_rectangle(g)                 g が vector<vector<bool / int / char ...>> のとき（0 以外が使えるマス）            O(HW)
//    grid_max_square(g, ok) / (g)          最大の正方形（GridSquare）                                                       O(HW)
//    grid_count_rectangles(g, ok) / (g)    使えるマスだけからなる長方形の個数（全部の部分長方形のうち。long long）              O(HW)
//    histogram_max_rectangle(h)            1 次元：ヒストグラム h（vector、高さ ≥ 0）の最大長方形（HistRect {area, l, r, height}。[l, r) の幅）   O(N)
//
//  注意: 最大のものが複数あるときはどれか 1 つ（どれになるかは決めない）。面積は long long（ヒストグラムの高さ × 幅が
//        9×10^18 を超える入力は不可）。個数は H²W² / 4 程度まで増えるので H×W が 10^9 を超えるとあふれる。
//        g の各行は同じ長さ。H = 0 や W = 0 のときは「無い」を返す。
//  速さの目安: 2000×2000 のグリッドで 最大長方形 約 0.12 秒・最大正方形 約 0.05 秒・個数 約 0.08 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    gridrect_test::random_test()   … 小さいグリッドの全探索との突き合わせ
//    gridrect_test::benchmark()     … 速度計測
//    gridrect_demo::demo()          … 全機能の使い方デモ（日本語の説明付き）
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
struct GridRect {
    long long area = 0;
    int r1 = 0, c1 = 0, r2 = 0, c2 = 0;  // [r1, r2) × [c1, c2)
};
struct GridSquare {
    int side = 0;
    int r = 0, c = 0;  // [r, r + side) × [c, c + side)
};
struct HistRect {
    long long area = 0;
    int l = 0, r = 0;  // [l, r)
    long long height = 0;
};

namespace grid_rect_internal {

// h[0..W) のヒストグラムの最大長方形で best を更新する（best.area より大きいときだけ）。h[W] = 0 の番兵が必要
template <class T>
inline void hist_scan(const T* h, int W, std::vector<int>& st, HistRect& best) {
    st.clear();
    for (int j = 0; j <= W; ++j) {
        while (!st.empty() && h[st.back()] >= h[j]) {
            const int t = st.back();
            st.pop_back();
            const int left = st.empty() ? 0 : st.back() + 1;
            const long long area = (long long)h[t] * (j - left);
            if (area > best.area) best.area = area, best.l = left, best.r = j, best.height = (long long)h[t];
        }
        st.push_back(j);
    }
}

// ok(i, j) が true のマスだけを使うグリッド H×W に対する本体
template <class F>
GridRect max_rect(int H, int W, F ok) {
    GridRect res;
    if (H <= 0 || W <= 0) return res;
    std::vector<int> h(W + 1, 0), st;
    st.reserve(W + 1);
    HistRect best;
    for (int i = 0; i < H; ++i) {
        for (int j = 0; j < W; ++j) h[j] = ok(i, j) ? h[j] + 1 : 0;
        const long long before = best.area;
        hist_scan(h.data(), W, st, best);
        if (best.area > before) res = GridRect{best.area, i + 1 - (int)best.height, best.l, i + 1, best.r};
    }
    return res;
}
template <class F>
GridSquare max_square(int H, int W, F ok) {
    GridSquare res;
    if (H <= 0 || W <= 0) return res;
    std::vector<int> dp(W + 1, 0);  // dp[j + 1] = (i, j) を右下とする正方形の最大の一辺。dp[0] = 0 は番兵
    for (int i = 0; i < H; ++i) {
        int diag = 0;  // 1 つ上の行の dp[j]（左上）
        for (int j = 0; j < W; ++j) {
            const int up = dp[j + 1];
            dp[j + 1] = ok(i, j) ? std::min(std::min(up, dp[j]), diag) + 1 : 0;
            diag = up;
            if (dp[j + 1] > res.side) res = GridSquare{dp[j + 1], i + 1 - dp[j + 1], j + 1 - dp[j + 1]};
        }
    }
    return res;
}
template <class F>
long long count_rect(int H, int W, F ok) {
    if (H <= 0 || W <= 0) return 0;
    std::vector<int> h(W, 0), st;
    std::vector<long long> f(W);  // f[j] = (i, j) を右下の角とする長方形の個数
    st.reserve(W);
    long long total = 0;
    for (int i = 0; i < H; ++i) {
        st.clear();
        for (int j = 0; j < W; ++j) {
            h[j] = ok(i, j) ? h[j] + 1 : 0;
            while (!st.empty() && h[st.back()] >= h[j]) st.pop_back();
            f[j] = (long long)h[j] * (j - (st.empty() ? -1 : st.back()));
            if (!st.empty()) f[j] += f[st.back()];
            total += f[j];
            st.push_back(j);
        }
    }
    return total;
}
inline int width_of(const std::vector<std::string>& g) { return g.empty() ? 0 : (int)g[0].size(); }
template <class T>
inline int width_of(const std::vector<std::vector<T>>& g) { return g.empty() ? 0 : (int)g[0].size(); }

}  // namespace grid_rect_internal

// ---- 文字のグリッド（使えるマスの文字が ok）----
inline GridRect grid_max_rectangle(const std::vector<std::string>& g, char ok = '.') {
    return grid_rect_internal::max_rect((int)g.size(), grid_rect_internal::width_of(g), [&](int i, int j) { return g[i][j] == ok; });
}
inline GridSquare grid_max_square(const std::vector<std::string>& g, char ok = '.') {
    return grid_rect_internal::max_square((int)g.size(), grid_rect_internal::width_of(g), [&](int i, int j) { return g[i][j] == ok; });
}
inline long long grid_count_rectangles(const std::vector<std::string>& g, char ok = '.') {
    return grid_rect_internal::count_rect((int)g.size(), grid_rect_internal::width_of(g), [&](int i, int j) { return g[i][j] == ok; });
}
// ---- bool / int などの 2 次元配列（0 以外が使えるマス）----
template <class T>
GridRect grid_max_rectangle(const std::vector<std::vector<T>>& g) {
    return grid_rect_internal::max_rect((int)g.size(), grid_rect_internal::width_of(g), [&](int i, int j) { return (bool)g[i][j]; });
}
template <class T>
GridSquare grid_max_square(const std::vector<std::vector<T>>& g) {
    return grid_rect_internal::max_square((int)g.size(), grid_rect_internal::width_of(g), [&](int i, int j) { return (bool)g[i][j]; });
}
template <class T>
long long grid_count_rectangles(const std::vector<std::vector<T>>& g) {
    return grid_rect_internal::count_rect((int)g.size(), grid_rect_internal::width_of(g), [&](int i, int j) { return (bool)g[i][j]; });
}
// ---- 1 次元：ヒストグラム h[0..N)（高さ ≥ 0）の最大長方形。無ければ area = 0 ----
template <class T>
HistRect histogram_max_rectangle(const std::vector<T>& h) {
    std::vector<T> a(h);
    a.push_back(T(0));
    std::vector<int> st;
    HistRect best;
    grid_rect_internal::hist_scan(a.data(), (int)h.size(), st, best);
    return best;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace gridrect_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define GR_CHECK(...)                                                                          \
    do {                                                                                       \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[grid_max_rectangle] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                      \
        }                                                                                      \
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
using Board = std::vector<std::vector<char>>;  // 1 が使えるマス

// 愚直解：長方形を全部列挙して、中が全部使えるか調べる（最大面積・最大の一辺・個数）
struct Brute {
    ll best_area = 0, count = 0;
    int best_side = 0;
};
static Brute brute(const Board& b, int H, int W) {
    Brute r;
    for (int r1 = 0; r1 < H; ++r1)
        for (int r2 = r1 + 1; r2 <= H; ++r2)
            for (int c1 = 0; c1 < W; ++c1)
                for (int c2 = c1 + 1; c2 <= W; ++c2) {
                    bool all = true;
                    for (int i = r1; i < r2 && all; ++i)
                        for (int j = c1; j < c2 && all; ++j) all = b[i][j] != 0;
                    if (!all) continue;
                    ++r.count;
                    r.best_area = std::max(r.best_area, (ll)(r2 - r1) * (c2 - c1));
                    if (r2 - r1 == c2 - c1) r.best_side = std::max(r.best_side, r2 - r1);
                }
    return r;
}
static bool all_ok(const Board& b, int r1, int c1, int r2, int c2) {
    for (int i = r1; i < r2; ++i)
        for (int j = c1; j < c2; ++j)
            if (!b[i][j]) return false;
    return true;
}
static void check_rect(const GridRect& g, const Board& b, int H, int W, ll expect_area) {
    GR_CHECK(g.area == expect_area);
    if (expect_area == 0) {
        GR_CHECK(g.r1 == 0 && g.c1 == 0 && g.r2 == 0 && g.c2 == 0);
        return;
    }
    GR_CHECK(0 <= g.r1 && g.r1 < g.r2 && g.r2 <= H && 0 <= g.c1 && g.c1 < g.c2 && g.c2 <= W);
    GR_CHECK((ll)(g.r2 - g.r1) * (g.c2 - g.c1) == g.area);
    GR_CHECK(all_ok(b, g.r1, g.c1, g.r2, g.c2));
}
static void check_square(const GridSquare& s, const Board& b, int H, int W, int expect_side) {
    GR_CHECK(s.side == expect_side);
    if (expect_side == 0) return;
    GR_CHECK(0 <= s.r && s.r + s.side <= H && 0 <= s.c && s.c + s.side <= W);
    GR_CHECK(all_ok(b, s.r, s.c, s.r + s.side, s.c + s.side));
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const int dens[] = {0, 20, 50, 80, 95, 100};
    // --- 小さいグリッド（3 種類の入力形式すべてで）---
    for (int it = 0; it < 3000 * TEST_SCALE; ++it) {
        const int H = (int)rnd(rng, 1, it % 10 == 0 ? 12 : 6), W = (int)rnd(rng, 1, it % 10 == 0 ? 12 : 6);
        const int d = dens[rnd(rng, 0, 5)];
        Board b(H, std::vector<char>(W));
        for (auto& row : b)
            for (auto& x : row) x = rnd(rng, 0, 99) < d;
        const Brute br = brute(b, H, W);
        // vector<string>（使えるマスの文字は '.' か、別の文字）
        const char okc = it % 2 ? '.' : 'o', ngc = it % 2 ? '#' : 'x';
        std::vector<std::string> gs(H, std::string(W, ngc));
        std::vector<std::vector<bool>> gb(H, std::vector<bool>(W));
        std::vector<std::vector<int>> gi(H, std::vector<int>(W));
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j) {
                if (b[i][j]) gs[i][j] = okc;
                gb[i][j] = b[i][j];
                gi[i][j] = b[i][j] ? (int)rnd(rng, 1, 5) : 0;
            }
        if (okc == '.') {
            check_rect(grid_max_rectangle(gs), b, H, W, br.best_area);
            check_square(grid_max_square(gs), b, H, W, br.best_side);
            GR_CHECK(grid_count_rectangles(gs) == br.count);
        }
        check_rect(grid_max_rectangle(gs, okc), b, H, W, br.best_area);
        check_square(grid_max_square(gs, okc), b, H, W, br.best_side);
        GR_CHECK(grid_count_rectangles(gs, okc) == br.count);
        check_rect(grid_max_rectangle(gb), b, H, W, br.best_area);
        check_square(grid_max_square(gb), b, H, W, br.best_side);
        GR_CHECK(grid_count_rectangles(gb) == br.count);
        check_rect(grid_max_rectangle(gi), b, H, W, br.best_area);
        check_square(grid_max_square(gi), b, H, W, br.best_side);
        GR_CHECK(grid_count_rectangles(gi) == br.count);
        cases += 4;
    }
    // --- 空のグリッド ---
    {
        const std::vector<std::string> e;
        GR_CHECK(grid_max_rectangle(e).area == 0 && grid_max_square(e).side == 0 && grid_count_rectangles(e) == 0);
        const std::vector<std::vector<bool>> eb;
        GR_CHECK(grid_max_rectangle(eb).area == 0 && grid_max_square(eb).side == 0 && grid_count_rectangles(eb) == 0);
        const std::vector<std::string> e2(3);  // 3 行 0 列
        GR_CHECK(grid_max_rectangle(e2).area == 0 && grid_max_square(e2).side == 0 && grid_count_rectangles(e2) == 0);
        cases += 3;
    }
    // --- 中くらいのグリッド（20×30 くらい）---
    for (int it = 0; it < 40 * TEST_SCALE; ++it) {
        const int H = (int)rnd(rng, 1, 18), W = (int)rnd(rng, 1, 18);
        const int d = dens[rnd(rng, 2, 5)];
        Board b(H, std::vector<char>(W));
        for (auto& row : b)
            for (auto& x : row) x = rnd(rng, 0, 99) < d;
        const Brute br = brute(b, H, W);
        std::vector<std::vector<char>> gc = b;
        check_rect(grid_max_rectangle(gc), b, H, W, br.best_area);
        check_square(grid_max_square(gc), b, H, W, br.best_side);
        GR_CHECK(grid_count_rectangles(gc) == br.count);
        cases += 3;
    }
    // --- 全部使える・全部使えない・1 行・1 列・大きいグリッドの式 ---
    {
        const int H = TEST_SCALE == 1 ? 60 : 700, W = TEST_SCALE == 1 ? 90 : 1100;
        std::vector<std::string> g(H, std::string(W, '.'));
        const GridRect r = grid_max_rectangle(g);
        GR_CHECK(r.area == (ll)H * W && r.r1 == 0 && r.c1 == 0 && r.r2 == H && r.c2 == W);
        const GridSquare s = grid_max_square(g);
        GR_CHECK(s.side == std::min(H, W));
        GR_CHECK(grid_count_rectangles(g) == (ll)H * (H + 1) / 2 * ((ll)W * (W + 1) / 2));
        std::vector<std::string> ng(H, std::string(W, '#'));
        GR_CHECK(grid_max_rectangle(ng).area == 0 && grid_max_square(ng).side == 0 && grid_count_rectangles(ng) == 0);
        // 1 行・1 列
        std::vector<std::string> row(1, std::string(W, '.'));
        row[0][W / 2] = '#';
        GR_CHECK(grid_max_rectangle(row).area == std::max(W / 2, W - W / 2 - 1));
        GR_CHECK(grid_max_square(row).side == 1);
        std::vector<std::string> col(H, ".");
        GR_CHECK(grid_max_rectangle(col).area == H && grid_count_rectangles(col) == (ll)H * (H + 1) / 2);
        // 市松模様：使えるマスは単独でしか取れない
        std::vector<std::string> cb(H, std::string(W, '#'));
        ll cells = 0;
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j)
                if ((i + j) % 2 == 0) cb[i][j] = '.', ++cells;
        GR_CHECK(grid_max_rectangle(cb).area == 1 && grid_max_square(cb).side == 1 && grid_count_rectangles(cb) == cells);
        cases += 9;
    }
    // --- 1 次元（ヒストグラム）---
    for (int it = 0; it < 5000 * TEST_SCALE; ++it) {
        const int N = (int)rnd(rng, 0, it % 10 == 0 ? 14 : 7);
        const ll hi = it % 4 == 0 ? 1000000000LL : (it % 4 == 1 ? 1 : 6);
        std::vector<ll> h(N);
        for (auto& x : h) x = rnd(rng, 0, hi);
        ll best = 0;
        for (int l = 0; l < N; ++l) {
            ll mn = LLONG_MAX;
            for (int r = l + 1; r <= N; ++r) {
                mn = std::min(mn, h[r - 1]);
                best = std::max(best, mn * (r - l));
            }
        }
        const HistRect hr = histogram_max_rectangle(h);
        GR_CHECK(hr.area == best);
        if (best > 0) {
            GR_CHECK(0 <= hr.l && hr.l < hr.r && hr.r <= N && hr.height > 0 && hr.area == hr.height * (hr.r - hr.l));
            for (int i = hr.l; i < hr.r; ++i) GR_CHECK(h[i] >= hr.height);
        }
        // int の vector でも同じ
        std::vector<int> hi32(h.begin(), h.end());
        GR_CHECK(histogram_max_rectangle(hi32).area == best);
        cases += 2;
    }
    // 最大値付近：高さ 10^9 × 幅 2×10^5（int の高さで 2×10^14）
    {
        std::vector<int> h(200000, 1000000000);
        const HistRect hr = histogram_max_rectangle(h);
        GR_CHECK(hr.area == 200000LL * 1000000000LL && hr.l == 0 && hr.r == 200000);
        ++cases;
    }
    std::cout << "[grid_max_rectangle] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[grid_max_rectangle] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 200 : 2000;
    ll chk = 0;
    for (int mode = 0; mode < 3; ++mode) {  // 0: 使えるマス 95%  1: 全部使える  2: 50%
        std::vector<std::string> g(N, std::string(N, '.'));
        if (mode != 1)
            for (auto& row : g)
                for (auto& c : row)
                    if (rnd(rng, 0, 99) >= (mode == 0 ? 95 : 50)) c = '#';
        auto t0 = std::chrono::steady_clock::now();
        const GridRect r = grid_max_rectangle(g);
        const ll t_rect = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        const GridSquare s = grid_max_square(g);
        const ll t_sq = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        const ll cnt = grid_count_rectangles(g);
        const ll t_cnt = elapsed_ms(t0);
        chk += r.area + s.side + cnt;
        std::cout << "[grid_max_rectangle] benchmark: " << N << "x" << N << " (" << (mode == 0 ? "使えるマス 95%" : mode == 1 ? "全部使える" : "使えるマス 50%")
                  << ")  最大長方形 " << t_rect << " ms / 最大正方形 " << t_sq << " ms / 個数 " << t_cnt << " ms  (check " << chk % 1000 << ")\n";
    }
    {
        std::vector<ll> h(200000);
        for (auto& x : h) x = rnd(rng, 0, 1000000000);
        const auto t0 = std::chrono::steady_clock::now();
        const HistRect hr = histogram_max_rectangle(h);
        std::cout << "[grid_max_rectangle] benchmark: ヒストグラム N=200000  " << elapsed_ms(t0) << " ms  (check " << hr.area % 1000 << ")\n";
    }
}

}  // namespace gridrect_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace gridrect_demo {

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
// 構造体は見やすい文字列にする
static std::string to_s(const GridRect& r) {
    return "{面積 " + to_s(r.area) + ", 行 [" + to_s(r.r1) + ", " + to_s(r.r2) + "), 列 [" + to_s(r.c1) + ", " + to_s(r.c2) + ")}";
}
static std::string to_s(const GridSquare& s) {
    return "{一辺 " + to_s(s.side) + ", 左上 (" + to_s(s.r) + ", " + to_s(s.c) + ")}";
}
static std::string to_s(const HistRect& h) {
    return "{面積 " + to_s(h.area) + ", 区間 [" + to_s(h.l) + ", " + to_s(h.r) + "), 高さ " + to_s(h.height) + "}";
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
#define SHOW(expr, comment) gridrect_demo::show(#expr, (expr), comment)
#define RUN(...)                       \
    gridrect_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("グリッドの最大長方形（grid_max_rectangle） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  grid_max_rectangle(g[, ok]) / grid_max_square(g[, ok]) / grid_count_rectangles(g[, ok])\n"
              << "  histogram_max_rectangle(h)\n"
              << "  構造体: GridRect {area, r1, c1, r2, c2} / GridSquare {side, r, c} / HistRect {area, l, r, height}\n";

    RUN(std::vector<std::string> g = {"..#..", "....#", "##...", "....."});
    note("使えるマスは '.'、壁は '#'（4 行 5 列）");

    api("【1】 grid_max_rectangle(g, ok = '.')", "GridRect", "使えるマスだけからなる最大面積の長方形（面積と [r1, r2) × [c1, c2)）。無ければ全部 0", "O(HW)");
    SHOW(grid_max_rectangle(g), "行 [2, 4) × 列 [2, 5) の 2×3");
    SHOW(grid_max_rectangle(g).area, "面積だけ使うとき");
    SHOW(grid_max_rectangle(std::vector<std::string>{"##", "##"}), "使えるマスが無い");
    RUN(std::vector<std::string> g2 = {"oxo", "ooo"});
    SHOW(grid_max_rectangle(g2, 'o'), "使えるマスの文字を 'o' にする");

    api("【2】 grid_max_rectangle(g)（bool / int の 2 次元配列）", "GridRect", "0 以外が使えるマス", "O(HW)");
    RUN(std::vector<std::vector<bool>> gb = {{true, true, false}, {true, true, true}});
    SHOW(grid_max_rectangle(gb), "");

    api("【3】 grid_max_square(g, ok = '.')", "GridSquare", "使えるマスだけからなる最大の正方形（一辺と左上の位置）。無ければ side = 0", "O(HW)");
    SHOW(grid_max_square(g), "");
    SHOW(grid_max_square(gb), "bool の配列でも同じ");

    api("【4】 grid_count_rectangles(g, ok = '.')", "long long", "使えるマスだけからなる長方形の個数（全部の部分長方形のうち）", "O(HW)");
    SHOW(grid_count_rectangles(g), "");
    SHOW(grid_count_rectangles(std::vector<std::string>{"..", ".."}), "2×2 全部使える → 3 × 3 = 9 個");
    SHOW(grid_count_rectangles(gb), "");

    api("【5】 histogram_max_rectangle(h)", "HistRect", "ヒストグラム（高さ ≥ 0）の最大長方形（面積・区間 [l, r)・高さ）", "O(N)");
    SHOW(histogram_max_rectangle(std::vector<int>{2, 1, 5, 6, 2, 3}), "高さ 5 と 6 の幅 2 → 10");
    SHOW(histogram_max_rectangle(std::vector<long long>{}), "空なら面積 0");
}

}  // namespace gridrect_demo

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
    gridrect_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    gridrect_test::benchmark();    // 速度計測
    gridrect_demo::demo();         // 使い方デモ
    return 0;
}
