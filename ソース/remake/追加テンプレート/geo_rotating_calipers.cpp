// =============================================================================
//  回転キャリパー法（点集合の凸包から、最小面積・最小周長の外接長方形、直径（最遠点対）、最小幅、各点の最遠点）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  点集合（整数座標 long long、|x|, |y| ≤ 10^9）から凸包を 1 回だけ作り、凸包の辺ごとに「その辺に平行な支持線のうち反対側のもの」
//  「辺に直交する支持線の両端」を表す 3 つの頂点を一周で求める（回転キャリパー法）。整数部分（外積・内積・距離の 2 乗）は __int128 で厳密
//    例: 「点をすべて含む長方形の最小面積・最小周長」「点集合の直径（最遠点対）」「点集合の幅（平行な 2 直線で挟む最小の幅）」
//
//  機能一覧（座標は long long。点の番号は渡した配列の中の番号）                                  計算量（N = 点の数、H = 凸包の頂点数）
//    RotatingCalipers rc(ps)         ps（vector<CaliperPoint>）から凸包を作る。同じ点は番号の小さい方を使う  O(N log N)
//    rc.hull_indices() / hull_points()   凸包の頂点（反時計回り・(x, y) が最小の点から・一直線の点なし）の番号 / 座標   O(1)
//    rc.min_area_rect()              最小面積の外接長方形 CaliperRect{area, perimeter, p[4]}（面積・周長は long double、p は 4 頂点を反時計回りに）  O(H)
//    rc.min_perimeter_rect()         最小周長の外接長方形（同じ形）                                      O(H)
//    rc.diameter()                   最も遠い 2 点 CaliperPair{d2, i, j}（距離の 2 乗は long long、i < j は番号）  O(H)
//    rc.min_width()                  最小幅 CaliperWidth{width, a, b}（width は long double。a, b = その幅を与える凸包の辺の端点の番号）  O(H)
//    rc.farthest_from_each()         各点 i について凸包の頂点のうち最も遠いもの CaliperFar{idx, d2} の vector（i 番目が点 i の答え）  O(N·H)
//
//  注意: 長方形は辺の向きが任意（軸に平行とは限らない）。点が 1 個なら 4 頂点とも同じ点・面積 0、一直線（凸包が 2 点）なら 4 頂点が a, b, b, a で
//        面積 0・周長は線分の長さの 2 倍、最小幅は 0。点が 0 個なら全部 0・番号 −1。長方形の 4 頂点は実数なので 1e-18 × 座標の大きさ 程度の誤差がある
//        farthest_from_each は凸包の頂点だけを候補に全部見るので O(N·H)。N = 2×10^5 のランダムな点なら H は数十で速いが、
//        円周上のように H が N に近い入力では N² になって間に合わない。同率の最遠点はどれか 1 つ
//        最小面積・最小周長の長方形は、いずれかの辺が凸包の辺に重なる（最小周長は面積と違って別の向きになることもあるが、どちらも辺の向きを全部試せば足りる）
//  速さの目安: N = 2×10^5 の一様乱数（H = 33）で凸包 約 0.03 秒・長方形 2 種と直径と幅 約 0.001 秒・farthest_from_each 約 0.01 秒。円周上（H ≈ 14 万）で凸包 約 0.03 秒・長方形 2 種と直径と幅 約 0.06 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    caliper_test::random_test()  … 全部の点対の向きで長方形・幅を求める愚直、全組の距離と突き合わせ
//    caliper_test::benchmark()    … 速度計測
//    caliper_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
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
struct CaliperPoint {
    long long x = 0, y = 0;
};
struct CaliperPointD {
    long double x = 0, y = 0;
};
struct CaliperRect {
    long double area = 0, perimeter = 0;
    CaliperPointD p[4];
};
struct CaliperPair {
    long long d2 = 0;
    int i = -1, j = -1;
};
struct CaliperWidth {
    long double width = 0;
    int a = -1, b = -1;
};
struct CaliperFar {
    int idx = -1;
    long long d2 = 0;
};

struct RotatingCalipers {
    explicit RotatingCalipers(std::vector<CaliperPoint> ps) : ps_(std::move(ps)) {
        const int n = (int)ps_.size();
        std::vector<int> id(n);
        for (int i = 0; i < n; ++i) id[i] = i;
        std::sort(id.begin(), id.end(), [&](int a, int b) {
            if (ps_[a].x != ps_[b].x) return ps_[a].x < ps_[b].x;
            if (ps_[a].y != ps_[b].y) return ps_[a].y < ps_[b].y;
            return a < b;
        });
        std::vector<int> u;  // 同じ点は番号の小さい方
        for (int k = 0; k < n; ++k)
            if (k == 0 || ps_[id[k]].x != ps_[u.back()].x || ps_[id[k]].y != ps_[u.back()].y) u.push_back(id[k]);
        const int m = (int)u.size();
        if (m <= 2) {
            h_ = u;
            return;
        }
        h_.assign(2 * m, 0);
        int k = 0;
        for (int i = 0; i < m; ++i) {
            while (k >= 2 && cr(h_[k - 2], h_[k - 1], u[i]) <= 0) --k;
            h_[k++] = u[i];
        }
        for (int i = m - 1, t = k + 1; i-- > 0;) {
            while (k >= t && cr(h_[k - 2], h_[k - 1], u[i]) <= 0) --k;
            h_[k++] = u[i];
        }
        h_.resize(k - 1);
    }
    const std::vector<int>& hull_indices() const { return h_; }
    std::vector<CaliperPoint> hull_points() const {
        std::vector<CaliperPoint> r;
        for (int i : h_) r.push_back(ps_[i]);
        return r;
    }

    CaliperRect min_area_rect() const { return best_rect(false); }
    CaliperRect min_perimeter_rect() const { return best_rect(true); }

    CaliperPair diameter() const {
        CaliperPair res;
        const int m = (int)h_.size();
        if (m == 0) return res;
        if (m == 1) {
            res.i = 0, res.j = ps_.size() >= 2 ? 1 : 0;
            return res;
        }
        auto upd = [&](int a, int b) {
            const long long d = d2_of(h_[a % m], h_[b % m]);
            if (res.i < 0 || d > res.d2) res.d2 = d, res.i = std::min(h_[a % m], h_[b % m]), res.j = std::max(h_[a % m], h_[b % m]);
        };
        if (m == 2) {
            upd(0, 1);
            return res;
        }
        each_edge([&](int i, int, int t, int) {
            for (int k = 0; k < 2; ++k) upd(i, t + k), upd(i + 1, t + k);
        });
        return res;
    }

    CaliperWidth min_width() const {
        CaliperWidth res;
        const int m = (int)h_.size();
        if (m == 2) res.a = h_[0], res.b = h_[1];
        if (m < 3) return res;
        long double best = -1;
        each_edge([&](int i, int, int t, int) {
            const CaliperPoint &a = hp(i), &b = hp(i + 1);
            const i128 ex = b.x - a.x, ey = b.y - a.y;
            const long double w = (long double)cross_e(ex, ey, a, hp(t)) / std::sqrt((long double)(ex * ex + ey * ey));
            if (best < 0 || w < best) best = w, res.width = w, res.a = h_[i % m], res.b = h_[(i + 1) % m];
        });
        return res;
    }

    std::vector<CaliperFar> farthest_from_each() const {
        std::vector<CaliperFar> res(ps_.size());
        for (size_t i = 0; i < ps_.size(); ++i) {
            long long best = -1;
            int bi = -1;
            for (int j : h_) {
                const long long d = d2_of((int)i, j);
                if (d > best) best = d, bi = j;
            }
            res[i] = {bi, best};
        }
        return res;
    }

   private:
    using i128 = __int128;
    std::vector<CaliperPoint> ps_;
    std::vector<int> h_;  // 凸包の頂点の番号
    i128 cr(int a, int b, int c) const {
        return (i128)(ps_[b].x - ps_[a].x) * (ps_[c].y - ps_[a].y) - (i128)(ps_[b].y - ps_[a].y) * (ps_[c].x - ps_[a].x);
    }
    const CaliperPoint& hp(int i) const { return ps_[h_[i % (int)h_.size()]]; }
    long long d2_of(int a, int b) const {
        const i128 dx = ps_[a].x - ps_[b].x, dy = ps_[a].y - ps_[b].y;
        return (long long)(dx * dx + dy * dy);
    }
    static i128 cross_e(i128 ex, i128 ey, const CaliperPoint& o, const CaliperPoint& q) { return ex * (q.y - o.y) - ey * (q.x - o.x); }
    static i128 dot_e(i128 ex, i128 ey, const CaliperPoint& o, const CaliperPoint& q) { return ex * (q.x - o.x) + ey * (q.y - o.y); }

    // 凸包の辺 i（頂点 i → i+1）ごとに f(i, r, t, l)：r = 辺の向きに最も進んだ頂点、t = 辺から最も遠い頂点、l = 辺の向きと逆に最も進んだ頂点（番号は凸包の中。mod 済みでない）
    template <class F>
    void each_edge(F&& f) const {
        const int m = (int)h_.size();
        int r = 1, t = 1, l = 1;
        for (int i = 0; i < m; ++i) {
            const CaliperPoint &a = hp(i), &b = hp(i + 1);
            const i128 ex = b.x - a.x, ey = b.y - a.y;
            r = std::max(r, i + 1);
            while (dot_e(ex, ey, a, hp(r + 1)) > dot_e(ex, ey, a, hp(r))) ++r;
            t = std::max(t, r);
            while (cross_e(ex, ey, a, hp(t + 1)) > cross_e(ex, ey, a, hp(t))) ++t;
            l = std::max(l, t);
            while (dot_e(ex, ey, a, hp(l + 1)) < dot_e(ex, ey, a, hp(l))) ++l;
            f(i, r, t, l);
        }
    }

    CaliperRect best_rect(bool perimeter) const {
        CaliperRect res;
        const int m = (int)h_.size();
        if (m == 0) return res;
        auto set_pt = [&](int k, const CaliperPoint& p) { res.p[k] = {(long double)p.x, (long double)p.y}; };
        if (m == 1) {
            for (int k = 0; k < 4; ++k) set_pt(k, hp(0));
            return res;
        }
        if (m == 2) {
            set_pt(0, hp(0)), set_pt(1, hp(1)), set_pt(2, hp(1)), set_pt(3, hp(0));
            res.perimeter = 2 * std::sqrt((long double)d2_of(h_[0], h_[1]));
            return res;
        }
        long double best = -1;
        int bi = 0, br = 0, bt = 0, bl = 0;
        each_edge([&](int i, int r, int t, int l) {
            const CaliperPoint &a = hp(i), &b = hp(i + 1);
            const i128 ex = b.x - a.x, ey = b.y - a.y, den = ex * ex + ey * ey;
            const i128 w = dot_e(ex, ey, a, hp(r)) - dot_e(ex, ey, a, hp(l)), hh = cross_e(ex, ey, a, hp(t));
            const long double v = perimeter ? 2 * ((long double)w + (long double)hh) / std::sqrt((long double)den) : (long double)w * (long double)hh / (long double)den;
            if (best < 0 || v < best) best = v, bi = i, br = r, bt = t, bl = l;
        });
        const CaliperPoint &a = hp(bi), &b = hp(bi + 1);
        const i128 ex = b.x - a.x, ey = b.y - a.y, den = ex * ex + ey * ey;
        const i128 lo = dot_e(ex, ey, a, hp(bl)), hi = dot_e(ex, ey, a, hp(br)), hh = cross_e(ex, ey, a, hp(bt));
        const long double fe = (long double)ex / (long double)den, fp = (long double)ey / (long double)den;
        const long double lo_d = (long double)lo, hi_d = (long double)hi, h_d = (long double)hh;
        auto corner = [&](long double s, long double u) {  // a + e·s/den + 垂直(e)·u/den
            return CaliperPointD{(long double)a.x + fe * s - fp * u, (long double)a.y + fp * s + fe * u};
        };
        res.p[0] = corner(lo_d, 0), res.p[1] = corner(hi_d, 0), res.p[2] = corner(hi_d, h_d), res.p[3] = corner(lo_d, h_d);
        res.area = (long double)(hi - lo) * (long double)hh / (long double)den;
        res.perimeter = 2 * ((long double)(hi - lo) + (long double)hh) / std::sqrt((long double)den);
        return res;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace caliper_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define RC_CHECK(...)                                                                                      \
    do {                                                                                                   \
        if (!(__VA_ARGS__)) {                                                                              \
            std::cerr << "[geo_rotating_calipers] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                  \
        }                                                                                                  \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
using ld = long double;
using i128 = __int128;

static bool close(ld a, ld b, ld rel = 1e-12L) { return std::fabs(a - b) <= rel * (1 + std::fabs(b)); }

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    for (int it = 0; it < 250 * TEST_SCALE; ++it) {
        static const int Rs[] = {1, 2, 3, 5, 8};
        const int mode = it % 6;
        std::vector<CaliperPoint> ps;
        if (mode == 4) {  // 大きい座標
            const int n = (int)rnd(rng, 1, 30);
            for (int i = 0; i < n; ++i) ps.push_back({rnd(rng, -1000000000, 1000000000), rnd(rng, -1000000000, 1000000000)});
        } else if (mode == 5) {  // 円周上
            const int n = (int)rnd(rng, 1, 40);
            for (int i = 0; i < n; ++i) {
                const ld th = (ld)rnd(rng, 0, 1000000) / 1000000.0L * 6.283185307179586L;
                ps.push_back({(ll)std::llround(1e9L * std::cos(th)), (ll)std::llround(1e9L * std::sin(th))});
            }
        } else {
            const int R = Rs[rnd(rng, 0, 4)], n = (int)rnd(rng, 1, 12);
            for (int i = 0; i < n; ++i) ps.push_back({rnd(rng, -R, R), rnd(rng, -R, R)});
            if (it % 7 == 0)  // 一直線
                for (auto& p : ps) p.y = 2 * p.x + 1;
        }
        const int n = (int)ps.size();
        const RotatingCalipers rc(ps);
        // --- 凸包
        const auto& h = rc.hull_indices();
        const int m = (int)h.size();
        RC_CHECK(m >= 1 && rc.hull_points().size() == h.size());
        for (int i = 0; i < m; ++i) {
            const auto &a = ps[h[i]], &b = ps[h[(i + 1) % m]], &c = ps[h[(i + 2) % m]];
            if (m >= 3) {
                RC_CHECK((i128)(b.x - a.x) * (c.y - a.y) - (i128)(b.y - a.y) * (c.x - a.x) > 0);
                for (const auto& q : ps) RC_CHECK((i128)(b.x - a.x) * (q.y - a.y) - (i128)(b.y - a.y) * (q.x - a.x) >= 0);
            }
            if (m == 2) {
                for (const auto& q : ps) RC_CHECK((i128)(b.x - a.x) * (q.y - a.y) - (i128)(b.y - a.y) * (q.x - a.x) == 0);
            }
        }
        cases += 2;
        // --- 愚直：全部の点対の向き
        bool any = false;
        ld best_area = 0, best_per = 0, best_w = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                const i128 ex = ps[j].x - ps[i].x, ey = ps[j].y - ps[i].y;
                if (ex == 0 && ey == 0) continue;
                i128 dmin = 0, dmax = 0, cmin = 0, cmax = 0;
                bool first = true;
                for (const auto& q : ps) {
                    const i128 d = ex * (q.x - ps[i].x) + ey * (q.y - ps[i].y), c = ex * (q.y - ps[i].y) - ey * (q.x - ps[i].x);
                    if (first) dmin = dmax = d, cmin = cmax = c, first = false;
                    dmin = std::min(dmin, d), dmax = std::max(dmax, d), cmin = std::min(cmin, c), cmax = std::max(cmax, c);
                }
                const ld den = (ld)(ex * ex + ey * ey), w = (ld)(dmax - dmin), hh = (ld)(cmax - cmin);
                const ld area = w * hh / den, per = 2 * (w + hh) / std::sqrt(den), wid = hh / std::sqrt(den);
                if (!any || area < best_area) best_area = area;
                if (!any || per < best_per) best_per = per;
                if (!any || wid < best_w) best_w = wid;
                any = true;
            }
        for (int pass = 0; pass < 2; ++pass) {
            const CaliperRect r = pass ? rc.min_perimeter_rect() : rc.min_area_rect();
            if (pass == 0) RC_CHECK(close(r.area, best_area)); else RC_CHECK(close(r.perimeter, best_per));
            // 4 頂点：長方形になっていて、全部の点を含み、面積・周長と合う
            const ld sc = 2e9L;
            const ld l1 = std::hypot(r.p[1].x - r.p[0].x, r.p[1].y - r.p[0].y), l2 = std::hypot(r.p[3].x - r.p[0].x, r.p[3].y - r.p[0].y);
            RC_CHECK(std::fabs(l1 * l2 - r.area) <= 1e-9L * (1 + r.area) + 1e-9L * sc);
            RC_CHECK(std::fabs(2 * (l1 + l2) - r.perimeter) <= 1e-9L * (1 + r.perimeter));
            RC_CHECK(std::fabs(r.p[2].x - (r.p[1].x + r.p[3].x - r.p[0].x)) <= 1e-9L * (1 + std::fabs(r.p[2].x)) + 1e-9L * sc);
            if (l1 > 0 && l2 > 0) {
                const ld ux = r.p[1].x - r.p[0].x, uy = r.p[1].y - r.p[0].y, vx = r.p[3].x - r.p[0].x, vy = r.p[3].y - r.p[0].y;
                RC_CHECK(std::fabs(ux * vx + uy * vy) <= 1e-9L * l1 * l2);
                for (const auto& q : ps) {
                    const ld du = (q.x - r.p[0].x) * ux + (q.y - r.p[0].y) * uy, dv = (q.x - r.p[0].x) * vx + (q.y - r.p[0].y) * vy;
                    RC_CHECK(du >= -1e-9L * l1 * sc && du <= l1 * l1 + 1e-9L * l1 * sc);
                    RC_CHECK(dv >= -1e-9L * l2 * sc && dv <= l2 * l2 + 1e-9L * l2 * sc);
                }
            }
            cases += 4;
        }
        const CaliperWidth w = rc.min_width();
        RC_CHECK(close(w.width, best_w));
        if (any && m >= 2) RC_CHECK(w.a >= 0 && w.b >= 0 && w.a != w.b);
        // --- 直径・各点の最遠点
        long long bd = -1;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) bd = std::max(bd, (ll)(((i128)(ps[i].x - ps[j].x) * (ps[i].x - ps[j].x) + (i128)(ps[i].y - ps[j].y) * (ps[i].y - ps[j].y))));
        const CaliperPair d = rc.diameter();
        if (n >= 2) {
            RC_CHECK(d.d2 == bd && d.i < d.j && d.i >= 0 && d.j < n);
            RC_CHECK((ll)(((i128)(ps[d.i].x - ps[d.j].x) * (ps[d.i].x - ps[d.j].x) + (i128)(ps[d.i].y - ps[d.j].y) * (ps[d.i].y - ps[d.j].y))) == bd);
        } else {
            RC_CHECK(d.d2 == 0 && d.i == 0 && d.j == 0);
        }
        const auto far = rc.farthest_from_each();
        RC_CHECK((int)far.size() == n);
        for (int i = 0; i < n; ++i) {
            ll b = -1;
            for (int j = 0; j < n; ++j) b = std::max(b, (ll)((i128)(ps[i].x - ps[j].x) * (ps[i].x - ps[j].x) + (i128)(ps[i].y - ps[j].y) * (ps[i].y - ps[j].y)));
            RC_CHECK(far[i].d2 == b && far[i].idx >= 0 && far[i].idx < n);
            RC_CHECK((ll)((i128)(ps[i].x - ps[far[i].idx].x) * (ps[i].x - ps[far[i].idx].x) + (i128)(ps[i].y - ps[far[i].idx].y) * (ps[i].y - ps[far[i].idx].y)) == b);
        }
        cases += 3 + n;
    }
    {  // 空
        const RotatingCalipers e({});
        RC_CHECK(e.hull_indices().empty() && e.min_area_rect().area == 0 && e.diameter().i == -1 && e.min_width().width == 0 && e.farthest_from_each().empty());
        ++cases;
    }
    std::cout << "[geo_rotating_calipers] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[geo_rotating_calipers] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    {
        std::vector<CaliperPoint> ps;
        for (int i = 0; i < N; ++i) ps.push_back({rnd(rng, -1000000000, 1000000000), rnd(rng, -1000000000, 1000000000)});
        const auto t0 = std::chrono::steady_clock::now();
        const RotatingCalipers rc(ps);
        const long long t1 = elapsed_ms(t0);
        const CaliperRect a = rc.min_area_rect(), b = rc.min_perimeter_rect();
        const CaliperPair d = rc.diameter();
        const CaliperWidth w = rc.min_width();
        const long long t2 = elapsed_ms(t0);
        const auto f = rc.farthest_from_each();
        std::cout << "[geo_rotating_calipers] benchmark: 一様乱数 N = " << N << "（H = " << rc.hull_indices().size() << "）: 凸包 " << t1 << " ms / 長方形 2 種・直径・幅 " << t2 - t1
                  << " ms / farthest_from_each " << elapsed_ms(t0) - t2 << " ms  (check " << (long long)(a.area + b.perimeter + w.width) % 1000 + d.d2 % 1000 + f[0].d2 % 1000 << ")\n";
    }
    {
        std::vector<CaliperPoint> ps;
        for (int i = 0; i < N; ++i) {
            const ld th = (ld)(rng() % 1000000007ULL) / 1000000007.0L * 6.283185307179586L;
            ps.push_back({(ll)std::llround(1e9L * std::cos(th)), (ll)std::llround(1e9L * std::sin(th))});
        }
        const auto t0 = std::chrono::steady_clock::now();
        const RotatingCalipers rc(ps);
        const long long t1 = elapsed_ms(t0);
        const CaliperRect a = rc.min_area_rect(), b = rc.min_perimeter_rect();
        const CaliperPair d = rc.diameter();
        const CaliperWidth w = rc.min_width();
        std::cout << "[geo_rotating_calipers] benchmark: 円周上 N = " << N << "（H = " << rc.hull_indices().size() << "）: 凸包 " << t1 << " ms / 長方形 2 種・直径・幅 " << elapsed_ms(t0) - t1
                  << " ms  (check " << (long long)(a.area + b.perimeter + w.width) % 1000 + d.d2 % 1000 << ")\n";
    }
}

}  // namespace caliper_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace caliper_demo {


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
#define SHOW(expr, comment) caliper_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    caliper_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static std::string rect_s(const CaliperRect& r) {
    std::string s = "面積 " + to_s((double)r.area) + " 周長 " + to_s((double)r.perimeter) + " 頂点";
    for (int k = 0; k < 4; ++k) s += " (" + to_s((double)r.p[k].x) + ", " + to_s((double)r.p[k].y) + ")";
    return s;
}

static void demo() {
    banner("回転キャリパー法（geo_rotating_calipers） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  RotatingCalipers rc(ps): hull_indices / hull_points / min_area_rect / min_perimeter_rect\n"
              << "                           diameter / min_width / farthest_from_each\n";

    std::cout << "\n  点: 0 (0,0)  1 (4,0)  2 (4,2)  3 (0,2)  4 (2,1)  5 (5,1)  6 (-1,1)\n";
    const RotatingCalipers rc({{0, 0}, {4, 0}, {4, 2}, {0, 2}, {2, 1}, {5, 1}, {-1, 1}});

    api("【1】 hull_indices() / hull_points()", "vector<int> / vector<CaliperPoint>", "凸包の頂点（反時計回り・(x, y) 最小の点から）の番号 / 座標", "O(1)");
    SHOW(rc.hull_indices(), "内部の点 4 は入らない");
    {
        std::string s;
        for (const auto& p : rc.hull_points()) s += "(" + to_s(p.x) + ", " + to_s(p.y) + ") ";
        note("hull_points() = " + s);
    }
    api("【2】 min_area_rect() / min_perimeter_rect()", "CaliperRect", "最小面積 / 最小周長の外接長方形（面積・周長・4 頂点）", "O(H)");
    note("最小面積: " + rect_s(rc.min_area_rect()));
    note("最小周長: " + rect_s(rc.min_perimeter_rect()));
    api("【3】 diameter() / min_width()", "CaliperPair / CaliperWidth", "最も遠い 2 点（距離の 2 乗と番号）/ 最小幅（とその辺の端点の番号）", "O(H)");
    {
        const CaliperPair d = rc.diameter();
        note("diameter: 距離の 2 乗 " + to_s(d.d2) + "  点 " + to_s(d.i) + " と " + to_s(d.j));
        const CaliperWidth w = rc.min_width();
        note("min_width: 幅 " + to_s((double)w.width) + "  辺 " + to_s(w.a) + " → " + to_s(w.b));
    }
    api("【4】 farthest_from_each()", "vector<CaliperFar>", "各点から最も遠い凸包の頂点（番号と距離の 2 乗）。O(N·H) なので H が大きい入力には使わない", "O(N·H)");
    {
        const auto f = rc.farthest_from_each();
        std::string s;
        for (size_t i = 0; i < f.size(); ++i) s += to_s(i) + "→" + to_s(f[i].idx) + "(" + to_s(f[i].d2) + ") ";
        note(s);
    }
    note("点が少ない（凸包が 2 点以下）ときの長方形: " + rect_s(RotatingCalipers({{0, 0}, {3, 4}}).min_area_rect()));
}

}  // namespace caliper_demo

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
    caliper_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    caliper_test::benchmark();    // 速度計測
    caliper_demo::demo();         // 使い方デモ
    return 0;
}
