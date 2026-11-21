// =============================================================================
//  凸多角形と直線・接線・極値（凸多角形と直線の交点・点からの 2 本の接線・方向に最も遠い頂点を O(log N) で）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  凸多角形（反時計回り・整数座標 long long・外積は __int128）を 1 回渡しておき、いくつもの問い合わせに O(log N) で答える。
//  頂点は反時計回りで、どの頂点から始めてもよい。連続する 3 頂点が一直線でない（厳密な凸）こと。
//  辺 k は頂点 k → 頂点 (k+1) % N。座標は |x|, |y| ≤ 10^9（問い合わせの直線・点も同じ範囲）
//    例: 「凸多角形を直線で切ったときの 2 つの交点」「外の点から多角形に引く接線」「ある向きに最も遠い頂点（凸多角形の内積の最大化）」
//
//  機能一覧（座標は long long）                                                               計算量
//    ConvexPolygonQuery cp(v)               頂点 v（vector<ConvexPoint>、反時計回り・厳密な凸）で作る
//    cp.size()                              頂点数                                                  O(1)
//    cp.extreme_vertex(dx, dy)              内積 dx·x + dy·y が最大の頂点の番号（(dx, dy) ≠ (0, 0)。最大が 2 つ（辺が垂直）ならどちらか）  O(log N)
//    cp.locate(x, y)                        点の位置：−1 外 / 0 周の上 / 1 内部（頂点 1・2 個でも可）      O(log N)
//    cp.intersect_line(ax, ay, bx, by)      直線（2 点 a ≠ b を通る）との交わり方 → ConvexLineHit       O(log N)
//        .kind  NONE（交わらない）/ TOUCH_VERTEX（頂点 1 つだけで接する。.e1 = .e2 = 頂点番号）/
//               TOUCH_EDGE（辺に重なって接する。.e1 = .e2 = 辺の番号）/ CROSS（内部を通り抜ける）
//        CROSS のとき: .e1 = 直線の右側（a → b の向きに対して）から左側へ入る辺、.e2 = 左側から右側へ出る辺
//               （頂点の上を通るときは、その頂点を終点とする辺）、(.x1, .y1) (.x2, .y2) = それぞれの辺との交点（long double）
//               TOUCH_* のときの (x1, y1) (x2, y2) は接する頂点 / 辺の両端点
//    cp.tangents(px, py)                    外の点（周の上・内部は不可）から引く 2 本の接線の接点 optional<pair<int, int>>
//                                           {右の接点, 左の接点}。右の接点 r = 全頂点が半直線 P → v[r] の左側（上を含む）、
//                                           左の接点 l = 全頂点が右側（上を含む）。点が外でなければ nullopt。
//                                           P と一直線になる辺があるときは、その辺の両端のどちらか              O(log N)
//
//  注意: 頂点数 3 未満では intersect_line が NONE、tangents が nullopt を返す（extreme_vertex と locate は 1・2 個でも動く）。
//        入力が反時計回りの厳密な凸であることは確かめない
//  速さの目安: 頂点数 約 14 万の凸多角形で extreme_vertex・locate・intersect_line・tangents を 2×10^5 回ずつ 約 0.5 秒（1 回あたり約 0.6 マイクロ秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    convline_test::random_test()  … 全頂点・全辺を見る愚直（始点をずらした多角形・一直線に近い入力を含む）と突き合わせ
//    convline_test::benchmark()    … 速度計測
//    convline_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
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
struct ConvexPoint {
    long long x = 0, y = 0;
};
struct ConvexLineHit {
    static constexpr int NONE = 0, TOUCH_VERTEX = 1, TOUCH_EDGE = 2, CROSS = 3;
    int kind = NONE;
    int e1 = -1, e2 = -1;
    long double x1 = 0, y1 = 0, x2 = 0, y2 = 0;
};

namespace convline_internal {
using i128 = __int128;
inline int sg(i128 v) { return v > 0 ? 1 : (v < 0 ? -1 : 0); }
// 巡回する列 val(0..n−1)（山が 1 つ・谷が 1 つ）の最大の位置。cmp(i, j) = sgn(val(j) − val(i))
template <class Cmp>
inline int cyc_argmax(int n, Cmp cmp) {
    auto extr = [&](int i) { return cmp((i + 1) % n, i) >= 0 && cmp(i, (i + n - 1) % n) < 0; };
    int lo = 0, hi = n;
    if (extr(0)) return 0;
    while (lo + 1 < hi) {
        const int m = (lo + hi) / 2;
        if (extr(m)) return m;
        const int ls = cmp((lo + 1) % n, lo), ms = cmp((m + 1) % n, m);
        ((ls < ms || (ls == ms && ls == cmp(lo, m))) ? hi : lo) = m;
    }
    return lo;
}
}  // namespace convline_internal

struct ConvexPolygonQuery {
    ConvexPolygonQuery() = default;
    explicit ConvexPolygonQuery(std::vector<ConvexPoint> v) : v_(std::move(v)) {}
    int size() const { return (int)v_.size(); }

    int extreme_vertex(long long dx, long long dy) const {
        using namespace convline_internal;
        const int n = size();
        auto val = [&](int i) { return (i128)dx * v_[i].x + (i128)dy * v_[i].y; };
        if (n < 3) {
            int b = 0;
            for (int i = 1; i < n; ++i)
                if (val(i) > val(b)) b = i;
            return b;
        }
        return cyc_argmax(n, [&](int i, int j) { return sg(val(j) - val(i)); });
    }

    int locate(long long x, long long y) const {
        using namespace convline_internal;
        const int n = size();
        if (n == 0) return -1;
        const i128 px = x - v_[0].x, py = y - v_[0].y;
        if (n == 1) return (px == 0 && py == 0) ? 0 : -1;
        if (n == 2) {
            const i128 ex = v_[1].x - v_[0].x, ey = v_[1].y - v_[0].y;
            if (ex * py - ey * px != 0) return -1;
            const i128 d = ex * px + ey * py;
            return (d >= 0 && d <= ex * ex + ey * ey) ? 0 : -1;
        }
        auto side = [&](int k) {  // 半直線 v0 → vk に対して p が左(+)・右(−)
            return sg((i128)(v_[k].x - v_[0].x) * py - (i128)(v_[k].y - v_[0].y) * px);
        };
        const int c1 = side(1), c2 = side(n - 1);
        if (c1 < 0 || c2 > 0) return -1;
        int lo = 1, hi = n - 1;  // side(lo) ≥ 0 を満たす最大の lo
        while (hi - lo > 0) {
            const int m = (lo + hi + 1) / 2;
            if (side(m) >= 0) lo = m;
            else hi = m - 1;
        }
        if (lo == n - 1) {  // 半直線 v0 → v_{n−1} の上
            const i128 ex = v_[n - 1].x - v_[0].x, ey = v_[n - 1].y - v_[0].y;
            const i128 d = ex * px + ey * py;
            return (d >= 0 && d <= ex * ex + ey * ey) ? 0 : -1;
        }
        const int t = sg((i128)(v_[lo + 1].x - v_[lo].x) * (y - v_[lo].y) - (i128)(v_[lo + 1].y - v_[lo].y) * (x - v_[lo].x));
        if (t < 0) return -1;
        if (t == 0) return 0;
        return (lo == 1 && c1 == 0) ? 0 : 1;
    }

    ConvexLineHit intersect_line(long long ax, long long ay, long long bx, long long by) const {
        using namespace convline_internal;
        ConvexLineHit res;
        const int n = size();
        if (n < 3) return res;
        const long long dx = bx - ax, dy = by - ay;
        auto S = [&](int i) { return (i128)dx * (v_[i].y - ay) - (i128)dy * (v_[i].x - ax); };  // 左が正
        const int hi = extreme_vertex(-dy, dx), lo = extreme_vertex(dy, -dx);
        const i128 shi = S(hi), slo = S(lo);
        if (shi < 0 || slo > 0) return res;
        if (shi == 0 || slo == 0) {
            const int v = shi == 0 ? hi : lo, nx = (v + 1) % n, pv = (v + n - 1) % n;
            if (S(nx) == 0) {
                res.kind = ConvexLineHit::TOUCH_EDGE, res.e1 = res.e2 = v;
                res.x1 = v_[v].x, res.y1 = v_[v].y, res.x2 = v_[nx].x, res.y2 = v_[nx].y;
            } else if (S(pv) == 0) {
                res.kind = ConvexLineHit::TOUCH_EDGE, res.e1 = res.e2 = pv;
                res.x1 = v_[pv].x, res.y1 = v_[pv].y, res.x2 = v_[v].x, res.y2 = v_[v].y;
            } else {
                res.kind = ConvexLineHit::TOUCH_VERTEX, res.e1 = res.e2 = v;
                res.x1 = res.x2 = v_[v].x, res.y1 = res.y2 = v_[v].y;
            }
            return res;
        }
        res.kind = ConvexLineHit::CROSS;
        int l = 0, h = (hi - lo + n) % n;  // lo → hi（左側の値が増えていく）。S(lo + l) < 0 ≤ S(lo + h)
        while (h - l > 1) {
            const int m = (l + h) / 2;
            if (S((lo + m) % n) >= 0) h = m;
            else l = m;
        }
        res.e1 = (lo + l) % n;
        l = 0, h = (lo - hi + n) % n;  // hi → lo（減っていく）。S(hi + l) > 0 ≥ S(hi + h)
        while (h - l > 1) {
            const int m = (l + h) / 2;
            if (S((hi + m) % n) <= 0) h = m;
            else l = m;
        }
        res.e2 = (hi + l) % n;
        auto point = [&](int e, long double& px, long double& py) {
            const int f = (e + 1) % n;
            const long double a = (long double)S(e), b = (long double)S(f), t = a / (a - b);
            px = v_[e].x + (long double)(v_[f].x - v_[e].x) * t;
            py = v_[e].y + (long double)(v_[f].y - v_[e].y) * t;
        };
        point(res.e1, res.x1, res.y1);
        point(res.e2, res.x2, res.y2);
        return res;
    }

    std::optional<std::pair<int, int>> tangents(long long px, long long py) const {
        using namespace convline_internal;
        const int n = size();
        if (n < 3 || locate(px, py) != -1) return std::nullopt;
        auto ang = [&](int i, int j) {  // 角度（P から見た向き）の比べ：+1 なら j の方が反時計回り
            return sg((i128)(v_[i].x - px) * (v_[j].y - py) - (i128)(v_[i].y - py) * (v_[j].x - px));
        };
        const int left = cyc_argmax(n, [&](int i, int j) { return ang(i, j); });
        const int right = cyc_argmax(n, [&](int i, int j) { return -ang(i, j); });
        return std::make_pair(right, left);
    }

   private:
    std::vector<ConvexPoint> v_;
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace convline_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define CL_CHECK(...)                                                                                    \
    do {                                                                                                 \
        if (!(__VA_ARGS__)) {                                                                            \
            std::cerr << "[geo_convex_line] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                \
        }                                                                                                \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;
using i128 = __int128;
using P = std::pair<ll, ll>;

static i128 cr(const P& a, const P& b, const P& c) {
    return (i128)(b.first - a.first) * (c.second - a.second) - (i128)(b.second - a.second) * (c.first - a.first);
}
static std::vector<P> brute_hull(std::vector<P> v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    if (v.size() <= 2) return v;
    std::vector<P> h(2 * v.size());
    size_t k = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        while (k >= 2 && cr(h[k - 2], h[k - 1], v[i]) <= 0) --k;
        h[k++] = v[i];
    }
    for (size_t i = v.size() - 1, t = k + 1; i-- > 0;) {
        while (k >= t && cr(h[k - 2], h[k - 1], v[i]) <= 0) --k;
        h[k++] = v[i];
    }
    h.resize(k - 1);
    return h;
}
static ConvexPolygonQuery make(const std::vector<P>& h) {
    std::vector<ConvexPoint> v;
    for (const auto& p : h) v.push_back({p.first, p.second});
    return ConvexPolygonQuery(v);
}
static int sgn_i(i128 v) { return v > 0 ? 1 : (v < 0 ? -1 : 0); }
static int brute_locate(const std::vector<P>& h, const P& p) {
    const size_t n = h.size();
    if (n == 1) return p == h[0] ? 0 : -1;
    if (n == 2) {
        if (cr(h[0], h[1], p) != 0) return -1;
        const i128 d = (i128)(p.first - h[0].first) * (h[1].first - h[0].first) + (i128)(p.second - h[0].second) * (h[1].second - h[0].second);
        const i128 e = (i128)(h[1].first - h[0].first) * (h[1].first - h[0].first) + (i128)(h[1].second - h[0].second) * (h[1].second - h[0].second);
        return (d >= 0 && d <= e) ? 0 : -1;
    }
    bool zero = false;
    for (size_t i = 0; i < n; ++i) {
        const int c = sgn_i(cr(h[i], h[(i + 1) % n], p));
        if (c < 0) return -1;
        if (c == 0) zero = true;
    }
    return zero ? 0 : 1;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    for (int it = 0; it < 250 * TEST_SCALE; ++it) {
        static const int Rs[] = {2, 3, 4, 6, 9};
        const int mode = it % 6;  // 5: 大きい座標（円周上に近い点で頂点が多い）
        ll R = Rs[rnd(rng, 0, 4)];
        std::vector<P> pts;
        if (mode == 5) {
            R = 1000000000LL;
            const int m = (int)rnd(rng, 3, 40);
            for (int i = 0; i < m; ++i) {
                const long double th = (long double)rnd(rng, 0, 1000000) / 1000000.0L * 6.283185307179586L;
                pts.push_back({(ll)std::llround(1e9L * std::cos(th)), (ll)std::llround(1e9L * std::sin(th))});
            }
        } else {
            const int m = (int)rnd(rng, 1, 14);
            for (int i = 0; i < m; ++i) pts.push_back({rnd(rng, -R, R), rnd(rng, -R, R)});
        }
        std::vector<P> h = brute_hull(pts);
        const int n = (int)h.size();
        std::rotate(h.begin(), h.begin() + rnd(rng, 0, n - 1), h.end());  // 始点をずらす
        const ConvexPolygonQuery cp = make(h);
        CL_CHECK(cp.size() == n);
        auto rq = [&](ll lim) { return P(rnd(rng, -lim, lim), rnd(rng, -lim, lim)); };
        auto pick_pt = [&]() -> P {  // 頂点・辺の中点・ランダム
            const int k = (int)rnd(rng, 0, 3);
            if (k == 0) return h[rnd(rng, 0, n - 1)];
            if (k == 1 && n >= 2) {
                const int i = (int)rnd(rng, 0, n - 1);
                const P &a = h[i], &b = h[(i + 1) % n];
                return P((a.first + b.first) / 2, (a.second + b.second) / 2);
            }
            return rq(R + (mode == 5 ? 0 : 2));
        };
        // --- extreme_vertex / locate
        for (int q = 0; q < 8; ++q) {
            ll dx = rnd(rng, -R, R), dy = rnd(rng, -R, R);
            if (q < 2) dx = 0, dy = rnd(rng, 0, 1) ? 1 : -1;
            if (q == 2) dx = rnd(rng, 0, 1) ? 1 : -1, dy = 0;
            if (dx == 0 && dy == 0) dx = 1;
            const int e = cp.extreme_vertex(dx, dy);
            CL_CHECK(e >= 0 && e < n);
            i128 best = (i128)dx * h[0].first + (i128)dy * h[0].second;
            for (const auto& p : h) best = std::max(best, (i128)dx * p.first + (i128)dy * p.second);
            CL_CHECK((i128)dx * h[e].first + (i128)dy * h[e].second == best);
            const P p = pick_pt();
            CL_CHECK(cp.locate(p.first, p.second) == brute_locate(h, p));
            cases += 2;
        }
        if (n < 3) {
            CL_CHECK(cp.intersect_line(0, 0, 1, 1).kind == ConvexLineHit::NONE);
            CL_CHECK(!cp.tangents(5 * R + 5, 0));
            ++cases;
            continue;
        }
        if (mode != 5)
            for (ll x = -R - 1; x <= R + 1; ++x)
                for (ll y = -R - 1; y <= R + 1; ++y) {
                    CL_CHECK(cp.locate(x, y) == brute_locate(h, P(x, y)));
                    ++cases;
                }
        // --- 直線との交わり
        for (int q = 0; q < 12; ++q) {
            P a = pick_pt(), b = pick_pt();
            if (q % 3 == 0) a = h[rnd(rng, 0, n - 1)], b = h[rnd(rng, 0, n - 1)];  // 頂点どうしを通る（辺・対角線・接線）
            if (a == b) b.first += 1;
            const ll dx = b.first - a.first, dy = b.second - a.second;
            std::vector<int> s(n);
            int pos = 0, neg = 0;
            for (int i = 0; i < n; ++i) {
                s[i] = sgn_i((i128)dx * (h[i].second - a.second) - (i128)dy * (h[i].first - a.first));
                pos += s[i] > 0, neg += s[i] < 0;
            }
            const ConvexLineHit r = cp.intersect_line(a.first, a.second, b.first, b.second);
            if (pos == n || neg == n) {
                CL_CHECK(r.kind == ConvexLineHit::NONE);
            } else if (pos == 0 || neg == 0) {
                int zc = 0, zi = -1;
                for (int i = 0; i < n; ++i)
                    if (s[i] == 0) ++zc, zi = i;
                if (zc == 1) {
                    CL_CHECK(r.kind == ConvexLineHit::TOUCH_VERTEX && r.e1 == zi && r.e2 == zi);
                    CL_CHECK(r.x1 == h[zi].first && r.y1 == h[zi].second);
                } else {
                    CL_CHECK(zc == 2);
                    int e = -1;
                    for (int i = 0; i < n; ++i)
                        if (s[i] == 0 && s[(i + 1) % n] == 0) e = i;
                    CL_CHECK(e >= 0 && r.kind == ConvexLineHit::TOUCH_EDGE && r.e1 == e && r.e2 == e);
                    CL_CHECK(r.x1 == h[e].first && r.x2 == h[(e + 1) % n].first && r.y2 == h[(e + 1) % n].second);
                }
            } else {
                CL_CHECK(r.kind == ConvexLineHit::CROSS);
                int up = -1, down = -1, cu = 0, cd = 0;
                for (int i = 0; i < n; ++i) {
                    const int j = (i + 1) % n;
                    if (s[i] < 0 && s[j] >= 0) up = i, ++cu;
                    if (s[i] > 0 && s[j] <= 0) down = i, ++cd;
                }
                CL_CHECK(cu == 1 && cd == 1 && r.e1 == up && r.e2 == down);
                for (int w = 0; w < 2; ++w) {
                    const int e = w ? down : up, f = (e + 1) % n;
                    const long double px = w ? r.x2 : r.x1, py = w ? r.y2 : r.y1;
                    // 直線の上にある
                    const long double sv = (long double)dx * (py - a.second) - (long double)dy * (px - a.first);
                    const long double sc = (std::fabs((long double)dx) + std::fabs((long double)dy)) * (std::fabs(px) + std::fabs(py) + std::fabs((long double)a.first) + std::fabs((long double)a.second) + 1);
                    CL_CHECK(std::fabs(sv) <= 1e-15L * sc);
                    // 辺の上にある（辺と平行でないので媒介変数で確かめる）
                    const long double ex = h[f].first - h[e].first, ey = h[f].second - h[e].second;
                    const long double tt = ((px - h[e].first) * ex + (py - h[e].second) * ey) / (ex * ex + ey * ey);
                    CL_CHECK(tt >= -1e-12L && tt <= 1 + 1e-12L);
                    CL_CHECK(std::fabs((px - h[e].first) * ey - (py - h[e].second) * ex) <= 1e-12L * (std::fabs(ex) + std::fabs(ey) + 1) * (std::fabs(px) + std::fabs(py) + 1e9L * (mode == 5)));
                }
            }
            ++cases;
        }
        // --- 接線
        for (int q = 0; q < 12; ++q) {
            const P p = (q % 3 == 0) ? P(h[rnd(rng, 0, n - 1)].first * 2 - h[rnd(rng, 0, n - 1)].first, h[rnd(rng, 0, n - 1)].second) : pick_pt();
            const int loc = brute_locate(h, p);
            const auto t = cp.tangents(p.first, p.second);
            if (loc != -1) {
                CL_CHECK(!t);
            } else {
                CL_CHECK(t.has_value());
                const int r = t->first, l = t->second;
                for (int i = 0; i < n; ++i) {
                    CL_CHECK(cr(p, h[r], h[i]) >= 0);
                    CL_CHECK(cr(p, h[l], h[i]) <= 0);
                }
            }
            ++cases;
        }
    }
    std::cout << "[geo_convex_line] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[geo_convex_line] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    std::vector<P> pts;
    for (int i = 0; i < N; ++i) {
        const long double th = (long double)(rng() % 1000000007ULL) / 1000000007.0L * 6.283185307179586L;
        pts.push_back({(ll)std::llround(1e9L * std::cos(th)), (ll)std::llround(1e9L * std::sin(th))});
    }
    const std::vector<P> h = brute_hull(pts);
    const ConvexPolygonQuery cp = make(h);
    const int Q = TEST_SCALE == 1 ? 20000 : 200000;
    const auto t0 = std::chrono::steady_clock::now();
    long long acc = 0;
    for (int i = 0; i < Q; ++i) {
        const ll x = rnd(rng, -1000000000, 1000000000), y = rnd(rng, -1000000000, 1000000000);
        acc += cp.extreme_vertex(x, y);
        acc += cp.locate(x, y);
        const auto r = cp.intersect_line(x, y, -y, x + 1);
        acc += r.kind + r.e1;
        const auto t = cp.tangents(2 * x, 2 * y);
        if (t) acc += t->first + t->second;
    }
    std::cout << "[geo_convex_line] benchmark: 頂点数 " << h.size() << " の凸多角形で 4 種の問い合わせを " << Q << " 回ずつ " << elapsed_ms(t0) << " ms  (check " << acc % 1000 << ")\n";
}

}  // namespace convline_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace convline_demo {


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
#define SHOW(expr, comment) convline_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    convline_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static std::string hit_s(const ConvexLineHit& r) {
    static const char* nm[] = {"NONE", "TOUCH_VERTEX", "TOUCH_EDGE", "CROSS"};
    return std::string(nm[r.kind]) + " e1=" + to_s(r.e1) + " e2=" + to_s(r.e2) + " p1=(" + to_s((double)r.x1) + ", " + to_s((double)r.y1) + ") p2=(" + to_s((double)r.x2) + ", " + to_s((double)r.y2) + ")";
}

static void demo() {
    banner("凸多角形と直線・接線・極値（geo_convex_line） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  ConvexPolygonQuery cp(vertices): size / extreme_vertex / locate / intersect_line / tangents\n";

    std::cout << "\n  多角形（反時計回り）: 頂点 0 (0,0)  1 (4,0)  2 (6,3)  3 (3,6)  4 (0,4)\n";
    const ConvexPolygonQuery cp({{0, 0}, {4, 0}, {6, 3}, {3, 6}, {0, 4}});

    api("【1】 extreme_vertex(dx, dy) / locate(x, y) / size()", "int / int / int", "内積が最大の頂点の番号 / 位置（−1 外・0 周・1 内部）/ 頂点数", "O(log N)");
    SHOW(cp.size(), "");
    SHOW(cp.extreme_vertex(1, 0), "x が最大の頂点 → 2 (6,3)");
    SHOW(cp.extreme_vertex(0, 1), "y が最大の頂点 → 3 (3,6)");
    SHOW(cp.extreme_vertex(-1, -1), "x + y が最小 → 0 (0,0)");
    SHOW(cp.locate(2, 2), "内部");
    SHOW(cp.locate(2, 0), "辺の上");
    SHOW(cp.locate(7, 3), "外");

    api("【2】 intersect_line(ax, ay, bx, by)", "ConvexLineHit", "2 点 a, b を通る直線との交わり方（NONE / TOUCH_VERTEX / TOUCH_EDGE / CROSS）と、交わる 2 辺・交点", "O(log N)");
    note("y = 2 の直線（(0,2) → (1,2)）: " + hit_s(cp.intersect_line(0, 2, 1, 2)));
    note("辺 2（頂点 2 → 3）に重なる x + y = 9（(9,0) → (0,9)）: " + hit_s(cp.intersect_line(9, 0, 0, 9)));
    note("下の辺に重なる y = 0（(0,0) → (1,0)）: " + hit_s(cp.intersect_line(0, 0, 1, 0)));
    note("頂点 3 だけに接する y = 6: " + hit_s(cp.intersect_line(0, 6, 1, 6)));
    note("離れた y = 9: " + hit_s(cp.intersect_line(0, 9, 1, 9)));

    api("【3】 tangents(px, py)", "optional<pair<int, int>>", "外の点から引く 2 本の接線の接点 {右の接点, 左の接点}（点が外でなければ nullopt）", "O(log N)");
    {
        const auto t = cp.tangents(10, 3);
        SHOW(t, "(10,3) から西を向いて、右（上側）の接点 3 (3,6)・左（下側）の接点 1 (4,0)");
        SHOW(cp.tangents(-3, 2), "左の外の点");
        SHOW(cp.tangents(2, 2), "内部の点は接線なし");
    }
}

}  // namespace convline_demo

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
    convline_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    convline_test::benchmark();    // 速度計測
    convline_demo::demo();         // 使い方デモ
    return 0;
}
