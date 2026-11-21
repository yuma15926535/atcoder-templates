// =============================================================================
//  円の反転・アポロニウスの円・アポロニウスの問題（実数の幾何：反転、距離比が一定の点の軌跡、3 つの円に接する円）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  実数（long double）の点・直線・円を自前で持つ。円による反転（中心 O・半径 R）、PA : PB = k : 1 となる点 P の軌跡、
//  3 つの円すべてに接する円（アポロニウスの問題）、3 点を通る円、2 点を通り半径 r の円
//    例: 「反転して円と直線の問題にする」「距離の比が一定の点の集合（アポロニウスの円）」「3 つの円に接する円」
//
//  機能一覧（Real = long double。直線は a x + b y = c（(a, b) は長さ 1）、円は {中心, 半径}）                     計算量
//    PointLD / LineLD / CircleLD / CircleOrLine   点 / 直線 / 円 / 「円または直線」（is_line が true なら line、false なら circle）
//    line_through_points(P, Q)                    2 点を通る直線（P == Q なら nullopt）                      O(1)
//    inversion_point(O, R, P)                     P の反転 O + R²/|OP|² · (P − O)（P == O なら nullopt）        O(1)
//    inversion_circle(O, R, C)                    円 C の反転像（O を通る円は直線、通らなければ円）→ CircleOrLine  O(1)
//    inversion_line(O, R, L)                      直線 L の反転像（O を通らない直線は O を通る円、通れば同じ直線）  O(1)
//    apollonius_locus(A, B, k)                    |PA| : |PB| = k : 1 となる P の軌跡（k = 1 は垂直二等分線の直線、
//                                                 それ以外は円）。A == B または k ≤ 0 なら nullopt                O(1)
//    circle_through_3_points(a, b, c)             3 点を通る円（一直線なら nullopt）                            O(1)
//    circles_through_2_points(a, b, r)            2 点を通る半径 r の円（0・1・2 個。a == b は空）               O(1)
//    apollonius_tangent_circles(c1, c2, c3)       3 つの円（半径 0 = 点も可）すべてに接する円（外接・内接どちらも）、最大 8 個  O(1)
//
//  注意: 比較は相対誤差 1e-12 程度（long double）。「O を通る」「一直線」「判別式が 0」の判定はこの誤差で行う。
//        apollonius_tangent_circles は、3 つの円の中心が一直線でも解く。ただし連立方程式が退化する（解が無数にある・
//        平行になる）ときは空を返す。得た円は条件を 1e-7 程度の誤差で確かめてから返す（接する 2 円がほとんど重なる
//        病的な入力では取りこぼすことがある）。inversion_line は直線の (a, b) が長さ 1 であること（line_through_points の結果なら満たす）
//  速さの目安: apollonius_tangent_circles を 2×10^5 回 約 0.55 秒、inversion_circle を 10^6 回 約 0.11 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    circex_test::random_test()  … 条件（反転の性質・距離比・接する・通る）を誤差 1e-6 で確かめる。3 つの円は「接する円を先に決めてから 3 つの円を作る」ので取りこぼしも検出
//    circex_test::benchmark()    … 速度計測
//    circex_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
struct PointLD {
    long double x = 0, y = 0;
    PointLD() = default;
    PointLD(long double x_, long double y_) : x(x_), y(y_) {}
    PointLD operator+(const PointLD& o) const { return PointLD(x + o.x, y + o.y); }
    PointLD operator-(const PointLD& o) const { return PointLD(x - o.x, y - o.y); }
    PointLD operator*(long double k) const { return PointLD(x * k, y * k); }
    PointLD operator/(long double k) const { return PointLD(x / k, y / k); }
};
struct LineLD {  // a x + b y = c（a² + b² = 1）
    long double a = 0, b = 0, c = 0;
    long double signed_dist(const PointLD& p) const { return a * p.x + b * p.y - c; }  // 符号つき距離（(a, b) の向きが正）
};
struct CircleLD {
    PointLD c;
    long double r = 0;
};
struct CircleOrLine {
    bool is_line = false;
    CircleLD circle;  // is_line == false のとき
    LineLD line;      // is_line == true のとき
};

namespace circex_internal {
using Real = long double;
inline Real dot(const PointLD& a, const PointLD& b) { return a.x * b.x + a.y * b.y; }
inline Real cross(const PointLD& a, const PointLD& b) { return a.x * b.y - a.y * b.x; }
inline Real norm2(const PointLD& a) { return dot(a, a); }
inline Real len(const PointLD& a) { return std::sqrt(norm2(a)); }
struct V3 {
    Real x, y, z;
};
inline V3 cross3(const V3& a, const V3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline Real dot3(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 mul3(const V3& a, Real k) { return {a.x * k, a.y * k, a.z * k}; }
inline V3 add3(const V3& a, const V3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
// A t² + B t + C = 0 の実数解（重解・誤差で判別式が負になりかけたものは 1 つにまとめる）
inline int solve_quadratic(Real A, Real B, Real C, Real* t) {
    if (std::fabs(A) <= 1e-12L) {
        if (std::fabs(B) <= 1e-12L) return 0;
        t[0] = -C / B;
        return 1;
    }
    const Real disc = B * B - 4 * A * C, sc = B * B + std::fabs(4 * A * C);
    if (disc < -1e-12L * sc) return 0;
    if (disc <= 1e-12L * sc) {
        t[0] = -B / (2 * A);
        return 1;
    }
    const Real q = -(B + (B >= 0 ? 1 : -1) * std::sqrt(disc)) / 2;
    t[0] = q / A;
    t[1] = C / q;
    return 2;
}
}  // namespace circex_internal

inline std::optional<LineLD> line_through_points(const PointLD& p, const PointLD& q) {
    const PointLD d = q - p;
    const long double l = circex_internal::len(d);
    if (l == 0) return std::nullopt;
    LineLD r;
    r.a = -d.y / l, r.b = d.x / l;
    r.c = r.a * p.x + r.b * p.y;
    return r;
}

inline std::optional<PointLD> inversion_point(const PointLD& o, long double R, const PointLD& p) {
    const PointLD v = p - o;
    const long double d2 = circex_internal::norm2(v);
    if (d2 == 0) return std::nullopt;
    return o + v * (R * R / d2);
}

inline CircleOrLine inversion_circle(const PointLD& o, long double R, const CircleLD& C) {
    using namespace circex_internal;
    const PointLD v = C.c - o;
    const long double d2 = norm2(v), r2 = C.r * C.r;
    CircleOrLine res;
    if (std::fabs(d2 - r2) <= 1e-12L * (d2 + r2)) {  // O を通る → 直線（O から最も遠い点の反転像を通り OC に垂直）
        const PointLD n = v / std::sqrt(d2);
        res.is_line = true;
        res.line.a = n.x, res.line.b = n.y;
        res.line.c = n.x * o.x + n.y * o.y + R * R / (2 * C.r);
    } else {
        const long double k = R * R / (d2 - r2);
        res.circle.c = o + v * k;
        res.circle.r = std::fabs(k) * C.r;
    }
    return res;
}

inline CircleOrLine inversion_line(const PointLD& o, long double R, const LineLD& L) {
    CircleOrLine res;
    const long double h = L.signed_dist(o);
    if (std::fabs(h) <= 1e-12L * (1 + std::fabs(o.x) + std::fabs(o.y) + std::fabs(L.c))) {  // O を通る直線はそのまま
        res.is_line = true;
        res.line = L;
        return res;
    }
    res.circle.c = o - PointLD(L.a, L.b) * (R * R / (2 * h));
    res.circle.r = R * R / (2 * std::fabs(h));
    return res;
}

inline std::optional<CircleOrLine> apollonius_locus(const PointLD& A, const PointLD& B, long double k) {
    using namespace circex_internal;
    const long double ab = len(B - A);
    if (ab == 0 || !(k > 0)) return std::nullopt;
    CircleOrLine res;
    if (std::fabs(k - 1) <= 1e-12L) {  // 垂直二等分線
        const PointLD n = (B - A) / ab, m = (A + B) / 2;
        res.is_line = true;
        res.line.a = n.x, res.line.b = n.y, res.line.c = dot(n, m);
        return res;
    }
    const long double k2 = k * k;
    res.circle.c = (A - B * k2) / (1 - k2);
    res.circle.r = k * ab / std::fabs(1 - k2);
    return res;
}

inline std::optional<CircleLD> circle_through_3_points(const PointLD& a, const PointLD& b, const PointLD& c) {
    using namespace circex_internal;
    const PointLD p = b - a, q = c - a;
    const long double cr = cross(p, q);
    if (std::fabs(cr) <= 1e-12L * len(p) * len(q)) return std::nullopt;
    const long double pp = norm2(p), qq = norm2(q), D = 2 * cr;
    const PointLD u((q.y * pp - p.y * qq) / D, (p.x * qq - q.x * pp) / D);
    CircleLD r;
    r.c = a + u, r.r = len(u);
    return r;
}

inline std::vector<CircleLD> circles_through_2_points(const PointLD& a, const PointLD& b, long double r) {
    using namespace circex_internal;
    std::vector<CircleLD> res;
    const long double ab = len(b - a);
    if (ab == 0 || !(r > 0)) return res;
    const long double h2 = r * r - ab * ab / 4;
    if (h2 < -1e-12L * r * r) return res;
    const PointLD m = (a + b) / 2, n = PointLD(-(b - a).y, (b - a).x) / ab;
    if (h2 <= 1e-12L * r * r) {
        res.push_back({m, r});
        return res;
    }
    const long double h = std::sqrt(h2);
    res.push_back({m + n * h, r});
    res.push_back({m - n * h, r});
    return res;
}

inline std::vector<CircleLD> apollonius_tangent_circles(const CircleLD& c1, const CircleLD& c2, const CircleLD& c3) {
    using namespace circex_internal;
    // 未知数 (x, y, r)。|P − Ci| = r + si·ri（s1 = +1 に固定、r は負でもよい）。式 2, 3 から式 1 を引くと平面 2 枚 → 直線 u0 + t w
    std::vector<CircleLD> res;
    const CircleLD* cs[3] = {&c1, &c2, &c3};
    const long double base = c1.c.x * c1.c.x + c1.c.y * c1.c.y - c1.r * c1.r;
    for (int sg = 0; sg < 4; ++sg) {
        const long double s2 = (sg & 1) ? -1 : 1, s3 = (sg & 2) ? -1 : 1;
        V3 n[2];
        long double rhs[2];
        for (int i = 0; i < 2; ++i) {
            const CircleLD& c = *cs[i + 1];
            const long double s = i == 0 ? s2 : s3;
            n[i] = {2 * (c.c.x - c1.c.x), 2 * (c.c.y - c1.c.y), 2 * (s * c.r - c1.r)};
            rhs[i] = (c.c.x * c.c.x + c.c.y * c.c.y - c.r * c.r) - base;
        }
        const V3 v = cross3(n[0], n[1]);
        const long double vv = dot3(v, v), sc = dot3(n[0], n[0]) * dot3(n[1], n[1]);
        if (vv <= 1e-24L * sc) continue;
        const V3 u0 = mul3(add3(mul3(cross3(n[1], v), rhs[0]), mul3(cross3(v, n[0]), rhs[1])), 1 / vv);
        const V3 w = mul3(v, 1 / std::sqrt(vv));
        const long double ex = u0.x - c1.c.x, ey = u0.y - c1.c.y, er = u0.z + c1.r;
        long double t[2];
        const int cnt = solve_quadratic(w.x * w.x + w.y * w.y - w.z * w.z, 2 * (ex * w.x + ey * w.y - er * w.z),
                                        ex * ex + ey * ey - er * er, t);
        for (int q = 0; q < cnt; ++q) {
            const V3 u = add3(u0, mul3(w, t[q]));
            CircleLD cand;
            cand.c = PointLD(u.x, u.y);
            cand.r = std::fabs(u.z);
            if (!(cand.r > 1e-12L)) continue;
            bool ok = true;
            for (int i = 0; i < 3 && ok; ++i) {
                const long double d = len(cand.c - cs[i]->c);
                const long double tol = 1e-7L * (1 + d + cand.r + cs[i]->r);
                ok = std::fabs(d - (cand.r + cs[i]->r)) <= tol || std::fabs(d - std::fabs(cand.r - cs[i]->r)) <= tol;
            }
            for (const CircleLD& o : res)
                if (ok && len(o.c - cand.c) <= 1e-9L * (1 + std::fabs(o.c.x) + std::fabs(o.c.y) + o.r) &&
                    std::fabs(o.r - cand.r) <= 1e-9L * (1 + o.r))
                    ok = false;
            if (ok) res.push_back(cand);
        }
    }
    return res;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace circex_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define CE_CHECK(...)                                                                                     \
    do {                                                                                                  \
        if (!(__VA_ARGS__)) {                                                                             \
            std::cerr << "[geo_circle_extra] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

using ld = long double;
static const ld TOL = 1e-6L;
static bool near(ld a, ld b, ld scale = 0) { return std::fabs(a - b) <= TOL * (1 + std::fabs(a) + std::fabs(b) + scale); }
static ld dist(const PointLD& a, const PointLD& b) { return std::hypot(a.x - b.x, a.y - b.y); }
static PointLD rpt(std::mt19937_64& rng, int R) { return PointLD((ld)rnd(rng, -R, R), (ld)rnd(rng, -R, R)); }
static PointLD on_circle(const CircleLD& c, ld th) { return PointLD(c.c.x + c.r * std::cos(th), c.c.y + c.r * std::sin(th)); }
// 点 p が「円または直線」の上にあるか
static bool on_shape(const CircleOrLine& s, const PointLD& p) {
    if (s.is_line) return near(s.line.signed_dist(p), 0, std::fabs(p.x) + std::fabs(p.y));
    return near(dist(p, s.circle.c), s.circle.r, std::fabs(s.circle.c.x) + std::fabs(s.circle.c.y));
}
static bool tangent_ok(const CircleLD& t, const CircleLD& c) {
    const ld d = dist(t.c, c.c);
    return near(d, t.r + c.r, d) || near(d, std::fabs(t.r - c.r), d);
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const ld PI = 3.14159265358979323846264338327950288L;
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        // --- 点の反転
        {
            const PointLD o = rpt(rng, 10), p = rpt(rng, 10);
            const ld R = (ld)rnd(rng, 1, 9);
            const auto q = inversion_point(o, R, p);
            if (dist(o, p) == 0) {
                CE_CHECK(!q);
            } else {
                CE_CHECK(q.has_value());
                CE_CHECK(near(dist(o, p) * dist(o, *q), R * R));
                const PointLD a = p - o, b = *q - o;
                CE_CHECK(near(a.x * b.y - a.y * b.x, 0, std::fabs(a.x * b.x + a.y * b.y)) && a.x * b.x + a.y * b.y > 0);
                const auto back = inversion_point(o, R, *q);
                CE_CHECK(back && near(back->x, p.x) && near(back->y, p.y));
            }
            ++cases;
        }
        // --- 円の反転（O を通る場合も）
        {
            CircleLD c{rpt(rng, 10), (ld)rnd(rng, 1, 9)};
            PointLD o = rpt(rng, 10);
            if (it % 3 == 0) o = on_circle(c, (ld)rnd(rng, 0, 1000) * 2 * PI / 1000);
            const bool through = std::fabs(dist(o, c.c) - c.r) <= 1e-9L;
            const ld R = (ld)rnd(rng, 1, 9);
            const CircleOrLine s = inversion_circle(o, R, c);
            CE_CHECK(s.is_line == through);
            for (int k = 0; k < 8; ++k) {
                const PointLD q = on_circle(c, (ld)rnd(rng, 0, 1000) * 2 * PI / 1000);
                if (dist(q, o) < 1e-3L) continue;
                CE_CHECK(on_shape(s, *inversion_point(o, R, q)));
                ++cases;
            }
            // 反転を 2 回すると元に戻る
            if (s.is_line) {
                const CircleOrLine b = inversion_line(o, R, s.line);
                CE_CHECK(!b.is_line && near(b.circle.r, c.r) && near(b.circle.c.x, c.c.x) && near(b.circle.c.y, c.c.y));
            } else {
                const CircleOrLine b = inversion_circle(o, R, s.circle);
                CE_CHECK(!b.is_line && near(b.circle.r, c.r) && near(b.circle.c.x, c.c.x) && near(b.circle.c.y, c.c.y));
            }
            cases += 2;
        }
        // --- 直線の反転
        {
            PointLD p = rpt(rng, 10), q = rpt(rng, 10);
            const auto l = line_through_points(p, q);
            if (dist(p, q) == 0) {
                CE_CHECK(!l);
            } else {
                CE_CHECK(l.has_value());
                CE_CHECK(near(l->signed_dist(p), 0, 20) && near(l->signed_dist(q), 0, 20) && near(l->a * l->a + l->b * l->b, 1));
                const bool through = it % 3 == 0;
                const PointLD o = through ? p + (q - p) * (ld)rnd(rng, -5, 5) : rpt(rng, 10);
                const ld R = (ld)rnd(rng, 1, 9);
                const CircleOrLine s = inversion_line(o, R, *l);
                const bool really_through = near(l->signed_dist(o), 0, 20);
                CE_CHECK(s.is_line == really_through);
                for (int k = 0; k < 8; ++k) {
                    const PointLD x = p + (q - p) * (ld)(rnd(rng, -20, 20) / 4.0);
                    if (dist(x, o) < 1e-3L) continue;
                    CE_CHECK(on_shape(s, *inversion_point(o, R, x)));
                    ++cases;
                }
                if (!s.is_line) {  // 円 → 直線に戻る
                    const CircleOrLine b = inversion_circle(o, R, s.circle);
                    CE_CHECK(b.is_line && near(std::fabs(b.line.signed_dist(p)), 0, 20));
                    ++cases;
                }
            }
        }
        // --- アポロニウスの円
        {
            const PointLD a = rpt(rng, 10), b = rpt(rng, 10);
            static const ld ks[] = {1.0L, 0.5L, 2.0L, 3.0L, 0.25L, 1.5L, 0.9L, 10.0L};
            const ld k = ks[rnd(rng, 0, 7)];
            const auto s = apollonius_locus(a, b, k);
            if (dist(a, b) == 0) {
                CE_CHECK(!s);
            } else {
                CE_CHECK(s.has_value() && s->is_line == (k == 1.0L));
                for (int j = 0; j < 12; ++j) {
                    PointLD p;
                    if (s->is_line) {
                        const PointLD m = (a + b) / 2, d = PointLD(-(b - a).y, (b - a).x);
                        p = m + d * (ld)(rnd(rng, -30, 30) / 7.0);
                    } else {
                        p = on_circle(s->circle, (ld)rnd(rng, 0, 1000) * 2 * PI / 1000);
                    }
                    CE_CHECK(near(dist(p, a), k * dist(p, b), std::fabs(p.x) + std::fabs(p.y)));
                    ++cases;
                }
            }
            CE_CHECK(!apollonius_locus(a, b + PointLD(1, 0), 0) && !apollonius_locus(a, b + PointLD(1, 0), -1));
            ++cases;
        }
        // --- 3 点を通る円・2 点を通り半径 r の円
        {
            const PointLD a = rpt(rng, 10), b = rpt(rng, 10), c = rpt(rng, 10);
            const auto s = circle_through_3_points(a, b, c);
            const ld cr = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            CE_CHECK(s.has_value() == (cr != 0));
            if (s) CE_CHECK(near(dist(s->c, a), s->r, 20) && near(dist(s->c, b), s->r, 20) && near(dist(s->c, c), s->r, 20));
            const ld r = (ld)rnd(rng, 1, 12) / 2;
            const auto v = circles_through_2_points(a, b, r);
            const ld d = dist(a, b);
            const size_t ex = d == 0 ? 0 : (d > 2 * r + 1e-9L ? 0 : (std::fabs(d - 2 * r) <= 1e-9L ? 1 : 2));
            CE_CHECK(v.size() == ex);
            for (const auto& cc : v) CE_CHECK(near(dist(cc.c, a), r, 20) && near(dist(cc.c, b), r, 20) && cc.r == r);
            if (v.size() == 2) CE_CHECK(dist(v[0].c, v[1].c) > 1e-9L);
            cases += 3;
        }
        // --- アポロニウスの問題：接する円を先に決めて 3 つの円を作る → 求めた円の中にあるはず
        {
            const CircleLD T{rpt(rng, 10), (ld)rnd(rng, 1, 8)};
            CircleLD cs[3];
            bool ok = true;
            for (int i = 0; i < 3 && ok; ++i) {
                const PointLD p = rpt(rng, 25);
                const ld D = dist(p, T.c);
                std::vector<ld> opts;
                if (D - T.r > 0.5L) opts.push_back(D - T.r);  // 外接
                if (D + T.r > 0.5L) opts.push_back(D + T.r);  // T が中に入る
                if (T.r - D > 0.5L) opts.push_back(T.r - D);  // 内側に入る
                if (opts.empty()) {
                    ok = false;
                    break;
                }
                cs[i] = {p, opts[rnd(rng, 0, (long long)opts.size() - 1)]};
            }
            if (ok) {
                const ld cr = (cs[1].c.x - cs[0].c.x) * (cs[2].c.y - cs[0].c.y) - (cs[1].c.y - cs[0].c.y) * (cs[2].c.x - cs[0].c.x);
                if (cr != 0) {
                    const auto res = apollonius_tangent_circles(cs[0], cs[1], cs[2]);
                    CE_CHECK(res.size() <= 8);
                    bool found = false;
                    for (const auto& t : res) {
                        for (int i = 0; i < 3; ++i) CE_CHECK(tangent_ok(t, cs[i]));
                        if (near(t.r, T.r, 5) && dist(t.c, T.c) <= TOL * 50) found = true;
                    }
                    CE_CHECK(found);
                    cases += 2;
                }
            }
        }
        // --- ふつうの 3 つの円（解の個数だけは 0〜8、すべて条件を満たす）・点（半径 0）
        {
            CircleLD cs[3];
            for (auto& c : cs) c = {rpt(rng, 15), (ld)rnd(rng, 0, 6)};
            const auto res = apollonius_tangent_circles(cs[0], cs[1], cs[2]);
            CE_CHECK(res.size() <= 8);
            for (const auto& t : res) {
                CE_CHECK(t.r > 0);
                for (int i = 0; i < 3; ++i) CE_CHECK(tangent_ok(t, cs[i]));
            }
            ++cases;
        }
    }
    std::cout << "[geo_circle_extra] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[geo_circle_extra] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 2000 : 200000;
    {
        const auto t0 = std::chrono::steady_clock::now();
        long long acc = 0;
        for (int i = 0; i < N; ++i) {
            const CircleLD a{rpt(rng, 1000), (ld)rnd(rng, 1, 100)}, b{rpt(rng, 1000), (ld)rnd(rng, 1, 100)}, c{rpt(rng, 1000), (ld)rnd(rng, 1, 100)};
            acc += (long long)apollonius_tangent_circles(a, b, c).size();
        }
        std::cout << "[geo_circle_extra] benchmark: apollonius_tangent_circles を " << N << " 回 " << elapsed_ms(t0) << " ms  (check " << acc % 1000 << ")\n";
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        ld acc = 0;
        for (int i = 0; i < N * 5; ++i) {
            const CircleLD a{rpt(rng, 1000), (ld)rnd(rng, 1, 100)};
            const CircleOrLine s = inversion_circle(rpt(rng, 1000), (ld)rnd(rng, 1, 100), a);
            acc += s.is_line ? s.line.c : s.circle.r;
        }
        std::cout << "[geo_circle_extra] benchmark: inversion_circle を " << N * 5 << " 回 " << elapsed_ms(t0) << " ms  (check " << (long long)acc % 1000 << ")\n";
    }
}

}  // namespace circex_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace circex_demo {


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
#define SHOW(expr, comment) circex_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    circex_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static std::string cs(const CircleLD& c) { return "円 中心 (" + to_s((double)c.c.x) + ", " + to_s((double)c.c.y) + ") 半径 " + to_s((double)c.r); }
static std::string cs(const CircleOrLine& s) {
    if (s.is_line) return "直線 " + to_s((double)s.line.a) + " x + " + to_s((double)s.line.b) + " y = " + to_s((double)s.line.c);
    return cs(s.circle);
}

static void demo() {
    banner("円の反転・アポロニウスの円（geo_circle_extra） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  PointLD / LineLD / CircleLD / CircleOrLine\n"
              << "  line_through_points / inversion_point / inversion_circle / inversion_line / apollonius_locus\n"
              << "  circle_through_3_points / circles_through_2_points / apollonius_tangent_circles\n";

    api("【1】 line_through_points(P, Q) / inversion_point(O, R, P)", "optional<LineLD> / optional<PointLD>", "2 点を通る直線 / 中心 O 半径 R の円による P の反転", "O(1)");
    {
        const auto l = line_through_points(PointLD(0, 0), PointLD(1, 1));
        note("(0,0) と (1,1) を通る直線 = " + cs(CircleOrLine{true, {}, *l}));
        const auto q = inversion_point(PointLD(0, 0), 2, PointLD(1, 0));
        note("O = (0,0), R = 2 で (1,0) を反転 = (" + to_s((double)q->x) + ", " + to_s((double)q->y) + ")   // 距離の積が R² = 4");
        note(std::string("P == O のとき ") + (inversion_point(PointLD(0, 0), 2, PointLD(0, 0)) ? "値あり" : "nullopt"));
    }
    api("【2】 inversion_circle(O, R, C) / inversion_line(O, R, L)", "CircleOrLine", "円 / 直線の反転像（O を通る円は直線に、O を通らない直線は円に）", "O(1)");
    {
        const CircleLD c{PointLD(3, 0), 1};
        note("円 (中心 (3,0) 半径 1) を O = 原点 R = 2 で反転 → " + cs(inversion_circle(PointLD(0, 0), 2, c)));
        const CircleLD c2{PointLD(1, 0), 1};
        note("O を通る円 (中心 (1,0) 半径 1) → " + cs(inversion_circle(PointLD(0, 0), 2, c2)));
        const auto l = *line_through_points(PointLD(2, -1), PointLD(2, 1));
        note("直線 x = 2 → " + cs(inversion_line(PointLD(0, 0), 2, l)));
        const auto l0 = *line_through_points(PointLD(0, 0), PointLD(1, 1));
        note("O を通る直線は同じ直線 → " + cs(inversion_line(PointLD(0, 0), 2, l0)));
    }
    api("【3】 apollonius_locus(A, B, k)", "optional<CircleOrLine>", "|PA| : |PB| = k : 1 となる点 P の軌跡（k = 1 は直線、それ以外は円）", "O(1)");
    note("A = (0,0), B = (3,0), k = 2 → " + cs(*apollonius_locus(PointLD(0, 0), PointLD(3, 0), 2)));
    note("k = 1 → " + cs(*apollonius_locus(PointLD(0, 0), PointLD(3, 0), 1)));
    note(std::string("k ≤ 0 や A == B は ") + (apollonius_locus(PointLD(0, 0), PointLD(3, 0), 0) ? "値あり" : "nullopt"));

    api("【4】 circle_through_3_points(a, b, c) / circles_through_2_points(a, b, r)", "optional<CircleLD> / vector<CircleLD>", "3 点を通る円 / 2 点を通る半径 r の円（0・1・2 個）", "O(1)");
    note("(0,0) (4,0) (0,3) を通る円 → " + cs(*circle_through_3_points(PointLD(0, 0), PointLD(4, 0), PointLD(0, 3))));
    note(std::string("一直線の 3 点 → ") + (circle_through_3_points(PointLD(0, 0), PointLD(1, 1), PointLD(2, 2)) ? "値あり" : "nullopt"));
    for (const auto& c : circles_through_2_points(PointLD(0, 0), PointLD(2, 0), 5.0L / 3)) note("(0,0) (2,0) を通る半径 5/3 → " + cs(c));
    note("半径が小さすぎると " + to_s(circles_through_2_points(PointLD(0, 0), PointLD(2, 0), 0.5L).size()) + " 個");

    api("【5】 apollonius_tangent_circles(c1, c2, c3)", "vector<CircleLD>", "3 つの円すべてに接する円（外接・内接どちらも）。最大 8 個", "O(1)");
    {
        const CircleLD a{PointLD(0, 0), 1}, b{PointLD(4, 0), 1}, c{PointLD(2, 3), 1};
        const auto v = apollonius_tangent_circles(a, b, c);
        note("半径 1 の 3 つの円 (0,0) (4,0) (2,3) に接する円は " + to_s(v.size()) + " 個");
        for (const auto& t : v) note("  " + cs(t));
    }
}

}  // namespace circex_demo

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
    circex_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    circex_test::benchmark();    // 速度計測
    circex_demo::demo();         // 使い方デモ
    return 0;
}
