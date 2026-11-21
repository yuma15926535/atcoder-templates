// =============================================================================
//  動的凸包（点を 1 つずつ追加しながら、凸包・面積の 2 倍・点が内部にあるか を答える）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  点を追加するだけ（削除なし）の凸包。上側の凸包と下側の凸包を std::map（x → y）で持ち、
//  追加のたびに近くの頂点だけを見て直す。整数座標 long long（|x|, |y| ≤ 10^9）、外積は __int128 で厳密
//    例: 「点が 1 つずつ追加され、そのつど凸包の面積を答える」「新しい点が今までの点の凸包の中か判定してから追加する」
//
//  機能一覧（座標は long long）                                                               計算量
//    DynamicHull h                        空の凸包
//    h.add(x, y) / h.add(HullPoint)       点を追加。凸包が変わったら true（内部・辺の上・同じ点なら false）  ならし O(log N)
//    h.locate(x, y)                       凸包に対する位置：−1 外 / 0 周（辺・頂点）上 / 1 内部（空なら −1）   O(log N)
//    h.contains(x, y)                     凸包の内部か周の上か（locate ≥ 0）                              O(log N)
//    h.contains_strict(x, y)              凸包の内部（周の上は含まない。locate == 1）                       O(log N)
//    h.vertices()                         凸包の頂点列（反時計回り。(x, y) が最小の頂点から。一直線の点は含まない）  O(H)
//    h.upper_vertices() / lower_vertices()  上側 / 下側の凸包（x の小さい順。端点を含む）                     O(H)
//    h.area2()                            凸包の面積の 2 倍（long long。|座標| ≤ 10^9 なら収まる）            O(1)
//    h.size() / h.count() / h.empty()     凸包の頂点数 / 追加した点の数（重複も数える）/ 点が 1 つもないか      O(1)
//
//  注意: 頂点は「角」だけ（辺の上の点は頂点にしない）。1 点だけなら頂点 1 つ、全部一直線なら両端の 2 点
//        同じ x の点は上側と下側で別々に持つので、縦線の上に点が並ぶ場合も正しい。H は凸包の頂点数
//  速さの目安: N = 2×10^5 の一様乱数の点で add と contains を N 回ずつ 約 0.06 秒、円周上の点（H ≈ 14 万）の add 2×10^5 回 約 0.9 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dynhull_test::random_test()  … 追加のたびに毎回作り直す静的な凸包・三角形に含まれるかの全探索と突き合わせ
//    dynhull_test::benchmark()    … 速度計測
//    dynhull_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct HullPoint {
    long long x = 0, y = 0;
    bool operator==(const HullPoint& o) const { return x == o.x && y == o.y; }
    bool operator!=(const HullPoint& o) const { return !(*this == o); }
};

namespace dynhull_internal {
using i128 = __int128;
using Map = std::map<long long, long long>;
// 上側の凸包（x → y）。下側は y の符号を反転して同じ構造で持つ
struct Chain {
    Map m;
    i128 trap = 0;  // Σ (x_{k+1} − x_k)(y_k + y_{k+1})（面積の 2 倍の計算用）
    static i128 edge(const std::pair<const long long, long long>& a, const std::pair<const long long, long long>& b) {
        return (i128)(b.first - a.first) * (a.second + b.second);
    }
    static i128 cross(const std::pair<const long long, long long>& a, const std::pair<const long long, long long>& b,
                      const std::pair<const long long, long long>& c) {
        return (i128)(b.first - a.first) * (c.second - a.second) - (i128)(b.second - a.second) * (c.first - a.first);
    }
    // −1 外（鎖より上・x の範囲外）/ 0 鎖の上・両端の x の縦線上 / 1 鎖より真下（x は両端の間）
    int state(long long x, long long y) const {
        if (m.empty()) return -1;
        auto it = m.lower_bound(x);
        if (it == m.end()) return -1;
        if (it->first == x) {
            if (y > it->second) return -1;
            if (y == it->second) return 0;
            return (it == m.begin() || std::next(it) == m.end()) ? 0 : 1;
        }
        if (it == m.begin()) return -1;
        auto pv = std::prev(it);
        const std::pair<const long long, long long> p(x, y);
        const i128 c = cross(*pv, *it, p);
        return c > 0 ? -1 : (c == 0 ? 0 : 1);
    }
    Map::iterator erase_at(Map::iterator it) {
        auto nx = std::next(it);
        const bool hl = it != m.begin(), hr = nx != m.end();
        if (hl && hr) {
            auto pv = std::prev(it);
            trap += edge(*pv, *nx) - edge(*pv, *it) - edge(*it, *nx);
        } else if (hl) {
            trap -= edge(*std::prev(it), *it);
        } else if (hr) {
            trap -= edge(*it, *nx);
        }
        return m.erase(it);
    }
    bool add(long long x, long long y) {
        if (state(x, y) >= 0) return false;
        auto it = m.lower_bound(x);
        if (it != m.end() && it->first == x) it = erase_at(it);
        const std::pair<const long long, long long> p(x, y);
        const bool hl = it != m.begin(), hr = it != m.end();
        if (hl && hr) {
            auto pv = std::prev(it);
            trap += edge(*pv, p) + edge(p, *it) - edge(*pv, *it);
        } else if (hl) {
            trap += edge(*std::prev(it), p);
        } else if (hr) {
            trap += edge(p, *it);
        }
        auto cur = m.emplace_hint(it, x, y);
        while (true) {  // 右側の不要な頂点を消す
            auto n1 = std::next(cur);
            if (n1 == m.end()) break;
            auto n2 = std::next(n1);
            if (n2 == m.end() || cross(*cur, *n1, *n2) < 0) break;
            erase_at(n1);
        }
        while (cur != m.begin()) {  // 左側
            auto p1 = std::prev(cur);
            if (p1 == m.begin()) break;
            auto p2 = std::prev(p1);
            if (cross(*p2, *p1, *cur) < 0) break;
            erase_at(p1);
        }
        return true;
    }
};
}  // namespace dynhull_internal

struct DynamicHull {
    bool add(long long x, long long y) {
        ++cnt_;
        const bool a = up_.add(x, y), b = lo_.add(x, -y);
        return a || b;
    }
    bool add(const HullPoint& p) { return add(p.x, p.y); }
    int locate(long long x, long long y) const { return std::min(up_.state(x, y), lo_.state(x, -y)); }
    bool contains(long long x, long long y) const { return locate(x, y) >= 0; }
    bool contains_strict(long long x, long long y) const { return locate(x, y) == 1; }
    std::vector<HullPoint> upper_vertices() const {
        std::vector<HullPoint> r;
        r.reserve(up_.m.size());
        for (const auto& kv : up_.m) r.push_back({kv.first, kv.second});
        return r;
    }
    std::vector<HullPoint> lower_vertices() const {
        std::vector<HullPoint> r;
        r.reserve(lo_.m.size());
        for (const auto& kv : lo_.m) r.push_back({kv.first, -kv.second});
        return r;
    }
    std::vector<HullPoint> vertices() const {
        std::vector<HullPoint> r = lower_vertices();
        if (r.empty()) return r;
        const std::vector<HullPoint> u = upper_vertices();
        const HullPoint front = r.front();
        for (int k = (int)u.size() - 1; k >= 0; --k) {
            const HullPoint& p = u[k];
            if (k == (int)u.size() - 1 && p == r.back()) continue;
            if (k == 0 && p == front) continue;
            r.push_back(p);
        }
        return r;
    }
    long long area2() const { return (long long)(up_.trap + lo_.trap); }
    int size() const {
        if (up_.m.empty()) return 0;
        const auto uf = *up_.m.begin(), lf = *lo_.m.begin();
        const auto ul = *up_.m.rbegin(), ll_ = *lo_.m.rbegin();
        const bool f = uf.first == lf.first && uf.second == -lf.second;
        const bool l = ul.first == ll_.first && ul.second == -ll_.second;
        if (up_.m.size() == 1 && lo_.m.size() == 1 && f) return 1;
        return (int)(up_.m.size() + lo_.m.size()) - (f ? 1 : 0) - (l ? 1 : 0);
    }
    long long count() const { return cnt_; }
    bool empty() const { return up_.m.empty(); }

   private:
    dynhull_internal::Chain up_, lo_;
    long long cnt_ = 0;
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dynhull_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DH_CHECK(...)                                                                                    \
    do {                                                                                                 \
        if (!(__VA_ARGS__)) {                                                                            \
            std::cerr << "[geo_dynamic_hull] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
// 愚直：毎回作り直す静的な凸包（monotone chain。反時計回り・一直線の点なし・最小の点から）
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
static ll brute_area2(const std::vector<P>& h) {
    i128 s = 0;
    for (size_t i = 0; i < h.size(); ++i) {
        const P &a = h[i], &b = h[(i + 1) % h.size()];
        s += (i128)a.first * b.second - (i128)a.second * b.first;
    }
    return (ll)s;
}
// 閉じた（退化してもよい）三角形 abc に p が入るか
static bool in_tri(const P& a, const P& b, const P& c, const P& p) {
    const i128 ar = cr(a, b, c);
    if (ar != 0) {
        const i128 d1 = cr(a, b, p), d2 = cr(b, c, p), d3 = cr(c, a, p);
        return ar > 0 ? (d1 >= 0 && d2 >= 0 && d3 >= 0) : (d1 <= 0 && d2 <= 0 && d3 <= 0);
    }
    const P q[3] = {a, b, c};
    i128 best = -1;
    int u = 0, w = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const i128 dx = q[i].first - q[j].first, dy = q[i].second - q[j].second;
            if (dx * dx + dy * dy > best) best = dx * dx + dy * dy, u = i, w = j;
        }
    if (best == 0) return p == a;
    if (cr(q[u], q[w], p) != 0) return false;
    const i128 dt = (i128)(p.first - q[u].first) * (q[w].first - q[u].first) + (i128)(p.second - q[u].second) * (q[w].second - q[u].second);
    return dt >= 0 && dt <= best;
}
// 愚直：−1 外 / 0 周の上 / 1 内部（カラテオドリの定理：凸包に入る ⇔ どれか 3 点（重複可）の三角形に入る）
static int brute_locate(const std::vector<P>& s, const P& p) {
    const int n = (int)s.size();
    bool inside = false;
    for (int i = 0; i < n && !inside; ++i)
        for (int j = i; j < n && !inside; ++j)
            for (int k = j; k < n && !inside; ++k) inside = in_tri(s[i], s[j], s[k], p);
    if (!inside) return -1;
    bool degenerate = true;
    for (int i = 0; i < n && degenerate; ++i)
        for (int j = i + 1; j < n && degenerate; ++j)
            for (int k = j + 1; k < n && degenerate; ++k) degenerate = cr(s[i], s[j], s[k]) == 0;
    if (degenerate) return 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (s[i] == s[j] || cr(s[i], s[j], p) != 0) continue;
            bool ok = true;
            for (int k = 0; k < n && ok; ++k) ok = cr(s[i], s[j], s[k]) >= 0;
            if (ok) return 0;
        }
    return 1;
}
static std::vector<P> to_p(const std::vector<HullPoint>& v) {
    std::vector<P> r;
    for (const auto& p : v) r.push_back({p.x, p.y});
    return r;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        static const int Rs[] = {1, 2, 3, 5, 8};
        const bool big = it % 10 == 9;
        const ll R = big ? 1000000000LL : Rs[rnd(rng, 0, 4)];
        const int n = (int)rnd(rng, 1, 12);
        DynamicHull h;
        DH_CHECK(h.empty() && h.size() == 0 && h.locate(0, 0) == -1 && h.area2() == 0 && h.vertices().empty());
        std::vector<P> pts, prev;
        for (int step = 0; step < n; ++step) {
            P p(rnd(rng, -R, R), rnd(rng, -R, R));
            if (!big && !pts.empty() && rnd(rng, 0, 4) == 0) p = pts[rnd(rng, 0, (ll)pts.size() - 1)];  // 重複
            const bool changed = (it % 2 == 0) ? h.add(p.first, p.second) : h.add(HullPoint{p.first, p.second});
            pts.push_back(p);
            const std::vector<P> bh = brute_hull(pts);
            DH_CHECK(to_p(h.vertices()) == bh);
            DH_CHECK(h.size() == (int)bh.size());
            DH_CHECK(h.area2() == brute_area2(bh));
            DH_CHECK(changed == (bh != prev));
            DH_CHECK(h.count() == (long long)pts.size() && !h.empty());
            prev = bh;
            // 上側・下側
            {
                const auto u = h.upper_vertices(), l = h.lower_vertices();
                DH_CHECK(!u.empty() && !l.empty());
                DH_CHECK(u.front().x == l.front().x && u.back().x == l.back().x);
                DH_CHECK(u.front().y >= l.front().y && u.back().y >= l.back().y);
            }
            cases += 6;
            for (int q = 0; q < 4; ++q) {
                P qq(rnd(rng, -R - (big ? 0 : 1), R + (big ? 0 : 1)), rnd(rng, -R - (big ? 0 : 1), R + (big ? 0 : 1)));
                if (q == 0) qq = pts[rnd(rng, 0, (ll)pts.size() - 1)];
                if (q == 1 && bh.size() >= 2) {  // 辺の中点（整数になるとき）
                    const P &a = bh[0], &b = bh[1];
                    if (((a.first + b.first) & 1) == 0 && ((a.second + b.second) & 1) == 0) qq = P((a.first + b.first) / 2, (a.second + b.second) / 2);
                }
                const int ex = brute_locate(pts, qq);
                DH_CHECK(h.locate(qq.first, qq.second) == ex);
                DH_CHECK(h.contains(qq.first, qq.second) == (ex >= 0));
                DH_CHECK(h.contains_strict(qq.first, qq.second) == (ex == 1));
                cases += 3;
            }
        }
        if (!big) {  // 最後に周辺の格子点すべて
            for (ll x = -R - 1; x <= R + 1; ++x)
                for (ll y = -R - 1; y <= R + 1; ++y) {
                    DH_CHECK(h.locate(x, y) == brute_locate(pts, P(x, y)));
                    ++cases;
                }
        }
    }
    std::cout << "[geo_dynamic_hull] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[geo_dynamic_hull] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    {
        const auto t0 = std::chrono::steady_clock::now();
        DynamicHull h;
        long long acc = 0;
        for (int i = 0; i < N; ++i) {
            h.add(rnd(rng, -1000000000, 1000000000), rnd(rng, -1000000000, 1000000000));
            acc += h.contains(rnd(rng, -1000000000, 1000000000), rnd(rng, -1000000000, 1000000000));
        }
        std::cout << "[geo_dynamic_hull] benchmark: 一様乱数の点 " << N << " 個の add と contains " << elapsed_ms(t0) << " ms  (H = " << h.size() << ", check " << acc % 1000 << ")\n";
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        DynamicHull h;
        long long acc = 0;
        for (int i = 0; i < N; ++i) {  // 円周上（頂点が多い）
            const long double th = (long double)(rng() % 1000000007ULL) / 1000000007.0L * 6.283185307179586L;
            h.add((long long)std::llround(1e9L * std::cos(th)), (long long)std::llround(1e9L * std::sin(th)));
            acc += h.area2() % 1000;
        }
        std::cout << "[geo_dynamic_hull] benchmark: 円周上の点 " << N << " 個の add " << elapsed_ms(t0) << " ms  (H = " << h.size() << ", check " << acc % 1000 << ")\n";
    }
}

}  // namespace dynhull_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dynhull_demo {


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
#define SHOW(expr, comment) dynhull_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    dynhull_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("動的凸包（geo_dynamic_hull） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  DynamicHull h: add / locate / contains / contains_strict / vertices / upper_vertices / lower_vertices\n"
              << "                 area2 / size / count / empty\n";

    api("【1】 add(x, y) / vertices() / area2() / size()", "bool / vector<HullPoint> / long long / int", "点を追加（凸包が変わったか）/ 凸包の頂点（反時計回り）/ 面積の 2 倍 / 頂点数", "ならし O(log N) / O(H) / O(1)");
    RUN(DynamicHull h);
    SHOW(h.empty(), "まだ点がない");
    SHOW(h.add(0, 0), "最初の点");
    SHOW(h.add(4, 0), "");
    SHOW(h.add(2, 0), "辺の上なので凸包は変わらない");
    SHOW(h.add(4, 4), "");
    SHOW(h.add(1, 1), "内部なので変わらない");
    SHOW(h.size(), "頂点は (0,0) (4,0) (4,4) の 3 つ");
    SHOW(h.area2(), "面積 8 の 2 倍");
    {
        std::string s;
        for (const auto& p : h.vertices()) s += "(" + to_s(p.x) + ", " + to_s(p.y) + ") ";
        note("vertices() = " + s);
    }
    SHOW(h.add(0, 4), "正方形になる");
    SHOW(h.area2(), "面積 16 の 2 倍");
    SHOW(h.count(), "追加した点の数（重複も数える）");

    api("【2】 locate(x, y) / contains(x, y) / contains_strict(x, y)", "int / bool / bool", "−1 外 / 0 周の上 / 1 内部 ／ 内部か周の上か ／ 内部だけか", "O(log N)");
    SHOW(h.locate(2, 2), "中心は内部");
    SHOW(h.locate(2, 0), "辺の上");
    SHOW(h.locate(4, 4), "頂点");
    SHOW(h.locate(5, 2), "外");
    SHOW(h.contains(2, 0), "周の上も含む");
    SHOW(h.contains_strict(2, 0), "周の上は含まない");
    SHOW(h.contains_strict(2, 2), "");

    api("【3】 upper_vertices() / lower_vertices()", "vector<HullPoint>", "上側 / 下側の凸包（x の小さい順。端点を含む）", "O(H)");
    {
        std::string s, t;
        for (const auto& p : h.upper_vertices()) s += "(" + to_s(p.x) + ", " + to_s(p.y) + ") ";
        for (const auto& p : h.lower_vertices()) t += "(" + to_s(p.x) + ", " + to_s(p.y) + ") ";
        note("upper = " + s);
        note("lower = " + t);
    }
    api("【4】 例：点が追加されるたびに面積を出す", "—", "add してから area2() を読む（面積は area2() / 2）", "O(N log N)");
    {
        DynamicHull g;
        const long long pts[5][2] = {{0, 0}, {3, 0}, {0, 3}, {5, 5}, {-2, 1}};
        std::string s;
        for (const auto& p : pts) g.add(p[0], p[1]), s += to_s(g.area2()) + " ";
        note("面積の 2 倍の推移 = " + s);
    }
}

}  // namespace dynhull_demo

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
    dynhull_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dynhull_test::benchmark();    // 速度計測
    dynhull_demo::demo();         // 使い方デモ
    return 0;
}
