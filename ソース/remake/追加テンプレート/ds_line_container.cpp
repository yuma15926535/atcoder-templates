// =============================================================================
//  Line Container（直線 y = a x + b を好きな順で追加し、任意の x での最大値・最小値を答える。上側・下側包絡線も出せる）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  直線を追加するたびに std::multiset で「いま最大（最小）になりうる直線」だけを傾き順に持ち、各直線が最適な x の上限を覚えておく（KACTL の LineContainer）。
//  傾きの順番・質問する x の順番・追加と質問の順番に制約がない。x は整数。交点は __int128 の床除算で厳密に求める（浮動小数点は使わない）
//    例: dp[i] = min_j (dp[j] + (h[i] − h[j])²) のような DP（j ごとに直線 a = −2 h[j]、b = dp[j] + h[j]² を足して x = h[i] で query）
//        ABC 系では「傾きが単調でない Convex Hull Trick」が必要な DP に使える
//
//  機能一覧（LineContainer<IS_MAX>。IS_MAX = true で最大値＝上側包絡線、false で最小値＝下側包絡線）          計算量
//    LineContainerMax lc / LineContainerMin lc   空の入れ物（別名。LineContainer<true> / LineContainer<false>）
//    lc.add(a, b)                       直線 y = a x + b を追加（同じ傾き・包絡線に出ない直線も追加してよい）     O(log N)（ならし）
//    lc.query(x)                        x での最大値（最小値）。直線がないときは EMPTY                           O(log N)
//    lc.query_line(x)                   x で最大（最小）になる直線 {a, b}。直線がないときは {0, EMPTY}            O(log N)
//    lc.envelope()                      包絡線を左から順に {a, b, lo, hi}（その直線が最適なのは整数 x ∈ [lo, hi]）の列で返す
//                                       最初の lo = LLONG_MIN、最後の hi = LLONG_MAX。区間は隙間なく並び、どれも空でない    O(包絡線の長さ)
//    lc.size() / lc.empty() / lc.clear() 包絡線に残っている直線の数 / 空か / 全部消す                           O(1) / O(1) / O(N)
//    LineContainerMax::EMPTY            直線がないときの値（Max 版は LLONG_MIN、Min 版は LLONG_MAX）
//
//  注意: |a| ≤ 4×10^18、|b| ≤ 4×10^18（Min 版は符号を反転して持つので LLONG_MIN は不可）。
//        query の返り値 a x + b は long long に収まる範囲で使う（内部の比較は __int128 なので途中であふれない）
//        同じ傾きの直線は大きい方（Min 版は小さい方）だけ残る。包絡線から外れた直線は戻ってこない（削除は不可）
//  速さの目安: N = 2×10^5 で add と query を N 回ずつ 約 0.03〜0.04 秒（傾きがランダムでも単調でも同程度）。同じ条件の動的 Li Chao Tree（x ∈ [−10^9, 10^9]）は約 0.015 秒で、
//        質問だけの速さなら Li Chao Tree の方が約 2 倍速い。こちらは x の範囲を決めなくてよく、包絡線（envelope）が取れるのが利点
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    lc_test::random_test()  … 全直線を試す愚直解との突き合わせ（包絡線も全 x で確認）
//    lc_test::benchmark()    … 速度計測（Li Chao Tree と比較）
//    lc_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace lc_internal {
struct Line {
    long long a, b;
    mutable long long p;  // この直線が最適なのは x <= p（次の直線との交点の床）
    bool operator<(const Line& o) const { return a < o.a; }
    bool operator<(long long x) const { return p < x; }
};
// floor(n / d)（d > 0）。結果は ±LLONG_MAX に丸める
inline long long floor_div_clamp(__int128 n, __int128 d) {
    if (n >= LLONG_MIN && n <= LLONG_MAX && d <= LLONG_MAX) {
        const long long nn = (long long)n, dd = (long long)d;
        long long q = nn / dd;
        if (nn % dd != 0 && nn < 0) --q;
        return q;
    }
    __int128 q = n / d;
    if (n % d != 0 && n < 0) --q;
    if (q > LLONG_MAX) return LLONG_MAX;
    if (q < -LLONG_MAX) return -LLONG_MAX;
    return (long long)q;
}
}  // namespace lc_internal

template <bool IS_MAX = true>
struct LineContainer {
    struct Segment {
        long long a, b, lo, hi;  // 直線 y = a x + b が最適なのは整数 x ∈ [lo, hi]
    };
    static constexpr long long EMPTY = IS_MAX ? LLONG_MIN : LLONG_MAX;

    void add(long long a, long long b) {
        if (!IS_MAX) a = -a, b = -b;  // 最小値は符号を反転した最大値として扱う
        {  // 同じ傾きの直線は 1 本しか持たない（大きい b だけ残す）
            const auto same = s_.find(lc_internal::Line{a, b, 0});
            if (same != s_.end()) {
                if (same->b >= b) return;
                s_.erase(same);
            }
        }
        auto z = s_.insert(lc_internal::Line{a, b, 0}), y = z++, x = y;
        while (isect(y, z)) z = s_.erase(z);
        if (x != s_.begin() && isect(--x, y)) isect(x, y = s_.erase(y));
        while ((y = x) != s_.begin() && (--x)->p >= y->p) isect(x, s_.erase(y));
    }
    long long query(long long x) const {
        if (s_.empty()) return EMPTY;
        const auto& l = *s_.lower_bound(x);
        const __int128 v = (__int128)l.a * x + l.b;
        return (long long)(IS_MAX ? v : -v);
    }
    std::pair<long long, long long> query_line(long long x) const {
        if (s_.empty()) return {0, EMPTY};
        const auto& l = *s_.lower_bound(x);
        return IS_MAX ? std::make_pair(l.a, l.b) : std::make_pair(-l.a, -l.b);
    }
    std::vector<Segment> envelope() const {
        std::vector<Segment> r;
        r.reserve(s_.size());
        long long lo = LLONG_MIN;  // 直線の傾きはすべて異なるので、区間は空にならない
        for (const auto& l : s_) {
            r.push_back({IS_MAX ? l.a : -l.a, IS_MAX ? l.b : -l.b, lo, l.p});
            lo = l.p == LLONG_MAX ? LLONG_MAX : l.p + 1;
        }
        return r;
    }
    size_t size() const { return s_.size(); }
    bool empty() const { return s_.empty(); }
    void clear() { s_.clear(); }

   private:
    using Set = std::multiset<lc_internal::Line, std::less<>>;
    Set s_;
    bool isect(typename Set::iterator x, typename Set::iterator y) {
        if (y == s_.end()) return x->p = LLONG_MAX, false;
        x->p = lc_internal::floor_div_clamp((__int128)x->b - y->b, (__int128)y->a - x->a);
        return x->p >= y->p;
    }
};
using LineContainerMax = LineContainer<true>;
using LineContainerMin = LineContainer<false>;
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace lc_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define LC_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[ds_line_container] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

using ll = long long;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 愚直解: 全直線を試す
struct Naive {
    std::vector<std::pair<ll, ll>> v;
    bool is_max;
    explicit Naive(bool m) : is_max(m) {}
    __int128 best(ll x) const {
        __int128 r = 0;
        bool first = true;
        for (auto [a, b] : v) {
            const __int128 t = (__int128)a * x + b;
            if (first || (is_max ? t > r : t < r)) r = t;
            first = false;
        }
        return r;
    }
};

template <bool IS_MAX>
static long long check_one(std::mt19937_64& rng, int mode) {
    // mode 0: 小さい値（同じ傾き・同じ直線が多い）/ 1: 大きい値 / 2: 傾き単調 / 3: 同じ傾きだけ
    long long cases = 0;
    LineContainer<IS_MAX> lc;
    Naive nv(IS_MAX);
    ll A, B, X;
    if (mode == 1) A = 1000000000LL, B = 4000000000000000000LL, X = 1000000000LL;
    else A = 6, B = 12, X = 25;
    LC_CHECK(lc.empty() && lc.size() == 0);
    LC_CHECK(lc.query(0) == LineContainer<IS_MAX>::EMPTY);
    LC_CHECK(lc.query_line(5).second == LineContainer<IS_MAX>::EMPTY);
    LC_CHECK(lc.envelope().empty());
    const int n = (int)rnd(rng, 1, mode == 1 ? 12 : 25);
    ll mono = -A;
    for (int i = 0; i < n; ++i) {
        ll a, b;
        if (mode == 2) mono += rnd(rng, 0, 2), a = mono, b = rnd(rng, -B, B);
        else if (mode == 3) a = 3, b = rnd(rng, -B, B);
        else a = rnd(rng, -A, A), b = rnd(rng, -B, B);
        if (mode == 2 && rng() % 2) a = -a;  // 負の傾きも
        lc.add(a, b);
        nv.v.push_back({a, b});
        // 質問
        for (int k = 0; k < 4; ++k) {
            ll x = rnd(rng, -X, X);
            if (k == 0) x = rng() % 2 ? X : -X;
            const __int128 e = nv.best(x);
            LC_CHECK(lc.query(x) == (ll)e);
            const auto [qa, qb] = lc.query_line(x);
            LC_CHECK((__int128)qa * x + qb == e);
            ++cases;
        }
    }
    LC_CHECK(!lc.empty());
    // 包絡線
    const auto env = lc.envelope();
    LC_CHECK(env.size() == lc.size());
    LC_CHECK(env.front().lo == LLONG_MIN && env.back().hi == LLONG_MAX);
    for (size_t i = 0; i < env.size(); ++i) {
        LC_CHECK(env[i].lo <= env[i].hi);
        if (i + 1 < env.size()) LC_CHECK(env[i].hi + 1 == env[i + 1].lo);
        std::vector<ll> xs = {env[i].lo, env[i].hi, env[i].lo + (ll)(((unsigned long long)env[i].hi - (unsigned long long)env[i].lo) / 2)};
        if (env[i].lo > LLONG_MIN) xs.push_back(env[i].lo - 1);
        for (ll x : xs) {
            const bool inside = env[i].lo <= x && x <= env[i].hi;
            const __int128 v = (__int128)env[i].a * x + env[i].b;
            if (inside) LC_CHECK(v == nv.best(x));
            else LC_CHECK(IS_MAX ? v <= nv.best(x) : v >= nv.best(x));
            ++cases;
        }
        if (i > 0) LC_CHECK(IS_MAX ? env[i].a > env[i - 1].a : env[i].a < env[i - 1].a);
    }
    if (mode != 1)  // 小さい値のときは全部の整数 x で、包絡線の区間から引いた直線と一致するか
        for (ll x = -X; x <= X; ++x) {
            size_t j = 0;
            while (!(env[j].lo <= x && x <= env[j].hi)) ++j;
            LC_CHECK((__int128)env[j].a * x + env[j].b == nv.best(x));
            ++cases;
        }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int mode = it % 4;
        cases += check_one<true>(rng, mode);
        cases += check_one<false>(rng, mode);
    }
    // 空・1 本だけ
    {
        LineContainerMax lc;
        lc.add(2, 3);
        LC_CHECK(lc.query(-5) == -7 && lc.query(LLONG_MAX / 4) == 2 * (LLONG_MAX / 4) + 3);
        LC_CHECK(lc.envelope().size() == 1 && lc.size() == 1);
        lc.clear();
        LC_CHECK(lc.empty() && lc.query(0) == LineContainerMax::EMPTY);
        LineContainerMin lm;
        lm.add(0, 0);
        lm.add(0, -1);
        lm.add(0, 5);
        LC_CHECK(lm.size() == 1 && lm.query(100) == -1 && lm.query_line(0) == std::make_pair(0LL, -1LL));
        cases += 4;
    }
    std::cout << "[ds_line_container] random_test: OK (" << cases << " cases)\n";
}

// 比較用: 動的 Li Chao Tree（x ∈ [lo, hi]、最大値）
struct LiChaoMax {
    struct Node {
        ll a, b;
        int l, r;
    };
    std::vector<Node> t;
    ll lo, hi;
    LiChaoMax(ll l, ll h) : lo(l), hi(h) {}
    static ll f(const Node& n, ll x) { return n.a * x + n.b; }
    void add(ll a, ll b) {
        if (t.empty()) {
            t.push_back({a, b, -1, -1});
            return;
        }
        int cur = 0;
        ll l = lo, r = hi;
        Node nw{a, b, -1, -1};
        for (;;) {
            const ll m = l + (r - l) / 2;
            Node& c = t[cur];
            if (f(nw, m) > f(c, m)) std::swap(nw.a, c.a), std::swap(nw.b, c.b);
            if (l == r) return;
            const bool goleft = f(nw, l) > f(c, l);
            const bool goright = f(nw, r) > f(c, r);
            if (!goleft && !goright) return;
            int& nx = goleft ? c.l : c.r;
            if (nx == -1) {
                nx = (int)t.size();
                t.push_back(nw);
                return;
            }
            const int nxt = nx;
            if (goleft) r = m;
            else l = m + 1;
            cur = nxt;
        }
    }
    ll query(ll x) const {
        ll res = LLONG_MIN;
        int cur = 0;
        ll l = lo, r = hi;
        while (cur != -1) {
            res = std::max(res, f(t[cur], x));
            const ll m = l + (r - l) / 2;
            if (x <= m) cur = t[cur].l, r = m;
            else cur = t[cur].r, l = m + 1;
        }
        return res;
    }
};

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_line_container] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    for (int mode = 0; mode < 2; ++mode) {  // 0: 傾きがランダム / 1: 傾きが単調増加
        std::vector<ll> A(N), B(N), X(N);
        for (int i = 0; i < N; ++i) {
            A[i] = mode == 0 ? rnd(rng, -1000000000, 1000000000) : (ll)i * 5000 - 500000000;
            B[i] = rnd(rng, -1000000000000000000LL, 1000000000000000000LL);
            X[i] = rnd(rng, -1000000000, 1000000000);
        }
        auto t0 = std::chrono::steady_clock::now();
        LineContainerMax lc;
        ll s1 = 0;
        for (int i = 0; i < N; ++i) lc.add(A[i], B[i]), s1 += lc.query(X[i]) % 1000;
        const ll t_lc = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        LiChaoMax li(-1000000000, 1000000000);
        ll s2 = 0;
        for (int i = 0; i < N; ++i) li.add(A[i], B[i]), s2 += li.query(X[i]) % 1000;
        const ll t_li = elapsed_ms(t0);
        LC_CHECK(s1 == s2);
        std::cout << "[ds_line_container] benchmark: " << (mode == 0 ? "傾きランダム" : "傾き単調増加") << " add と query を " << N
                  << " 回ずつ  LineContainer " << t_lc << " ms / Li Chao Tree（動的） " << t_li << " ms  (check " << s1 % 1000 << ")\n";
    }
}

}  // namespace lc_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace lc_demo {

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
#define SHOW(expr, comment) lc_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    lc_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Line Container（ds_line_container） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  LineContainerMax / LineContainerMin lc: add / query / query_line / envelope / size / empty / clear / EMPTY\n";

    api("【1】 add(a, b) / query(x)", "void / long long", "直線 y = a x + b を追加 / x での最大値（Min 版は最小値）", "O(log N)");
    RUN(LineContainerMax lc);
    RUN(lc.add(1, 0); lc.add(-1, 0); lc.add(0, 3));
    SHOW(lc.query(0), "max(0, 0, 3) = 3");
    SHOW(lc.query(5), "max(5, −5, 3) = 5");
    SHOW(lc.query(-4), "max(−4, 4, 3) = 4");
    RUN(LineContainerMin lm);
    RUN(lm.add(1, 0); lm.add(-1, 0); lm.add(0, -3));
    SHOW(lm.query(2), "min(2, −2, −3) = −3");
    SHOW(lm.query(10), "min(10, −10, −3) = −10");

    api("【2】 query_line(x)", "pair<long long, long long>", "x で最大（最小）になる直線 {a, b}。直線がないときは {0, EMPTY}", "O(log N)");
    SHOW(lc.query_line(5), "x = 5 では y = x");
    SHOW(lc.query_line(0), "x = 0 では y = 3（定数）");
    LineContainerMax empty_lc;
    SHOW(empty_lc.query_line(0), "空のとき");
    SHOW(empty_lc.query(0), "空のとき（LLONG_MIN）");

    api("【3】 envelope()", "vector<Segment{a, b, lo, hi}>", "上側（下側）包絡線を左から順に、各直線が最適な整数 x の区間 [lo, hi] として返す", "O(包絡線の長さ)");
    {
        const auto env = lc.envelope();
        for (const auto& s : env)
            note("y = " + to_s(s.a) + " x + " + to_s(s.b) + "   x ∈ [" + (s.lo == LLONG_MIN ? std::string("-inf") : to_s(s.lo)) + ", " +
                 (s.hi == LLONG_MAX ? std::string("+inf") : to_s(s.hi)) + "]");
    }

    api("【4】 size() / empty() / clear()", "size_t / bool / void", "包絡線に残っている直線の数 / 空か / 全部消す", "O(1) / O(1) / O(N)");
    RUN(lc.add(0, -100));  // 常に負けるので包絡線に出ない
    SHOW(lc.size(), "y = −100 は一度も最大にならないので増えない（3 本のまま）");
    SHOW(lc.empty(), "");
    RUN(lc.clear());
    SHOW(lc.empty(), "全部消した");

    api("【5】 同じ傾き・非単調な追加：dp[i] = min_j (dp[j] + (h_i − h_j)²)", "—",
        "j ごとに直線 a = −2 h_j、b = dp[j] + h_j² を足し、x = h_i で最小値を取る（傾きが単調でなくても使える）", "O(N log N)");
    {
        const std::vector<long long> h = {5, 1, 7, 3, 9, 2};
        LineContainerMin cht;
        std::vector<long long> dp(h.size(), 0);
        cht.add(-2 * h[0], dp[0] + h[0] * h[0]);
        for (size_t i = 1; i < h.size(); ++i) {
            dp[i] = cht.query(h[i]) + h[i] * h[i];
            cht.add(-2 * h[i], dp[i] + h[i] * h[i]);
        }
        note("h = " + to_s(h) + " → dp = " + to_s(dp) + "");
    }
}

}  // namespace lc_demo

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
    lc_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    lc_test::benchmark();    // 速度計測
    lc_demo::demo();         // 使い方デモ
    return 0;
}
