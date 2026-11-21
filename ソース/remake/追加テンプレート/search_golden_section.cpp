// =============================================================================
//  凸関数の最小化（整数の Fibonacci 探索・整数の三分探索・実数の黄金分割探索。最大化版も）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  f が区間で凸（または上に凸の最大化）のとき、区間を縮めて最小（最大）の位置と値を求める。
//  Fibonacci 探索は整数で、区間の長さが約 1/φ（≈0.618）ずつ縮み、1 回の評価で 1 点だけ新しく調べる。
//  三分探索は長さが 2/3 ずつ縮み、1 回に 2 点評価するので評価回数が多い（比較用）。
//    例: f の評価が重い（O(N) かかる）ときの「コストが最小になる位置」、実数の最適化、ABC の「凸関数の最小値」
//
//  機能一覧（区間 [lo, hi] は閉区間。f は凸関数）                                       評価回数
//    fibonacci_search_min(lo, hi, f)      整数の最小 → {x, value, evals}（∼ log_φ(hi − lo) + 2）  ≈ 1.44 log2(範囲)
//    fibonacci_search_max(lo, hi, f)      整数の最大（f は上に凸）→ {x, value, evals}            同上
//    ternary_search_min(lo, hi, f)        整数の最小（比較用の三分探索）→ {x, value, evals}       ≈ 2 log_{3/2}(範囲)
//    golden_section_min(lo, hi, f, n)     実数の最小。評価回数 n を指定 → {x, value, evals}         n（1 回 1 点）
//    golden_section_max(lo, hi, f, n)     実数の最大（f は上に凸）→ {x, value, evals}              n
//
//  注意: 整数版は hi − lo ≤ 2×10^18 程度まで（内部で Fibonacci 数を使う）。関数の値は long long に収まること。
//        凸でない関数や「平らな部分が最小以外にもある」関数（例: 極小が複数）には使えない。
//        平らな部分が最小の所だけにあるなら使える（f(x) = max(|x − c|, d) など）。
//        実数版の結果 x は [lo, hi] の中、評価回数 n は 2 以上。
//        実数版は関数の値の大小だけで進むので、最小の近くで f の値が丸め誤差より小さい差しか出ないと、
//        位置の精度は約 √ε（≈ 10^−8 の相対精度）で止まる（例: f = (x − c)² + 2 のような大きな定数項）。
//  速さの目安（Release）: 範囲 10^18 の整数で Fibonacci は平均 89 回、三分探索は平均 200 回の評価。
//                       golden_section_min（60 回評価）は 10^6 回で 605 ms。
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    search_test::random_test()  … 全部の整数を調べる愚直解と突き合わせ（評価回数も検査）
//    search_test::benchmark()    … 速度計測と評価回数の比較（Fibonacci と三分探索）
//    search_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct IntMinResult {
    long long x;      // 最小（最大）になる整数
    long long value;  // そのときの f(x)
    long long evals;  // f を呼んだ回数
};
struct RealMinResult {
    double x;
    double value;
    int evals;
};

// 整数上の凸関数の最小（Fibonacci 探索）。区間 [lo, hi]（lo ≤ hi）
// 区間の右端を超えた所は +∞ とみなして、長さ F_k の区間の中で 1 点ずつ減らす。評価した点は再利用する
template <class F>
IntMinResult fibonacci_search_min(long long lo, long long hi, F&& f) {
    const long long H = hi - lo;  // 探す範囲は [0, H]（lo からの距離）
    const long long BIG = std::numeric_limits<long long>::max();
    std::vector<long long> fib = {0, 1, 1, 2, 3};  // fib[k] = F_k
    while (fib.back() < H) fib.push_back(fib[fib.size() - 1] + fib[fib.size() - 2]);
    IntMinResult best{lo, BIG, 0};
    auto g = [&](long long t) -> long long {  // t は lo からの距離。H より右は +∞
        if (t > H) return BIG;
        const long long x = lo + t;
        const long long v = f(x);
        ++best.evals;
        if (v < best.value) best.value = v, best.x = x;
        return v;
    };
    int k = (int)fib.size() - 1;  // 区間は [a, a + F_k]
    long long a = 0;
    long long t1 = a + fib[k - 2], t2 = a + fib[k - 1];
    long long v1 = g(t1), v2 = g(t2);
    while (k > 4) {
        if (v1 <= v2) {  // 最小は [a, t2] にある（t1 は新しい t2 として再利用）
            --k;
            t2 = t1, v2 = v1;
            t1 = a + fib[k - 2], v1 = g(t1);
        } else {  // 最小は [t1, a + F_k] にある（t2 は新しい t1 として再利用）
            a = t1;
            --k;
            t1 = t2, v1 = v2;
            t2 = a + fib[k - 1], v2 = g(t2);
        }
    }
    for (long long t = a; t <= a + fib[k] && t <= H; ++t) g(t);  // 残りの 4 点以下
    return best;
}

// 整数上の上に凸な関数の最大（Fibonacci 探索を符号反転して使う）
template <class F>
IntMinResult fibonacci_search_max(long long lo, long long hi, F&& f) {
    IntMinResult r = fibonacci_search_min(lo, hi, [&](long long x) { return -f(x); });
    r.value = -r.value;
    return r;
}

// 整数上の凸関数の最小（三分探索。比較用）
template <class F>
IntMinResult ternary_search_min(long long lo, long long hi, F&& f) {
    IntMinResult best{lo, std::numeric_limits<long long>::max(), 0};
    auto g = [&](long long x) {
        const long long v = f(x);
        ++best.evals;
        if (v < best.value) best.value = v, best.x = x;
        return v;
    };
    while (hi - lo > 2) {
        const long long d = (hi - lo) / 3;
        const long long m1 = lo + d, m2 = hi - d;
        const long long v1 = g(m1), v2 = g(m2);
        if (v1 < v2) hi = m2 - 1;       // 最小は [lo, m2) にある
        else if (v1 > v2) lo = m1 + 1;  // 最小は (m1, hi] にある
        else lo = m1, hi = m2;          // 同じ値なら最小は [m1, m2] にある
    }
    for (long long x = lo; x <= hi; ++x) g(x);
    return best;
}

// 実数上の凸関数の最小（黄金分割探索）。評価回数 evals（2 以上）を指定する。1 回の評価で区間を約 0.618 倍にする
template <class F>
RealMinResult golden_section_min(double lo, double hi, F&& f, int evals) {
    const double r = (std::sqrt(5.0) - 1.0) / 2.0;  // 1/φ
    double a = lo, b = hi;
    double c = b - r * (b - a), d = a + r * (b - a);
    double fc = f(c), fd = f(d);
    int used = 2;
    RealMinResult best = fc <= fd ? RealMinResult{c, fc, 0} : RealMinResult{d, fd, 0};
    while (used < evals) {
        if (fc < fd) {  // 最小は [a, d] にある
            b = d, d = c, fd = fc;
            c = b - r * (b - a);
            fc = f(c);
            ++used;
            if (fc < best.value) best = RealMinResult{c, fc, 0};
        } else {  // 最小は [c, b] にある
            a = c, c = d, fc = fd;
            d = a + r * (b - a);
            fd = f(d);
            ++used;
            if (fd < best.value) best = RealMinResult{d, fd, 0};
        }
    }
    best.evals = used;
    return best;
}

// 実数上の上に凸な関数の最大（黄金分割探索を符号反転して使う）
template <class F>
RealMinResult golden_section_max(double lo, double hi, F&& f, int evals) {
    RealMinResult r = golden_section_min(lo, hi, [&](double x) { return -f(x); }, evals);
    r.value = -r.value;
    return r;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace search_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

[[maybe_unused]] static long long g_checks = 0;  // 実行した検査の数

#define SR_CHECK(...)                                                                          \
    do {                                                                                       \
        ++g_checks;                                                                            \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[search_golden_section] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
using Fn = std::function<ll(ll)>;

// 愚直: 区間の全部の整数で最小値を求める
static ll brute_min(ll lo, ll hi, const Fn& f) {
    ll m = f(lo);
    for (ll x = lo; x <= hi; ++x) m = std::min(m, f(x));
    return m;
}
// Fibonacci 探索の評価回数の上限の目安（k_init + 2。k_init は F_k ≥ 範囲 となる最小の k ≥ 4）
static ll fib_eval_bound(ll H) {
    std::vector<ll> F = {0, 1, 1, 2, 3};
    while (F.back() < H) F.push_back(F[F.size() - 1] + F[F.size() - 2]);
    return (ll)F.size() - 1 + 2;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    ll max_evals = 0;
    // 1. 凸関数の族（平らな底・折れ線・二次・非対称）を、小さい区間の全部で愚直と突き合わせる
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const ll c = rnd(rng, -30, 30), c2 = rnd(rng, -30, 30), a = rnd(rng, 0, 5), b = rnd(rng, -5, 5), d = rnd(rng, 0, 10);
        const int fam = (int)rnd(rng, 0, 4);
        Fn f;
        if (fam == 0) f = [=](ll x) { return a * std::llabs(x - c) + b; };                  // 折れ線（a = 0 なら定数）
        else if (fam == 1) f = [=](ll x) { return std::max(std::llabs(x - c), d); };       // 底が平ら
        else if (fam == 2) f = [=](ll x) { return (x - c) * (x - c) + b; };                // 二次
        else f = [=](ll x) { return std::llabs(x - c) + std::llabs(x - c2); };             // 二点の間が平ら
        for (ll lo = -35; lo <= 35; lo += 3) {
            for (ll hi = lo; hi <= 35; hi += 4) {
                const ll want = brute_min(lo, hi, f);
                const auto fr = fibonacci_search_min(lo, hi, f);
                SR_CHECK(fr.value == want);
                SR_CHECK(lo <= fr.x && fr.x <= hi && f(fr.x) == fr.value);
                SR_CHECK(fr.evals <= fib_eval_bound(hi - lo));
                max_evals = std::max(max_evals, fr.evals);
                const auto tr = ternary_search_min(lo, hi, f);
                SR_CHECK(tr.value == want);
                SR_CHECK(lo <= tr.x && tr.x <= hi && f(tr.x) == tr.value);
                // 最大化: −f（上に凸）の最大は −(f の最小)
                const auto mr = fibonacci_search_max(lo, hi, [&](ll x) { return -f(x); });
                SR_CHECK(mr.value == -want);
                SR_CHECK(f(mr.x) == want);
            }
        }
    }
    // 2. 大きい区間（10^18 付近）: 最小は c ただ 1 つ。評価回数も数える
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const ll lo = rnd(rng, -1000000000000000000LL, 0);
        const ll hi = rnd(rng, 0, 1000000000000000000LL);
        const ll c = rnd(rng, lo, hi);
        auto f = [c](ll x) { return std::llabs(x - c); };
        const auto fr = fibonacci_search_min(lo, hi, f);
        SR_CHECK(fr.value == 0 && fr.x == c);
        SR_CHECK(fr.evals <= fib_eval_bound(hi - lo));
        const auto tr = ternary_search_min(lo, hi, f);
        SR_CHECK(tr.value == 0 && tr.x == c);
    }
    // 3. 実数の黄金分割探索: 二次関数（中心 c は区間の外でもよい）。最小値・最大値・位置を確かめる
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const double lo = (double)rnd(rng, -100, 0) / 3.0;
        const double hi = lo + (double)rnd(rng, 1, 200) / 7.0;
        const double c = lo + (double)rnd(rng, -100, 300) / 100.0 * (hi - lo);
        const double xs = std::min(std::max(c, lo), hi);  // 凸関数の最小は c を区間に入れたもの
        auto f = [c](double x) { return (x - c) * (x - c); };  // 最小の近くで値が小さいほど比較の精度が出る
        const auto g = golden_section_min(lo, hi, f, 90);
        SR_CHECK(std::fabs(g.x - xs) <= 1e-9 * (hi - lo) + 1e-12);
        SR_CHECK(std::fabs(g.value - (xs - c) * (xs - c)) <= 1e-9 * (1.0 + (hi - lo) * (hi - lo)));
        SR_CHECK(g.evals == 90);
        const auto gm = golden_section_max(lo, hi, [c](double x) { return -(x - c) * (x - c); }, 90);
        SR_CHECK(std::fabs(gm.x - xs) <= 1e-9 * (hi - lo) + 1e-12);
    }
    std::cout << "[search_golden_section] random_test: OK (" << g_checks << " cases, Fibonacci 評価回数の最大 " << max_evals << ")\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[search_golden_section] benchmark: (デバッグビルドなので規模を小さくした。速度は Release ビルドで確認する)\n";
    const int Q = TEST_SCALE == 1 ? 200 : 20000;
    const ll LO = 0, HI = 1000000000000000000LL;
    std::vector<ll> cs;
    for (int i = 0; i < Q; ++i) cs.push_back(rnd(rng, LO, HI));
    long long ev_f = 0, ev_t = 0;
    auto t0 = std::chrono::steady_clock::now();
    for (ll c : cs) {
        const auto r = fibonacci_search_min(LO, HI, [c](ll x) { return std::llabs(x - c); });
        SR_CHECK(r.value == 0);
        ev_f += r.evals;
    }
    std::cout << "[search_golden_section] benchmark: fibonacci_search_min 範囲 10^18 を " << Q << " 回  平均評価回数 " << ev_f / Q << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    for (ll c : cs) {
        const auto r = ternary_search_min(LO, HI, [c](ll x) { return std::llabs(x - c); });
        SR_CHECK(r.value == 0);
        ev_t += r.evals;
    }
    std::cout << "[search_golden_section] benchmark: ternary_search_min   範囲 10^18 を " << Q << " 回  平均評価回数 " << ev_t / Q << "  " << elapsed_ms(t0) << " ms\n";
    t0 = std::chrono::steady_clock::now();
    double sum = 0;
    const int G = TEST_SCALE == 1 ? 20000 : 1000000;
    for (int i = 0; i < G; ++i) {
        const double c = (double)(i % 1000) / 1000.0;
        sum += golden_section_min(0.0, 1.0, [c](double x) { return (x - c) * (x - c); }, 60).x;
    }
    std::cout << "[search_golden_section] benchmark: golden_section_min 60 回評価 × " << G << " 回  " << elapsed_ms(t0) << " ms  (check " << std::fixed << std::setprecision(2) << sum / G << ")\n";
}

}  // namespace search_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace search_demo {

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
#define SHOW(expr, comment) search_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    search_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("凸関数の最小化（search_golden_section） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  fibonacci_search_min / fibonacci_search_max / ternary_search_min\n"
              << "  golden_section_min / golden_section_max\n";

    auto f1 = [](long long x) { return (x - 37) * (x - 37); };
    api("【1】 fibonacci_search_min(lo, hi, f)", "IntMinResult {x, value, evals}", "整数区間の凸関数の最小。Fibonacci 探索（評価回数が少ない）", "評価 ≈ 1.44 log2(範囲)");
    RUN(auto r1 = fibonacci_search_min(0, 100, f1));
    SHOW(r1.x, "最小になる整数（37）");
    SHOW(r1.value, "最小値 0");
    SHOW(r1.evals, "f を呼んだ回数");

    api("【2】 ternary_search_min(lo, hi, f)", "IntMinResult", "比較用の三分探索。同じ答えだが評価回数が多い", "評価 ≈ 2 log_{3/2}(範囲)");
    RUN(auto r2 = ternary_search_min(0, 100, f1));
    SHOW(r2.x, "同じ答え");
    SHOW(r2.evals, "Fibonacci より多い");

    auto f2 = [](long long x) { return std::max(std::llabs(x - 50), 10LL); };
    api("【3】 fibonacci_search_max(lo, hi, f)", "IntMinResult", "上に凸な関数の最大（符号反転して Fibonacci 探索）", "同上");
    auto g2 = [](long long x) { return -(x - 37) * (x - 37); };
    RUN(auto r3 = fibonacci_search_max(0, 100, g2));
    SHOW(r3.x, "最大になる整数（37）");
    SHOW(r3.value, "最大値 0");
    RUN(auto r4 = fibonacci_search_min(0, 100, f2));
    SHOW(r4.value, "底が平らな f: 最小値 10（x は 40〜60 のどこでもよい）");

    auto f3 = [](double x) { return (x - 3.0) * (x - 3.0); };
    api("【4】 golden_section_min(lo, hi, f, n)", "RealMinResult {x, value, evals}", "実数区間の凸関数の最小。評価回数 n を指定", "n（1 回 1 点）");
    RUN(auto g1 = golden_section_min(0.0, 10.0, f3, 60));
    SHOW(g1.x, "3 に近い（区間を 0.618 倍ずつ縮める）");
    SHOW(g1.value, "最小値 0 に近い");
    SHOW(g1.evals, "指定した評価回数");

    auto g3 = [](double x) { return -(x - 2.5) * (x - 2.5); };
    api("【5】 golden_section_max(lo, hi, f, n)", "RealMinResult", "実数区間の上に凸な関数の最大", "n");
    RUN(auto g2r = golden_section_max(0.0, 10.0, g3, 60));
    SHOW(g2r.x, "2.5 に近い");
    SHOW(g2r.value, "最大値 0 に近い");
}

}  // namespace search_demo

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
    search_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    search_test::benchmark();    // 速度計測
    search_demo::demo();         // 使い方デモ
    return 0;
}
