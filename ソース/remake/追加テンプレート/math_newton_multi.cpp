// =============================================================================
//  多変数のニュートン法と多項式の根（連立非線形方程式 F(x) = 0・実係数多項式の全部の実根・全部の複素根）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  連立方程式 F(x) = 0（F: R^n → R^n）を、ヤコビ行列 J(x) で F(x + d) ≈ F(x) + J d = 0 を解いて x に d を足すのを繰り返して解く。
//  1 回の更新で |F| が減らなければ d を半分にする（減衰つき）ので、初期値が少し遠くても発散しにくい。解は初期値の近くの 1 つ
//  実数根は「微分の実数根で区切ると各区間で単調」を使い、微分の根から再帰的に求めて、区間ごとに二分法をする。
//  複素根は Aberth 法（Durand–Kerner の改良版・3 次収束）と Durand–Kerner 法の両方を用意した
//    例: 「円と曲線の交点」「2 つの式を同時に満たす (x, y)」「多項式 = 0 の解を全部（実数だけ・複素数も）」
//
//  機能一覧（x・F の値・係数は double。多項式の係数は低い次数から。vector<int> や vector<long long> も渡せる）      計算量
//    newton_system(F, J, x0, max_iter = 100, eps = 1e-12)
//        F: vector<double> → vector<double>、J: vector<double> → vector<vector<double>>（J[i][j] = ∂F_i/∂x_j、n × n）
//        |F(x)|_∞ ≤ eps になる x を optional<vector<double>> で返す。max_iter 回で収束しない・ヤコビ行列が特異・値が nan のとき nullopt   1 回 O(n^3 + F, J)
//    newton_system_numeric(F, x0, max_iter = 100, eps = 1e-12)     ヤコビ行列を中心差分（h = 10^-6 × max(1, |x_j|)）で作る（J を書かなくてよい）   1 回 2n 回の F
//    poly_roots_real(coef)       実数根を全部（昇順・重複なし。重根は 1 つだけ。零多項式・定数は空）                          O(N^3 × 100)（N = 次数）
//    poly_roots_complex(coef, max_iter = 1000, eps = 1e-13)      複素根を全部（重複を含めて次数と同じ個数。Aberth 法。実部→虚部の昇順）  1 反復 O(N^2)
//    poly_roots_complex_dk(coef, max_iter = 1000, eps = 1e-13)   同じものを Durand–Kerner 法で（1 次収束。重根で遅い）
//
//  注意: ニュートン法は初期値の近くの解しか見つからない（局所的）。eps は |F|∞ の絶対誤差なので、F の値が大きい問題では緩める。
//        重根（x 軸に接する根）は精度が落ちる（2 重根で 約 1e-8、3 重根で 約 1e-5）。実数根の「ほぼ重根」（微分の根 c で |p(c)| ≤ 1e-12 × Σ|a_i| max(1, |c|)^i のもの。つまり間隔が 1e-6 くらいまで近い 2 根）は重根 1 つとみなす。
//        poly_roots_real の再帰の深さは次数（100 程度までを想定）。複素根の収束判定は「p(z) ≤ eps × Σ|a_i||z|^i」で、収束しなくても現在の値を返す
//  速さの目安: n = 40 の連立方程式 100 問で newton_system 約 0.01 秒・numeric 約 0.06 秒、次数 60 の実数根 約 0.001 秒、次数 100 の複素根 Aberth 約 0.002 秒（Durand–Kerner 約 0.004 秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    newton_test::random_test()  … 根が分かっている問題・作った根から多項式を作って戻るか・符号変化の全探索との突き合わせ
//    newton_test::benchmark()    … 速度計測
//    newton_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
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
namespace newton_internal {
[[noreturn]] inline void fail(const char* msg) {
    std::cerr << "newton: " << msg << "\n";
    std::abort();
}
inline double norm_inf(const std::vector<double>& v) {
    double m = 0;
    for (double x : v) {
        if (!(std::abs(x) <= m)) m = std::abs(x);  // nan が来たら nan になる
    }
    return m;
}
// A x = b をガウスの消去法（部分ピボット選択）で解く。特異（ピボット ≤ 1e-14 × 成分の最大）なら false
inline bool solve_linear(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double>& x) {
    const int n = (int)b.size();
    double mx = 0;
    for (const auto& r : A)
        for (double v : r) mx = std::max(mx, std::abs(v));
    if (!(mx > 0) || !std::isfinite(mx)) return false;
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int i = c + 1; i < n; ++i)
            if (std::abs(A[i][c]) > std::abs(A[p][c])) p = i;
        if (!(std::abs(A[p][c]) > 1e-14 * mx)) return false;
        std::swap(A[p], A[c]);
        std::swap(b[p], b[c]);
        for (int i = c + 1; i < n; ++i) {
            const double f = A[i][c] / A[c][c];
            if (f == 0) continue;
            for (int j = c; j < n; ++j) A[i][j] -= f * A[c][j];
            b[i] -= f * b[c];
        }
    }
    x.assign(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < n; ++j) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
    return true;
}
inline double horner(const std::vector<double>& p, double x) {
    double r = 0;
    for (int i = (int)p.size() - 1; i >= 0; --i) r = r * x + p[i];
    return r;
}
inline double abs_horner(const std::vector<double>& p, double x) {  // Σ |p_i| |x|^i（丸め誤差の大きさの目安）
    double r = 0;
    const double ax = std::abs(x);
    for (int i = (int)p.size() - 1; i >= 0; --i) r = r * ax + std::abs(p[i]);
    return r;
}
// 最高次が 0 でない実数係数の p の実数根（昇順・重複なし）
inline std::vector<double> real_roots_rec(const std::vector<double>& p) {
    const int d = (int)p.size() - 1;
    std::vector<double> out;
    if (d <= 0) return out;
    if (d == 1) {
        out.push_back(-p[0] / p[1] + 0.0);  // + 0.0 は −0 を 0 にする
        return out;
    }
    std::vector<double> q(d);
    for (int i = 1; i <= d; ++i) q[i - 1] = i * p[i];
    const std::vector<double> crit = real_roots_rec(q);  // 微分の根で区切ると各区間で p は単調
    double R = 0;
    for (int i = 0; i < d; ++i) R = std::max(R, std::abs(p[i] / p[d]));
    R += 1;
    std::vector<double> xs;
    xs.push_back(-R);
    for (double c : crit)
        if (c > -R && c < R) xs.push_back(c);
    xs.push_back(R);
    const int m = (int)xs.size();
    std::vector<double> v(m);
    std::vector<char> zr(m, 0);
    for (int k = 0; k < m; ++k) {
        v[k] = horner(p, xs[k]);
        zr[k] = std::abs(v[k]) <= 1e-12 * abs_horner(p, std::max(1.0, std::abs(xs[k])));  // 0 の近くで S が小さすぎないように max(1, |x|) で
    }
    for (int k = 1; k + 1 < m; ++k)
        if (zr[k]) out.push_back(xs[k]);  // 微分の根でほぼ 0 → 重根
    for (int k = 0; k + 1 < m; ++k) {
        if (zr[k] || zr[k + 1]) continue;
        if ((v[k] < 0) == (v[k + 1] < 0)) continue;
        double lo = xs[k], hi = xs[k + 1];
        const bool neg_lo = v[k] < 0;
        for (int it = 0; it < 200; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (!(mid > lo && mid < hi)) break;
            const double vm = horner(p, mid);
            if (vm == 0) {
                lo = hi = mid;
                break;
            }
            if ((vm < 0) == neg_lo) lo = mid;
            else hi = mid;
        }
        out.push_back(std::abs(horner(p, lo)) <= std::abs(horner(p, hi)) ? lo : hi);
    }
    std::sort(out.begin(), out.end());
    return out;
}
typedef std::complex<double> Cd;
inline std::vector<Cd> complex_roots(std::vector<double> p, int max_iter, double eps, bool aberth) {
    std::vector<Cd> res;
    while (!p.empty() && p.back() == 0) p.pop_back();
    if (p.empty()) return res;
    size_t zeros = 0;
    while (zeros + 1 < p.size() && p[zeros] == 0) ++zeros;  // x^k で割れる分は根 0
    p.erase(p.begin(), p.begin() + zeros);
    res.assign(zeros, Cd(0, 0));
    const int d = (int)p.size() - 1;
    if (d == 1) res.push_back(Cd(-p[0] / p[1] + 0.0, 0));
    if (d >= 2) {
        std::vector<Cd> a(d + 1);
        for (int i = 0; i <= d; ++i) a[i] = p[i] / p[d];  // monic
        std::vector<double> absp(d + 1);
        for (int i = 0; i <= d; ++i) absp[i] = std::abs(a[i]);
        const double r = std::pow(absp[0], 1.0 / d);
        std::vector<Cd> z(d);
        for (int k = 0; k < d; ++k) z[k] = std::polar(r, 2 * 3.14159265358979323846 * k / d + 0.4);
        int extra = 3;  // 残差が eps 以下になってからも、数回は更新を続ける（ほぼ重根の組の精度を上げるため）
        for (int it = 0; it < max_iter; ++it) {
            bool done = true;
            for (int k = 0; k < d; ++k) {
                Cd pv = a[d], dp = 0;
                for (int i = d - 1; i >= 0; --i) dp = dp * z[k] + pv, pv = pv * z[k] + a[i];
                double S = 0;
                const double az = std::abs(z[k]);
                for (int i = d; i >= 0; --i) S = S * az + absp[i];
                if (!(std::abs(pv) <= eps * S)) done = false;
                else if (extra <= 0) continue;
                Cd step;
                if (aberth) {
                    Cd w = std::abs(dp) == 0 ? Cd(1e-8 * (1 + az), 0) : pv / dp, s = 0;
                    for (int j = 0; j < d; ++j)
                        if (j != k) {
                            const Cd df = z[k] - z[j];
                            s += std::abs(df) == 0 ? Cd(1e8, 0) : Cd(1.0, 0) / df;
                        }
                    const Cd den = Cd(1, 0) - w * s;
                    step = std::abs(den) == 0 ? w : w / den;
                } else {
                    Cd den = 1;
                    for (int j = 0; j < d; ++j)
                        if (j != k) {
                            const Cd df = z[k] - z[j];
                            den *= std::abs(df) == 0 ? Cd(1e-8, 0) : df;
                        }
                    step = pv / den;
                }
                z[k] -= step;
            }
            if (done && extra-- <= 0) break;
        }
        for (const Cd& v : z) res.push_back(v);
    }
    std::sort(res.begin(), res.end(), [](const Cd& x, const Cd& y) { return x.real() != y.real() ? x.real() < y.real() : x.imag() < y.imag(); });
    return res;
}
template <class T>
std::vector<double> to_double(const std::vector<T>& c) {
    return std::vector<double>(c.begin(), c.end());
}
}  // namespace newton_internal

// F(x) = 0 を、ヤコビ行列 jac(x)（n × n）を使うニュートン法（減衰つき）で。収束しなければ nullopt
template <class Func, class Jac>
std::optional<std::vector<double>> newton_system(Func f, Jac jac, std::vector<double> x, int max_iter = 100, double eps = 1e-12) {
    using namespace newton_internal;
    const size_t n = x.size();
    std::vector<double> fx = f(x);
    if (fx.size() != n) fail("newton_system: F must return n values");
    double nf = norm_inf(fx);
    for (int it = 0;; ++it) {
        if (!std::isfinite(nf)) return std::nullopt;
        if (nf <= eps) return x;
        if (it >= max_iter) return std::nullopt;
        const std::vector<std::vector<double>> J = jac(x);
        if (J.size() != n) fail("newton_system: J must be n x n");
        std::vector<double> rhs(n), dx;
        for (size_t i = 0; i < n; ++i) rhs[i] = -fx[i];
        if (!solve_linear(J, rhs, dx)) return std::nullopt;
        bool ok = false;
        double t = 1;
        for (int h = 0; h < 40 && !ok; ++h, t *= 0.5) {
            std::vector<double> xn(n);
            for (size_t i = 0; i < n; ++i) xn[i] = x[i] + t * dx[i];
            std::vector<double> fn = f(xn);
            const double nn = norm_inf(fn);
            if (std::isfinite(nn) && nn < nf) {
                x.swap(xn);
                fx.swap(fn);
                nf = nn;
                ok = true;
            }
        }
        if (!ok) return std::nullopt;
    }
}
template <class Func>
std::optional<std::vector<double>> newton_system_numeric(Func f, std::vector<double> x, int max_iter = 100, double eps = 1e-12) {
    const size_t n = x.size();
    auto jac = [&](const std::vector<double>& p) {
        std::vector<std::vector<double>> J(n, std::vector<double>(n));
        std::vector<double> q = p;
        for (size_t j = 0; j < n; ++j) {
            const double h = 1e-6 * std::max(1.0, std::abs(p[j]));
            q[j] = p[j] + h;
            const std::vector<double> fp = f(q);
            q[j] = p[j] - h;
            const std::vector<double> fm = f(q);
            q[j] = p[j];
            for (size_t i = 0; i < n; ++i) J[i][j] = (fp[i] - fm[i]) / (2 * h);
        }
        return J;
    };
    return newton_system(f, jac, std::move(x), max_iter, eps);
}
// 実数根を全部（昇順・重複なし）
template <class T>
std::vector<double> poly_roots_real(const std::vector<T>& coef) {
    std::vector<double> p = newton_internal::to_double(coef);
    while (!p.empty() && p.back() == 0) p.pop_back();
    return newton_internal::real_roots_rec(p);
}
template <class T>
std::vector<std::complex<double>> poly_roots_complex(const std::vector<T>& coef, int max_iter = 1000, double eps = 1e-13) {
    return newton_internal::complex_roots(newton_internal::to_double(coef), max_iter, eps, true);
}
template <class T>
std::vector<std::complex<double>> poly_roots_complex_dk(const std::vector<T>& coef, int max_iter = 1000, double eps = 1e-13) {
    return newton_internal::complex_roots(newton_internal::to_double(coef), max_iter, eps, false);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace newton_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define NWT_CHECK(...)                                                                          \
    do {                                                                                       \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[math_newton_multi] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

typedef std::complex<double> Cd;
typedef std::vector<double> VD;
typedef std::vector<std::vector<double>> MD;

static double rnd_real(std::mt19937_64& rng, double lo, double hi) { return lo + (hi - lo) * (double)(rng() >> 11) / 9007199254740992.0; }
static double norm_inf(const VD& v) {
    double m = 0;
    for (double x : v) m = std::max(m, std::abs(x));
    return m;
}
// p に (x − r) をかける
static VD mul_lin(const VD& p, double r) {
    VD q(p.size() + 1, 0.0);
    for (size_t i = 0; i < p.size(); ++i) q[i + 1] += p[i], q[i] -= r * p[i];
    return q;
}
// p に (x − u)^2 + w^2 をかける
static VD mul_quad(const VD& p, double u, double w) {
    VD q(p.size() + 2, 0.0);
    const double b = -2 * u, c = u * u + w * w;
    for (size_t i = 0; i < p.size(); ++i) q[i + 2] += p[i], q[i + 1] += b * p[i], q[i] += c * p[i];
    return q;
}
static double eval_p(const VD& p, double x) {
    double r = 0;
    for (int i = (int)p.size() - 1; i >= 0; --i) r = r * x + p[i];
    return r;
}
static double abs_eval(const VD& p, double x) {
    double r = 0;
    for (int i = (int)p.size() - 1; i >= 0; --i) r = r * std::abs(x) + std::abs(p[i]);
    return r;
}
static Cd eval_c(const VD& p, Cd z) {
    Cd r = 0;
    for (int i = (int)p.size() - 1; i >= 0; --i) r = r * z + p[i];
    return r;
}

// ---- 連立方程式：F_i(x) = Σ_j A_ij x_j + s_i x_i^3 + sin(x_{i+1}) − b_i （A は対角優位で、解は 1 つ）----
struct Sys {
    int n;
    MD A;
    VD s, b;
    VD F(const VD& x) const {
        VD r(n);
        for (int i = 0; i < n; ++i) {
            double v = s[i] * x[i] * x[i] * x[i] + std::sin(x[(i + 1) % n]) - b[i];
            for (int j = 0; j < n; ++j) v += A[i][j] * x[j];
            r[i] = v;
        }
        return r;
    }
    MD J(const VD& x) const {
        MD m = A;
        for (int i = 0; i < n; ++i) {
            m[i][i] += 3 * s[i] * x[i] * x[i];
            m[i][(i + 1) % n] += std::cos(x[(i + 1) % n]);
        }
        return m;
    }
};
static long long test_newton(std::mt19937_64& rng) {
    long long cases = 0;
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        Sys S;
        S.n = (int)rnd(rng, 1, it % 20 == 0 ? 12 : 5);
        const int n = S.n;
        S.A.assign(n, VD(n, 0));
        S.s.assign(n, 0);
        S.b.assign(n, 0);
        VD xs(n);
        for (int i = 0; i < n; ++i) {
            double off = 0;
            for (int j = 0; j < n; ++j)
                if (j != i) S.A[i][j] = rnd_real(rng, -1, 1), off += std::abs(S.A[i][j]);
            S.A[i][i] = off + 2.5 + rnd_real(rng, 0, 1);
            S.s[i] = rnd_real(rng, 0, 0.3);
            xs[i] = rnd_real(rng, -2, 2);
        }
        S.b.assign(n, 0.0);
        S.b = S.F(xs);  // b = F0(xs)（b なしの F）にすると F(xs) = 0
        NWT_CHECK(norm_inf(S.F(xs)) < 1e-12);
        VD x0 = xs;
        const double dist = it % 5 == 0 ? 2.0 : 0.5;
        for (double& v : x0) v += rnd_real(rng, -dist, dist);
        auto f = [&](const VD& x) { return S.F(x); };
        auto jf = [&](const VD& x) { return S.J(x); };
        const auto r1 = newton_system(f, jf, x0), r2 = newton_system_numeric(f, x0);
        if (dist <= 0.5) NWT_CHECK(r1.has_value() && r2.has_value());
        for (const auto* r : {&r1, &r2})
            if (r->has_value()) {
                NWT_CHECK(norm_inf(S.F(**r)) <= 1e-11);
                VD d(n);
                for (int i = 0; i < n; ++i) d[i] = (**r)[i] - xs[i];
                NWT_CHECK(norm_inf(d) <= 1e-7);
                ++cases;
            }
        cases += 2;
    }
    // 決まった例
    {
        auto f = [](const VD& x) { return VD{x[0] * x[0] + x[1] * x[1] - 4, x[0] - x[1]}; };
        auto jf = [](const VD& x) { return MD{{2 * x[0], 2 * x[1]}, {1, -1}}; };
        const auto r = newton_system(f, jf, VD{1, 2});
        NWT_CHECK(r && std::abs((*r)[0] - std::sqrt(2.0)) < 1e-10 && std::abs((*r)[1] - std::sqrt(2.0)) < 1e-10);
        const auto r2 = newton_system_numeric(f, VD{-1, -3});
        NWT_CHECK(r2 && std::abs((*r2)[0] + std::sqrt(2.0)) < 1e-9 && std::abs((*r2)[1] + std::sqrt(2.0)) < 1e-9);
        // 実数解がない
        auto g = [](const VD& x) { return VD{x[0] * x[0] + 1}; };
        auto gj = [](const VD& x) { return MD{{2 * x[0]}}; };
        NWT_CHECK(!newton_system(g, gj, VD{1.0}) && !newton_system_numeric(g, VD{1.0}));
        // ヤコビ行列が特異（x = 0 で F = 1 → J = 0）
        auto h = [](const VD& x) { return VD{x[0] * x[0] + 1}; };
        NWT_CHECK(!newton_system_numeric(h, VD{0.0}));
        // 初めから解なら 0 回で返る・max_iter = 0 で解でなければ nullopt
        NWT_CHECK(newton_system(f, jf, VD{std::sqrt(2.0), std::sqrt(2.0)}, 0, 1e-9).has_value());
        NWT_CHECK(!newton_system(f, jf, VD{1, 2}, 0));
        // 1 変数：cos x = x
        auto c1 = [](const VD& x) { return VD{std::cos(x[0]) - x[0]}; };
        const auto r3 = newton_system_numeric(c1, VD{0.0});
        NWT_CHECK(r3 && std::abs((*r3)[0] - 0.7390851332151607) < 1e-10);
        cases += 8;
    }
    return cases;
}

// 実数根：作った根と比べる
static long long test_real_roots_known(std::mt19937_64& rng, double* max_err) {
    long long cases = 0;
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        VD p = {(rng() & 1) ? 1.0 : -2.5};
        std::vector<double> roots;
        std::vector<int> used;
        int deg = 0, maxm = 1;
        const int k = (int)rnd(rng, 0, 5);
        for (int t = 0; t < k; ++t) {
            const int j = (int)rnd(rng, -16, 16);
            if (std::find(used.begin(), used.end(), j) != used.end()) continue;
            const int m = rnd(rng, 0, 99) < 25 ? (rnd(rng, 0, 99) < 25 ? 3 : 2) : 1;
            if (deg + m > 8) continue;
            used.push_back(j);
            roots.push_back(j * 0.25);
            maxm = std::max(maxm, m);
            for (int q = 0; q < m; ++q) p = mul_lin(p, j * 0.25), ++deg;
        }
        const int nq = (int)rnd(rng, 0, 2);
        for (int t = 0; t < nq; ++t) p = mul_quad(p, rnd_real(rng, -3, 3), rnd_real(rng, 0.5, 2));
        for (int t = 0; t < (int)rnd(rng, 0, 2); ++t) p.push_back(0.0);  // 最高次の係数が 0（無視される）
        std::sort(roots.begin(), roots.end());
        const auto got = poly_roots_real(p);
        if (got.size() != roots.size()) { std::cerr << std::setprecision(17) << "p:"; for (double v : p) std::cerr << " " << v; std::cerr << "\nroots:"; for (double v : roots) std::cerr << ' ' << v; std::cerr << "\ngot:"; for (double v : got) std::cerr << ' ' << v; std::cerr << "\n"; }
        NWT_CHECK(got.size() == roots.size());
        const double tol = maxm == 1 ? 1e-7 : (maxm == 2 ? 1e-6 : 1e-3);
        for (size_t i = 0; i < roots.size(); ++i) {
            const double e = std::abs(got[i] - roots[i]);
            *max_err = std::max(*max_err, maxm == 1 ? e : 0.0);
            NWT_CHECK(e <= tol * (1 + std::abs(roots[i])));
        }
        cases += 1 + (long long)roots.size();
    }
    return cases;
}
// 実数根：ランダムな整数係数（符号変化の全探索と比べる）
static long long test_real_roots_random(std::mt19937_64& rng) {
    long long cases = 0;
    const int G = TEST_SCALE == 1 ? 4000 : 20000;
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int d = (int)rnd(rng, 0, 10);
        std::vector<long long> ci(d + 1);
        for (auto& v : ci) v = rnd(rng, -5, 5);
        if (it % 4 == 0)
            for (int i = 0; i < d / 2; ++i) ci[i] = 0;  // x^k で割れる形
        VD p(ci.begin(), ci.end());
        const auto got = poly_roots_real(ci);  // vector<long long> も渡せる
        VD t = p;
        while (!t.empty() && t.back() == 0) t.pop_back();
        const int dd = (int)t.size() - 1;
        if (dd <= 0) {
            NWT_CHECK(got.empty());
            ++cases;
            continue;
        }
        double R = 0;
        for (int i = 0; i < dd; ++i) R = std::max(R, std::abs(t[i] / t[dd]));
        R += 1;
        for (size_t i = 0; i < got.size(); ++i) {
            NWT_CHECK(std::abs(eval_p(t, got[i])) <= 1e-11 * abs_eval(t, std::max(1.0, std::abs(got[i]))));
            NWT_CHECK(i == 0 || got[i - 1] < got[i]);
            NWT_CHECK(std::abs(got[i]) < R);
        }
        // 格子点で符号が変わる区間には必ず根がある
        double px = -R, pv = eval_p(t, px);
        for (int g = 1; g <= G; ++g) {
            const double x = -R + 2 * R * g / G, v = eval_p(t, x);
            if ((pv < 0 && v > 0) || (pv > 0 && v < 0)) {
                bool found = false;
                for (double r : got)
                    if (r >= px - 1e-9 && r <= x + 1e-9) found = true;
                NWT_CHECK(found);
            }
            px = x, pv = v;
        }
        cases += 1 + (long long)got.size();
    }
    // 小さい例
    NWT_CHECK(poly_roots_real(VD{}).empty() && poly_roots_real(VD{0, 0}).empty() && poly_roots_real(VD{5}).empty());
    NWT_CHECK(poly_roots_real(VD{-2, 0, 1}).size() == 2 && std::abs(poly_roots_real(VD{-2, 0, 1})[1] - std::sqrt(2.0)) < 1e-12);
    NWT_CHECK(poly_roots_real(VD{1, 0, 1}).empty());
    NWT_CHECK(poly_roots_real(VD{0, 0, 1}) == VD{0.0} && poly_roots_real(VD{0, 0, 0, 1}) == VD{0.0});
    NWT_CHECK(poly_roots_real(VD{1, -2, 1}).size() == 1 && std::abs(poly_roots_real(VD{1, -2, 1})[0] - 1) < 1e-9);
    NWT_CHECK(poly_roots_real(VD{3, 2}) == VD{-1.5});
    return cases + 6;
}

// 根から多項式を作り直して係数を比べる・各根の残差を見る
static long long check_rebuild(const VD& p, const std::vector<Cd>& got, bool dk, double ctol) {
    VD t = p;
    while (!t.empty() && t.back() == 0) t.pop_back();
    NWT_CHECK(got.size() == (t.empty() ? 0 : t.size() - 1));
    if (t.size() < 2) return 1;
    std::vector<Cd> q = {Cd(t.back(), 0)};
    for (const Cd& z : got) {
        std::vector<Cd> nq(q.size() + 1, Cd(0, 0));
        for (size_t i = 0; i < q.size(); ++i) nq[i + 1] += q[i], nq[i] -= z * q[i];
        q = nq;
    }
    double sc = 0;
    for (double v : t) sc += std::abs(v);
    for (size_t i = 0; i < t.size(); ++i) NWT_CHECK(std::abs(q[i] - Cd(t[i], 0)) <= ctol * sc * (dk ? 100 : 1));
    for (const Cd& z : got) NWT_CHECK(std::abs(eval_c(t, z)) <= (dk ? 1e-6 : 1e-9) * abs_eval(t, std::abs(z)));
    return 2;
}
// 複素根：作った根と比べる + 作り直す
static long long check_complex(const VD& p, const std::vector<Cd>& truth, double tol, bool dk) {
    long long cases = 0;
    const auto got = dk ? poly_roots_complex_dk(p) : poly_roots_complex(p);
    NWT_CHECK(got.size() == truth.size());
    std::vector<char> used(got.size(), 0);
    for (const Cd& z : truth) {
        int best = -1;
        for (size_t j = 0; j < got.size(); ++j)
            if (!used[j] && (best < 0 || std::abs(got[j] - z) < std::abs(got[best] - z))) best = (int)j;
        NWT_CHECK(best >= 0 && std::abs(got[best] - z) <= tol * (1 + std::abs(z)));
        used[best] = 1;
        ++cases;
    }
    return cases + check_rebuild(p, got, dk, tol < 1e-6 ? 1e-8 : 1e-5);
}
static long long test_complex_roots(std::mt19937_64& rng) {
    long long cases = 0;
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        std::vector<Cd> truth;
        VD p = {(rng() & 1) ? 1.0 : -3.0};
        int maxm = 1;
        auto far = [&](Cd z) {
            for (const Cd& w : truth)
                if (std::abs(w - z) < 0.4 || std::abs(std::conj(w) - z) < 0.4) return false;
            return std::abs(std::conj(z) - z) < 0.4 ? std::abs(z.imag()) < 1e-12 : true;
        };
        const int tries = (int)rnd(rng, 0, 6);
        for (int t = 0; t < tries && (int)truth.size() < 9; ++t) {
            const bool real_root = rnd(rng, 0, 1);
            const Cd z = real_root ? Cd(rnd_real(rng, -3, 3), 0) : Cd(rnd_real(rng, -3, 3), rnd_real(rng, 0.5, 3));
            if (!far(z)) continue;
            const int m = rnd(rng, 0, 99) < 20 ? 2 : 1;
            maxm = std::max(maxm, m);
            for (int q = 0; q < m; ++q) {
                if (real_root) p = mul_lin(p, z.real()), truth.push_back(z);
                else p = mul_quad(p, z.real(), z.imag()), truth.push_back(z), truth.push_back(std::conj(z));
            }
        }
        const int zr = (int)rnd(rng, 0, 2);  // 根 0 を x^k で
        for (int q = 0; q < zr; ++q) p.insert(p.begin(), 0.0), truth.push_back(Cd(0, 0)), maxm = std::max(maxm, zr);
        cases += check_complex(p, truth, maxm == 1 ? 1e-7 : 1e-4, false);
        cases += check_complex(p, truth, maxm == 1 ? 1e-6 : 1e-3, true);
    }
    // ランダムな整数係数（根は分からないので作り直した多項式と残差で）
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int d = (int)rnd(rng, 0, 12);
        VD p(d + 1);
        for (auto& v : p) v = (double)rnd(rng, -5, 5);
        if (it % 5 == 0)
            for (int i = 0; i < d / 2; ++i) p[i] = 0;
        cases += check_rebuild(p, poly_roots_complex(p), false, 1e-6);
        cases += check_rebuild(p, poly_roots_complex_dk(p), true, 1e-6);
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    cases += test_newton(rng);
    double max_err = 0;
    cases += test_real_roots_known(rng, &max_err);
    cases += test_real_roots_random(rng);
    cases += test_complex_roots(rng);
    std::cout << "[math_newton_multi] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_newton_multi] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int n = TEST_SCALE == 1 ? 10 : 40, Q = TEST_SCALE == 1 ? 5 : 100;
    double chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    int ok1 = 0, ok2 = 0;
    for (int q = 0; q < Q; ++q) {
        Sys S;
        S.n = n;
        S.A.assign(n, VD(n, 0));
        S.s.assign(n, 0.1);
        VD xs(n), x0(n);
        for (int i = 0; i < n; ++i) {
            double off = 0;
            for (int j = 0; j < n; ++j)
                if (j != i) S.A[i][j] = rnd_real(rng, -1, 1), off += std::abs(S.A[i][j]);
            S.A[i][i] = off + 2.5;
            xs[i] = rnd_real(rng, -2, 2);
            x0[i] = xs[i] + rnd_real(rng, -1, 1);
        }
        S.b.assign(n, 0.0);
        S.b = S.F(xs);
        const auto r = newton_system([&](const VD& x) { return S.F(x); }, [&](const VD& x) { return S.J(x); }, x0);
        if (r) ++ok1, chk += (*r)[0];
    }
    const long long t_newton = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    for (int q = 0; q < Q; ++q) {
        Sys S;
        S.n = n;
        S.A.assign(n, VD(n, 0));
        S.s.assign(n, 0.1);
        VD xs(n), x0(n);
        for (int i = 0; i < n; ++i) {
            double off = 0;
            for (int j = 0; j < n; ++j)
                if (j != i) S.A[i][j] = rnd_real(rng, -1, 1), off += std::abs(S.A[i][j]);
            S.A[i][i] = off + 2.5;
            xs[i] = rnd_real(rng, -2, 2);
            x0[i] = xs[i] + rnd_real(rng, -1, 1);
        }
        S.b.assign(n, 0.0);
        S.b = S.F(xs);
        const auto r = newton_system_numeric([&](const VD& x) { return S.F(x); }, x0);
        if (r) ++ok2, chk += (*r)[0];
    }
    const long long t_numeric = elapsed_ms(t0);
    const int D = TEST_SCALE == 1 ? 20 : 60, DC = TEST_SCALE == 1 ? 30 : 100;
    VD p(D + 1), pc(DC + 1);
    for (auto& v : p) v = rnd_real(rng, -1, 1);
    for (auto& v : pc) v = rnd_real(rng, -1, 1);
    t0 = std::chrono::steady_clock::now();
    const auto rr = poly_roots_real(p);
    const long long t_real = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto ra = poly_roots_complex(pc);
    const long long t_aberth = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto rd = poly_roots_complex_dk(pc);
    const long long t_dk = elapsed_ms(t0);
    chk += (double)rr.size() + ra[0].real() + rd[0].real();
    std::cout << "[math_newton_multi] benchmark: n = " << n << " の連立方程式を " << Q << " 問  newton_system " << t_newton << " ms（成功 " << ok1 << "）/ numeric " << t_numeric << " ms（成功 " << ok2
              << "）,  次数 " << D << " の実数根 " << t_real << " ms / 次数 " << DC << " の複素根 Aberth " << t_aberth << " ms・Durand–Kerner " << t_dk << " ms  (check " << (long long)std::abs(chk) % 1000 << ")\n";
}

}  // namespace newton_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace newton_demo {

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
#define SHOW(expr, comment) newton_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    newton_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("多変数ニュートン法・多項式の根（math_newton_multi） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  newton_system(F, J, x0, max_iter, eps) / newton_system_numeric(F, x0, max_iter, eps)\n"
              << "  poly_roots_real(coef) / poly_roots_complex(coef, max_iter, eps) / poly_roots_complex_dk(coef, max_iter, eps)\n";

    api("【1】 newton_system(F, J, x0, max_iter = 100, eps = 1e-12)", "optional<vector<double>>", "F(x) = 0 を、ヤコビ行列 J を使う減衰つきニュートン法で。|F|∞ ≤ eps になれば x、収束しなければ nullopt", "1 回 O(n^3)");
    RUN(auto F = [](const std::vector<double>& v) { return std::vector<double>{v[0] * v[0] + v[1] * v[1] - 4, v[0] - v[1]}; });  // 円 x^2 + y^2 = 4 と直線 y = x
    RUN(auto J = [](const std::vector<double>& v) { return std::vector<std::vector<double>>{{2 * v[0], 2 * v[1]}, {1, -1}}; });
    SHOW(newton_system(F, J, {1, 2}), "(√2, √2) = (1.41421356…, 1.41421356…)");
    SHOW(newton_system(F, J, {-1, -3}), "初期値の近くの解 (−√2, −√2)");
    SHOW(newton_system(F, J, {1, 2}, 1), "反復が足りない → nullopt");
    SHOW(newton_system([](const std::vector<double>& v) { return std::vector<double>{v[0] * v[0] + 1}; }, [](const std::vector<double>& v) { return std::vector<std::vector<double>>{{2 * v[0]}}; }, {1.0}), "実数解がない → nullopt");

    api("【2】 newton_system_numeric(F, x0, max_iter = 100, eps = 1e-12)", "optional<vector<double>>", "ヤコビ行列を中心差分で作る（J を書かなくてよい）", "1 回 F を 2n 回");
    SHOW(newton_system_numeric(F, {1, 2}), "J なしでも同じ解");
    SHOW(newton_system_numeric([](const std::vector<double>& v) { return std::vector<double>{std::cos(v[0]) - v[0]}; }, {0.0}), "cos x = x の解 0.739085…");

    api("【3】 poly_roots_real(coef)", "vector<double>", "実数根を全部（昇順・重複なし）。coef は低い次数から（vector<int> でもよい）", "O(N^3 × 100)");
    SHOW(poly_roots_real(std::vector<int>{-6, 11, -6, 1}), "x^3 − 6x^2 + 11x − 6 = (x − 1)(x − 2)(x − 3)");
    SHOW(poly_roots_real(std::vector<int>{-2, 0, 1}), "x^2 − 2 = 0 → ±√2");
    SHOW(poly_roots_real(std::vector<int>{1, 0, 1}), "x^2 + 1 = 0 は実数根なし");
    SHOW(poly_roots_real(std::vector<int>{1, -2, 1}), "(x − 1)^2 は重根でも 1 つだけ");
    SHOW(poly_roots_real(std::vector<int>{0, 0, 0, 1}), "x^3 = 0 → 0");

    api("【4】 poly_roots_complex(coef) / poly_roots_complex_dk(coef)", "vector<complex<double>>", "複素根を全部（重複を含めて次数と同じ個数）。Aberth 法 / Durand–Kerner 法。実部→虚部の昇順", "1 反復 O(N^2)");
    SHOW(poly_roots_complex(std::vector<int>{1, 0, 1}), "x^2 + 1 = 0 → ±i");
    SHOW(poly_roots_complex(std::vector<int>{-1, 0, 0, 0, 1}), "x^4 = 1 → ±1, ±i");
    SHOW(poly_roots_complex_dk(std::vector<int>{-6, 11, -6, 1}), "Durand–Kerner でも同じ（1, 2, 3）");
    SHOW(poly_roots_complex(std::vector<int>{0, 0, 1, 1}), "x^2 (x + 1) = 0 → 0, 0, −1");
}

}  // namespace newton_demo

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
    newton_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    newton_test::benchmark();    // 速度計測
    newton_demo::demo();         // 使い方デモ
    return 0;
}
