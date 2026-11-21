// =============================================================================
//  三重対角・巡回三重対角・上 Hessenberg の連立一次方程式（実数 / mod p / 任意の体の型、ピボット選択つきで O(N)・O(N^2)）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  対角成分とその両隣だけが 0 でない行列 A（三重対角）の連立方程式 A x = d を O(N) で解く（Thomas 法の拡張）。
//  普通の Thomas 法はピボットが 0（に近い）と壊れるので、ここでは「下の行のほうが大きければ（体の型では対角が 0 なら）行を入れ替える」
//  部分ピボット選択つきにしている（LAPACK の dgtsv と同じ。入れ替えで 2 つ右上まで成分が増えるだけで O(N) のまま）。
//  だから A が正則なら必ず解ける。特異なら nullopt（どちらにしたかの明記：「一般の方法に切り替える」のではなく「入れ替えて解く」）
//    例: 「1 次元の拡散・弾性体の釣り合い（−x[i−1] + 2 x[i] − x[i+1] = d[i]）」「mod p の三重対角の連立方程式」「輪になった N 点の釣り合い（巡回）」
//
//  添字の約束（a, b, c, d はすべて長さ n）: A[i][i] = b[i]、A[i][i−1] = a[i]（i ≥ 1）、A[i][i+1] = c[i]（i ≤ n−2）
//    三重対角では a[0] と c[n−1] は使わない。巡回では A[0][n−1] += a[0]、A[n−1][0] += c[n−1] として使う
//    （n = 2 では A[0][1] = c[0] + a[0]、A[1][0] = a[1] + c[1]、n = 1 では A[0][0] = b[0] + a[0] + c[0]）
//
//  機能一覧                                                                                      計算量
//    実数版（T = double / long double。eps は「0 とみなす」相対誤差。ピボットの絶対値 ≤ eps × (a, b, c の絶対値の最大) なら特異）
//      tridiagonal_solve(a, b, c, d, eps = 1e-12)             A x = d の解 optional<vector<T>>（特異なら nullopt）      O(N)
//      cyclic_tridiagonal_solve(a, b, c, d, eps = 1e-12)      巡回三重対角（Sherman–Morrison）                          O(N)
//      hessenberg_solve(H, d, eps = 1e-12)                    上 Hessenberg（H[i][j] は i ≤ j + 1 の成分だけ使う。H は n × n）  O(N^2)
//    mod p 版（mod は素数で 2^31 未満。値は負でも・mod 以上でもよい）
//      tridiagonal_solve_mod(a, b, c, d, mod) / cyclic_tridiagonal_solve_mod(a, b, c, d, mod) / hessenberg_solve_mod(H, d, mod)   optional<vector<long long>>
//    体の型版（T は + − * / == != と T(0) T(1) T(2) を持つ型：atcoder::modint など。割り算が体の割り算であること）
//      tridiagonal_solve_field(a, b, c, d) / cyclic_tridiagonal_solve_field(a, b, c, d) / hessenberg_solve_field(H, d)       optional<vector<T>>
//    行列式
//      tridiagonal_det(a, b, c)                               三重対角の行列式（漸化式 f[i] = b[i] f[i−1] − a[i] c[i−1] f[i−2]。double・modint・__int128 など）  O(N)
//      tridiagonal_det_mod(a, b, c, mod)                      mod p で（long long の配列）
//
//  注意: 巡回三重対角は A = T + u v^T（T は両端の対角を少し変えた三重対角）として T の連立方程式を 2 本解いて合成する（Sherman–Morrison）。
//        T が特異になる（補正の値 g を 3 通り試してもだめ）場合と、実数で残差が大きい場合は、疎な行どうしの消去（部分ピボット選択つき、
//        持ち越す 2 行と新しい 1 行から選ぶ）に切り替える。これも O(N) で、A が正則なら必ず解ける（遅くなるだけ）
//        mod は素数でなければならない（逆元をフェルマーの小定理で求める）。値は 2^31 未満
//  速さの目安: N = 2×10^5 で 実数 約 0.02 秒・mod 約 0.17 秒（巡回もほぼ同じ）、上 Hessenberg は N = 1500 で 実数 約 0.03 秒・mod 約 0.06 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    tri_test::random_test()  … 密な行列のガウスの消去法（愚直。実数・mod p）・行列式の定義どおりの展開との突き合わせ
//    tri_test::benchmark()    … 速度計測
//    tri_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace tridiag_internal {
[[noreturn]] inline void fail(const char* msg) {
    std::cerr << "tridiagonal: " << msg << "\n";
    std::abort();
}
// 計算の道具（実数・mod p・体の型で同じアルゴリズムを使うための部品）
template <class T>
struct RealOps {
    typedef T V;
    T tol, eps;  // tol = eps × (行列の成分の最大)
    V zero() const { return T(0); }
    V one() const { return T(1); }
    bool is_zero(V x) const { return std::abs(x) <= tol; }
    bool is_small(V x) const { return std::abs(x) <= eps; }  // 「1 + v^T z」のような無次元の量用
    bool swap_first(V diag, V below) const { return std::abs(below) > std::abs(diag); }
    int pick(V x0, V x1, V x2) const {  // 絶対値が最大のもの（ピボット選択）。全部 0 とみなせるなら −1
        int k = 0;
        V best = std::abs(x0);
        if (std::abs(x1) > best) k = 1, best = std::abs(x1);
        if (std::abs(x2) > best) k = 2, best = std::abs(x2);
        return best <= tol ? -1 : k;
    }
    static constexpr bool kVerify = true;  // 巡回の答えを残差で確かめる
    V mag(V x) const { return std::abs(x); }
    bool resid_ok(V r, V s) const { return std::abs(r) <= T(1e-9) * s + tol; }
    V plus(V x, V y) const { return x + y; }
    V minus(V x, V y) const { return x - y; }
    V times(V x, V y) const { return x * y; }
    V negate(V x) const { return -x; }
    V inverse(V x) const { return T(1) / x; }
    V gamma(int k, V b0) const {  // 巡回の補正の候補
        if (k == 0) return is_zero(b0) ? T(1) : -b0;
        if (k == 1) return T(1);
        return T(-2);
    }
};
template <class T>
struct FieldOps {
    typedef T V;
    V zero() const { return T(0); }
    V one() const { return T(1); }
    bool is_zero(const V& x) const { return x == T(0); }
    bool is_small(const V& x) const { return x == T(0); }
    bool swap_first(const V& diag, const V& below) const { return diag == T(0) && below != T(0); }
    int pick(const V& x0, const V& x1, const V& x2) const { return x0 != T(0) ? 0 : (x1 != T(0) ? 1 : (x2 != T(0) ? 2 : -1)); }
    static constexpr bool kVerify = false;
    V mag(const V& x) const { return x; }
    bool resid_ok(const V&, const V&) const { return true; }
    V plus(const V& x, const V& y) const { return x + y; }
    V minus(const V& x, const V& y) const { return x - y; }
    V times(const V& x, const V& y) const { return x * y; }
    V negate(const V& x) const { return T(0) - x; }
    V inverse(const V& x) const { return T(1) / x; }
    V gamma(int k, const V& b0) const {
        if (k == 0) return b0 == T(0) ? T(1) : T(0) - b0;
        if (k == 1) return T(1);
        return T(2) == T(0) ? T(1) : T(2);
    }
};
struct ModOps {
    typedef long long V;
    long long mod;
    V zero() const { return 0; }
    V one() const { return 1 % mod; }
    bool is_zero(V x) const { return x == 0; }
    bool is_small(V x) const { return x == 0; }
    bool swap_first(V diag, V below) const { return diag == 0 && below != 0; }
    int pick(V x0, V x1, V x2) const { return x0 != 0 ? 0 : (x1 != 0 ? 1 : (x2 != 0 ? 2 : -1)); }
    static constexpr bool kVerify = false;
    V mag(V x) const { return x; }
    bool resid_ok(V, V) const { return true; }
    V plus(V x, V y) const { return x + y >= mod ? x + y - mod : x + y; }
    V minus(V x, V y) const { return x >= y ? x - y : x - y + mod; }
    V times(V x, V y) const { return x * y % mod; }
    V negate(V x) const { return x ? mod - x : 0; }
    V inverse(V x) const {
        V r = 1, e = mod - 2;
        for (; e; e >>= 1, x = x * x % mod)
            if (e & 1) r = r * x % mod;
        return r;
    }
    V gamma(int k, V b0) const {
        V g = k == 0 ? (b0 ? mod - b0 : 1) : (k == 1 ? 1 : 2 % mod);
        return g ? g : 1;
    }
};
// 三重対角 A x = rhs（rhs は K 本まとめて。解は rhs の中に上書き）。部分ピボット選択つきの O(N)。特異なら false
template <int K, class Ops>
bool tri_solve(const Ops& O, const std::vector<typename Ops::V>& a, const std::vector<typename Ops::V>& b, const std::vector<typename Ops::V>& c,
               const std::array<std::vector<typename Ops::V>*, K>& rhs) {
    typedef typename Ops::V V;
    const int n = (int)b.size();
    if (n == 0) return true;
    std::vector<V> dg = b, du = c, du2(n, O.zero()), dl(n, O.zero()), ip(n, O.zero());
    for (int i = 0; i + 1 < n; ++i) dl[i] = a[i + 1];  // dl[i] = A[i+1][i]
    for (int i = 0; i + 1 < n; ++i) {
        if (O.swap_first(dg[i], dl[i])) {  // 行 i と行 i + 1 を入れ替える（行 i + 1 が新しい 2 つ右上まで伸びる）
            if (O.is_zero(dl[i])) return false;
            const V piv = dl[i];
            ip[i] = O.inverse(piv);
            const V fact = O.times(dg[i], ip[i]);
            const V t = dg[i + 1];
            dg[i + 1] = O.minus(du[i], O.times(fact, t));
            dg[i] = piv;
            du[i] = t;
            if (i + 2 < n) {
                du2[i] = du[i + 1];
                du[i + 1] = O.negate(O.times(fact, du2[i]));
            }
            for (int k = 0; k < K; ++k) {
                std::vector<V>& r = *rhs[k];
                const V r0 = r[i];
                r[i] = r[i + 1];
                r[i + 1] = O.minus(r0, O.times(fact, r[i]));
            }
        } else {
            if (O.is_zero(dg[i])) return false;
            ip[i] = O.inverse(dg[i]);
            const V fact = O.times(dl[i], ip[i]);
            dg[i + 1] = O.minus(dg[i + 1], O.times(fact, du[i]));
            for (int k = 0; k < K; ++k) {
                std::vector<V>& r = *rhs[k];
                r[i + 1] = O.minus(r[i + 1], O.times(fact, r[i]));
            }
        }
    }
    if (O.is_zero(dg[n - 1])) return false;
    ip[n - 1] = O.inverse(dg[n - 1]);
    for (int k = 0; k < K; ++k) {  // 後退代入
        std::vector<V>& x = *rhs[k];
        x[n - 1] = O.times(x[n - 1], ip[n - 1]);
        for (int i = n - 2; i >= 0; --i) {
            V s = O.minus(x[i], O.times(du[i], x[i + 1]));
            if (i + 2 < n) s = O.minus(s, O.times(du2[i], x[i + 2]));
            x[i] = O.times(s, ip[i]);
        }
    }
    return true;
}
template <class Ops>
bool tri_solve1(const Ops& O, const std::vector<typename Ops::V>& a, const std::vector<typename Ops::V>& b, const std::vector<typename Ops::V>& c,
                std::vector<typename Ops::V>& x) {
    return tri_solve<1, Ops>(O, a, b, c, std::array<std::vector<typename Ops::V>*, 1>{&x});
}
// 巡回三重対角を、疎な行どうしの消去（部分ピボット選択つき）で直接解く（n ≥ 3）。A が正則なら必ず解ける。Sherman–Morrison が使えない入力用
template <class Ops>
bool cyc_direct(const Ops& O, const std::vector<typename Ops::V>& a, const std::vector<typename Ops::V>& b, const std::vector<typename Ops::V>& c,
                const std::vector<typename Ops::V>& d, std::vector<typename Ops::V>& x) {
    typedef typename Ops::V V;
    typedef std::pair<int, V> E;
    const int n = (int)b.size();
    std::vector<std::vector<E>> row(n);
    std::vector<V> rh = d;
    auto add = [&](int i, int j, const V& v) {
        for (E& e : row[i])
            if (e.first == j) {
                e.second = O.plus(e.second, v);
                return;
            }
        row[i].push_back(E(j, v));
    };
    auto get = [&](int i, int j) {
        for (const E& e : row[i])
            if (e.first == j) return e.second;
        return O.zero();
    };
    for (int i = 0; i < n; ++i) add(i, i, b[i]), add(i, (i + n - 1) % n, a[i]), add(i, (i + 1) % n, c[i]);
    // 列 cc を消す。候補の行は「持ち越した 2 行 u, v」と新しい行 cc + 1（これ以外の行は列 cc に成分がない）
    std::vector<int> prow(n, -1);
    std::vector<V> pinv(n, O.zero());
    int u = 0, v = n - 1;
    for (int cc = 0; cc + 2 < n; ++cc) {
        const int cand[3] = {u, v, cc + 1};
        const V val[3] = {get(cand[0], cc), get(cand[1], cc), get(cand[2], cc)};
        const int k = O.pick(val[0], val[1], val[2]);
        if (k < 0) return false;
        const int P = cand[k];
        prow[cc] = P;
        pinv[cc] = O.inverse(val[k]);
        int nxt[2], t = 0;
        for (int m = 0; m < 3; ++m) {
            if (m == k) continue;
            const int Q = cand[m];
            const V f = O.times(val[m], pinv[cc]);
            const std::vector<E> pr = row[P];
            for (const E& e : pr) add(Q, e.first, O.negate(O.times(f, e.second)));
            rh[Q] = O.minus(rh[Q], O.times(f, rh[P]));
            for (size_t j = 0; j < row[Q].size(); ++j)
                if (row[Q][j].first == cc) {
                    row[Q].erase(row[Q].begin() + j);
                    break;
                }
            nxt[t++] = Q;
        }
        u = nxt[0], v = nxt[1];
    }
    // 残った 2 行は列 n − 2, n − 1 だけ
    const V m0 = get(u, n - 2), m1 = get(v, n - 2);
    const int k = O.pick(m0, m1, O.zero());
    if (k < 0) return false;
    const int P = k == 0 ? u : v, Q = k == 0 ? v : u;
    const V ip = O.inverse(k == 0 ? m0 : m1), f = O.times(k == 0 ? m1 : m0, ip);
    const V q1 = O.minus(get(Q, n - 1), O.times(f, get(P, n - 1)));
    if (O.is_zero(q1)) return false;
    x.assign(n, O.zero());
    x[n - 1] = O.times(O.minus(rh[Q], O.times(f, rh[P])), O.inverse(q1));
    x[n - 2] = O.times(O.minus(rh[P], O.times(get(P, n - 1), x[n - 1])), ip);
    for (int cc = n - 3; cc >= 0; --cc) {
        const int R = prow[cc];
        V s = rh[R];
        for (const E& e : row[R])
            if (e.first > cc) s = O.minus(s, O.times(e.second, x[e.first]));
        x[cc] = O.times(s, pinv[cc]);
    }
    return true;
}
// 巡回三重対角（Sherman–Morrison）。x に解を入れる。解けなければ false
template <class Ops>
bool cyc_solve(const Ops& O, const std::vector<typename Ops::V>& a, const std::vector<typename Ops::V>& b, const std::vector<typename Ops::V>& c,
               const std::vector<typename Ops::V>& d, std::vector<typename Ops::V>& x) {
    typedef typename Ops::V V;
    const int n = (int)b.size();
    x = d;
    if (n == 0) return true;
    if (n == 1) {
        const V v = O.plus(O.plus(b[0], a[0]), c[0]);
        if (O.is_zero(v)) return false;
        x[0] = O.times(d[0], O.inverse(v));
        return true;
    }
    if (n == 2) {  // 両側の隣が同じ列なので、足し合わせた三重対角
        std::vector<V> a2 = {O.zero(), O.plus(a[1], c[1])}, c2 = {O.plus(c[0], a[0]), O.zero()};
        return tri_solve1(O, a2, b, c2, x);
    }
    const V p = a[0], q = c[n - 1];  // A[0][n−1] と A[n−1][0]
    if (O.is_zero(p) && O.is_zero(q)) return tri_solve1(O, a, b, c, x);  // 巡回の成分がなければ普通の三重対角
    for (int k = 0; k < 3; ++k) {  // A = T + u v^T（u = (g, 0, …, 0, q)、v = (1, 0, …, 0, p / g)）。T が特異なら g を変える
        const V g = O.gamma(k, b[0]), ig = O.inverse(g);
        std::vector<V> tb = b, y = d, z(n, O.zero());
        tb[0] = O.minus(b[0], g);
        tb[n - 1] = O.minus(b[n - 1], O.times(O.times(q, p), ig));
        z[0] = g;
        z[n - 1] = q;
        if (!tri_solve<2, Ops>(O, a, tb, c, std::array<std::vector<V>*, 2>{&y, &z})) continue;
        const V vn = O.times(p, ig);
        const V vy = O.plus(y[0], O.times(vn, y[n - 1])), vz = O.plus(z[0], O.times(vn, z[n - 1]));
        const V den = O.plus(O.one(), vz);
        if (O.is_small(den)) return false;  // det A = det T × (1 + v^T z) = 0
        const V coef = O.times(vy, O.inverse(den));
        for (int i = 0; i < n; ++i) x[i] = O.minus(y[i], O.times(coef, z[i]));
        if (Ops::kVerify) {  // 実数：T が特異に近いと精度が落ちるので、残差が大きければ直接解く方法にする
            bool ok = true;
            for (int i = 0; i < n && ok; ++i) {
                const V xl = x[i == 0 ? n - 1 : i - 1], xr = x[i == n - 1 ? 0 : i + 1];
                const V t1 = O.times(a[i], xl), t2 = O.times(b[i], x[i]), t3 = O.times(c[i], xr);
                const V r = O.minus(O.plus(O.plus(t1, t2), t3), d[i]);
                ok = O.resid_ok(r, O.plus(O.plus(O.mag(t1), O.mag(t2)), O.plus(O.mag(t3), O.mag(d[i]))));
            }
            if (!ok) break;
        }
        return true;
    }
    return cyc_direct(O, a, b, c, d, x);  // g をどう変えても T が特異だった（A は正則かもしれない）
}
// 上 Hessenberg（H[i][j] は i ≤ j + 1 だけ使う）の連立方程式。O(N^2)。隣り合う 2 行の入れ替え（ピボット選択）つき
template <class Ops>
bool hess_solve(const Ops& O, std::vector<std::vector<typename Ops::V>> H, std::vector<typename Ops::V> d, std::vector<typename Ops::V>& x) {
    typedef typename Ops::V V;
    const int n = (int)d.size();
    if ((int)H.size() != n) fail("hessenberg_solve: H must be n x n");
    for (int i = 0; i < n; ++i)
        if ((int)H[i].size() != n) fail("hessenberg_solve: H must be n x n");
    std::vector<V> ip(n, O.zero());
    for (int i = 0; i < n; ++i) {
        if (i + 1 < n && O.swap_first(H[i][i], H[i + 1][i])) {
            std::swap(H[i], H[i + 1]);
            std::swap(d[i], d[i + 1]);
        }
        if (O.is_zero(H[i][i])) return false;
        ip[i] = O.inverse(H[i][i]);
        if (i + 1 < n) {
            const V f = O.times(H[i + 1][i], ip[i]);
            for (int j = i + 1; j < n; ++j) H[i + 1][j] = O.minus(H[i + 1][j], O.times(f, H[i][j]));
            d[i + 1] = O.minus(d[i + 1], O.times(f, d[i]));
        }
    }
    x.assign(n, O.zero());
    for (int i = n - 1; i >= 0; --i) {
        V s = d[i];
        for (int j = i + 1; j < n; ++j) s = O.minus(s, O.times(H[i][j], x[j]));
        x[i] = O.times(s, ip[i]);
    }
    return true;
}
template <class T>
RealOps<T> real_ops(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c, double eps) {
    static_assert(std::is_floating_point<T>::value, "T must be double / long double");
    T mx = 0;
    for (const T& v : a) mx = std::max(mx, std::abs(v));
    for (const T& v : b) mx = std::max(mx, std::abs(v));
    for (const T& v : c) mx = std::max(mx, std::abs(v));
    return RealOps<T>{(T)eps * mx, (T)eps};
}
inline std::vector<long long> reduce_mod(const std::vector<long long>& v, long long mod) {
    std::vector<long long> r(v.size());
    for (size_t i = 0; i < v.size(); ++i) r[i] = ((v[i] % mod) + mod) % mod;
    return r;
}
inline void check_sizes(size_t n, size_t a, size_t c, size_t d) {
    if (a != n || c != n || d != n) fail("a, b, c, d must have the same length");
}
}  // namespace tridiag_internal

// ---- 実数版 ----
template <class T>
std::optional<std::vector<T>> tridiagonal_solve(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c, std::vector<T> d, double eps = 1e-12) {
    tridiag_internal::check_sizes(b.size(), a.size(), c.size(), d.size());
    const auto O = tridiag_internal::real_ops(a, b, c, eps);
    if (!tridiag_internal::tri_solve1(O, a, b, c, d)) return std::nullopt;
    return d;
}
template <class T>
std::optional<std::vector<T>> cyclic_tridiagonal_solve(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c, const std::vector<T>& d, double eps = 1e-12) {
    tridiag_internal::check_sizes(b.size(), a.size(), c.size(), d.size());
    const auto O = tridiag_internal::real_ops(a, b, c, eps);
    std::vector<T> x;
    if (!tridiag_internal::cyc_solve(O, a, b, c, d, x)) return std::nullopt;
    return x;
}
template <class T>
std::optional<std::vector<T>> hessenberg_solve(const std::vector<std::vector<T>>& H, const std::vector<T>& d, double eps = 1e-12) {
    T mx = 0;
    for (const auto& row : H)
        for (const T& v : row) mx = std::max(mx, std::abs(v));
    const tridiag_internal::RealOps<T> O{(T)eps * mx, (T)eps};
    std::vector<T> x;
    if (!tridiag_internal::hess_solve(O, H, d, x)) return std::nullopt;
    return x;
}
// ---- mod p 版（mod は素数・2^31 未満）----
inline std::optional<std::vector<long long>> tridiagonal_solve_mod(const std::vector<long long>& a, const std::vector<long long>& b, const std::vector<long long>& c, const std::vector<long long>& d, long long mod) {
    using namespace tridiag_internal;
    check_sizes(b.size(), a.size(), c.size(), d.size());
    std::vector<long long> x = reduce_mod(d, mod);
    if (!tri_solve1(ModOps{mod}, reduce_mod(a, mod), reduce_mod(b, mod), reduce_mod(c, mod), x)) return std::nullopt;
    return x;
}
inline std::optional<std::vector<long long>> cyclic_tridiagonal_solve_mod(const std::vector<long long>& a, const std::vector<long long>& b, const std::vector<long long>& c, const std::vector<long long>& d, long long mod) {
    using namespace tridiag_internal;
    check_sizes(b.size(), a.size(), c.size(), d.size());
    std::vector<long long> x;
    if (!cyc_solve(ModOps{mod}, reduce_mod(a, mod), reduce_mod(b, mod), reduce_mod(c, mod), reduce_mod(d, mod), x)) return std::nullopt;
    return x;
}
inline std::optional<std::vector<long long>> hessenberg_solve_mod(std::vector<std::vector<long long>> H, const std::vector<long long>& d, long long mod) {
    using namespace tridiag_internal;
    for (auto& row : H) row = reduce_mod(row, mod);
    std::vector<long long> x;
    if (!hess_solve(ModOps{mod}, std::move(H), reduce_mod(d, mod), x)) return std::nullopt;
    return x;
}
// ---- 体の型版（atcoder::modint など）----
template <class T>
std::optional<std::vector<T>> tridiagonal_solve_field(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c, std::vector<T> d) {
    tridiag_internal::check_sizes(b.size(), a.size(), c.size(), d.size());
    if (!tridiag_internal::tri_solve1(tridiag_internal::FieldOps<T>(), a, b, c, d)) return std::nullopt;
    return d;
}
template <class T>
std::optional<std::vector<T>> cyclic_tridiagonal_solve_field(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c, const std::vector<T>& d) {
    tridiag_internal::check_sizes(b.size(), a.size(), c.size(), d.size());
    std::vector<T> x;
    if (!tridiag_internal::cyc_solve(tridiag_internal::FieldOps<T>(), a, b, c, d, x)) return std::nullopt;
    return x;
}
template <class T>
std::optional<std::vector<T>> hessenberg_solve_field(std::vector<std::vector<T>> H, const std::vector<T>& d) {
    std::vector<T> x;
    if (!tridiag_internal::hess_solve(tridiag_internal::FieldOps<T>(), std::move(H), d, x)) return std::nullopt;
    return x;
}
// ---- 行列式 ----
template <class T>
T tridiagonal_det(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c) {
    tridiag_internal::check_sizes(b.size(), a.size(), c.size(), b.size());
    T prev = T(1), cur = T(1);
    for (size_t i = 0; i < b.size(); ++i) {
        const T nx = i == 0 ? b[0] : b[i] * cur - a[i] * c[i - 1] * prev;
        prev = cur, cur = nx;
    }
    return cur;
}
inline long long tridiagonal_det_mod(const std::vector<long long>& a, const std::vector<long long>& b, const std::vector<long long>& c, long long mod) {
    tridiag_internal::check_sizes(b.size(), a.size(), c.size(), b.size());
    long long prev = 1 % mod, cur = 1 % mod;
    for (size_t i = 0; i < b.size(); ++i) {
        const long long bi = ((b[i] % mod) + mod) % mod;
        long long nx = bi;
        if (i > 0) {
            const long long ai = ((a[i] % mod) + mod) % mod, ci = ((c[i - 1] % mod) + mod) % mod;
            nx = (bi * cur % mod - ai * ci % mod * prev % mod + mod) % mod;
        }
        prev = cur, cur = nx;
    }
    return cur;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace tri_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define TRI_CHECK(...)                                                                          \
    do {                                                                                       \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[math_tridiagonal] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

typedef long double ld;
typedef std::vector<ld> VD;
typedef std::vector<ll> VL;
typedef std::vector<VD> MD;
typedef std::vector<VL> ML;

// テスト用の体の型（mod M。atcoder::modint の代わり）
template <ll M>
struct TM {
    ll v = 0;
    TM() {}
    TM(ll x) : v(((x % M) + M) % M) {}
    TM operator+(const TM& o) const { return TM(v + o.v); }
    TM operator-(const TM& o) const { return TM(v - o.v + M); }
    TM operator*(const TM& o) const { return TM(v * o.v % M); }
    TM operator/(const TM& o) const {
        ll r = 1, e = M - 2, x = o.v;
        for (; e; e >>= 1, x = x * x % M)
            if (e & 1) r = r * x % M;
        return TM(v * r % M);
    }
    bool operator==(const TM& o) const { return v == o.v; }
    bool operator!=(const TM& o) const { return v != o.v; }
};

static VL reduce_vec(const VL& v, ll mod) {
    VL r(v.size());
    for (size_t i = 0; i < v.size(); ++i) r[i] = ((v[i] % mod) + mod) % mod;
    return r;
}

// ---- 愚直：密な行列のガウスの消去法 ----
static std::optional<VD> dense_solve(MD A, VD d) {
    const int n = (int)d.size();
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int i = c + 1; i < n; ++i)
            if (std::abs(A[i][c]) > std::abs(A[p][c])) p = i;
        if (std::abs(A[p][c]) < 1e-11L) return std::nullopt;
        std::swap(A[p], A[c]);
        std::swap(d[p], d[c]);
        for (int i = c + 1; i < n; ++i) {
            const ld f = A[i][c] / A[c][c];
            for (int j = c; j < n; ++j) A[i][j] -= f * A[c][j];
            d[i] -= f * d[c];
        }
    }
    VD x(n);
    for (int i = n - 1; i >= 0; --i) {
        ld s = d[i];
        for (int j = i + 1; j < n; ++j) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
    return x;
}
static ld dense_det(MD A) {
    const int n = (int)A.size();
    ld det = 1;
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int i = c + 1; i < n; ++i)
            if (std::abs(A[i][c]) > std::abs(A[p][c])) p = i;
        if (A[p][c] == 0) return 0;
        if (p != c) std::swap(A[p], A[c]), det = -det;
        det *= A[c][c];
        for (int i = c + 1; i < n; ++i) {
            const ld f = A[i][c] / A[c][c];
            for (int j = c; j < n; ++j) A[i][j] -= f * A[c][j];
        }
    }
    return det;
}
static ll pw_mod(ll x, ll e, ll m) {
    ll r = 1 % m;
    x %= m;
    for (; e; e >>= 1, x = x * x % m)
        if (e & 1) r = r * x % m;
    return r;
}
// mod p の密なガウスの消去法。唯一の解がなければ nullopt。det があれば行列式も返す
static std::optional<VL> dense_solve_mod(ML A, VL d, ll mod, ll* det_out = nullptr) {
    const int n = (int)d.size();
    ll det = 1 % mod;
    bool singular = false;
    for (int c = 0; c < n && !singular; ++c) {
        int p = -1;
        for (int i = c; i < n; ++i)
            if (A[i][c] % mod) {
                p = i;
                break;
            }
        if (p < 0) {
            singular = true;
            det = 0;
            break;
        }
        if (p != c) std::swap(A[p], A[c]), std::swap(d[p], d[c]), det = (mod - det) % mod;
        det = det * A[c][c] % mod;
        const ll inv = pw_mod(A[c][c], mod - 2, mod);
        for (int i = c + 1; i < n; ++i) {
            const ll f = A[i][c] * inv % mod;
            if (!f) continue;
            for (int j = c; j < n; ++j) A[i][j] = ((A[i][j] - f * A[c][j]) % mod + mod) % mod;
            d[i] = ((d[i] - f * d[c]) % mod + mod) % mod;
        }
    }
    if (det_out) *det_out = singular ? 0 : det;
    if (singular) return std::nullopt;
    VL x(n);
    for (int i = n - 1; i >= 0; --i) {
        ll s = d[i];
        for (int j = i + 1; j < n; ++j) s = ((s - A[i][j] * x[j]) % mod + mod) % mod;
        x[i] = s * pw_mod(A[i][i], mod - 2, mod) % mod;
    }
    return x;
}
// 三重対角（cyc なら巡回）を密な行列に
template <class T>
static std::vector<std::vector<T>> to_dense(const std::vector<T>& a, const std::vector<T>& b, const std::vector<T>& c, bool cyc) {
    const int n = (int)b.size();
    std::vector<std::vector<T>> A(n, std::vector<T>(n, T(0)));
    for (int i = 0; i < n; ++i) {
        A[i][i] = A[i][i] + b[i];
        if (cyc) {
            A[i][(i + n - 1) % n] = A[i][(i + n - 1) % n] + a[i];
            A[i][(i + 1) % n] = A[i][(i + 1) % n] + c[i];
        } else {
            if (i >= 1) A[i][i - 1] = A[i][i - 1] + a[i];
            if (i + 1 < n) A[i][i + 1] = A[i][i + 1] + c[i];
        }
    }
    return A;
}
static ld max_abs(const VD& v) {
    ld m = 0;
    for (ld x : v) m = std::max(m, std::abs(x));
    return m;
}
template <class T>
static VD to_ld(const std::vector<T>& v) {
    return VD(v.begin(), v.end());
}
static ld rnd_real(std::mt19937_64& rng) { return (ld)rnd(rng, -1000000, 1000000) / 1000000; }

// 実数の連立方程式 1 件：密な愚直解と比べる。条件が悪い（解が大きい）ものは比べない
template <class T>
static long long check_real_case(std::mt19937_64& rng, int n, int type, bool cyc) {
    std::vector<T> a(n), b(n), c(n), d(n);
    for (int i = 0; i < n; ++i) {
        a[i] = (T)rnd_real(rng), c[i] = (T)rnd_real(rng), d[i] = (T)rnd_real(rng) * 5;
        if (type == 0) {  // 対角優位
            b[i] = (T)(std::abs(a[i]) + std::abs(c[i]) + (T)(0.5 + std::abs(rnd_real(rng)))) * (rnd(rng, 0, 1) ? 1 : -1);
        } else if (type == 1) {
            b[i] = (T)rnd_real(rng) * 2;
        } else {  // 対角が 0 のことが多い（ピボットの入れ替えが必要）
            b[i] = rnd(rng, 0, 99) < 40 ? T(0) : (T)rnd_real(rng);
        }
    }
    const auto A = to_dense<ld>(to_ld(a), to_ld(b), to_ld(c), cyc);
    const auto ref = dense_solve(A, to_ld(d));
    const auto got = cyc ? cyclic_tridiagonal_solve(a, b, c, d) : tridiagonal_solve(a, b, c, d);
    if (!ref) return 0;  // ほぼ特異
    const ld mx = max_abs(*ref);
    if (mx > 1e4L) return 0;  // 条件が悪い
    TRI_CHECK(got.has_value());
    TRI_CHECK((int)got->size() == n);
    const ld tol = (std::is_same<T, double>::value ? 1e-7L : 1e-10L) * (1 + mx);
    for (int i = 0; i < n; ++i) TRI_CHECK(std::abs((ld)(*got)[i] - (*ref)[i]) <= tol);
    return 1;
}

// mod p の連立方程式 1 件：密な愚直解と完全に一致するか（唯一の解がなければ nullopt）
static long long check_mod_case(std::mt19937_64& rng, int n, ll mod, int zero_pct, bool cyc, long long* fails) {
    VL a(n), b(n), c(n), d(n);
    for (int i = 0; i < n; ++i) {
        a[i] = rnd(rng, -3 * mod, 3 * mod), c[i] = rnd(rng, 0, mod - 1), d[i] = rnd(rng, 0, mod - 1);
        b[i] = rnd(rng, 0, 99) < zero_pct ? 0 : rnd(rng, 0, mod - 1);
        if (rnd(rng, 0, 99) < zero_pct / 2) a[i] = 0;
        if (rnd(rng, 0, 99) < zero_pct / 2) c[i] = 0;
    }
    const auto A = to_dense<ll>(VL(a), VL(b), VL(c), cyc);
    // to_dense は mod を取らないので密な愚直側で正規化
    ML Am = A;
    for (auto& r : Am)
        for (auto& v : r) v = ((v % mod) + mod) % mod;
    ll det_ref = 0;
    const auto ref = dense_solve_mod(Am, reduce_vec(d, mod), mod, &det_ref);
    const auto got = cyc ? cyclic_tridiagonal_solve_mod(a, b, c, d, mod) : tridiagonal_solve_mod(a, b, c, d, mod);
    if (cyc && ref && !got) {  // 退化した入力で巡回が失敗する場合を数える（仕様どおり：mod が小さいときだけ許す）
        TRI_CHECK(false);
        ++*fails;
        return 1;
    }
    TRI_CHECK(got.has_value() == ref.has_value());
    if (ref) TRI_CHECK(*got == *ref);
    if (!cyc) TRI_CHECK(tridiagonal_det_mod(a, b, c, mod) == det_ref);
    return 2;
}

// 上 Hessenberg（実数）1 件
template <class T>
static long long check_hess_real(std::mt19937_64& rng, int n, int type) {
    std::vector<std::vector<T>> H(n, std::vector<T>(n, T(0)));
    std::vector<T> d(n);
    MD A(n, VD(n, 0));
    for (int i = 0; i < n; ++i) {
        d[i] = (T)rnd_real(rng) * 5;
        for (int j = std::max(0, i - 1); j < n; ++j) {
            T v = (T)rnd_real(rng);
            if (type == 2 && rnd(rng, 0, 99) < 35) v = 0;
            if (type == 0 && i == j) v += (T)(i + 1 < n && j + 1 <= n ? (v < 0 ? -1 : 1) * (T)(n + 1) / 2 : 1);
            H[i][j] = v, A[i][j] = v;
        }
        for (int j = 0; j < i - 1; ++j) H[i][j] = (T)777;  // 使わない成分は何が入っていても関係ない
    }
    const auto ref = dense_solve(A, to_ld(d));
    const auto got = hessenberg_solve(H, d);
    if (!ref) return 0;
    const ld mx = max_abs(*ref);
    if (mx > 1e4L) return 0;
    TRI_CHECK(got.has_value());
    const ld tol = (std::is_same<T, double>::value ? 1e-7L : 1e-10L) * (1 + mx);
    for (int i = 0; i < n; ++i) TRI_CHECK(std::abs((ld)(*got)[i] - (*ref)[i]) <= tol);
    return 1;
}
// 上 Hessenberg（mod p・体の型）1 件
template <ll M>
static long long check_hess_mod(std::mt19937_64& rng, int n, int zero_pct) {
    ML H(n, VL(n, 0));
    VL d(n);
    for (int i = 0; i < n; ++i) {
        d[i] = rnd(rng, -M, 2 * M);
        for (int j = std::max(0, i - 1); j < n; ++j) H[i][j] = rnd(rng, 0, 99) < zero_pct ? 0 : rnd(rng, -2 * M, 2 * M);
    }
    ML Hu = H;  // 下三角側に雑音を入れても無視されること
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i - 1; ++j) Hu[i][j] = rnd(rng, 0, M - 1);
    ML Am = H;
    for (auto& r : Am)
        for (auto& v : r) v = ((v % M) + M) % M;
    const auto ref = dense_solve_mod(Am, reduce_vec(d, M), M);
    const auto got = hessenberg_solve_mod(Hu, d, M);
    TRI_CHECK(got.has_value() == ref.has_value());
    if (ref) TRI_CHECK(*got == *ref);
    std::vector<std::vector<TM<M>>> HF(n, std::vector<TM<M>>(n));
    std::vector<TM<M>> dF(n);
    for (int i = 0; i < n; ++i) {
        dF[i] = TM<M>(d[i]);
        for (int j = 0; j < n; ++j) HF[i][j] = TM<M>(Hu[i][j]);
    }
    const auto gf = hessenberg_solve_field(HF, dF);
    TRI_CHECK(gf.has_value() == ref.has_value());
    if (ref)
        for (int i = 0; i < n; ++i) TRI_CHECK((*gf)[i].v == (*ref)[i]);
    return 4;
}
// 体の型（TM）の三重対角・巡回・行列式 1 件
template <ll M>
static long long check_field_case(std::mt19937_64& rng, int n, int zero_pct, bool cyc, long long* fails) {
    VL a(n), b(n), c(n), d(n);
    std::vector<TM<M>> fa(n), fb(n), fc(n), fd(n);
    for (int i = 0; i < n; ++i) {
        a[i] = rnd(rng, 0, M - 1), c[i] = rnd(rng, 0, M - 1), d[i] = rnd(rng, 0, M - 1);
        b[i] = rnd(rng, 0, 99) < zero_pct ? 0 : rnd(rng, 0, M - 1);
        fa[i] = TM<M>(a[i]), fb[i] = TM<M>(b[i]), fc[i] = TM<M>(c[i]), fd[i] = TM<M>(d[i]);
    }
    ML Am = to_dense<ll>(a, b, c, cyc);
    for (auto& r : Am)
        for (auto& v : r) v = ((v % M) + M) % M;
    ll det_ref = 0;
    const auto ref = dense_solve_mod(Am, d, M, &det_ref);
    const auto got = cyc ? cyclic_tridiagonal_solve_field(fa, fb, fc, fd) : tridiagonal_solve_field(fa, fb, fc, fd);
    if (cyc && ref && !got) {
        TRI_CHECK(false);
        ++*fails;
        return 1;
    }
    TRI_CHECK(got.has_value() == ref.has_value());
    if (ref)
        for (int i = 0; i < n; ++i) TRI_CHECK((*got)[i].v == (*ref)[i]);
    if (!cyc) TRI_CHECK(tridiagonal_det(fa, fb, fc).v == det_ref);
    return 3;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0, fails = 0;
    auto nsize = [&](int it) { return it % 25 == 0 ? (int)rnd(rng, 30, 150) : (int)rnd(rng, 0, 12); };
    // 1. 実数の三重対角・巡回三重対角（密なガウスの消去法と比べる）
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = nsize(it), type = it % 3;
        cases += check_real_case<double>(rng, n, type, false);
        cases += check_real_case<long double>(rng, n, type, false);
        cases += check_real_case<double>(rng, n, type, true);
        cases += check_real_case<long double>(rng, n, type, true);
        ++cases;
    }
    // 2. 特異（零行）は nullopt
    for (int n = 1; n <= 8; ++n) {
        VD a(n, 1), b(n, 2), c(n, 1), d(n, 1);
        const int z = n / 2;
        a[z] = b[z] = c[z] = 0;
        TRI_CHECK(!tridiagonal_solve(a, b, c, d));
        TRI_CHECK(!tridiagonal_solve_mod(VL(a.begin(), a.end()), VL(b.begin(), b.end()), VL(c.begin(), c.end()), VL(d.begin(), d.end()), 998244353));
        if (n >= 2) TRI_CHECK(!cyclic_tridiagonal_solve(a, b, c, d));
        cases += 2 + (n >= 2);
    }
    TRI_CHECK(tridiagonal_solve(VD{}, VD{}, VD{}, VD{}) && tridiagonal_solve(VD{}, VD{}, VD{}, VD{})->empty());
    TRI_CHECK(cyclic_tridiagonal_solve(VD{}, VD{}, VD{}, VD{}) && hessenberg_solve(std::vector<VD>{}, VD{}) && hessenberg_solve_mod({}, {}, 7)->empty());
    TRI_CHECK(!tridiagonal_solve(VD{0}, VD{0}, VD{0}, VD{1}));
    TRI_CHECK(tridiagonal_solve(VD{0}, VD{4}, VD{0}, VD{2}) && std::abs((*tridiagonal_solve(VD{0}, VD{4}, VD{0}, VD{2}))[0] - 0.5L) < 1e-15L);
    cases += 4;
    // 3. 実数の上 Hessenberg
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const int n = it % 25 == 0 ? (int)rnd(rng, 30, 120) : (int)rnd(rng, 0, 12);
        cases += check_hess_real<double>(rng, n, it % 3) + check_hess_real<long double>(rng, n, it % 3);
        ++cases;
    }
    // 4. mod p：ピボットが 0 になる入力も多く含める（零の割合を変える）
    const ll mods[] = {2, 3, 5, 7, 11, 13, 998244353, 1000000007, 2147483647};
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const ll mod = mods[it % 9];
        const int n = nsize(it), zp = (int)rnd(rng, 0, 60);
        cases += check_mod_case(rng, n, mod, zp, false, &fails);
        cases += check_mod_case(rng, n, mod, zp, true, &fails);
    }
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = it % 25 == 0 ? (int)rnd(rng, 30, 100) : (int)rnd(rng, 0, 10), zp = (int)rnd(rng, 0, 50);
        cases += check_hess_mod<7>(rng, n, zp) + check_hess_mod<998244353>(rng, n, zp) + check_hess_mod<2>(rng, n, zp);
    }
    // 5. 体の型（TM）
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = nsize(it), zp = (int)rnd(rng, 0, 50);
        cases += check_field_case<998244353>(rng, n, zp, false, &fails) + check_field_case<998244353>(rng, n, zp, true, &fails);
        cases += check_field_case<13>(rng, n, zp, false, &fails) + check_field_case<13>(rng, n, zp, true, &fails);
        cases += check_field_case<5>(rng, n, zp, false, &fails) + check_field_case<5>(rng, n, zp, true, &fails);
    }
    // 5b. 直接解法 cyc_direct（Sherman–Morrison を通さず）を mod で直接比べる
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const ll mod = mods[it % 9];
        const int n = (int)rnd(rng, 3, it % 20 == 0 ? 80 : 10), zp = (int)rnd(rng, 0, 70);
        VL a(n), b(n), c(n), d(n);
        for (int i = 0; i < n; ++i) {
            a[i] = rnd(rng, 0, mod - 1), c[i] = rnd(rng, 0, mod - 1), d[i] = rnd(rng, 0, mod - 1);
            b[i] = rnd(rng, 0, 99) < zp ? 0 : rnd(rng, 0, mod - 1);
            if (rnd(rng, 0, 99) < zp / 2) a[i] = 0;
            if (rnd(rng, 0, 99) < zp / 2) c[i] = 0;
        }
        ML Am = to_dense<ll>(a, b, c, true);
        for (auto& r : Am)
            for (auto& v : r) v = ((v % mod) + mod) % mod;
        const auto ref = dense_solve_mod(Am, d, mod);
        VL x;
        const bool ok = tridiag_internal::cyc_direct(tridiag_internal::ModOps{mod}, a, b, c, d, x);
        TRI_CHECK(ok == ref.has_value());
        if (ref) TRI_CHECK(x == *ref);
        cases += 2;
    }
    // 6. 行列式：実数（定義どおりの密な消去）・整数（__int128 で正確）
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 8);
        std::vector<__int128> ia(n), ib(n), ic(n);
        VD da(n), db(n), dc(n);
        for (int i = 0; i < n; ++i) {
            ia[i] = rnd(rng, -5, 5), ib[i] = rnd(rng, -5, 5), ic[i] = rnd(rng, -5, 5);
            da[i] = (ld)ia[i], db[i] = (ld)ib[i], dc[i] = (ld)ic[i];
        }
        const ld ref = n == 0 ? 1 : dense_det(to_dense<ld>(da, db, dc, false));
        const __int128 got = tridiagonal_det(ia, ib, ic);
        TRI_CHECK(std::abs((ld)got - ref) < 1e-6L);
        TRI_CHECK(std::abs(tridiagonal_det(da, db, dc) - ref) < 1e-6L);
        ++cases;
    }
    std::cout << "[math_tridiagonal] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_tridiagonal] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000, M = TEST_SCALE == 1 ? 100 : 1500;
    const ll mod = 998244353;
    std::vector<double> a(N), b(N), c(N), d(N);
    VL ma(N), mb(N), mc(N), md(N);
    for (int i = 0; i < N; ++i) {
        a[i] = rnd_real(rng), c[i] = rnd_real(rng), d[i] = rnd_real(rng);
        b[i] = std::abs(a[i]) + std::abs(c[i]) + 1;
        ma[i] = rnd(rng, 0, mod - 1), mb[i] = rnd(rng, 1, mod - 1), mc[i] = rnd(rng, 0, mod - 1), md[i] = rnd(rng, 0, mod - 1);
    }
    double chk = 0;
    auto t0 = std::chrono::steady_clock::now();
    chk += (*tridiagonal_solve(a, b, c, d))[N / 2];
    const long long t_real = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    chk += (*cyclic_tridiagonal_solve(a, b, c, d))[N / 2];
    const long long t_cyc = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    chk += (double)(*tridiagonal_solve_mod(ma, mb, mc, md, mod))[N / 2];
    const long long t_mod = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto cm = cyclic_tridiagonal_solve_mod(ma, mb, mc, md, mod);
    chk += cm ? (double)(*cm)[N / 2] : 0;
    const long long t_cmod = elapsed_ms(t0);
    std::vector<VD> H(M, VD(M, 0));
    std::vector<double> hd(M);
    ML HM(M, VL(M, 0));
    VL hmd(M);
    for (int i = 0; i < M; ++i) {
        hd[i] = rnd_real(rng), hmd[i] = rnd(rng, 0, mod - 1);
        for (int j = std::max(0, i - 1); j < M; ++j) H[i][j] = (double)rnd_real(rng) + (i == j ? 3 : 0), HM[i][j] = rnd(rng, 0, mod - 1);
    }
    std::vector<std::vector<double>> Hd(M, std::vector<double>(M));
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) Hd[i][j] = (double)H[i][j];
    t0 = std::chrono::steady_clock::now();
    chk += (*hessenberg_solve(Hd, hd))[M / 2];
    const long long t_hess = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto hm = hessenberg_solve_mod(HM, hmd, mod);
    chk += hm ? (double)(*hm)[M / 2] : 0;
    const long long t_hmod = elapsed_ms(t0);
    std::cout << "[math_tridiagonal] benchmark: N = " << N << "  実数 " << t_real << " ms / 巡回（実数）" << t_cyc << " ms / mod " << t_mod << " ms / 巡回（mod）" << t_cmod
              << " ms,  Hessenberg N = " << M << "  実数 " << t_hess << " ms / mod " << t_hmod << " ms  (check " << (long long)chk % 1000 << ")\n";
}

}  // namespace tri_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace tri_demo {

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
#define SHOW(expr, comment) tri_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    tri_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("三重対角・巡回・Hessenberg の連立方程式（math_tridiagonal） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  実数: tridiagonal_solve / cyclic_tridiagonal_solve / hessenberg_solve\n"
              << "  mod : tridiagonal_solve_mod / cyclic_tridiagonal_solve_mod / hessenberg_solve_mod\n"
              << "  体  : tridiagonal_solve_field / cyclic_tridiagonal_solve_field / hessenberg_solve_field\n"
              << "  行列式: tridiagonal_det / tridiagonal_det_mod\n";

    api("【1】 tridiagonal_solve(a, b, c, d, eps = 1e-12)", "optional<vector<T>>", "三重対角 A x = d（A[i][i−1] = a[i]、A[i][i] = b[i]、A[i][i+1] = c[i]。a[0] と c[n−1] は使わない）。特異なら nullopt", "O(N)");
    RUN(const std::vector<double> a = {0, -1, -1, -1}, b = {2, 2, 2, 2}, c = {-1, -1, -1, 0}, d = {1, 0, 0, 1});
    SHOW(tridiagonal_solve(a, b, c, d), "−x[i−1] + 2 x[i] − x[i+1] = d[i]（両端は壁）の解 (1, 1, 1, 1)");
    SHOW(tridiagonal_solve(std::vector<double>{0, 1}, std::vector<double>{0, 0}, std::vector<double>{1, 0}, std::vector<double>{3, 5}), "対角が 0 でも行を入れ替えて解ける： x1 = 3, x0 = 5");
    SHOW(tridiagonal_solve(std::vector<double>{0, 0}, std::vector<double>{1, 0}, std::vector<double>{0, 0}, std::vector<double>{1, 1}), "特異 → nullopt");

    api("【2】 cyclic_tridiagonal_solve(a, b, c, d)", "optional<vector<T>>", "巡回三重対角（A[0][n−1] += a[0]、A[n−1][0] += c[n−1]）。Sherman–Morrison", "O(N)");
    SHOW(cyclic_tridiagonal_solve(std::vector<double>{-1, -1, -1, -1}, std::vector<double>{3, 3, 3, 3}, std::vector<double>{-1, -1, -1, -1}, std::vector<double>{1, 1, 1, 1}), "輪になった 4 点。対称なので全部 1");

    api("【3】 hessenberg_solve(H, d, eps = 1e-12)", "optional<vector<T>>", "上 Hessenberg（H[i][j] は i ≤ j + 1 の成分だけ使う）", "O(N^2)");
    SHOW(hessenberg_solve(std::vector<std::vector<double>>{{2, 1, 1}, {1, 3, 1}, {0, 1, 4}}, std::vector<double>{4, 5, 5}), "(1, 1, 1)");

    api("【4】 *_mod(…, mod)", "optional<vector<long long>>", "mod p（素数で 2^31 未満）。ピボットが 0 になる入力でも行を入れ替えて解く", "O(N) / O(N^2)");
    SHOW(tridiagonal_solve_mod({0, 1, 1, 1}, {0, 0, 0, 0}, {1, 1, 1, 0}, {1, 2, 3, 4}, 998244353), "対角が全部 0 の三重対角（行の入れ替えで解ける）");
    SHOW(cyclic_tridiagonal_solve_mod({1, 1, 1, 1}, {3, 3, 3, 3}, {1, 1, 1, 1}, {5, 5, 5, 5}, 13), "輪の 4 点（全部 1）");
    SHOW(hessenberg_solve_mod({{0, 1}, {1, 1}}, {1, 2}, 7), "[[0, 1], [1, 1]] x = (1, 2)");
    SHOW(tridiagonal_solve_mod({0, 1}, {1, 1}, {1, 0}, {1, 1}, 2), "mod 2 では特異 → nullopt");

    api("【5】 *_field(…)（T は atcoder::modint など）", "optional<vector<T>>", "体の型の配列でそのまま解く（このデモでは自作の小さな mod 型 TM を使用）", "O(N) / O(N^2)");
    {
        typedef tri_test::TM<998244353> M;
        const std::vector<M> fa = {M(0), M(1), M(1)}, fb = {M(2), M(2), M(2)}, fc = {M(1), M(1), M(0)}, fd = {M(1), M(2), M(3)};
        const auto x = tridiagonal_solve_field(fa, fb, fc, fd);
        std::vector<long long> xv;
        for (const auto& v : *x) xv.push_back(v.v);
        note("tridiagonal_solve_field(fa, fb, fc, fd) -> " + to_s(xv) + "（mod 998244353）");
        const auto y = cyclic_tridiagonal_solve_field(fa, fb, fc, fd);
        std::vector<long long> yv;
        for (const auto& v : *y) yv.push_back(v.v);
        note("cyclic_tridiagonal_solve_field(fa, fb, fc, fd) -> " + to_s(yv));
        std::vector<std::vector<M>> HF = {{M(1), M(2)}, {M(3), M(4)}};
        const auto z = hessenberg_solve_field(HF, std::vector<M>{M(5), M(6)});
        note("hessenberg_solve_field([[1, 2], [3, 4]], (5, 6)) -> " + to_s(std::vector<long long>{(*z)[0].v, (*z)[1].v}));
    }

    api("【6】 tridiagonal_det(a, b, c) / tridiagonal_det_mod(a, b, c, mod)", "T / long long", "三重対角の行列式（漸化式）", "O(N)");
    SHOW(tridiagonal_det(a, b, c), "4 点の 2, −1 の行列式 = 5");
    SHOW(tridiagonal_det(std::vector<long long>{0, 1}, std::vector<long long>{1, 1}, std::vector<long long>{1, 0}), "[[1, 1], [1, 1]] → 0");
    SHOW(tridiagonal_det_mod({0, 1, 1}, {2, 2, 2}, {1, 1, 0}, 7), "[[2, 1, 0], [1, 2, 1], [0, 1, 2]] の det = 4");
}

}  // namespace tri_demo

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
    tri_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    tri_test::benchmark();    // 速度計測
    tri_demo::demo();         // 使い方デモ
    return 0;
}
