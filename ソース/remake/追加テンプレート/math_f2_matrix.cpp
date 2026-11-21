// =============================================================================
//  F2（mod 2）の行列（ビットで持つ：積・累乗・ランク・行列式・逆行列・連立一次方程式（解の 1 つと解空間の基底）・ベクトルとの積）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  成分が 0 / 1 で、足し算が XOR・掛け算が AND の行列。1 行を unsigned long long の配列（64 列ずつ）で持つので、
//  行の足し算・掃き出しが 1/64 になる。行列積は Four Russians（8 列ずつ表を作って足す）で O(N^3 / 64) よりさらに速い
//    例: 「スイッチ（ライト消し）の連立方程式（各スイッチ 0/1・各ライトの XOR が決まっている）」「mod 2 の線形漸化式を N 項先まで（A^N）」
//        「mod 2 の行列式・階数」「XOR で作れる値のうち何通りか（解空間の次元）」
//
//  機能一覧（行列は 0 / 1。ベクトルは vector<int>（0 / 1））                                計算量（n × m の行列）
//    F2Matrix A(n, m)                    n × m の零行列（F2Matrix::identity(n) は単位行列）
//    F2Matrix::from_rows(rows)           vector<vector<int>>（0 / 1。下位 1 ビットだけ見る）から / from_strings(strs) は '0' '1' の文字列の配列から
//    A.rows() / A.cols()                 行数 / 列数
//    A.get(i, j) / A.set(i, j, v) / A.flip(i, j)   成分の読み書き（flip は反転）                O(1)
//    A.to_rows()                         vector<vector<int>> に戻す                            O(nm)
//    A == B / A != B / A + B / A += B    等しいか / 和（XOR。サイズが同じ）                    O(nm / 64)
//    A * B                               行列積（A の列数 = B の行数）                          O(n k m / 64)（Four Russians で約 1/4）
//    A.pow(e)                            A^e（正方行列。e は 0 以上の unsigned long long）       O(n^3 / 64 × log e)
//    A.transpose()                       転置                                                  O(nm)（1 の個数）
//    A.mul_vec(x)                        A x（x は長さ m）→ 長さ n                              O(nm / 64)
//    A.vec_mul(x)                        x^T A（x は長さ n）→ 長さ m                            O(nm / 64)
//    A.rank()                            階数                                                  O(n m min(n, m) / 64)
//    A.det()                             行列式（正方行列。0 か 1）                              O(n^3 / 64)
//    A.inverse()                         逆行列（optional。正則でなければ nullopt）              O(n^3 / 64)
//    A.solve(b)                          A x = b。F2Solution{ok, x, kernel}：ok なら x は解の 1 つ、
//                                        kernel は A y = 0 の解の基底（解は x + kernel の XOR の組み合わせで全部。解の数は 2^kernel.size()）
//    A.kernel()                          A y = 0 の解の基底（vector<vector<int>>）                O(n m min(n, m) / 64)
//
//  注意: 行列の大きさは実行時に決める（ビットセットのように固定長ではない）。メモリは n × ⌈m / 64⌉ ワード。
//        サイズが合わない演算は表示して abort する。解が無いときは solve が ok = false（x は空）
//  速さの目安: N = 2000 で 積 約 0.01 秒・rank 約 0.02 秒・逆行列 約 0.06 秒・solve 約 0.05 秒、N = 500 の pow(10^18) 約 0.015 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    f2m_test::random_test()  … int の行列での愚直な積・掃き出し・行列式の定義どおりの和・解の全探索との突き合わせ
//    f2m_test::benchmark()    … 速度計測
//    f2m_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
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
namespace f2_internal {
typedef unsigned long long u64;
[[noreturn]] inline void fail(const char* msg) {
    std::cerr << "F2Matrix: " << msg << "\n";
    std::abort();
}
// n 行（1 行 w ワード）の a の最初の ncols 列で掃き出す。full なら上の行も消す（簡約行階段形）。階数を返し、主成分の列を pivot に入れる
inline int eliminate(std::vector<u64>& a, int n, int w, int ncols, bool full, std::vector<int>* pivot) {
    int r = 0;
    for (int c = 0; c < ncols && r < n; ++c) {
        const int cw = c >> 6;
        const u64 bit = 1ULL << (c & 63);
        int p = r;
        while (p < n && !(a[(size_t)p * w + cw] & bit)) ++p;
        if (p == n) continue;
        if (p != r) std::swap_ranges(a.begin() + (size_t)p * w, a.begin() + (size_t)(p + 1) * w, a.begin() + (size_t)r * w);
        const u64* pr = &a[(size_t)r * w];
        for (int i = full ? 0 : r + 1; i < n; ++i) {
            if (i == r) continue;
            u64* ri = &a[(size_t)i * w];
            if (ri[cw] & bit)
                for (int k = cw; k < w; ++k) ri[k] ^= pr[k];  // 主成分より左の列は両方 0
        }
        if (pivot) pivot->push_back(c);
        ++r;
    }
    return r;
}
}  // namespace f2_internal

struct F2Solution {
    bool ok = false;                         // 解があるか
    std::vector<int> x;                      // 解の 1 つ（ok のとき）。自由な変数は 0
    std::vector<std::vector<int>> kernel;    // A y = 0 の解の基底
};

class F2Matrix {
    typedef f2_internal::u64 u64;

   public:
    F2Matrix() : n_(0), m_(0), w_(0) {}
    F2Matrix(int n, int m) : n_(n), m_(m), w_((m + 63) >> 6), a_((size_t)n * ((m + 63) >> 6), 0ULL) {}
    static F2Matrix identity(int n) {
        F2Matrix r(n, n);
        for (int i = 0; i < n; ++i) r.set(i, i, 1);
        return r;
    }
    static F2Matrix from_rows(const std::vector<std::vector<int>>& rows) {
        const int n = (int)rows.size(), m = n ? (int)rows[0].size() : 0;
        F2Matrix r(n, m);
        for (int i = 0; i < n; ++i) {
            if ((int)rows[i].size() != m) f2_internal::fail("from_rows: row lengths differ");
            for (int j = 0; j < m; ++j)
                if (rows[i][j] & 1) r.a_[(size_t)i * r.w_ + (j >> 6)] |= 1ULL << (j & 63);
        }
        return r;
    }
    static F2Matrix from_strings(const std::vector<std::string>& strs) {
        const int n = (int)strs.size(), m = n ? (int)strs[0].size() : 0;
        F2Matrix r(n, m);
        for (int i = 0; i < n; ++i) {
            if ((int)strs[i].size() != m) f2_internal::fail("from_strings: row lengths differ");
            for (int j = 0; j < m; ++j)
                if (strs[i][j] == '1') r.a_[(size_t)i * r.w_ + (j >> 6)] |= 1ULL << (j & 63);
        }
        return r;
    }
    int rows() const { return n_; }
    int cols() const { return m_; }
    int get(int i, int j) const { return (int)((a_[(size_t)i * w_ + (j >> 6)] >> (j & 63)) & 1ULL); }
    void set(int i, int j, int v) {
        u64& x = a_[(size_t)i * w_ + (j >> 6)];
        const u64 bit = 1ULL << (j & 63);
        x = (v & 1) ? (x | bit) : (x & ~bit);
    }
    void flip(int i, int j) { a_[(size_t)i * w_ + (j >> 6)] ^= 1ULL << (j & 63); }
    std::vector<std::vector<int>> to_rows() const {
        std::vector<std::vector<int>> r(n_, std::vector<int>(m_));
        for (int i = 0; i < n_; ++i)
            for (int j = 0; j < m_; ++j) r[i][j] = get(i, j);
        return r;
    }
    bool operator==(const F2Matrix& o) const { return n_ == o.n_ && m_ == o.m_ && a_ == o.a_; }
    bool operator!=(const F2Matrix& o) const { return !(*this == o); }
    F2Matrix& operator+=(const F2Matrix& o) {
        if (n_ != o.n_ || m_ != o.m_) f2_internal::fail("operator+: size mismatch");
        for (size_t k = 0; k < a_.size(); ++k) a_[k] ^= o.a_[k];
        return *this;
    }
    F2Matrix operator+(const F2Matrix& o) const { return F2Matrix(*this) += o; }

    F2Matrix operator*(const F2Matrix& o) const {
        if (m_ != o.n_) f2_internal::fail("operator*: size mismatch");
        F2Matrix c(n_, o.m_);
        const int W = o.w_;
        if (n_ == 0 || m_ == 0 || W == 0) return c;
        if (n_ < 64) {  // 行が少ないときは、立っているビットの行をそのまま足す
            for (int i = 0; i < n_; ++i) {
                u64* ci = &c.a_[(size_t)i * W];
                for (int wi = 0; wi < w_; ++wi) {
                    u64 x = a_[(size_t)i * w_ + wi];
                    while (x) {
                        const int j = (wi << 6) + __builtin_ctzll(x);
                        x &= x - 1;
                        const u64* bj = &o.a_[(size_t)j * W];
                        for (int k = 0; k < W; ++k) ci[k] ^= bj[k];
                    }
                }
            }
            return c;
        }
        // Four Russians: A の 8 列ずつ、B のその 8 行の XOR の全部（256 通り）を表にして、各行に 1 回で足す
        std::vector<u64> tbl((size_t)256 * W, 0ULL);
        for (int g = 0; g * 8 < m_; ++g) {
            const int r = std::min(8, m_ - g * 8);
            for (int mask = 1; mask < (1 << r); ++mask) {
                const u64* src = &tbl[(size_t)(mask & (mask - 1)) * W];
                const u64* br = &o.a_[(size_t)(g * 8 + __builtin_ctz(mask)) * W];
                u64* dst = &tbl[(size_t)mask * W];
                for (int k = 0; k < W; ++k) dst[k] = src[k] ^ br[k];
            }
            const int aw = (g * 8) >> 6, sh = (g * 8) & 63;
            for (int i = 0; i < n_; ++i) {
                const unsigned byte = (unsigned)((a_[(size_t)i * w_ + aw] >> sh) & 255ULL);
                if (!byte) continue;
                u64* ci = &c.a_[(size_t)i * W];
                const u64* t = &tbl[(size_t)byte * W];
                for (int k = 0; k < W; ++k) ci[k] ^= t[k];
            }
        }
        return c;
    }
    F2Matrix pow(unsigned long long e) const {
        if (n_ != m_) f2_internal::fail("pow: not square");
        F2Matrix r = identity(n_), b = *this;
        for (; e; e >>= 1) {
            if (e & 1) r = r * b;
            if (e > 1) b = b * b;
        }
        return r;
    }
    F2Matrix transpose() const {
        F2Matrix t(m_, n_);
        for (int i = 0; i < n_; ++i)
            for (int wi = 0; wi < w_; ++wi) {
                u64 x = a_[(size_t)i * w_ + wi];
                while (x) {
                    const int j = (wi << 6) + __builtin_ctzll(x);
                    x &= x - 1;
                    t.a_[(size_t)j * t.w_ + (i >> 6)] |= 1ULL << (i & 63);
                }
            }
        return t;
    }
    std::vector<int> mul_vec(const std::vector<int>& x) const {  // A x
        if ((int)x.size() != m_) f2_internal::fail("mul_vec: size mismatch");
        std::vector<u64> xw(w_, 0ULL);
        for (int j = 0; j < m_; ++j)
            if (x[j] & 1) xw[j >> 6] |= 1ULL << (j & 63);
        std::vector<int> r(n_);
        for (int i = 0; i < n_; ++i) {
            u64 acc = 0;
            const u64* ri = &a_[(size_t)i * w_];
            for (int k = 0; k < w_; ++k) acc ^= ri[k] & xw[k];
            r[i] = __builtin_parityll(acc);
        }
        return r;
    }
    std::vector<int> vec_mul(const std::vector<int>& x) const {  // x^T A
        if ((int)x.size() != n_) f2_internal::fail("vec_mul: size mismatch");
        std::vector<u64> acc(w_, 0ULL);
        for (int i = 0; i < n_; ++i)
            if (x[i] & 1) {
                const u64* ri = &a_[(size_t)i * w_];
                for (int k = 0; k < w_; ++k) acc[k] ^= ri[k];
            }
        std::vector<int> r(m_);
        for (int j = 0; j < m_; ++j) r[j] = (int)((acc[j >> 6] >> (j & 63)) & 1ULL);
        return r;
    }
    int rank() const {
        std::vector<u64> t = a_;
        return f2_internal::eliminate(t, n_, w_, m_, false, nullptr);
    }
    int det() const {
        if (n_ != m_) f2_internal::fail("det: not square");
        return rank() == n_ ? 1 : 0;
    }
    std::optional<F2Matrix> inverse() const {
        if (n_ != m_) f2_internal::fail("inverse: not square");
        const int n = n_, w2 = (2 * n + 63) >> 6;
        std::vector<u64> t((size_t)n * w2, 0ULL);
        for (int i = 0; i < n; ++i) {  // [A | I]
            for (int k = 0; k < w_; ++k) t[(size_t)i * w2 + k] = a_[(size_t)i * w_ + k];
            t[(size_t)i * w2 + ((n + i) >> 6)] |= 1ULL << ((n + i) & 63);
        }
        if (f2_internal::eliminate(t, n, w2, n, true, nullptr) < n) return std::nullopt;
        F2Matrix r(n, n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if ((t[(size_t)i * w2 + ((n + j) >> 6)] >> ((n + j) & 63)) & 1ULL) r.a_[(size_t)i * r.w_ + (j >> 6)] |= 1ULL << (j & 63);
        return r;
    }
    F2Solution solve(const std::vector<int>& b) const {
        if ((int)b.size() != n_) f2_internal::fail("solve: size mismatch");
        return solve_impl(&b);
    }
    std::vector<std::vector<int>> kernel() const { return solve_impl(nullptr).kernel; }

   private:
    int n_, m_, w_;
    std::vector<u64> a_;  // 行ごとに w_ ワード。m_ 列より右のビットは常に 0
    F2Solution solve_impl(const std::vector<int>* b) const {
        const int w2 = (m_ + 1 + 63) >> 6;  // 右端に b の列を付ける
        std::vector<u64> t((size_t)n_ * w2, 0ULL);
        for (int i = 0; i < n_; ++i) {
            for (int k = 0; k < w_; ++k) t[(size_t)i * w2 + k] = a_[(size_t)i * w_ + k];
            if (b && ((*b)[i] & 1)) t[(size_t)i * w2 + (m_ >> 6)] |= 1ULL << (m_ & 63);
        }
        std::vector<int> piv;
        const int r = f2_internal::eliminate(t, n_, w2, m_, true, &piv);
        auto at = [&](int i, int j) { return (int)((t[(size_t)i * w2 + (j >> 6)] >> (j & 63)) & 1ULL); };
        F2Solution s;
        s.ok = true;
        for (int i = r; i < n_; ++i)
            if (at(i, m_)) s.ok = false;  // 0 = 1 の行
        if (s.ok && b) {
            s.x.assign(m_, 0);
            for (int i = 0; i < r; ++i) s.x[piv[i]] = at(i, m_);
        }
        std::vector<char> is_piv(m_, 0);
        for (int c : piv) is_piv[c] = 1;
        for (int f = 0; f < m_; ++f) {
            if (is_piv[f]) continue;
            std::vector<int> y(m_, 0);
            y[f] = 1;
            for (int i = 0; i < r; ++i) y[piv[i]] = at(i, f);
            s.kernel.push_back(std::move(y));
        }
        return s;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace f2m_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define F2M_CHECK(...)                                                                          \
    do {                                                                                       \
        if (!(__VA_ARGS__)) {                                                                  \
            std::cerr << "[math_f2_matrix] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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

typedef std::vector<std::vector<int>> Mat;

// 行が 0 本でも列数を保つ変換
static F2Matrix to_f2(const Mat& a, int cols) {
    F2Matrix r((int)a.size(), cols);
    for (size_t i = 0; i < a.size(); ++i)
        for (int j = 0; j < cols; ++j) r.set((int)i, j, a[i][j]);
    return r;
}
static Mat rand_mat(std::mt19937_64& rng, int n, int m, int dens) {  // dens: 1 が立つ確率（%）
    Mat a(n, std::vector<int>(m));
    for (auto& r : a)
        for (auto& v : r) v = rnd(rng, 0, 99) < dens ? 1 : 0;
    return a;
}
static Mat naive_mul(const Mat& a, const Mat& b, int k, int m) {
    const int n = (int)a.size();
    Mat c(n, std::vector<int>(m, 0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) {
            int s = 0;
            for (int t = 0; t < k; ++t) s += a[i][t] * b[t][j];
            c[i][j] = s % 2;
        }
    return c;
}
static Mat naive_identity(int n) {
    Mat a(n, std::vector<int>(n, 0));
    for (int i = 0; i < n; ++i) a[i][i] = 1;
    return a;
}
// int の掃き出し（愚直）。階数
static int naive_rank(Mat a, int m) {
    const int n = (int)a.size();
    int r = 0;
    for (int c = 0; c < m && r < n; ++c) {
        int p = -1;
        for (int i = r; i < n; ++i)
            if (a[i][c]) {
                p = i;
                break;
            }
        if (p < 0) continue;
        std::swap(a[p], a[r]);
        for (int i = r + 1; i < n; ++i)
            if (a[i][c])
                for (int j = 0; j < m; ++j) a[i][j] ^= a[r][j];
        ++r;
    }
    return r;
}
// 行列式の定義どおり（置換の和）。n ≤ 7
static int leibniz_det(const Mat& a) {
    const int n = (int)a.size();
    std::vector<int> p(n);
    for (int i = 0; i < n; ++i) p[i] = i;
    int s = 0;
    do {
        int pr = 1;
        for (int i = 0; i < n; ++i) pr &= a[i][p[i]];
        s ^= pr;
    } while (std::next_permutation(p.begin(), p.end()));
    return s;
}
static std::vector<int> naive_mul_vec(const Mat& a, const std::vector<int>& x) {
    std::vector<int> r(a.size(), 0);
    for (size_t i = 0; i < a.size(); ++i) {
        int s = 0;
        for (size_t j = 0; j < x.size(); ++j) s += a[i][j] * x[j];
        r[i] = s % 2;
    }
    return r;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    auto big_dim = [&]() { return (int)rnd(rng, 60, 140); };
    // 1. 積・和・転置・ベクトルとの積・成分の読み書き
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const bool big = it % 15 == 0;
        const int n = big ? big_dim() : (int)rnd(rng, 0, 12), k = big ? (int)rnd(rng, 1, 140) : (int)rnd(rng, 0, 12), m = big ? (int)rnd(rng, 1, 140) : (int)rnd(rng, 0, 12);
        const int dens = (int)rnd(rng, 0, 4) * 25 + (it % 3 == 0 ? 0 : 5);
        const Mat a = rand_mat(rng, n, k, dens), b = rand_mat(rng, k, m, (int)rnd(rng, 0, 100));
        const F2Matrix A = to_f2(a, k), B = to_f2(b, m);
        F2M_CHECK((n == 0 || A.to_rows() == a) && A.cols() == k && B.rows() == k);
        const F2Matrix C = A * B;
        const Mat c = naive_mul(a, b, k, m);
        F2M_CHECK(C.rows() == n && C.cols() == m);
        F2M_CHECK(C.to_rows() == c);
        F2M_CHECK(C == to_f2(c, m));
        if (n > 0 && k > 0) {
            F2M_CHECK(A.transpose().to_rows() == [&] {
                Mat t(k, std::vector<int>(n));
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < k; ++j) t[j][i] = a[i][j];
                return t;
            }());
            std::vector<int> x(k), y(n);
            for (auto& v : x) v = (int)rnd(rng, 0, 1);
            for (auto& v : y) v = (int)rnd(rng, 0, 1);
            F2M_CHECK(A.mul_vec(x) == naive_mul_vec(a, x));
            Mat at(k, std::vector<int>(n));
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < k; ++j) at[j][i] = a[i][j];
            F2M_CHECK(A.vec_mul(y) == naive_mul_vec(at, y));
            // 和・set / flip
            const Mat a2 = rand_mat(rng, n, k, 50);
            Mat s = a;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < k; ++j) s[i][j] ^= a2[i][j];
            F2M_CHECK((A + to_f2(a2, k)).to_rows() == s);
            F2Matrix E = A;
            const int i0 = (int)rnd(rng, 0, n - 1), j0 = (int)rnd(rng, 0, k - 1);
            E.flip(i0, j0);
            F2M_CHECK(E.get(i0, j0) == (a[i0][j0] ^ 1) && E != A);
            E.set(i0, j0, a[i0][j0]);
            F2M_CHECK(E == A);
            E.set(i0, j0, 1);
            F2M_CHECK(E.get(i0, j0) == 1);
            cases += 5;
        }
        cases += 5;
    }
    // from_strings
    {
        const F2Matrix S = F2Matrix::from_strings({"101", "011"});
        F2M_CHECK(S.to_rows() == (Mat{{1, 0, 1}, {0, 1, 1}}));
        ++cases;
    }
    // 2. 累乗
    for (int it = 0; it < 100 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, it % 10 == 0 ? 70 : 8);
        const Mat a = rand_mat(rng, n, n, (int)rnd(rng, 5, 60));
        const F2Matrix A = F2Matrix::from_rows(a);
        Mat p = naive_identity(n);
        F2Matrix Q = F2Matrix::identity(n);
        F2M_CHECK(A.pow(0) == Q);
        const int E = n > 20 ? 5 : 20;
        for (int e = 1; e <= E; ++e) {
            p = naive_mul(p, a, n, n);
            F2M_CHECK(A.pow(e).to_rows() == p);
            ++cases;
        }
        const unsigned long long e1 = rng() >> 20, e2 = rng() >> 30;  // 大きな指数は A^(e1 + e2) = A^e1 A^e2 と比べる
        F2M_CHECK(A.pow(e1 + e2) == A.pow(e1) * A.pow(e2));
        cases += 2;
    }
    // 3. ランク・行列式・逆行列
    for (int it = 0; it < 400 * TEST_SCALE; ++it) {
        const bool big = it % 12 == 0;
        const int n = big ? big_dim() : (int)rnd(rng, 0, 9), m = big ? (int)rnd(rng, 1, 140) : (int)rnd(rng, 0, 9);
        Mat a;
        if (it % 3 == 0) {  // 低ランクにする
            const int r = (int)rnd(rng, 0, std::min(n, m) + 1);
            a = naive_mul(rand_mat(rng, n, r, 50), rand_mat(rng, r, m, 50), r, m);
        } else {
            a = rand_mat(rng, n, m, (int)rnd(rng, 3, 97));
        }
        const F2Matrix A = to_f2(a, m);
        const int rk = naive_rank(a, m);
        F2M_CHECK(A.rank() == rk);
        ++cases;
        if (n == m) {
            const int d = n <= 7 ? leibniz_det(a) : (rk == n ? 1 : 0);
            F2M_CHECK(A.det() == d);
            F2M_CHECK(d == (rk == n ? 1 : 0));
            const auto inv = A.inverse();
            F2M_CHECK(inv.has_value() == (d == 1));
            if (inv) {
                F2M_CHECK(naive_mul(a, inv->to_rows(), n, n) == naive_identity(n));
                F2M_CHECK((*inv * A) == F2Matrix::identity(n));
            }
            cases += 3;
        }
    }
    // 4. 連立方程式（小さいものは解を全探索）
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 9), m = (int)rnd(rng, 0, 9);
        const Mat a = rand_mat(rng, n, m, (int)rnd(rng, 5, 95));
        std::vector<int> b(n);
        if (it % 2 == 0) {
            for (auto& v : b) v = (int)rnd(rng, 0, 1);
        } else {  // 解があるように作る
            std::vector<int> x0(m);
            for (auto& v : x0) v = (int)rnd(rng, 0, 1);
            b = naive_mul_vec(a, x0);
        }
        const F2Matrix A = to_f2(a, m);
        long long cnt_b = 0, cnt_0 = 0;
        for (int mask = 0; mask < (1 << m); ++mask) {
            std::vector<int> x(m);
            for (int j = 0; j < m; ++j) x[j] = (mask >> j) & 1;
            const auto y = naive_mul_vec(a, x);
            if (y == b) ++cnt_b;
            if (std::all_of(y.begin(), y.end(), [](int v) { return v == 0; })) ++cnt_0;
        }
        const F2Solution s = A.solve(b);
        F2M_CHECK(s.ok == (cnt_b > 0));
        F2M_CHECK((1LL << s.kernel.size()) == cnt_0);
        if (s.ok) {
            F2M_CHECK((int)s.x.size() == m);
            F2M_CHECK(naive_mul_vec(a, s.x) == b);
            F2M_CHECK((1LL << s.kernel.size()) == cnt_b);
        }
        for (const auto& y : s.kernel) F2M_CHECK(naive_mul_vec(a, y) == std::vector<int>(n, 0));
        F2M_CHECK(naive_rank(s.kernel, m) == (int)s.kernel.size());  // 基底は 1 次独立
        F2M_CHECK(A.kernel() == s.kernel);
        cases += 6;
    }
    // 5. 連立方程式（大きいもの：解が合っているか・基底の個数 = m − rank）
    for (int it = 0; it < 40 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 140), m = (int)rnd(rng, 1, 140);
        const Mat a = rand_mat(rng, n, m, (int)rnd(rng, 3, 60));
        std::vector<int> b(n), x0(m);
        for (auto& v : x0) v = (int)rnd(rng, 0, 1);
        b = it % 2 ? naive_mul_vec(a, x0) : b;
        if (it % 2 == 0)
            for (auto& v : b) v = (int)rnd(rng, 0, 1);
        const F2Matrix A = to_f2(a, m);
        const F2Solution s = A.solve(b);
        Mat ab = a;
        for (int i = 0; i < n; ++i) ab[i].push_back(b[i]);
        const int rk = naive_rank(a, m);
        F2M_CHECK(s.ok == (naive_rank(ab, m + 1) == rk));
        F2M_CHECK((int)s.kernel.size() == m - rk);
        if (s.ok) F2M_CHECK(naive_mul_vec(a, s.x) == b);
        for (const auto& y : s.kernel) F2M_CHECK(naive_mul_vec(a, y) == std::vector<int>(n, 0));
        F2M_CHECK(naive_rank(s.kernel, m) == (int)s.kernel.size());
        cases += 5;
    }
    std::cout << "[math_f2_matrix] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_f2_matrix] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 300 : 2000;
    auto make = [&](int n, int m) {
        F2Matrix a(n, m);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < m; ++j) a.set(i, j, (int)(rng() & 1));
        return a;
    };
    const F2Matrix A = make(N, N), B = make(N, N);
    auto t0 = std::chrono::steady_clock::now();
    const F2Matrix C = A * B;
    const long long t_mul = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const int rk = A.rank();
    const long long t_rank = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto inv = A.inverse();
    const long long t_inv = elapsed_ms(t0);
    std::vector<int> b(N);
    for (auto& v : b) v = (int)(rng() & 1);
    t0 = std::chrono::steady_clock::now();
    const F2Solution s = A.solve(b);
    const long long t_solve = elapsed_ms(t0);
    const int M = TEST_SCALE == 1 ? 100 : 500;
    const F2Matrix P = make(M, M);
    t0 = std::chrono::steady_clock::now();
    const F2Matrix Q = P.pow(1000000000000000000ULL);
    const long long t_pow = elapsed_ms(t0);
    std::cout << "[math_f2_matrix] benchmark: N = " << N << "  積 " << t_mul << " ms / rank " << t_rank << " ms / 逆行列 " << t_inv << " ms / solve " << t_solve
              << " ms,  N = " << M << " の pow(10^18) " << t_pow << " ms  (check " << C.get(0, 0) + rk + (inv ? 1 : 0) + (int)s.kernel.size() + Q.get(0, 0) << ")\n";
}

}  // namespace f2m_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace f2m_demo {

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
#define SHOW(expr, comment) f2m_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    f2m_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("F2 の行列（math_f2_matrix） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  F2Matrix A(n, m) / identity(n) / from_rows / from_strings / rows / cols / get / set / flip / to_rows\n"
              << "  ==  !=  +  +=  *  pow  transpose  mul_vec  vec_mul  rank  det  inverse  solve  kernel\n";

    api("【1】 作る・読み書き  F2Matrix::from_strings / from_rows / get / set / flip / to_rows", "F2Matrix / int / —", "文字列（'0' '1'）か 0/1 の二重配列から作る。成分の読み書き", "O(nm) / O(1)");
    RUN(F2Matrix A = F2Matrix::from_strings({"110", "011", "101"}));
    SHOW(A.to_rows(), "各行");
    SHOW(A.get(0, 1), "A[0][1]");
    RUN(A.flip(0, 0); A.set(2, 2, 0));
    SHOW(A.to_rows(), "A[0][0] を反転・A[2][2] を 0 に");
    SHOW(F2Matrix::identity(2).to_rows(), "単位行列");

    api("【2】 A * B / A + B / A.pow(e) / A.transpose()", "F2Matrix", "積（mod 2）/ 和（XOR）/ 累乗 / 転置", "O(n^3 / 64) / O(n^2 / 64) / O(n^3 / 64 × log e) / O(nm)");
    RUN(F2Matrix B = F2Matrix::from_strings({"10", "11"}));
    SHOW((B * B).to_rows(), "B^2");
    SHOW(B.pow(3).to_rows(), "B^3（B^3 = I）");
    SHOW(B.pow(1000000000000000000ULL).to_rows(), "e は 10^18 でもよい（B の周期は 3 なので B^(10^18 mod 3)）");
    SHOW((B + F2Matrix::identity(2)).to_rows(), "XOR");
    SHOW(B.transpose().to_rows(), "転置");

    api("【3】 A.mul_vec(x) / A.vec_mul(x)", "vector<int>", "A x（列ベクトルとの積）/ x^T A（行ベクトルとの積）", "O(nm / 64)");
    SHOW(B.mul_vec({1, 1}), "B (1, 1)^T = (1, 0)^T");
    SHOW(B.vec_mul({1, 0}), "(1, 0) B = B の 0 行目");

    api("【4】 A.rank() / A.det() / A.inverse()", "int / int / optional<F2Matrix>", "階数 / 行列式（0 か 1）/ 逆行列（正則でなければ nullopt）", "O(n^3 / 64)");
    SHOW(A.rank(), "");
    SHOW(A.det(), "");
    RUN(const F2Matrix C = F2Matrix::from_strings({"110", "011", "111"}));
    SHOW(C.det(), "正則");
    SHOW(C.inverse().has_value(), "");
    SHOW(C.inverse()->to_rows(), "逆行列");
    SHOW((C * *C.inverse() == F2Matrix::identity(3)), "C C^{-1} = I");
    SHOW(F2Matrix::from_strings({"11", "11"}).inverse().has_value(), "正則でない");

    api("【5】 A.solve(b) / A.kernel()", "F2Solution{ok, x, kernel} / vector<vector<int>>", "A x = b の解の 1 つと A y = 0 の基底（解全体 = x + kernel の XOR の組み合わせ）", "O(n m min(n, m) / 64)");
    RUN(const F2Matrix L = F2Matrix::from_strings({"1100", "0110", "0011", "1001"}));  // 4 つのライトが輪になり、スイッチ j は j と j+1 のライトを反転
    RUN(const F2Solution s = L.solve({1, 1, 0, 0}));
    SHOW(s.ok, "解がある");
    SHOW(s.x, "スイッチの押し方の 1 つ");
    SHOW(s.kernel, "押しても何も変わらない押し方の基底（解の数 2^kernel.size()）");
    SHOW(L.mul_vec(s.x), "確認：A x = b");
    SHOW(L.solve({1, 0, 0, 0}).ok, "解なし（ok = false）");
    SHOW(L.kernel(), "A y = 0 の基底");
}

}  // namespace f2m_demo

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
    f2m_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    f2m_test::benchmark();    // 速度計測
    f2m_demo::demo();         // 使い方デモ
    return 0;
}
