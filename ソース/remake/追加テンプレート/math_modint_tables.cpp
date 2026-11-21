// =============================================================================
//  modint の表と和（逆元の表・まとめて逆元・べき乗表・等比数列の和・等差×等比の和）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  modint の型 mint をテンプレート引数にとる。ユーザーの ModInt998 / ModInt<MOD>・ACL の modint998244353 / modint / static_modint<M> の
//  どれでもそのまま動く。mint に要求する演算は次だけ:
//      mint(long long)  /  + - *（単項マイナスは使わない）  /  mint::mod()（静的メンバ。int でも long long でもよい）  /  .val()
//      （/ は inv_all_mod だけが使う）
//  使い方: using mint = ModInt998;  auto inv = inv_table_mod<mint>(n);
//    例: 1〜n の逆元を前計算して nCr や分数の和を速く求める、等比数列の和（公比 1 や mod が素数でない場合も OK）、Σ i·r^i
//
//  機能一覧（n・指数は long long / int。添字は 0 始まり）                                  計算量
//    inv_table_mod<mint>(n)            vector<mint> inv（inv[0] = 0, inv[i] = i の逆元 (1 ≤ i ≤ n)）   O(n)
//    inv_table_mod<mint>(n, p)         同上（mod を p で渡す。mint::mod() が無い型用）
//    inv_all_mod(a)                    optional<vector<mint>>：a[i] の逆元を全部（a に 0 があれば nullopt）  O(n + log mod)
//    pow_table_mod(b, n)               vector<mint>：b^0, b^1, ..., b^n                              O(n)
//    geom_sum_mod(r, n)                Σ_{i<n} r^i（逆元を使わない。r = 1 や r − 1 が逆元を持たなくても正しい）  O(log n)
//    arith_geom_sum_mod(a, d, r, n)    Σ_{i<n} (a + i·d) r^i（同様に逆元を使わない）                O(log n)
//
//  注意
//    - inv_table_mod は mod が素数で mod > n のとき（漸化式 inv[i] = −(p / i)·inv[p % i]）。mod が素数でないときは使えない
//    - inv_all_mod は全要素の積が逆元を持つこと（mod が素数なら 0 でなければよい）。n = 0 は空の vector を返す
//    - geom_sum_mod・arith_geom_sum_mod は mod が素数でなくても（偶数でも）正しい。n = 0 は 0。n は long long（10^18 でもよい）
//    - 値 val() は 0 以上 mod 未満の整数を返すこと。n が負のときは inv_table_mod・pow_table_mod は空の vector
//  速さの目安: N = 2×10^6 で inv_table_mod 約 0.09 秒・inv_all_mod 約 0.1 秒・pow_table_mod 約 0.04 秒、geom_sum_mod と arith_geom_sum_mod を n ≤ 10^18 で 10^5 回ずつ 約 0.5 秒（テスト用の素朴な modint での値。ModInt ならもっと速い）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    mtab_test::random_test()  … 愚直計算（逆元を探す・掛け算を繰り返す・定義どおりの和）と突き合わせ。素数・合成数・実行時 mod の mint で
//    mtab_test::benchmark()    … 速度計測
//    mtab_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
// 1〜n の逆元の表（mod が素数で mod > n）。inv[0] = 0
template <class mint>
std::vector<mint> inv_table_mod(int n, long long p) {
    if (n < 0) return {};
    std::vector<mint> inv(n + 1);
    if (n >= 1) inv[1] = mint(1);
    for (int i = 2; i <= n; ++i) inv[i] = mint(0) - mint(p / i) * inv[p % i];
    return inv;
}
template <class mint>
std::vector<mint> inv_table_mod(int n) {
    return inv_table_mod<mint>(n, (long long)mint::mod());
}

// a[i] の逆元を全部（累積積。逆元の計算は 1 回だけ）。0 があれば nullopt
template <class mint>
std::optional<std::vector<mint>> inv_all_mod(const std::vector<mint>& a) {
    const int n = (int)a.size();
    std::vector<mint> pre(n + 1);
    pre[0] = mint(1);
    for (int i = 0; i < n; ++i) {
        if (a[i].val() == 0) return std::nullopt;
        pre[i + 1] = pre[i] * a[i];
    }
    std::vector<mint> res(n);
    mint t = mint(1) / pre[n];  // 全体の積の逆元
    for (int i = n - 1; i >= 0; --i) {
        res[i] = t * pre[i];
        t = t * a[i];
    }
    return res;
}

// b^0, ..., b^n
template <class mint>
std::vector<mint> pow_table_mod(mint b, int n) {
    if (n < 0) return {};
    std::vector<mint> t(n + 1);
    t[0] = mint(1);
    for (int i = 1; i <= n; ++i) t[i] = t[i - 1] * b;
    return t;
}

// Σ_{i<n} r^i。(k, S_k, r^k) を k → 2k / k → k+1 と進める（n の上位ビットから）
template <class mint>
mint geom_sum_mod(mint r, long long n) {
    mint s = mint(0), pw = mint(1);
    for (int b = 62; b >= 0; --b) {
        s = s + pw * s;  // S_2k = S_k (1 + r^k)
        pw = pw * pw;
        if ((n >> b) & 1) {
            s = s + pw;  // S_{k+1} = S_k + r^k
            pw = pw * r;
        }
    }
    return s;
}

// Σ_{i<n} (a + i d) r^i。S0 = Σ r^i、S1 = Σ i r^i、pw = r^k、kk = k（mint）を持って進める
template <class mint>
mint arith_geom_sum_mod(mint a, mint d, mint r, long long n) {
    mint s0 = mint(0), s1 = mint(0), pw = mint(1), kk = mint(0);
    for (int b = 62; b >= 0; --b) {
        s1 = s1 + pw * (kk * s0 + s1);  // Σ_{i<2k} i r^i = S1 + r^k (k S0 + S1)
        s0 = s0 + pw * s0;
        pw = pw * pw;
        kk = kk + kk;
        if ((n >> b) & 1) {
            s1 = s1 + kk * pw;  // 新しい項 i = k
            s0 = s0 + pw;
            pw = pw * r;
            kk = kk + mint(1);
        }
    }
    return a * s0 + d * s1;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace mtab_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define MT_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[math_modint_tables] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                   \
        }                                                                                                   \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using ll = long long;

// テスト用の最小の modint。コンパイル時の mod（素数でも合成数でもよい。/ は素数のときだけ）
template <ll M>
struct TM {
    ll v;
    TM(ll x = 0) : v(((x % M) + M) % M) {}
    static ll mod() { return M; }
    ll val() const { return v; }
    friend TM operator+(TM a, TM b) { return TM(a.v + b.v); }
    friend TM operator-(TM a, TM b) { return TM(a.v - b.v); }
    friend TM operator*(TM a, TM b) { return TM(a.v * b.v); }
    friend TM operator/(TM a, TM b) {  // 素数 M 前提（フェルマー）
        TM r(1), x = b;
        for (ll e = M - 2; e > 0; e >>= 1, x = x * x)
            if (e & 1) r = r * x;
        return a * r;
    }
};
// 実行時に mod が決まる版（mint::mod() が静的関数）
struct DM {
    static inline ll M = 998244353;
    ll v;
    DM(ll x = 0) : v(((x % M) + M) % M) {}
    static int mod() { return (int)M; }  // int を返す型もある
    int val() const { return (int)v; }
    friend DM operator+(DM a, DM b) { return DM(a.v + b.v); }
    friend DM operator-(DM a, DM b) { return DM(a.v - b.v); }
    friend DM operator*(DM a, DM b) { return DM(a.v * b.v); }
    friend DM operator/(DM a, DM b) {
        DM r(1), x = b;
        for (ll e = M - 2; e > 0; e >>= 1, x = x * x)
            if (e & 1) r = r * x;
        return a * r;
    }
};

template <class mint>
static mint pw_naive(mint b, ll e) {  // 愚直（e 回掛ける）
    mint r(1);
    for (ll i = 0; i < e; ++i) r = r * b;
    return r;
}
template <class mint>
static mint pw_fast(mint b, ll e) {
    mint r(1);
    for (; e > 0; e >>= 1, b = b * b)
        if (e & 1) r = r * b;
    return r;
}

static ll cases = 0;

// 素数 mint で 3 つの表を愚直と比較
template <class mint>
static void test_prime(std::mt19937_64& rng, int n_max) {
    const ll p = mint::mod();
    for (int it = 0; it < 6; ++it) {
        const int n = (int)rnd(rng, 0, std::min<ll>(n_max, p - 1));
        const auto inv = inv_table_mod<mint>(n);
        MT_CHECK((int)inv.size() == n + 1);
        MT_CHECK(inv[0].val() == 0);
        for (int i = 1; i <= n; ++i) {
            // 愚直: i * x ≡ 1 になる x を全探索（小さい p）、大きい p は i^(p-2)
            if (p <= 2000) {
                ll x = 1;
                while ((x * i) % p != 1) ++x;
                MT_CHECK(inv[i].val() == x);
            } else {
                MT_CHECK((inv[i] * mint(i)).val() == 1);
            }
            ++cases;
        }
        const auto inv2 = inv_table_mod<mint>(n, p);
        MT_CHECK(inv2.size() == inv.size());
        for (int i = 0; i <= n; ++i) MT_CHECK(inv2[i].val() == inv[i].val());
        // まとめて逆元
        const int m = (int)rnd(rng, 0, 30);
        std::vector<mint> a(m);
        bool has0 = false;
        for (auto& x : a) {
            x = mint(rnd(rng, 0, 4) == 0 ? 0 : rnd(rng, 1, 1000000000LL));
            if (x.val() == 0) has0 = true;
        }
        const auto r = inv_all_mod(a);
        MT_CHECK(r.has_value() == !has0);
        if (r) {
            MT_CHECK(r->size() == a.size());
            for (int i = 0; i < m; ++i) {
                MT_CHECK(((*r)[i] * a[i]).val() == 1 % p);
                ++cases;
            }
        }
        ++cases;
        // べき乗表
        const mint b(rnd(rng, -5, 1000000000LL));
        const int k = (int)rnd(rng, -1, 40);
        const auto pt = pow_table_mod(b, k);
        MT_CHECK((int)pt.size() == std::max(k + 1, 0));
        for (int i = 0; i <= k; ++i) {
            MT_CHECK(pt[i].val() == pw_naive(b, i).val());
            ++cases;
        }
    }
}

// geom_sum・arith_geom_sum を定義どおりの和と比較（素数でない mod でも）
template <class mint>
static void test_sums(std::mt19937_64& rng, int iters) {
    const ll p = mint::mod();
    for (int it = 0; it < iters; ++it) {
        mint r(rnd(rng, 0, 5) == 0 ? rnd(rng, 0, 1) : rnd(rng, -3, p + 3));
        if (rnd(rng, 0, 7) == 0) r = mint(p - 1);
        const mint a(rnd(rng, -5, 1000000000LL)), d(rnd(rng, -5, 1000000000LL));
        mint s0(0), s1(0), pw(1);
        for (ll n = 0; n <= 70; ++n) {
            MT_CHECK(geom_sum_mod(r, n).val() == s0.val());
            MT_CHECK(arith_geom_sum_mod(a, d, r, n).val() == s1.val());
            s0 = s0 + pw;
            s1 = s1 + (a + d * mint(n)) * pw;
            pw = pw * r;
            ++cases;
        }
        // 大きい n: (r − 1) S_n = r^n − 1、T(n+1) − T(n) = (a + n d) r^n
        for (int q = 0; q < 3; ++q) {
            const ll n = rnd(rng, 100, 4000000000000000000LL);
            const mint rn = pw_fast(r, n);
            MT_CHECK(((r - mint(1)) * geom_sum_mod(r, n)).val() == (rn - mint(1)).val());
            MT_CHECK((arith_geom_sum_mod(a, d, r, n + 1) - arith_geom_sum_mod(a, d, r, n)).val() == ((a + d * mint(n)) * rn).val());
            cases += 2;
        }
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    test_prime<TM<998244353>>(rng, 300);
    test_prime<TM<1000000007>>(rng, 300);
    test_prime<TM<101>>(rng, 100);
    test_prime<TM<13>>(rng, 12);
    test_prime<TM<2>>(rng, 1);
    for (const ll p : {3LL, 7LL, 1000003LL, 1000000007LL}) {
        DM::M = p;
        for (int it = 0; it < 10; ++it) test_prime<DM>(rng, 200);
    }
    DM::M = 998244353;
    const int its = 40 * TEST_SCALE;
    test_sums<TM<998244353>>(rng, its);
    test_sums<TM<1000000007>>(rng, its);
    test_sums<TM<12>>(rng, its);       // 合成数（偶数）
    test_sums<TM<1000000>>(rng, its);  // 合成数
    test_sums<TM<1>>(rng, 5);          // mod 1
    test_sums<TM<2>>(rng, its);
    test_sums<TM<65536>>(rng, its);
    DM::M = 999983;
    test_sums<DM>(rng, its);
    DM::M = 100;
    test_sums<DM>(rng, its);
    DM::M = 998244353;
    std::cout << "[math_modint_tables] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[math_modint_tables] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    using mint = TM<998244353>;
    const int N = TEST_SCALE == 1 ? 20000 : 2000000;
    auto t0 = std::chrono::steady_clock::now();
    const auto inv = inv_table_mod<mint>(N);
    const ll t_inv = elapsed_ms(t0);
    std::vector<mint> a(N);
    for (int i = 0; i < N; ++i) a[i] = mint(rnd(rng, 1, 998244352));
    t0 = std::chrono::steady_clock::now();
    const auto ia = inv_all_mod(a);
    const ll t_all = elapsed_ms(t0);
    t0 = std::chrono::steady_clock::now();
    const auto pt = pow_table_mod(mint(3), N);
    const ll t_pow = elapsed_ms(t0);
    const int Q = TEST_SCALE == 1 ? 2000 : 100000;
    t0 = std::chrono::steady_clock::now();
    ll chk = 0;
    for (int i = 0; i < Q; ++i) {
        const ll n = rnd(rng, 1, 1000000000000000000LL);
        chk += geom_sum_mod(mint(rnd(rng, 0, 998244352)), n).val() + arith_geom_sum_mod(mint(i), mint(7), mint(rnd(rng, 0, 998244352)), n).val();
    }
    const ll t_sum = elapsed_ms(t0);
    std::cout << "[math_modint_tables] benchmark: N = " << N << "  inv_table_mod " << t_inv << " ms / inv_all_mod " << t_all << " ms / pow_table_mod " << t_pow
              << " ms / geom_sum_mod と arith_geom_sum_mod を n ≤ 10^18 で " << Q << " 回ずつ " << t_sum << " ms  (check " << (inv[N].val() + (*ia)[0].val() + pt[N].val() + chk) % 1000 << ")\n";
}

}  // namespace mtab_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace mtab_demo {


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
#define SHOW(expr, comment) mtab_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    mtab_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


using mint = mtab_test::TM<998244353>;
static std::string ms(const std::vector<mint>& v) {
    std::vector<long long> t;
    for (auto& x : v) t.push_back(x.val());
    return to_s(t);
}

static void demo() {
    banner("modint の表と和（math_modint_tables） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧（mint は modint の型。using mint = ModInt998; など）\n"
              << "  inv_table_mod<mint>(n) / inv_table_mod<mint>(n, p) / inv_all_mod(a) / pow_table_mod(b, n)\n"
              << "  geom_sum_mod(r, n) / arith_geom_sum_mod(a, d, r, n)\n";

    api("【1】 inv_table_mod<mint>(n) / inv_table_mod<mint>(n, p)", "vector<mint>", "inv[i] = i の逆元（1 ≤ i ≤ n、inv[0] = 0）。mod は素数で n より大きいこと。2 つ目は mod を p で渡す", "O(n)");
    RUN(const auto inv = inv_table_mod<mint>(5));
    note("inv = " + ms(inv));
    SHOW((inv[3] * mint(3)).val(), "3 × inv[3] = 1");
    SHOW(ms(inv_table_mod<mint>(3, 998244353)), "mod を明示");

    api("【2】 inv_all_mod(a)", "optional<vector<mint>>", "a[i] の逆元を全部（累積積で逆元の計算は 1 回だけ）。a に 0 があれば nullopt", "O(n + log mod)");
    RUN(const std::vector<mint> a = {mint(2), mint(10), mint(123456789)});
    RUN(const auto ia = inv_all_mod(a));
    note("ia = " + ms(*ia) + "   （a[i] × ia[i] = 1）");
    SHOW(inv_all_mod(std::vector<mint>{mint(1), mint(0)}).has_value(), "0 を含むので nullopt");

    api("【3】 pow_table_mod(b, n)", "vector<mint>", "b^0, b^1, ..., b^n", "O(n)");
    SHOW(ms(pow_table_mod(mint(2), 10)), "2 の冪");

    api("【4】 geom_sum_mod(r, n)", "mint", "Σ_{i<n} r^i。r = 1 や r − 1 が逆元を持たない mod でも正しい（逆元を使わない）", "O(log n)");
    SHOW(geom_sum_mod(mint(2), 10).val(), "1 + 2 + ... + 512 = 1023");
    SHOW(geom_sum_mod(mint(1), 1000000000000000000LL).val(), "r = 1 なら n mod 998244353");
    SHOW(geom_sum_mod(mtab_test::TM<12>(5), 3).val(), "mod 12 の世界で 1 + 5 + 25 = 31 → 7");

    api("【5】 arith_geom_sum_mod(a, d, r, n)", "mint", "Σ_{i<n} (a + i·d) r^i（等差 × 等比）", "O(log n)");
    SHOW(arith_geom_sum_mod(mint(1), mint(1), mint(2), 5).val(), "1·1 + 2·2 + 3·4 + 4·8 + 5·16 = 129");
    SHOW(arith_geom_sum_mod(mint(0), mint(1), mint(1), 100).val(), "Σ i = 4950（r = 1 でもよい）");
}

}  // namespace mtab_demo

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
    mtab_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    mtab_test::benchmark();    // 速度計測
    mtab_demo::demo();         // 使い方デモ
    return 0;
}
