// =============================================================================
//  数式の構文解析（+ − * / % ^・括弧・単項マイナス・1 文字の変数の式を構文木にして、何度でも評価する）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  文字列の式を 1 回だけ解析して構文木（ノードの配列）にし、変数に値を入れて何度でも評価する。解析も評価も非再帰
//  （演算子スタックで解析し、ノードは「子が親より先」の順に並ぶので、評価は配列を前から見るだけ）。括弧が何万重でも落ちない
//    例: 「(1+2)*3-4 のような式の値を求める」問題、式を文字列で与えられて x を変えながら何度も評価する問題、
//        値の型を mod 付きの整数（ACL の modint など）や double にして計算する
//
//  文法（空白は読み飛ばす。タブ・改行も）
//    式 = 項 ( (+|−) 項 )*   項 = 単項 ( (*|/|%) 単項 )*   単項 = (+|−) 単項 | べき   べき = 原子 ( ^ 単項 )?   原子 = 整数 | 英字 1 文字 | ( 式 )
//    ・^ は右結合（2^3^2 = 2^9）。単項マイナスは * より強く ^ より弱い（−2^2 = −4、(−2)^2 = 4）。指数に符号も書ける（2^-1）
//    ・整数リテラルは 0 以上で long long に収まるもの。小数は書けない（double でも 1.5 は 3/2 と書く）
//    ・変数は英字 1 文字（a〜z, A〜Z）。値を入れていない変数は 0（T()）
//
//  機能一覧                                                                                  計算量
//    parse_expr(s)                    文字列 s を構文木 ExprTree にする（失敗しても例外は投げない）          O(|s|)
//    t.ok()                           解析に成功したか
//    t.error_pos / t.error            失敗した位置（0 始まり。式の終わりなら |s|。閉じていない '(' は最も内側のもの。成功なら −1）/ 日本語のメッセージ
//    t.nodes / t.root                 構文木（ExprNode の配列と根の番号。op は 'n' 整数・'v' 変数・'N' 単項マイナス・'+' '-' '*' '/' '%' '^'。a, b は子）
//    t.used_variables()               式に出てくる変数の文字（昇順の string）
//    ExprVars<T> v / v.set(c, x)      変数に入れる値の表（既定は T()）
//    t.eval(v)  /  t.eval<T>()        評価して std::optional<T>。評価できなければ nullopt（失敗した式に対しても nullopt）   O(ノード数)
//    t.eval(v, buf)                   同じ。buf（vector<T>）を使い回してメモリ確保を省く。大量に評価するとき
//    evaluate_expression<T>(s)        解析して変数なしで評価（解析失敗も評価失敗も nullopt）
//
//  評価の意味（T は long long・double・mod 付きの整数型など。リテラルは T(long long)、単項マイナスは T(0) − x）
//    ・nullopt になるのは「0 での / と %」「整数の % で T が % を持たない型」「指数が負の整数べき」「LLONG_MIN / −1 のあふれ」
//    ・整数の / と % は C++ と同じ（0 方向に切り捨て。% の符号は左辺と同じ）。double の % は fmod。double の ^ は std::pow
//    ・整数・modint の ^ は繰り返し 2 乗。指数は long long にして使う（modint なら .val()）。0^0 = 1
//    ・long long のあふれは考えない（未定義。大きな答えになる式は T に modint を使う）
//
//  速さの目安: Release（-O2）で、約 72 万文字の式（ノード 60 万個）の解析 約 0.03 秒、
//              そのノード 60 万個の評価（long long）を 100 回 約 0.16 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    exprparse_test::random_test()  … ランダムな式を、元の構文木の直接評価と、別実装の再帰下降パーサと突き合わせ
//    exprparse_test::benchmark()    … 速度計測
//    exprparse_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace expr_internal {
template <class T, class = void>
struct has_mod : std::false_type {};
template <class T>
struct has_mod<T, std::void_t<decltype(std::declval<const T&>() % std::declval<const T&>())>> : std::true_type {};
template <class T, class = void>
struct has_val : std::false_type {};
template <class T>
struct has_val<T, std::void_t<decltype(std::declval<const T&>().val())>> : std::true_type {};

template <class T>
long long to_ll(const T& x) {  // 指数として使う整数
    if constexpr (std::is_arithmetic_v<T>) return (long long)x;
    else if constexpr (has_val<T>::value) return (long long)x.val();
    else return (long long)x;
}
template <class T>
bool pow_op(const T& a, const T& b, T& out) {
    if constexpr (std::is_floating_point_v<T>) {
        out = std::pow(a, b);
        return true;
    } else {
        const long long e = to_ll(b);
        if (e < 0) return false;
        unsigned long long ee = (unsigned long long)e;
        T r = T(1), base = a;
        while (true) {
            if (ee & 1) r = r * base;
            ee >>= 1;
            if (!ee) break;
            base = base * base;
        }
        out = r;
        return true;
    }
}
// 2 項演算。評価できなければ false
template <class T>
bool apply_bin(char op, const T& a, const T& b, T& out) {
    switch (op) {
        case '+': out = a + b; return true;
        case '-': out = a - b; return true;
        case '*': out = a * b; return true;
        case '/':
            if (b == T(0)) return false;
            if constexpr (std::is_integral_v<T> && std::is_signed_v<T>) {
                if (b == T(-1)) {
                    if (a == std::numeric_limits<T>::min()) return false;
                    out = T(0) - a;
                    return true;
                }
            }
            out = a / b;
            return true;
        case '%':
            if (b == T(0)) return false;
            if constexpr (std::is_integral_v<T>) {
                if constexpr (std::is_signed_v<T>) {
                    if (b == T(-1)) {
                        out = T(0);
                        return true;
                    }
                }
                out = a % b;
                return true;
            } else if constexpr (std::is_floating_point_v<T>) {
                out = std::fmod(a, b);
                return true;
            } else if constexpr (has_mod<T>::value) {
                out = a % b;
                return true;
            } else {
                return false;
            }
        case '^': return pow_op(a, b, out);
    }
    return false;
}
}  // namespace expr_internal

// 変数に入れる値の表（英字 1 文字 → 値）
template <class T>
struct ExprVars {
    std::array<T, 128> v{};
    void set(char c, T x) { v[(unsigned char)c & 127] = x; }
};

struct ExprNode {
    char op;        // 'n' 整数 / 'v' 変数 / 'N' 単項マイナス / '+' '-' '*' '/' '%' '^'
    int a, b;       // 子の番号（なければ −1）。子の番号は自分より小さい
    long long val;  // 'n' なら値、'v' なら文字
};

struct ExprTree {
    std::vector<ExprNode> nodes;
    int root = -1;
    int error_pos = -1;  // 失敗した位置（成功なら −1）
    std::string error;
    bool ok() const { return error_pos < 0; }
    std::string used_variables() const {
        bool used[128] = {};
        for (const auto& n : nodes)
            if (n.op == 'v') used[n.val & 127] = true;
        std::string s;
        for (int c = 0; c < 128; ++c)
            if (used[c]) s += (char)c;
        return s;
    }
    template <class T>
    std::optional<T> eval(const ExprVars<T>& vars, std::vector<T>& buf) const {
        if (!ok()) return std::nullopt;
        buf.resize(nodes.size());
        for (size_t i = 0; i < nodes.size(); ++i) {
            const ExprNode& n = nodes[i];
            if (n.op == 'n') buf[i] = T(n.val);
            else if (n.op == 'v') buf[i] = vars.v[(unsigned char)n.val & 127];
            else if (n.op == 'N') buf[i] = T(0) - buf[n.a];
            else if (!expr_internal::apply_bin(n.op, buf[n.a], buf[n.b], buf[i])) return std::nullopt;
        }
        return buf[root];
    }
    template <class T>
    std::optional<T> eval(const ExprVars<T>& vars) const {
        std::vector<T> buf;
        return eval(vars, buf);
    }
    template <class T>
    std::optional<T> eval() const {
        return eval(ExprVars<T>());
    }
};

// 文字列の式を構文木にする（演算子スタック。再帰しない）
inline ExprTree parse_expr(const std::string& s) {
    ExprTree t;
    const int n = (int)s.size();
    struct Op {
        char c;
        int pos;
    };
    std::vector<Op> ops;
    std::vector<int> vals;
    auto prec = [](char c) { return (c == '+' || c == '-') ? 1 : c == 'N' ? 3 : c == '^' ? 4 : 2; };
    auto make = [&](char op, int a, int b, long long val) {
        t.nodes.push_back({op, a, b, val});
        return (int)t.nodes.size() - 1;
    };
    auto reduce = [&]() {  // スタックの先頭の演算子を 1 つ node にする
        const char c = ops.back().c;
        ops.pop_back();
        if (c == 'N') {
            vals.back() = make('N', vals.back(), -1, 0);
        } else {
            const int b = vals.back();
            vals.pop_back();
            vals.back() = make(c, vals.back(), b, 0);
        }
    };
    auto fail = [&](int pos, const char* msg) {
        t.nodes.clear();
        t.root = -1;
        t.error_pos = pos;
        t.error = msg;
    };
    bool want = true;  // 次に来るのは値（数・変数・'('・単項演算子）か
    bool any = false;
    for (int i = 0; i < n; ++i) {
        const char c = s[i];
        if (c == ' ' || c == '\t' || c == '\n' || c == '\r') continue;
        any = true;
        if (c >= '0' && c <= '9') {
            if (!want) return fail(i, "数の前に演算子がない"), t;
            unsigned long long v = 0;
            int j = i;
            for (; j < n && s[j] >= '0' && s[j] <= '9'; ++j) {
                const int d = s[j] - '0';
                if (v > ((unsigned long long)LLONG_MAX - (unsigned long long)d) / 10) return fail(i, "整数が大きすぎる"), t;
                v = v * 10 + (unsigned long long)d;
            }
            vals.push_back(make('n', -1, -1, (long long)v));
            want = false;
            i = j - 1;
        } else if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')) {
            if (!want) return fail(i, "変数の前に演算子がない"), t;
            vals.push_back(make('v', -1, -1, c));
            want = false;
        } else if (c == '(') {
            if (!want) return fail(i, "'(' の前に演算子がない"), t;
            ops.push_back({'(', i});
        } else if (c == ')') {
            if (want) return fail(i, "')' の前に値がない"), t;
            while (!ops.empty() && ops.back().c != '(') reduce();
            if (ops.empty()) return fail(i, "対応する '(' がない"), t;
            ops.pop_back();
        } else if (c == '+' || c == '-' || c == '*' || c == '/' || c == '%' || c == '^') {
            if (want) {  // 単項
                if (c == '-') ops.push_back({'N', i});
                else if (c != '+') return fail(i, "演算子の前に値がない"), t;
                continue;
            }
            const int p = prec(c);
            const bool right = (c == '^');
            while (!ops.empty() && ops.back().c != '(' && (prec(ops.back().c) > p || (prec(ops.back().c) == p && !right))) reduce();
            ops.push_back({c, i});
            want = true;
        } else {
            return fail(i, "使えない文字"), t;
        }
    }
    if (want) return fail(n, any ? "式が途中で終わっている" : "式が空"), t;
    while (!ops.empty()) {
        if (ops.back().c == '(') return fail(ops.back().pos, "対応する ')' がない"), t;
        reduce();
    }
    t.root = (int)t.nodes.size() - 1;
    return t;
}

// 解析して変数なしで評価（どちらかが失敗したら nullopt）
template <class T>
std::optional<T> evaluate_expression(const std::string& s) {
    const ExprTree t = parse_expr(s);
    if (!t.ok()) return std::nullopt;
    return t.eval<T>();
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace exprparse_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define EXP_CHECK(...)                                                                                      \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[str_expression_parser] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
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
typedef __int128 I128;

// ---- 生成した構文木（元の木。これを直接評価した値が正解）----
struct GNode {
    int kind;  // 0 整数 / 1 変数 / 2 単項マイナス / 3 2 項
    char op;
    ll val;
    int l, r;
};
struct Gen {
    std::mt19937_64& rng;
    std::vector<GNode> g;
    bool allow_mod;
    explicit Gen(std::mt19937_64& r, bool am) : rng(r), allow_mod(am) {}
    int add(GNode n) {
        g.push_back(n);
        return (int)g.size() - 1;
    }
    int gen(int depth) {
        if (depth == 0 || rnd(rng, 0, 3) == 0) {
            if (rnd(rng, 0, 4) == 0) return add({1, 0, "xyZ"[rnd(rng, 0, 2)], -1, -1});
            return add({0, 0, rnd(rng, 0, 5) == 0 ? rnd(rng, 0, 1000) : rnd(rng, 0, 9), -1, -1});
        }
        if (rnd(rng, 0, 5) == 0) {
            const int c = gen(depth - 1);
            return add({2, 0, 0, c, -1});
        }
        const char* ops = allow_mod ? "+-*/%^" : "+-*/^";
        const char op = ops[rnd(rng, 0, (ll)std::string(ops).size() - 1)];
        const int l = gen(depth - 1), r = gen(depth - 1);
        return add({3, op, 0, l, r});
    }
    static int prec(char c) { return (c == '+' || c == '-') ? 1 : c == '^' ? 4 : 2; }
    std::string wrap(bool p, const std::string& x) { return p ? "(" + x + ")" : x; }
    std::string str(int id) {
        const GNode& n = g[id];
        std::string s;
        if (n.kind == 0) s = std::to_string(n.val);
        else if (n.kind == 1) s = std::string(1, (char)n.val);
        else if (n.kind == 2) {
            const GNode& c = g[n.l];
            s = "-" + wrap(c.kind == 3 && c.op != '^', str(n.l));
        } else {
            const GNode& L = g[n.l];
            const GNode& R = g[n.r];
            bool pl = false, pr = false;
            if (L.kind == 3) pl = prec(L.op) < prec(n.op) || (prec(L.op) == prec(n.op) && n.op == '^');
            if (L.kind == 2) pl = (n.op == '^');
            if (R.kind == 3) pr = prec(R.op) < prec(n.op) || (prec(R.op) == prec(n.op) && n.op != '^');
            s = wrap(pl, str(n.l)) + (rnd(rng, 0, 3) == 0 ? " " : "") + std::string(1, n.op) + (rnd(rng, 0, 3) == 0 ? " " : "") + wrap(pr, str(n.r));
        }
        if (rnd(rng, 0, 7) == 0) s = "(" + s + ")";
        return s;
    }
    std::string spaced(const std::string& s) {  // 数の途中以外にランダムに空白を入れる
        std::string o;
        if (rnd(rng, 0, 3) == 0) o += ' ';
        for (size_t i = 0; i < s.size(); ++i) {
            if (i && !(isdigit((unsigned char)s[i - 1]) && isdigit((unsigned char)s[i])) && rnd(rng, 0, 7) == 0) o += (rnd(rng, 0, 5) == 0 ? '\t' : ' ');
            o += s[i];
        }
        if (rnd(rng, 0, 3) == 0) o += ' ';
        return o;
    }
};

// ll の正解：int128 で直接評価。evalerr = 評価できない節がある / skip = あふれそうなので比べない
struct Vars3 {
    ll x, y, z;
    ll of(char c) const { return c == 'x' ? x : c == 'y' ? y : c == 'Z' ? z : 0; }
};
static I128 g_eval_ll(const Gen& G, int id, const Vars3& vs, bool& evalerr, bool& skip) {
    const GNode& n = G.g[id];
    I128 v = 0;
    if (n.kind == 0) v = n.val;
    else if (n.kind == 1) v = vs.of((char)n.val);
    else if (n.kind == 2) v = -g_eval_ll(G, n.l, vs, evalerr, skip);
    else {
        const I128 a = g_eval_ll(G, n.l, vs, evalerr, skip), b = g_eval_ll(G, n.r, vs, evalerr, skip);
        switch (n.op) {
            case '+': v = a + b; break;
            case '-': v = a - b; break;
            case '*': v = a * b; break;
            case '/':
                if (b == 0) evalerr = true;
                else v = a / b;
                break;
            case '%':
                if (b == 0) evalerr = true;
                else v = a % b;
                break;
            default: {  // ^
                if (b < 0) evalerr = true;
                else if (a == 0) v = (b == 0);
                else if (a == 1) v = 1;
                else if (a == -1) v = (b % 2 == 0) ? 1 : -1;
                else if (b > 40) skip = true;
                else {
                    v = 1;
                    for (int i = 0; i < (int)b; ++i) {
                        v *= a;
                        if (v > 2000000000 || v < -2000000000) {
                            skip = true;
                            break;
                        }
                    }
                }
            }
        }
    }
    if (v > 2000000000 || v < -2000000000) skip = true, v = 0;
    return v;
}

// double の正解
static double g_eval_d(const Gen& G, int id, const Vars3& vs, bool& evalerr) {
    const GNode& n = G.g[id];
    if (n.kind == 0) return (double)n.val;
    if (n.kind == 1) return (double)vs.of((char)n.val);
    if (n.kind == 2) return 0.0 - g_eval_d(G, n.l, vs, evalerr);
    const double a = g_eval_d(G, n.l, vs, evalerr), b = g_eval_d(G, n.r, vs, evalerr);
    switch (n.op) {
        case '+': return a + b;
        case '-': return a - b;
        case '*': return a * b;
        case '/':
            if (b == 0.0) evalerr = true;
            return b == 0.0 ? 0.0 : a / b;
        case '%':
            if (b == 0.0) evalerr = true;
            return b == 0.0 ? 0.0 : std::fmod(a, b);
        default: return std::pow(a, b);
    }
}

// mod 998244353 の型（テスト用）
struct TMod {
    static const ll P = 998244353;
    ll v = 0;
    TMod() = default;
    TMod(ll x) : v(((x % P) + P) % P) {}
    ll val() const { return v; }
    TMod operator+(const TMod& o) const { return TMod(v + o.v); }
    TMod operator-(const TMod& o) const { return TMod(v - o.v); }
    TMod operator*(const TMod& o) const { return TMod(v * o.v); }
    TMod operator/(const TMod& o) const { return *this * o.inv(); }
    bool operator==(const TMod& o) const { return v == o.v; }
    TMod pw(ll e) const {
        TMod r(1), b = *this;
        for (; e; e >>= 1, b = b * b)
            if (e & 1) r = r * b;
        return r;
    }
    TMod inv() const { return pw(P - 2); }
};
static TMod g_eval_m(const Gen& G, int id, const Vars3& vs, bool& evalerr) {
    const GNode& n = G.g[id];
    if (n.kind == 0) return TMod(n.val);
    if (n.kind == 1) return TMod(vs.of((char)n.val));
    if (n.kind == 2) return TMod(0) - g_eval_m(G, n.l, vs, evalerr);
    const TMod a = g_eval_m(G, n.l, vs, evalerr), b = g_eval_m(G, n.r, vs, evalerr);
    switch (n.op) {
        case '+': return a + b;
        case '-': return a - b;
        case '*': return a * b;
        case '/':
            if (b.v == 0) evalerr = true;
            return b.v == 0 ? TMod(0) : a / b;
        default: return a.pw(b.v);  // ^（% は生成しない）
    }
}

// ---- 別実装：再帰下降パーサ（ll の意味で int128 評価）----
struct Ref {
    const std::string& s;
    int p = 0;
    bool bad = false, ev = false, ovf = false;
    Vars3 vs;
    Ref(const std::string& str, const Vars3& v) : s(str), vs(v) {}
    int n() const { return (int)s.size(); }
    void ws() {
        while (p < n() && (s[p] == ' ' || s[p] == '\t' || s[p] == '\n' || s[p] == '\r')) ++p;
    }
    I128 chk(I128 v) {
        if (v > 2000000000 || v < -2000000000) ovf = true, v = 0;
        return v;
    }
    I128 expr() {
        I128 v = term();
        while (!bad) {
            ws();
            if (p < n() && (s[p] == '+' || s[p] == '-')) {
                const char c = s[p++];
                const I128 r = term();
                if (bad) return 0;
                v = chk(c == '+' ? v + r : v - r);
            } else break;
        }
        return v;
    }
    I128 term() {
        I128 v = unary();
        while (!bad) {
            ws();
            if (p < n() && (s[p] == '*' || s[p] == '/' || s[p] == '%')) {
                const char c = s[p++];
                const I128 r = unary();
                if (bad) return 0;
                if (c == '*') v = chk(v * r);
                else if (r == 0) ev = true, v = 0;
                else v = chk(c == '/' ? v / r : v % r);
            } else break;
        }
        return v;
    }
    I128 unary() {
        ws();
        if (p < n() && s[p] == '-') {
            ++p;
            const I128 v = unary();
            return bad ? 0 : chk(-v);
        }
        if (p < n() && s[p] == '+') {
            ++p;
            return unary();
        }
        return power();
    }
    I128 power() {
        const I128 b = atom();
        if (bad) return 0;
        ws();
        if (p < n() && s[p] == '^') {
            ++p;
            const I128 e = unary();
            if (bad) return 0;
            return pw(b, e);
        }
        return b;
    }
    I128 pw(I128 b, I128 e) {
        if (e < 0) return ev = true, 0;
        if (b == 0) return e == 0 ? 1 : 0;
        if (b == 1) return 1;
        if (b == -1) return e % 2 == 0 ? 1 : -1;
        if (e > 40) return ovf = true, 0;
        I128 r = 1;
        for (int i = 0; i < (int)e; ++i) {
            r *= b;
            if (r > 2000000000 || r < -2000000000) return ovf = true, 0;
        }
        return r;
    }
    I128 atom() {
        ws();
        if (p >= n()) return bad = true, 0;
        const char c = s[p];
        if (c >= '0' && c <= '9') {
            I128 v = 0;
            while (p < n() && s[p] >= '0' && s[p] <= '9') v = v * 10 + (s[p++] - '0');
            return chk(v);
        }
        if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')) {
            ++p;
            return vs.of(c);
        }
        if (c == '(') {
            ++p;
            const I128 v = expr();
            if (bad) return 0;
            ws();
            if (p < n() && s[p] == ')') return ++p, v;
            return bad = true, 0;
        }
        return bad = true, 0;
    }
};

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // --- 手書きの例（値）---
    struct HV {
        const char* s;
        ll v;
    };
    const HV hv[] = {{"1+2*3", 7},        {"2^3^2", 512},       {"-2^2", -4},        {"(-2)^2", 4},       {"7/2", 3},
                     {"-7/2", -3},        {"-7%3", -1},         {"7%-3", 1},         {"10-3-2", 5},       {"2*3%4", 2},
                     {"--3", 3},          {"+-+3", -3},         {" 1 + 2 ", 3},      {"2^0", 1},          {"0^0", 1},
                     {"0^5", 0},          {"2^10", 1024},       {"(((7)))", 7},      {"8/2/2", 2},        {"2^3*2", 16},
                     {"-3^2", -9},        {"2*-3", -6},         {"9223372036854775807", LLONG_MAX},
                     {"-9223372036854775807", -LLONG_MAX},      {"2^-0", 1},         {"1-(2-3)", 2},      {"(1+2)*(3+4)", 21},
                     {"\t1\n+\r2 ", 3},   {"2^2^0", 2},         {"100%7%4", 2},      {"-(-(-(5)))", -5},  {"12345", 12345}};
    for (const auto& h : hv) {
        EXP_CHECK(evaluate_expression<ll>(h.s) == std::optional<ll>(h.v));
        ++cases;
    }
    // 評価できない式
    for (const char* s : {"100/0", "5%0", "2^-1", "1/(2-2)", "3%(1-1)", "-9223372036854775807-1", "0/0"}) {
        const ExprTree t = parse_expr(s);
        if (std::string(s) == "-9223372036854775807-1") {  // これは評価できる（LLONG_MIN）
            EXP_CHECK(t.ok() && t.eval<ll>() == std::optional<ll>(LLONG_MIN));
        } else {
            EXP_CHECK(t.ok() && !t.eval<ll>().has_value());
        }
        ++cases;
    }
    EXP_CHECK(!evaluate_expression<ll>("(-9223372036854775807-1)/(0-1)").has_value());  // LLONG_MIN / −1
    ++cases;
    // 手書きの例（エラーの位置）
    struct HE {
        const char* s;
        int pos;
    };
    const HE he[] = {{"", 0},          {"   ", 3},       {"1+", 2},        {"(1+2", 0},        {"1+2)", 3},     {"1 2", 2},
                     {"1+*2", 2},      {"3 $ 4", 2},     {"()", 1},        {"x y", 2},         {"(", 1},        {"2 3 +", 2},
                     {"1+(2", 2},      {"((1)", 0},      {"*1", 0},        {"1)(2", 1},        {"99999999999999999999", 0},
                     {"9223372036854775808", 0},         {"1+-", 3},       {"(1)(2)", 3},      {"2x", 1},       {"1 + (2 * ", 9},
                     {"/", 0},         {"^2", 0},        {"1^^2", 2},      {"(1+2))", 5},      {"-", 1}};
    for (const auto& e : he) {
        const ExprTree t = parse_expr(e.s);
        EXP_CHECK(!t.ok() && t.error_pos == e.pos && !t.error.empty() && t.nodes.empty());
        EXP_CHECK(!t.eval<ll>().has_value());
        EXP_CHECK(!evaluate_expression<double>(e.s).has_value());
        cases += 3;
    }

    // --- 生成した式 × 元の木の直接評価（ll / double / mod）---
    for (int it = 0; it < 4000 * TEST_SCALE; ++it) {
        const bool no_pct = it % 4 == 3;  // % を含まない式だけ mod の型でも調べる
        Gen G(rng, !no_pct);
        const int root = G.gen((int)rnd(rng, 0, 6));
        const std::string s = G.spaced(G.str(root));
        const ExprTree t = parse_expr(s);
        EXP_CHECK(t.ok());
        EXP_CHECK(t.root == (int)t.nodes.size() - 1);
        for (size_t i = 0; i < t.nodes.size(); ++i) {  // 子は自分より前
            const auto& nd = t.nodes[i];
            if (nd.op == 'n' || nd.op == 'v') continue;
            EXP_CHECK(nd.a >= 0 && nd.a < (int)i);
            if (nd.op != 'N') EXP_CHECK(nd.b >= 0 && nd.b < (int)i);
        }
        // used_variables
        {
            std::string uv;
            for (char c : std::string("Zxy"))
                for (const auto& gn : G.g)
                    if (gn.kind == 1 && (char)gn.val == c) {
                        uv += c;
                        break;
                    }
            // 元の木に出てくる変数（根から辿れないものは生成しないので全部出てくる）
            EXP_CHECK(t.used_variables() == uv);
        }
        std::vector<ll> buf_unused;
        std::vector<ll> buf;
        std::vector<double> bufd;
        std::vector<TMod> bufm;
        for (int rep = 0; rep < 3; ++rep) {
            const Vars3 vs{rnd(rng, -5, 5), rnd(rng, -5, 5), rnd(rng, -5, 5)};
            ExprVars<ll> v;
            v.set('x', vs.x), v.set('y', vs.y), v.set('Z', vs.z);
            bool evalerr = false, skip = false;
            const I128 ex = g_eval_ll(G, root, vs, evalerr, skip);
            if (!skip) {
                const auto got = t.eval(v, buf);
                if (evalerr) EXP_CHECK(!got.has_value());
                else EXP_CHECK(got.has_value() && (I128)*got == ex);
                EXP_CHECK(t.eval(v) == got);
                ++cases;
            }
            ExprVars<double> vd;
            vd.set('x', (double)vs.x), vd.set('y', (double)vs.y), vd.set('Z', (double)vs.z);
            bool errd = false;
            const double exd = g_eval_d(G, root, vs, errd);
            const auto gd = t.eval(vd, bufd);
            if (errd) EXP_CHECK(!gd.has_value());
            else EXP_CHECK(gd.has_value() && ((*gd == exd) || (std::isnan(*gd) && std::isnan(exd))));
            ++cases;
            if (no_pct) {
                ExprVars<TMod> vm;
                vm.set('x', TMod(vs.x)), vm.set('y', TMod(vs.y)), vm.set('Z', TMod(vs.z));
                bool errm = false;
                const TMod exm = g_eval_m(G, root, vs, errm);
                const auto gm = t.eval(vm, bufm);
                if (errm) EXP_CHECK(!gm.has_value());
                else EXP_CHECK(gm.has_value() && gm->v == exm.v);
                ++cases;
            }
        }
    }

    // --- 文字列そのものの比較（正しい式をこわしたものを含む）× 別実装の再帰下降パーサ ---
    const std::string alpha = "00112233445566778899+-*/%^()  xyZ";
    long long ok_cnt = 0, bad_cnt = 0;
    for (int it = 0; it < 40000 * TEST_SCALE; ++it) {
        std::string s;
        if (it % 2 == 0) {
            const int len = (int)rnd(rng, 1, 14);
            for (int i = 0; i < len; ++i) s += alpha[rnd(rng, 0, (ll)alpha.size() - 1)];
        } else {
            Gen G(rng, true);
            s = G.str(G.gen((int)rnd(rng, 0, 4)));
            const int muts = (int)rnd(rng, 0, 2);
            for (int m = 0; m < muts; ++m) {
                const int k = (int)rnd(rng, 0, 2);
                const char c = alpha[rnd(rng, 0, (ll)alpha.size() - 1)];
                if (s.empty()) s += c;
                else if (k == 0) s.erase((size_t)rnd(rng, 0, (ll)s.size() - 1), 1);
                else if (k == 1) s[(size_t)rnd(rng, 0, (ll)s.size() - 1)] = c;
                else s.insert((size_t)rnd(rng, 0, (ll)s.size()), 1, c);
            }
        }
        const Vars3 vs{rnd(rng, -5, 5), rnd(rng, -5, 5), rnd(rng, -5, 5)};
        Ref ref(s, vs);
        const I128 rv = ref.expr();
        ref.ws();
        const bool rbad = ref.bad || ref.p != ref.n();
        const ExprTree t = parse_expr(s);
        EXP_CHECK(t.ok() == !rbad);
        ++cases;
        if (rbad) {
            EXP_CHECK(t.error_pos >= 0 && t.error_pos <= (int)s.size());
            ++bad_cnt;
            continue;
        }
        ++ok_cnt;
        if (ref.ovf) continue;
        ExprVars<ll> v;
        v.set('x', vs.x), v.set('y', vs.y), v.set('Z', vs.z);
        const auto got = t.eval(v);
        if (ref.ev) EXP_CHECK(!got.has_value());
        else EXP_CHECK(got.has_value() && (I128)*got == rv);
        ++cases;
    }
    EXP_CHECK(ok_cnt > 3000 && bad_cnt > 3000);  // 両方のケースが十分に含まれている

    // --- 深い入れ子（落ちない・値が合う）---
    {
        const int D = TEST_SCALE == 1 ? 20000 : 300000;
        EXP_CHECK(evaluate_expression<ll>(std::string(D, '(') + "1" + std::string(D, ')')) == std::optional<ll>(1));
        EXP_CHECK(evaluate_expression<ll>(std::string(D + 1, '-') + "1") == std::optional<ll>(-1));
        EXP_CHECK(evaluate_expression<ll>(std::string(D, '-') + "1") == std::optional<ll>(1));
        std::string p;
        for (int i = 0; i < D; ++i) p += "1^";
        EXP_CHECK(evaluate_expression<ll>(p + "1") == std::optional<ll>(1));
        std::string q;
        for (int i = 0; i < D; ++i) q += "1+";
        EXP_CHECK(evaluate_expression<ll>(q + "1") == std::optional<ll>(D + 1));
        std::string r;
        for (int i = 0; i < D; ++i) r += "(1+";
        r += "1" + std::string(D, ')');
        EXP_CHECK(evaluate_expression<ll>(r) == std::optional<ll>(D + 1));
        EXP_CHECK(!parse_expr(std::string(D, '(') + "1").ok() && parse_expr(std::string(D, '(') + "1").error_pos == D - 1);  // 閉じていない最も内側の (
        EXP_CHECK(parse_expr("1" + std::string(D, ')')).error_pos == 1);
        cases += 8;
    }
    // --- 変数の既定値と使い回し ---
    {
        const ExprTree t = parse_expr("x*x + y");
        ExprVars<ll> v;
        EXP_CHECK(t.eval(v) == std::optional<ll>(0));
        v.set('x', 7);
        EXP_CHECK(t.eval(v) == std::optional<ll>(49));
        v.set('y', -3);
        std::vector<ll> buf;
        EXP_CHECK(t.eval(v, buf) == std::optional<ll>(46));
        EXP_CHECK(t.used_variables() == "xy");
        EXP_CHECK(t.eval<ll>() == std::optional<ll>(0));
        cases += 5;
    }
    std::cout << "[str_expression_parser] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    if (TEST_SCALE == 1) std::cout << "[str_expression_parser] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int REP = TEST_SCALE == 1 ? 6000 : 60000;
    std::string s;
    for (int i = 0; i < REP; ++i) s += "(x+3)*2-x%5+";
    s += "1";
    auto t0 = std::chrono::steady_clock::now();
    const ExprTree t = parse_expr(s);
    EXP_CHECK(t.ok());
    std::cout << "[str_expression_parser] benchmark: " << s.size() << " 文字・" << t.nodes.size() << " ノードの解析 " << elapsed_ms(t0) << " ms\n";
    ExprVars<ll> v;
    std::vector<ll> buf;
    ll sink = 0;
    const int E = TEST_SCALE == 1 ? 10 : 100;
    t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < E; ++i) {
        v.set('x', i + 7);
        sink += *t.eval(v, buf);
    }
    std::cout << "[str_expression_parser] benchmark: long long で " << E << " 回の評価 " << elapsed_ms(t0) << " ms  (check " << sink % 1000 << ")\n";
}

}  // namespace exprparse_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace exprparse_demo {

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
#define SHOW(expr, comment) exprparse_demo::show(#expr, (expr), comment)
#define RUN(...)                        \
    exprparse_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("数式の構文解析（str_expression_parser） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  parse_expr(s) -> ExprTree: ok / error_pos / error / nodes / root / used_variables / eval(vars) / eval(vars, buf) / eval<T>()\n"
              << "  ExprVars<T>: set(c, x)        evaluate_expression<T>(s)\n";

    api("evaluate_expression<T>(s)", "std::optional<T>", "式を解析して変数なしで評価する。文法エラーも評価エラー（0 で割るなど）も nullopt", "O(|s|)");
    SHOW(evaluate_expression<long long>("1+2*3"), "掛け算が先");
    SHOW(evaluate_expression<long long>("(1 + 2) * 3"), "括弧と空白");
    SHOW(evaluate_expression<long long>("2^3^2"), "^ は右結合 → 2^9");
    SHOW(evaluate_expression<long long>("-2^2"), "単項マイナスは ^ より弱い");
    SHOW(evaluate_expression<long long>("-7/2"), "整数の割り算は 0 方向に切り捨て");
    SHOW(evaluate_expression<long long>("-7%3"), "余りの符号は左辺と同じ");
    SHOW(evaluate_expression<long long>("1/0"), "0 での割り算は nullopt");
    SHOW(evaluate_expression<long long>("1+"), "文法エラーも nullopt");
    SHOW(evaluate_expression<double>("7/2"), "T = double なら 3.5");

    api("parse_expr(s) / t.ok() / t.error_pos / t.error", "ExprTree / bool / int / string", "構文木を作る。失敗したら error_pos に位置（0 始まり）と日本語のメッセージ", "O(|s|)");
    RUN(ExprTree bad = parse_expr("1 + (2 * 3"));
    SHOW(bad.ok(), "");
    SHOW(bad.error_pos, "閉じていない '(' の位置");
    SHOW(bad.error, "");
    SHOW(parse_expr("1 + 2 3").error_pos, "2 の次に演算子がない（3 の位置）");
    SHOW(parse_expr("4 + ").error_pos, "式が途中で終わる → 文字列の長さ");
    SHOW(parse_expr("2 $ 3").error, "使えない文字");

    api("t.nodes / t.root", "vector<ExprNode> / int", "構文木。子の番号は親より小さい。op: 'n' 整数・'v' 変数・'N' 単項マイナス・'+' '-' '*' '/' '%' '^'", "—");
    RUN(ExprTree t = parse_expr("(x + 3) * 2 - y"));
    SHOW(t.nodes.size(), "x, 3, +, 2, *, y, − の 7 ノード");
    SHOW(t.root, "最後のノードが根");
    SHOW(t.nodes[t.root].op, "根は引き算");

    api("ExprVars<T> v / v.set(c, x) / t.used_variables()", "— / — / string", "変数（英字 1 文字）に入れる値の表（既定は 0）/ 式に出てくる変数", "O(ノード数)");
    SHOW(t.used_variables(), "出てくる変数");
    RUN(ExprVars<long long> v);
    RUN(v.set('x', 5));
    RUN(v.set('y', 1));

    api("t.eval(v) / t.eval(v, buf) / t.eval<T>()", "std::optional<T>", "変数に v の値を入れて評価。buf（vector<T>）を渡すとメモリ確保を省ける。評価できなければ nullopt", "O(ノード数)");
    SHOW(t.eval(v), "(5 + 3) * 2 − 1");
    RUN(std::vector<long long> buf);
    RUN(for (long long x = 0; x < 3; ++x) { v.set('x', x); note("x = " + to_s(x) + " → " + to_s(t.eval(v, buf))); });
    SHOW(t.eval<long long>(), "変数なし。x = y = 0 として (0 + 3) * 2 − 0");
    SHOW(parse_expr("10 / (x - 5)").eval(v), "x = 2 のままなら 10 / (−3) = −3（割り算は 0 方向）");
    RUN(v.set('x', 5));
    SHOW(parse_expr("10 / (x - 5)").eval(v), "0 で割るので nullopt");
    note("mod 付きの型（ACL の modint など）も T に使える。割り算は逆元、^ の指数は .val()。% は型が持っていれば使う");
}

}  // namespace exprparse_demo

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
    exprparse_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    exprparse_test::benchmark();    // 速度計測
    exprparse_demo::demo();         // 使い方デモ
    return 0;
}
