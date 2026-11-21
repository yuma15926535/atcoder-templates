// =============================================================================
//  Bitap（Shift-And）法（文字クラス付きの出現位置・k 誤り（編集距離）・ハミング距離 k 以下の一致）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  パターンの「先頭から j+1 文字が、今読んだところまでの末尾に一致しているか」をビット列 D（j ビット目）に持ち、
//  1 文字読むごとに D = ((D << 1) | 1) & B[c]（B[c] = 位置 j で文字 c が許されるかのビット列）で更新する。
//  最後の位置のビットが立てば一致。ビット演算なので、パターン長 M ≤ 64 なら 1 ワードで O(N)、
//  M が大きいときは多ワード版で O(N M / 64)。パターンの各位置に「許す文字の集合」を持てる（文字クラス）。
//  誤りを許す版は Wu–Manber 法（誤り数 d ごとにビット列を持つ）
//    例: 「文字列 S の中に、? を任意の 1 文字とみなして一致する T の出現」「編集距離が k 以下で T に似た部分文字列の終端」
//  文字は 0〜255 の byte（std::string）。位置は 0 始まり、区間は半開区間 [l, r)。パターンは 1 文字以上
//
//  パターンの書き方（bitap_parse(syntax)）: 普通の文字はそのまま、? は任意の 1 文字、[abc] は a・b・c のどれか、
//    [a-z] は範囲、[^abc] は a・b・c 以外、\x は x という文字そのもの（? [ ] \ ^ - を文字として書くとき）
//
//  機能一覧（Bitap64 は M ≤ 64、Bitap は M の制限なし。API は同じ）                                    計算量（Bitap64 / Bitap）
//    Bitap64 bp(pat)                 pat（std::string）をそのままの文字列として。M > 64 だとエラー
//    Bitap64 bp(classes)             classes は BitapClasses（位置ごとの許す文字の bitset<256>）
//    Bitap64::parse(syntax)          上の書き方の文字列から作る
//    bp.size()                       パターンの長さ M
//    bp.find_all(text)               一致する開始位置を昇順に全部（vector<int>）                     O(N + M) / O(N M / 64)
//    bp.find_first(text)             最初の開始位置（なければ −1）
//    bp.contains(text)               含まれるか
//    bp.count(text)                  出現数
//    bp.find_all_k_errors(text, k)   text の部分文字列でパターンとの編集距離（挿入・削除・置換が各 1）が k 以下のものがある、
//                                    終了位置 e（text[.., e) の e。1 ≤ e ≤ N）を昇順に（vector<int>）  O(N k) / O(N k M / 64)
//    bp.find_all_k_mismatches(text, k)  text[i, i + M) とパターンの不一致が k 個以下の開始位置 i（ハミング距離。置換だけ）
//                                                                                                  O(N k) / O(N k M / 64)
//    Bitap（Bitap64 と同じ関数。M の制限なし）、bitap_literal(s)、bitap_parse(syntax)（BitapClasses を返す）
//    bitap_find_all(text, pat, syntax = false)   M で Bitap64 と Bitap を自動で選ぶ（syntax = true なら pat を上の書き方で読む）
//
//  注意: 文字クラスの位置に許す文字がない（空集合）と、そこは何にも一致しない。k 誤りの「一致」の判定は、パターンの位置 j と
//        文字 c について c ∈ classes[j] なら一致（コスト 0）、そうでなければ置換（コスト 1）。k ≥ M だと全部の e が答えになる
//  速さの目安: N = 10^6 で Bitap64 の find_all 1 ms 未満（k = 3 の k_errors は約 0.005 秒）、M = 1000 の Bitap の find_all 約 0.015 秒（k = 3 の k_errors は約 0.15 秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    bitap_test::random_test()  … 1 文字ずつ比べる愚直解・編集距離の DP との突き合わせ（Bitap64・Bitap・parse）
//    bitap_test::benchmark()    … 速度計測
//    bitap_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <bitset>
#include <chrono>
#include <cstdint>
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
using BitapClasses = std::vector<std::bitset<256>>;  // 位置ごとの「許す文字の集合」
namespace bitap_internal {
[[noreturn]] inline void fail(const char* msg) {
    std::cerr << "bitap: " << msg << "\n";
    std::abort();
}
}  // namespace bitap_internal
// そのままの文字列（各位置はその 1 文字だけ許す）
inline BitapClasses bitap_literal(const std::string& s) {
    BitapClasses cls(s.size());
    for (size_t j = 0; j < s.size(); ++j) cls[j].set((unsigned char)s[j]);
    return cls;
}
// ? ・[abc]・[a-z]・[^abc]・\x を解釈する
inline BitapClasses bitap_parse(const std::string& syntax) {
    BitapClasses cls;
    const size_t n = syntax.size();
    for (size_t i = 0; i < n;) {
        std::bitset<256> s;
        const char c = syntax[i];
        if (c == '?') {
            s.set(), ++i;
        } else if (c == '\\') {
            if (i + 1 >= n) bitap_internal::fail("末尾の \\ の後に文字がない");
            s.set((unsigned char)syntax[i + 1]), i += 2;
        } else if (c == '[') {
            ++i;
            bool neg = false;
            if (i < n && syntax[i] == '^') neg = true, ++i;
            bool closed = false;
            while (i < n) {
                if (syntax[i] == ']') {
                    closed = true, ++i;
                    break;
                }
                unsigned char lo = (unsigned char)syntax[i];
                if (syntax[i] == '\\') {
                    if (i + 1 >= n) bitap_internal::fail("末尾の \\ の後に文字がない");
                    lo = (unsigned char)syntax[i + 1], ++i;
                }
                ++i;
                if (i + 1 < n && syntax[i] == '-' && syntax[i + 1] != ']') {  // 範囲 lo-hi
                    unsigned char hi = (unsigned char)syntax[i + 1];
                    i += 2;
                    if (hi == '\\') {
                        if (i >= n) bitap_internal::fail("末尾の \\ の後に文字がない");
                        hi = (unsigned char)syntax[i], ++i;
                    }
                    if (lo > hi) bitap_internal::fail("[a-b] の範囲が逆");
                    for (int x = lo; x <= hi; ++x) s.set(x);
                } else {
                    s.set(lo);
                }
            }
            if (!closed) bitap_internal::fail("[ が閉じていない");
            if (neg) s.flip();
        } else {
            s.set((unsigned char)c), ++i;
        }
        cls.push_back(s);
    }
    return cls;
}

// パターン長 M ≤ 64 の高速版
struct Bitap64 {
    explicit Bitap64(const std::string& pat) : Bitap64(bitap_literal(pat)) {}
    explicit Bitap64(const BitapClasses& cls) : m_((int)cls.size()) {
        if (m_ < 1 || m_ > 64) bitap_internal::fail("Bitap64 のパターン長は 1 以上 64 以下");
        for (int c = 0; c < 256; ++c) b_[c] = 0;
        for (int j = 0; j < m_; ++j)
            for (int c = 0; c < 256; ++c)
                if (cls[j][c]) b_[c] |= 1ULL << j;
        hi_ = 1ULL << (m_ - 1);
    }
    static Bitap64 parse(const std::string& syntax) { return Bitap64(bitap_parse(syntax)); }
    int size() const { return m_; }
    std::vector<int> find_all(const std::string& text) const {
        std::vector<int> res;
        uint64_t d = 0;
        for (int i = 0; i < (int)text.size(); ++i) {
            d = ((d << 1) | 1) & b_[(unsigned char)text[i]];
            if (d & hi_) res.push_back(i - m_ + 1);
        }
        return res;
    }
    int find_first(const std::string& text) const {
        uint64_t d = 0;
        for (int i = 0; i < (int)text.size(); ++i) {
            d = ((d << 1) | 1) & b_[(unsigned char)text[i]];
            if (d & hi_) return i - m_ + 1;
        }
        return -1;
    }
    bool contains(const std::string& text) const { return find_first(text) >= 0; }
    long long count(const std::string& text) const {
        long long cnt = 0;
        uint64_t d = 0;
        for (int i = 0; i < (int)text.size(); ++i) {
            d = ((d << 1) | 1) & b_[(unsigned char)text[i]];
            cnt += (d & hi_) != 0;
        }
        return cnt;
    }
    // 編集距離 k 以下で一致する部分文字列の終了位置 e（1 ≤ e ≤ N）
    std::vector<int> find_all_k_errors(const std::string& text, int k) const {
        std::vector<int> res;
        if (k < 0) return res;
        std::vector<uint64_t> r(k + 1);
        for (int d = 0; d <= k; ++d) r[d] = d >= 64 ? ~0ULL : (1ULL << d) - 1;
        for (int i = 0; i < (int)text.size(); ++i) {
            const uint64_t b = b_[(unsigned char)text[i]];
            uint64_t old_prev = 0, new_prev = 0;
            for (int d = 0; d <= k; ++d) {
                const uint64_t old = r[d];
                uint64_t nw = ((old << 1) | 1) & b;
                if (d > 0) nw |= old_prev | ((old_prev | new_prev) << 1) | 1;
                old_prev = old, new_prev = nw, r[d] = nw;
            }
            if (r[k] & hi_) res.push_back(i + 1);
        }
        return res;
    }
    // ハミング距離 k 以下の開始位置
    std::vector<int> find_all_k_mismatches(const std::string& text, int k) const {
        std::vector<int> res;
        if (k < 0) return res;
        std::vector<uint64_t> r(k + 1, 0);
        for (int i = 0; i < (int)text.size(); ++i) {
            const uint64_t b = b_[(unsigned char)text[i]];
            for (int d = k; d >= 0; --d) {
                uint64_t nw = ((r[d] << 1) | 1) & b;
                if (d > 0) nw |= (r[d - 1] << 1) | 1;
                r[d] = nw;
            }
            if (r[k] & hi_) res.push_back(i - m_ + 1);
        }
        return res;
    }

   private:
    int m_;
    uint64_t hi_;
    uint64_t b_[256];
};

// パターン長の制限なし（多ワード版）
struct Bitap {
    explicit Bitap(const std::string& pat) : Bitap(bitap_literal(pat)) {}
    explicit Bitap(const BitapClasses& cls) : m_((int)cls.size()), w_((m_ + 63) / 64) {
        if (m_ < 1) bitap_internal::fail("パターンは 1 文字以上");
        b_.assign(256 * (size_t)w_, 0);
        for (int j = 0; j < m_; ++j)
            for (int c = 0; c < 256; ++c)
                if (cls[j][c]) b_[(size_t)c * w_ + j / 64] |= 1ULL << (j % 64);
        hw_ = (m_ - 1) / 64, hm_ = 1ULL << ((m_ - 1) % 64);
    }
    static Bitap parse(const std::string& syntax) { return Bitap(bitap_parse(syntax)); }
    int size() const { return m_; }
    std::vector<int> find_all(const std::string& text) const {
        std::vector<int> res;
        std::vector<uint64_t> d(w_, 0);
        for (int i = 0; i < (int)text.size(); ++i) {
            step(d.data(), &b_[(size_t)(unsigned char)text[i] * w_]);
            if (d[hw_] & hm_) res.push_back(i - m_ + 1);
        }
        return res;
    }
    int find_first(const std::string& text) const {
        std::vector<uint64_t> d(w_, 0);
        for (int i = 0; i < (int)text.size(); ++i) {
            step(d.data(), &b_[(size_t)(unsigned char)text[i] * w_]);
            if (d[hw_] & hm_) return i - m_ + 1;
        }
        return -1;
    }
    bool contains(const std::string& text) const { return find_first(text) >= 0; }
    long long count(const std::string& text) const {
        long long cnt = 0;
        std::vector<uint64_t> d(w_, 0);
        for (int i = 0; i < (int)text.size(); ++i) {
            step(d.data(), &b_[(size_t)(unsigned char)text[i] * w_]);
            cnt += (d[hw_] & hm_) != 0;
        }
        return cnt;
    }
    std::vector<int> find_all_k_errors(const std::string& text, int k) const {
        std::vector<int> res;
        if (k < 0) return res;
        const size_t W = w_;
        std::vector<uint64_t> ro((k + 1) * W, 0), rn((k + 1) * W, 0);
        for (int d = 1; d <= k; ++d)
            for (int j = 0; j < d && j < 64 * w_; ++j) ro[d * W + j / 64] |= 1ULL << (j % 64);
        for (int i = 0; i < (int)text.size(); ++i) {
            const uint64_t* b = &b_[(size_t)(unsigned char)text[i] * W];
            for (int d = 0; d <= k; ++d) {
                const uint64_t* x = &ro[d * W];
                uint64_t* nd = &rn[d * W];
                uint64_t c1 = 1, c2 = 1;
                for (size_t w = 0; w < W; ++w) {
                    uint64_t v = ((x[w] << 1) | c1) & b[w];
                    c1 = x[w] >> 63;
                    if (d > 0) {
                        const uint64_t y = ro[(d - 1) * W + w], yz = y | rn[(d - 1) * W + w];
                        v |= y | (yz << 1) | c2;
                        c2 = yz >> 63;
                    }
                    nd[w] = v;
                }
            }
            ro.swap(rn);
            if (ro[k * W + hw_] & hm_) res.push_back(i + 1);
        }
        return res;
    }
    std::vector<int> find_all_k_mismatches(const std::string& text, int k) const {
        std::vector<int> res;
        if (k < 0) return res;
        const size_t W = w_;
        std::vector<uint64_t> r((k + 1) * W, 0);
        for (int i = 0; i < (int)text.size(); ++i) {
            const uint64_t* b = &b_[(size_t)(unsigned char)text[i] * W];
            for (int d = k; d >= 0; --d) {
                uint64_t* x = &r[d * W];
                uint64_t c1 = 1, c2 = 1;
                for (size_t w = 0; w < W; ++w) {
                    const uint64_t xv = x[w];
                    uint64_t v = ((xv << 1) | c1) & b[w];
                    c1 = xv >> 63;
                    if (d > 0) {
                        const uint64_t y = r[(d - 1) * W + w];
                        v |= (y << 1) | c2;
                        c2 = y >> 63;
                    }
                    x[w] = v;
                }
            }
            if (r[k * W + hw_] & hm_) res.push_back(i - m_ + 1);
        }
        return res;
    }

   private:
    int m_, w_, hw_;
    uint64_t hm_;
    std::vector<uint64_t> b_;  // b_[c * w_ + w]
    void step(uint64_t* d, const uint64_t* b) const {
        uint64_t carry = 1;
        for (int w = 0; w < w_; ++w) {
            const uint64_t x = d[w];
            d[w] = ((x << 1) | carry) & b[w];
            carry = x >> 63;
        }
    }
};
// M で Bitap64 / Bitap を選んで全出現の開始位置を返す。syntax = true なら pat を bitap_parse の書き方で読む
inline std::vector<int> bitap_find_all(const std::string& text, const std::string& pat, bool syntax = false) {
    const BitapClasses cls = syntax ? bitap_parse(pat) : bitap_literal(pat);
    if (cls.size() <= 64) return Bitap64(cls).find_all(text);
    return Bitap(cls).find_all(text);
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace bitap_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define BT_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[str_bitap] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

using Cls = BitapClasses;
static const char ALPHA[] = {'a', 'b', 'c', '\0', (char)0xFF};  // 'a'..'c' が中心。0 と 255 も少し混ぜる

static char rnd_char(std::mt19937_64& rng, int sigma) {
    if (rnd(rng, 0, 29) == 0) return ALPHA[3 + rnd(rng, 0, 1)];
    return ALPHA[rnd(rng, 0, sigma - 1)];
}
// 愚直: 開始位置 s で 1 文字ずつ比べる
static std::vector<int> brute_exact(const std::string& t, const Cls& c) {
    std::vector<int> r;
    const int n = (int)t.size(), m = (int)c.size();
    for (int s = 0; s + m <= n; ++s) {
        bool ok = true;
        for (int j = 0; j < m && ok; ++j) ok = c[j][(unsigned char)t[s + j]];
        if (ok) r.push_back(s);
    }
    return r;
}
static std::vector<int> brute_hamming(const std::string& t, const Cls& c, int k) {
    std::vector<int> r;
    const int n = (int)t.size(), m = (int)c.size();
    for (int s = 0; s + m <= n; ++s) {
        int bad = 0;
        for (int j = 0; j < m; ++j) bad += !c[j][(unsigned char)t[s + j]];
        if (bad <= k) r.push_back(s);
    }
    return r;
}
// 部分文字列 t[l, r) とパターンの編集距離（定義どおりの DP）
static int edit_distance(const std::string& t, int l, int r, const Cls& c) {
    const int m = (int)c.size(), len = r - l;
    std::vector<std::vector<int>> d(m + 1, std::vector<int>(len + 1, 0));
    for (int j = 0; j <= m; ++j) d[j][0] = j;
    for (int i = 0; i <= len; ++i) d[0][i] = i;
    for (int j = 1; j <= m; ++j)
        for (int i = 1; i <= len; ++i) {
            const int sub = d[j - 1][i - 1] + (c[j - 1][(unsigned char)t[l + i - 1]] ? 0 : 1);
            d[j][i] = std::min({sub, d[j - 1][i] + 1, d[j][i - 1] + 1});
        }
    return d[m][len];
}
// 終了位置 e ごとに、すべての開始位置の部分文字列との編集距離の最小を取る（遅い。小さい入力用）
static std::vector<int> brute_edit_slow(const std::string& t, const Cls& c, int k) {
    std::vector<int> r;
    for (int e = 1; e <= (int)t.size(); ++e) {
        int best = 1 << 30;
        for (int s = 0; s <= e; ++s) best = std::min(best, edit_distance(t, s, e, c));
        if (best <= k) r.push_back(e);
    }
    return r;
}
// Sellers の DP（開始位置が自由）
static std::vector<int> brute_edit_dp(const std::string& t, const Cls& c, int k) {
    const int n = (int)t.size(), m = (int)c.size();
    std::vector<int> prev(m + 1), cur(m + 1), r;
    for (int j = 0; j <= m; ++j) prev[j] = j;
    for (int i = 1; i <= n; ++i) {
        cur[0] = 0;
        for (int j = 1; j <= m; ++j) {
            const int sub = prev[j - 1] + (c[j - 1][(unsigned char)t[i - 1]] ? 0 : 1);
            cur[j] = std::min({sub, prev[j] + 1, cur[j - 1] + 1});
        }
        if (cur[m] <= k) r.push_back(i);
        prev = cur;
    }
    return r;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    // 1. parse
    for (int it = 0; it < 500 * TEST_SCALE; ++it) {
        std::string syn;
        Cls expect;
        const int len = (int)rnd(rng, 0, 8);
        for (int j = 0; j < len; ++j) {
            std::bitset<256> s;
            const int kind = (int)rnd(rng, 0, 6);
            const std::string special = "?[]\\^-";
            if (kind == 0) {  // 普通の文字
                const char c = "abxyz019"[rnd(rng, 0, 7)];
                syn += c, s.set((unsigned char)c);
            } else if (kind == 1) {  // ?
                syn += '?', s.set();
            } else if (kind == 2) {  // エスケープ
                const char c = special[rnd(rng, 0, 5)];
                syn += '\\', syn += c, s.set((unsigned char)c);
            } else {  // [...]
                const bool neg = rnd(rng, 0, 3) == 0;
                syn += '[';
                if (neg) syn += '^';
                const int items = (int)rnd(rng, 0, 3);
                for (int q = 0; q < items; ++q) {
                    if (rnd(rng, 0, 2) == 0) {  // 範囲
                        char lo = (char)('a' + rnd(rng, 0, 12)), hi = (char)(lo + rnd(rng, 0, 10));
                        syn += lo, syn += '-', syn += hi;
                        for (int x = lo; x <= hi; ++x) s.set(x);
                    } else if (rnd(rng, 0, 3) == 0) {  // エスケープ
                        const char c = special[rnd(rng, 0, 5)];
                        syn += '\\', syn += c, s.set((unsigned char)c);
                    } else {
                        const char c = "abcdxyz?^-"[rnd(rng, 0, 9)];
                        // '-' が単独で先頭・途中に来ても範囲にならないよう、'-' と '^' はエスケープして書く
                        if (c == '-' || c == '^') syn += '\\';
                        syn += c, s.set((unsigned char)c);
                    }
                }
                syn += ']';
                if (neg) s.flip();
            }
            expect.push_back(s);
        }
        const Cls got = bitap_parse(syn);
        BT_CHECK(got == expect);
        cases += 1;
    }
    {  // 手で書いた例
        const Cls c = bitap_parse("a?[b-d]\\?[^a]");
        BT_CHECK(c.size() == 5 && c[0]['a'] && !c[0]['b'] && c[1]['z'] && c[2]['c'] && !c[2]['e'] && c[3]['?'] && !c[3]['a'] && !c[4]['a'] && c[4]['b']);
        BT_CHECK(bitap_parse("").empty());
        BT_CHECK(bitap_parse("[]").size() == 1 && bitap_parse("[]")[0].none());
        BT_CHECK(bitap_parse("[a-]").size() == 1 && bitap_parse("[a-]")[0]['a'] && bitap_parse("[a-]")[0]['-']);
        cases += 4;
    }
    // 2. 出現・誤り
    for (int it = 0; it < 900 * TEST_SCALE; ++it) {
        const int sigma = (int)rnd(rng, 1, 3);
        const int mode = (int)rnd(rng, 0, 5);
        int m;
        if (mode <= 2) m = (int)rnd(rng, 1, 8);
        else if (mode == 3) m = (int)rnd(rng, 60, 68);
        else if (mode == 4) m = (int)rnd(rng, 124, 132);
        else m = (int)rnd(rng, 1, 70);
        Cls cls(m);
        std::string sample;
        for (int j = 0; j < m; ++j) {
            const int kind = (int)rnd(rng, 0, 9);
            if (kind <= 5) cls[j].set((unsigned char)rnd_char(rng, sigma));
            else if (kind == 6) cls[j].set();
            else if (kind == 7) cls[j].set((unsigned char)rnd_char(rng, sigma)), cls[j].set((unsigned char)rnd_char(rng, sigma));
            else if (kind == 8) cls[j].set((unsigned char)'a'), cls[j].flip();
            // kind == 9: 空集合
            std::vector<int> cs;
            for (int c = 0; c < 256; ++c)
                if (cls[j][c]) cs.push_back(c);
            sample += cs.empty() ? 'a' : (char)cs[rnd(rng, 0, (long long)cs.size() - 1)];
        }
        // テキスト: パターンに沿った断片（少し壊す）とランダム文字をつなぐ
        std::string text;
        const int pieces = (int)rnd(rng, 0, 5);
        for (int q = 0; q < pieces; ++q) {
            if (rnd(rng, 0, 1)) {
                std::string p = sample;
                const int br = (int)rnd(rng, 0, 3);
                for (int z = 0; z < br && !p.empty(); ++z) {
                    const int pos = (int)rnd(rng, 0, (long long)p.size() - 1), what = (int)rnd(rng, 0, 2);
                    if (what == 0) p[pos] = rnd_char(rng, sigma);
                    else if (what == 1) p.erase(p.begin() + pos);
                    else p.insert(p.begin() + pos, rnd_char(rng, sigma));
                }
                text += p;
            } else {
                const int l = (int)rnd(rng, 0, 20);
                for (int z = 0; z < l; ++z) text += rnd_char(rng, sigma);
            }
        }
        const int k = (int)rnd(rng, 0, 4);
        const auto ex = brute_exact(text, cls);
        const auto hm = brute_hamming(text, cls, k);
        const auto ed = brute_edit_dp(text, cls, k);
        if (m <= 6 && text.size() <= 14) {
            BT_CHECK(brute_edit_slow(text, cls, k) == ed);  // DP 自体の確認（部分文字列ごとの編集距離）
            ++cases;
        }
        const Bitap wide(cls);
        BT_CHECK(wide.size() == m);
        BT_CHECK(wide.find_all(text) == ex);
        BT_CHECK(wide.find_first(text) == (ex.empty() ? -1 : ex[0]));
        BT_CHECK(wide.contains(text) == !ex.empty());
        BT_CHECK(wide.count(text) == (long long)ex.size());
        BT_CHECK(wide.find_all_k_mismatches(text, k) == hm);
        BT_CHECK(wide.find_all_k_errors(text, k) == ed);
        BT_CHECK(wide.find_all_k_errors(text, -1).empty() && wide.find_all_k_mismatches(text, -1).empty());
        cases += 8;
        if (m <= 64) {
            const Bitap64 fast(cls);
            BT_CHECK(fast.size() == m);
            BT_CHECK(fast.find_all(text) == ex);
            BT_CHECK(fast.find_first(text) == (ex.empty() ? -1 : ex[0]));
            BT_CHECK(fast.contains(text) == !ex.empty());
            BT_CHECK(fast.count(text) == (long long)ex.size());
            BT_CHECK(fast.find_all_k_mismatches(text, k) == hm);
            BT_CHECK(fast.find_all_k_errors(text, k) == ed);
            cases += 6;
        }
        BT_CHECK(Bitap(cls).find_all_k_errors(text, k + 5) == brute_edit_dp(text, cls, k + 5));  // 大きい k（k ≥ M も）
        ++cases;
    }
    // 3. 文字列版・parse 版・自動選択
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int m = (int)rnd(rng, 1, 10) + (it % 5 == 0 ? 60 : 0);
        std::string pat, text;
        for (int j = 0; j < m; ++j) pat += (char)('a' + rnd(rng, 0, 1));
        const int n = (int)rnd(rng, 0, 80);
        for (int j = 0; j < n; ++j) text += (char)('a' + rnd(rng, 0, 1));
        const auto ex = brute_exact(text, bitap_literal(pat));
        BT_CHECK(bitap_find_all(text, pat) == ex);
        if (m <= 64) BT_CHECK(Bitap64(pat).find_all(text) == ex);
        BT_CHECK(Bitap(pat).find_all(text) == ex);
        // 構文版（? を混ぜる）
        std::string syn = pat;
        for (int j = 0; j < m; ++j)
            if (rnd(rng, 0, 3) == 0) syn.replace(j, 1, "?");
        const auto ex2 = brute_exact(text, bitap_parse(syn));
        BT_CHECK(bitap_find_all(text, syn, true) == ex2);
        BT_CHECK(Bitap::parse(syn).find_all(text) == ex2);
        if (m <= 64) BT_CHECK(Bitap64::parse(syn).find_all(text) == ex2);
        cases += 5;
    }
    std::cout << "[str_bitap] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[str_bitap] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 50000 : 1000000;
    std::string text(N, 'a');
    for (auto& c : text) c = (char)('a' + rnd(rng, 0, 3));
    std::string p64 = text.substr(N / 3, 40), p1000 = text.substr(N / 2, TEST_SCALE == 1 ? 300 : 1000);
    p64[5] = '?';
    {
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = Bitap64::parse(p64).find_all(text);
        std::cout << "[str_bitap] benchmark: Bitap64 find_all N = " << N << ", M = 40  " << elapsed_ms(t0) << " ms  (出現 " << r.size() << ")\n";
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = Bitap(p1000).find_all(text);
        std::cout << "[str_bitap] benchmark: Bitap find_all N = " << N << ", M = " << p1000.size() << "  " << elapsed_ms(t0) << " ms  (出現 " << r.size() << ")\n";
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = Bitap64(p64).find_all_k_errors(text, 3);
        std::cout << "[str_bitap] benchmark: Bitap64 find_all_k_errors k = 3, N = " << N << ", M = 40  " << elapsed_ms(t0) << " ms  (個数 " << r.size() << ")\n";
        const auto t1 = std::chrono::steady_clock::now();
        const auto r2 = Bitap64(p64).find_all_k_mismatches(text, 3);
        std::cout << "[str_bitap] benchmark: Bitap64 find_all_k_mismatches k = 3  " << elapsed_ms(t1) << " ms  (個数 " << r2.size() << ")\n";
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = Bitap(p1000).find_all_k_errors(text, 3);
        std::cout << "[str_bitap] benchmark: Bitap find_all_k_errors k = 3, N = " << N << ", M = " << p1000.size() << "  " << elapsed_ms(t0) << " ms  (個数 " << r.size() << ")\n";
    }
}

}  // namespace bitap_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace bitap_demo {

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
#define SHOW(expr, comment) bitap_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    bitap_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Bitap 法（str_bitap） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  Bitap64 bp(pat) / Bitap64(classes) / Bitap64::parse(syntax)   … M ≤ 64\n"
              << "  Bitap   bp(pat) / Bitap(classes)   / Bitap::parse(syntax)     … M の制限なし\n"
              << "    size / find_all / find_first / contains / count / find_all_k_errors / find_all_k_mismatches\n"
              << "  bitap_literal(s) / bitap_parse(syntax) / bitap_find_all(text, pat, syntax)\n";

    api("【1】 find_all(text) / find_first(text) / contains(text) / count(text)", "vector<int> / int / bool / long long",
        "パターンが一致する開始位置を全部 / 最初の開始位置（なければ −1）/ 含まれるか / 出現数", "O(N + M)（Bitap は O(N M / 64)）");
    RUN(Bitap64 bp(std::string("aba")));
    SHOW(bp.find_all("abababa"), "重なる出現も全部");
    SHOW(bp.find_first("xxabaxx"), "");
    SHOW(bp.contains("abxba"), "");
    SHOW(bp.count("abababa"), "");

    api("【2】 文字クラス: Bitap64::parse(syntax) / bitap_parse / Bitap64(classes)", "Bitap64 / BitapClasses",
        "? は任意の 1 文字、[abc] は a・b・c のどれか、[a-z] は範囲、[^abc] はそれ以外、\\x は x 自身", "O(M × 256)");
    RUN(auto cl = Bitap64::parse("a?[b-d]"));
    SHOW(cl.find_all("abbaxdaec"), "a・何でも・b か c か d");
    RUN(auto cl2 = Bitap64::parse("[^ab]\\?"));
    SHOW(cl2.find_all("a?c?b?"), "a・b 以外の 1 文字の後ろに ? 自身");
    RUN(BitapClasses cls = bitap_literal("xy"));
    RUN(cls[1].set('z'));
    SHOW(Bitap64(cls).find_all("xyxzxw"), "2 文字目に y か z を許す（自分で bitset を作る）");

    api("【3】 find_all_k_errors(text, k)", "vector<int>",
        "編集距離（挿入・削除・置換が各 1）が k 以下で一致する部分文字列の終了位置 e（text[.., e)）", "O(N k)（Bitap は O(N k M / 64)）");
    RUN(Bitap64 abc(std::string("abcd")));
    SHOW(abc.find_all_k_errors("xabdxabcdx", 0), "k = 0 は普通の一致（abcd の終了位置）");
    SHOW(abc.find_all_k_errors("xabdxabcdx", 1), "abd（c を 1 回削除）・abcdx の末尾の x（挿入）なども入る");

    api("【4】 find_all_k_mismatches(text, k)", "vector<int>", "ハミング距離（置換だけ）が k 以下の開始位置", "O(N k)（Bitap は O(N k M / 64)）");
    SHOW(abc.find_all_k_mismatches("xabxdabcdx", 1), "abxd（1 か所違い）と abcd");
    SHOW(abc.find_all_k_mismatches("xabxdabcdx", 0), "");

    api("【5】 Bitap（M > 64 でも使える）と bitap_find_all(text, pat, syntax)", "vector<int>",
        "M の制限がない多ワード版 / M で自動選択（syntax = true なら構文で読む）", "O(N M / 64)");
    {
        const std::string pat(100, 'a');
        const std::string text(105, 'a');
        note("pat = a が 100 個、text = a が 105 個");
        note("Bitap(pat).find_all(text) -> " + to_s(Bitap(pat).find_all(text)) + "    // 開始位置 0〜5");
        note("bitap_find_all(\"abcabc\", \"b?\", true) -> " + to_s(bitap_find_all("abcabc", "b?", true)));
        note("bitap_find_all(\"abcabc\", \"bc\") -> " + to_s(bitap_find_all("abcabc", "bc")));
    }
}

}  // namespace bitap_demo

// =============================================================================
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
    bitap_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    bitap_test::benchmark();    // 速度計測
    bitap_demo::demo();         // 使い方デモ
    return 0;
}
