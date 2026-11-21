// =============================================================================
//  Fast Set（64 分木の整数集合 [0, N)：追加・削除・x 以上の最小・x 以下の最大がビット演算で速い。std::set の代わり）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  0 以上 N 未満の整数の集合を、64 ビットずつ束ねた木（段数 log_64 N）で持つ。N = 10^8 でも 4 段・メモリ 約 13 MB。
//  std::set の lower_bound に当たる next(x)（x 以上で最小）と、それより小さい側の prev(x)（x 以下で最大）が、ctz / clz の数回で済む
//    例: 「まだ使っていない番号のうち x 以降で最小」（Union-Find の代わり）、「追加・削除しながら隣の要素を調べる」、
//        座標圧縮した点の集合から前後の点を探す（ABC 系の set を使う問題を高速化したいとき）
//
//  機能一覧（FastSet64。要素は int、x が範囲外でもよい）                                    計算量（段数 = log_64 N）
//    FastSet64 fs(N)                    空の集合 [0, N)                                              O(N / 64)
//    fs.insert(x)                       x を追加。新しく入ったら true、すでにあれば false                  O(log_64 N)
//    fs.erase(x)                        x を削除。消えたら true、元からなければ false                     O(log_64 N)
//    fs.contains(x)                     x があるか（範囲外は false）                                      O(1)
//    fs.next(x)                         x 以上で最小の要素。なければ -1（x < 0 は 0 として扱う）            O(log_64 N)
//    fs.prev(x)                         x 以下で最大の要素。なければ -1（x ≥ N は N − 1 として扱う）        O(log_64 N)
//    fs.min() / fs.max()                最小 / 最大の要素。空なら -1                                      O(log_64 N)
//    fs.size() / fs.empty() / fs.universe()   要素数 / 空か / N                                          O(1)
//    fs.to_vector()                     全要素を昇順に並べたもの                                         O(N / 64 + 要素数)
//    fs.clear()                         空にする                                                         O(N / 64)
//    要素を昇順に回す: for (int x = fs.min(); x != -1; x = fs.next(x + 1)) { ... }
//
//  注意: 要素は [0, N) の整数のみ（insert / erase の範囲外は何もしない。false を返す）。N は 0 でもよい（常に空）
//  速さの目安: insert / erase / next / prev を同じ割合で 10^6 回ずつ混ぜて N = 10^6 で 約 0.012 秒（std::set は 約 0.28 秒）、N = 10^8 で 約 0.03 秒（std::set は 約 0.3 秒）。約 10〜25 倍速い
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    fs_test::random_test()  … std::set と全操作を突き合わせる
//    fs_test::benchmark()    … 速度計測（std::set と比較）
//    fs_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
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
struct FastSet64 {
    FastSet64() : FastSet64(0) {}
    explicit FastSet64(int n) : n_(n < 0 ? 0 : n), cnt_(0) {
        int m = n_;
        do {
            m = (m + 63) >> 6;
            seg_.emplace_back(m, 0ULL);
        } while (m > 1);
    }
    bool insert(int x) {
        if (x < 0 || x >= n_ || contains(x)) return false;
        ++cnt_;
        for (size_t h = 0; h < seg_.size(); ++h) {
            seg_[h][x >> 6] |= 1ULL << (x & 63);
            x >>= 6;
        }
        return true;
    }
    bool erase(int x) {
        if (!contains(x)) return false;
        --cnt_;
        for (size_t h = 0; h < seg_.size(); ++h) {
            seg_[h][x >> 6] &= ~(1ULL << (x & 63));
            if (seg_[h][x >> 6]) break;
            x >>= 6;
        }
        return true;
    }
    bool contains(int x) const { return x >= 0 && x < n_ && (seg_[0][x >> 6] >> (x & 63) & 1); }
    int next(int x) const {  // x 以上で最小。なければ -1
        if (x < 0) x = 0;
        if (x >= n_) return -1;
        for (size_t h = 0; h < seg_.size(); ++h) {
            if ((size_t)(x >> 6) == seg_[h].size()) break;
            const unsigned long long d = seg_[h][x >> 6] >> (x & 63);
            if (!d) {
                x = (x >> 6) + 1;
                continue;
            }
            x += __builtin_ctzll(d);
            for (int g = (int)h - 1; g >= 0; --g) x = (x << 6) + __builtin_ctzll(seg_[g][x]);
            return x;
        }
        return -1;
    }
    int prev(int x) const {  // x 以下で最大。なければ -1
        if (x < 0) return -1;
        if (x >= n_) x = n_ - 1;
        for (size_t h = 0; h < seg_.size(); ++h) {
            if (x < 0) break;
            const unsigned long long d = seg_[h][x >> 6] << (63 - (x & 63));
            if (!d) {
                x = (x >> 6) - 1;
                continue;
            }
            x -= __builtin_clzll(d);
            for (int g = (int)h - 1; g >= 0; --g) x = (x << 6) + 63 - __builtin_clzll(seg_[g][x]);
            return x;
        }
        return -1;
    }
    int min() const { return next(0); }
    int max() const { return prev(n_ - 1); }
    int size() const { return cnt_; }
    bool empty() const { return cnt_ == 0; }
    int universe() const { return n_; }
    std::vector<int> to_vector() const {
        std::vector<int> r;
        r.reserve(cnt_);
        for (size_t i = 0; i < seg_[0].size(); ++i)
            for (unsigned long long w = seg_[0][i]; w; w &= w - 1) r.push_back((int)(i << 6) + __builtin_ctzll(w));
        return r;
    }
    void clear() {
        for (auto& v : seg_) std::fill(v.begin(), v.end(), 0ULL);
        cnt_ = 0;
    }

   private:
    int n_, cnt_;
    std::vector<std::vector<unsigned long long>> seg_;  // seg_[0] が要素そのもの、seg_[h + 1] は seg_[h] の各語が空でないか
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace fs_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define FS_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[ds_fast_set64] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                            \
        }                                                                                            \
    } while (0)

using ll = long long;

[[maybe_unused]] static ll rnd(std::mt19937_64& rng, ll lo, ll hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (ll)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static ll elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (ll)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

static long long compare_all(const FastSet64& fs, const std::set<int>& st, int n) {
    long long cases = 0;
    FS_CHECK(fs.size() == (int)st.size() && fs.empty() == st.empty());
    FS_CHECK(fs.min() == (st.empty() ? -1 : *st.begin()));
    FS_CHECK(fs.max() == (st.empty() ? -1 : *st.rbegin()));
    for (int x = -3; x <= n + 2; ++x) {
        auto it = st.lower_bound(x);
        FS_CHECK(fs.next(x) == (it == st.end() ? -1 : *it));
        auto jt = st.upper_bound(x);
        FS_CHECK(fs.prev(x) == (jt == st.begin() ? -1 : *std::prev(jt)));
        FS_CHECK(fs.contains(x) == (st.count(x) > 0));
        cases += 3;
    }
    FS_CHECK(fs.to_vector() == std::vector<int>(st.begin(), st.end()));
    std::vector<int> walk;
    for (int x = fs.min(); x != -1; x = fs.next(x + 1)) walk.push_back(x);
    FS_CHECK(walk == std::vector<int>(st.begin(), st.end()));
    return cases + 2;
}

static void random_test() {
    std::mt19937_64 rng(20261120);
    long long cases = 0;
    const int sizes[] = {0, 1, 2, 3, 63, 64, 65, 127, 128, 129, 1000, 4095, 4096, 4097, 20000, 262144, 262145};
    for (int n : sizes) {
        const int rounds = (n >= 20000 ? 3 : 20) * TEST_SCALE;
        for (int it = 0; it < rounds; ++it) {
            FastSet64 fs(n);
            std::set<int> st;
            FS_CHECK(fs.universe() == n);
            const int ops = (int)rnd(rng, 1, n >= 4096 ? 3000 : 300);
            const int dense = (int)rnd(rng, 0, 2);  // 0: ふつう / 1: 全部埋める方向 / 2: 一部の範囲だけ
            for (int t = 0; t < ops; ++t) {
                int x = (int)rnd(rng, -2, n + 1);
                if (dense == 2 && n > 0) x = (int)rnd(rng, std::max(0, n / 2 - 70), std::min(n - 1, n / 2 + 70));
                const int k = (int)rnd(rng, 0, 9);
                if (k < (dense == 1 ? 8 : 5)) {
                    const bool r = fs.insert(x);
                    const bool ok = x >= 0 && x < n;
                    FS_CHECK(r == (ok && st.insert(x).second));
                } else {
                    const bool r = fs.erase(x);
                    FS_CHECK(r == (st.erase(x) > 0));
                }
                if (t % 37 == 0 && n < 5000) cases += compare_all(fs, st, n);
                else {  // 軽い確認
                    const int y = (int)rnd(rng, -2, n + 1);
                    auto it2 = st.lower_bound(y);
                    FS_CHECK(fs.next(y) == (it2 == st.end() ? -1 : *it2));
                    auto jt = st.upper_bound(y);
                    FS_CHECK(fs.prev(y) == (jt == st.begin() ? -1 : *std::prev(jt)));
                    FS_CHECK(fs.size() == (int)st.size());
                    cases += 3;
                }
            }
            if (n < 20000) cases += compare_all(fs, st, n);
            if (rng() % 3 == 0) {
                fs.clear();
                st.clear();
                if (n < 5000) cases += compare_all(fs, st, n);
                fs.insert(n / 2);
                if (n > 0) st.insert(n / 2);
                if (n < 5000) cases += compare_all(fs, st, n);
            }
        }
    }
    // 満杯にしてから 1 つずつ消す
    for (int n : {1, 64, 65, 4097}) {
        FastSet64 fs(n);
        std::set<int> st;
        for (int i = 0; i < n; ++i) fs.insert(i), st.insert(i);
        cases += compare_all(fs, st, n);
        std::vector<int> ord(n);
        for (int i = 0; i < n; ++i) ord[i] = i;
        std::shuffle(ord.begin(), ord.end(), rng);
        for (int x : ord) {
            FS_CHECK(fs.erase(x));
            st.erase(x);
            if (n < 100 || x % 61 == 0) cases += compare_all(fs, st, n);
        }
        FS_CHECK(fs.empty() && fs.min() == -1 && fs.max() == -1);
    }
    std::cout << "[ds_fast_set64] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_fast_set64] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int Q = TEST_SCALE == 1 ? 20000 : 1000000;
    for (int N : {1000000, 100000000}) {
        // 操作列: insert / erase / next / prev を同じ割合でランダムに Q 回
        std::vector<int> op(Q), xs(Q);
        for (int i = 0; i < Q; ++i) op[i] = (int)(rng() % 4), xs[i] = (int)(rng() % N);
        auto t0 = std::chrono::steady_clock::now();
        FastSet64 fs(N);
        ll s1 = 0;
        for (int i = 0; i < Q; ++i) {
            if (op[i] == 0) fs.insert(xs[i]);
            else if (op[i] == 1) fs.erase(xs[i]);
            else if (op[i] == 2) s1 += fs.next(xs[i]);
            else s1 += fs.prev(xs[i]);
        }
        const ll t_fs = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        std::set<int> st;
        ll s2 = 0;
        for (int i = 0; i < Q; ++i) {
            if (op[i] == 0) st.insert(xs[i]);
            else if (op[i] == 1) st.erase(xs[i]);
            else if (op[i] == 2) {
                auto it = st.lower_bound(xs[i]);
                s2 += it == st.end() ? -1 : *it;
            } else {
                auto it = st.upper_bound(xs[i]);
                s2 += it == st.begin() ? -1 : *std::prev(it);
            }
        }
        const ll t_st = elapsed_ms(t0);
        FS_CHECK(s1 == s2);
        std::cout << "[ds_fast_set64] benchmark: N = " << N << "  insert / erase / next / prev を計 " << Q << " 回  FastSet64 " << t_fs
                  << " ms / std::set " << t_st << " ms  (check " << s1 % 1000 << ")\n";
    }
}

}  // namespace fs_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace fs_demo {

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
#define SHOW(expr, comment) fs_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    fs_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Fast Set（ds_fast_set64） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  FastSet64 fs(N): insert / erase / contains / next / prev / min / max / size / empty / universe / to_vector / clear\n";

    api("【1】 insert(x) / erase(x) / contains(x)", "bool / bool / bool", "x を追加（新しく入ったら true）/ 削除（消えたら true）/ あるか", "O(log_64 N) / O(log_64 N) / O(1)");
    RUN(FastSet64 fs(100));
    SHOW(fs.insert(5), "新しく入った");
    SHOW(fs.insert(5), "すでにある");
    RUN(fs.insert(70); fs.insert(20); fs.insert(99));
    SHOW(fs.contains(20), "");
    SHOW(fs.contains(21), "");
    SHOW(fs.erase(20), "消えた");
    SHOW(fs.erase(20), "元からない");
    SHOW(fs.insert(100), "範囲外（N 以上）は入らない");

    api("【2】 next(x) / prev(x)", "int", "x 以上で最小 / x 以下で最大。なければ -1", "O(log_64 N)");
    SHOW(fs.next(6), "6 以上で最小は 70");
    SHOW(fs.next(5), "x 自身を含む");
    SHOW(fs.next(100), "なし");
    SHOW(fs.prev(69), "69 以下で最大は 5");
    SHOW(fs.prev(70), "x 自身を含む");
    SHOW(fs.prev(4), "なし");

    api("【3】 min() / max() / size() / empty() / universe()", "int / int / int / bool / int", "最小 / 最大（空なら -1）/ 要素数 / 空か / N", "O(log_64 N) / O(1)");
    SHOW(fs.min(), "");
    SHOW(fs.max(), "");
    SHOW(fs.size(), "5, 70, 99");
    SHOW(fs.empty(), "");
    SHOW(fs.universe(), "");

    api("【4】 to_vector() / 昇順に回す / clear()", "vector<int> / — / void", "全要素を昇順に / next で 1 つずつたどる / 空にする", "O(N / 64 + 要素数)");
    SHOW(fs.to_vector(), "");
    {
        std::string s;
        for (int x = fs.min(); x != -1; x = fs.next(x + 1)) s += to_s(x) + " ";
        note("for (int x = fs.min(); x != -1; x = fs.next(x + 1)) → " + s);
    }
    RUN(fs.clear());
    SHOW(fs.empty(), "");
    SHOW(fs.min(), "空なら -1");

    api("【5】 使用済みでない番号を x 以降で探す（Union-Find の代わり）", "—", "0..N−1 を全部入れておき、使った番号を erase、next(x) で x 以降の未使用で最小を探す", "O(log_64 N)");
    {
        FastSet64 unused(10);
        for (int i = 0; i < 10; ++i) unused.insert(i);
        unused.erase(3);
        unused.erase(4);
        unused.erase(5);
        note("3, 4, 5 を使用済みにしたあと next(3) = " + to_s(unused.next(3)) + "（6 が空いている）");
    }
}

}  // namespace fs_demo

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
    fs_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    fs_test::benchmark();    // 速度計測
    fs_demo::demo();         // 使い方デモ
    return 0;
}
