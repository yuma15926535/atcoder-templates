// =============================================================================
//  永続 Binary Trie（非負整数を入れる版管理つきの Trie。区間の xor 最大・最小・k 番目・x 未満の個数）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  非負整数（B ビット）の多重集合を版ごとに持つ。insert / erase は新しい版を返し、古い版はそのまま残る。
//  配列 a から作ると「版 i = a[0, i) を入れたもの」になり、版 r と版 l の差が a[l, r) の要素の多重集合になる
//  （各ノードに通った個数を持ち、2 つの版の個数の差で数える）
//    例: 「区間 [l, r) の a_i のうち x との xor が最大のもの」「区間で x 未満の個数」「区間の a_i xor x を小さい順に並べたときの k 番目」
//
//  機能一覧（値は long long の非負整数で 0 ≤ x < 2^bits。版は int の番号）                         計算量
//    PersistentBinaryTrie t(bits = 30)   空の集合（版 0）。bits ≤ 62                                     O(1)
//    PersistentBinaryTrie t(a, bits)     版 i = a[0, i) を入れたもの（版 0 〜 N）                          O(N bits)
//    t.insert(ver, x)                    版 ver に x を 1 個足した新しい版の番号                          O(bits)
//    t.erase(ver, x)                     版 ver から x を 1 個除いた新しい版の番号（x が無ければ −1 で版は作らない） O(bits)
//    t.num_versions()                    版の数（次の版の番号）                                          O(1)
//
//    以下は「版 vr の集合から版 vl の集合を引いた多重集合」D に対する問い合わせ（vl の中身が vr に含まれること）
//    区間 [l, r) なら t.xxx(r, l, ...)。版全体なら vl = 0（空の版）を渡す
//    t.size(vr, vl)                      |D|                                                            O(1)
//    t.count(vr, vl, x)                  D に x が何個あるか                                             O(bits)
//    t.count_less(vr, vl, x)             D の中の x 未満の個数（x が範囲外でも可）                         O(bits)
//    t.count_xor_less(vr, vl, x, y)      (a xor x) < y となる a の個数（y が範囲外でも可）                 O(bits)
//    t.kth(vr, vl, k)                    D の k 番目に小さい値（0 始まり。範囲外なら −1）                    O(bits)
//    t.kth_xor(vr, vl, x, k)             (a xor x) を小さい順に並べた k 番目の値（0 始まり。範囲外なら −1）  O(bits)
//    t.max_xor(vr, vl, x)                max (a xor x)（D が空なら −1）。a 自身は 返り値 xor x                O(bits)
//    t.min_xor(vr, vl, x)                min (a xor x)（D が空なら −1）                                  O(bits)
//
//  注意: 値が 2^bits 以上・負だと正しく動かない（x の範囲は 0 ≤ x < 2^bits。count / count_less / count_xor_less の
//        比較側（x や y）は範囲外でも可）。ver・k の範囲チェックはしない。メモリは 1 回の insert で bits + 1 ノード（12 バイト）
//  速さの目安: N = 2×10^5・bits = 30 で構築（insert 2×10^5 回）約 0.1 秒、max_xor・count_less・kth_xor を 2×10^5 回ずつ（区間はばらばら）約 0.8 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    ptrie_test::random_test()  … 多重集合を配列で持つ愚直解との突き合わせ
//    ptrie_test::benchmark()    … 速度計測
//    ptrie_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
class PersistentBinaryTrie {
   public:
    explicit PersistentBinaryTrie(int bits = 30) : bits_(bits) {
        nodes_.push_back({{0, 0}, 0});  // ノード 0 = 空
        root_.push_back(0);
    }
    // 版 i = a[0, i) を入れたもの（版 0 〜 N）
    explicit PersistentBinaryTrie(const std::vector<long long>& a, int bits = 30) : PersistentBinaryTrie(bits) {
        nodes_.reserve(a.size() * (size_t)(bits + 1) + 1);
        root_.reserve(a.size() + 1);
        for (long long x : a) insert((int)root_.size() - 1, x);
    }
    int insert(int ver, long long x) {
        int old = root_[ver];
        int cur = copy_node(old, +1);
        root_.push_back(cur);
        for (int b = bits_ - 1; b >= 0; --b) {
            const int d = (int)((x >> b) & 1);
            const int oc = nodes_[old].c[d];
            const int nn = copy_node(oc, +1);
            nodes_[cur].c[d] = nn;
            cur = nn, old = oc;
        }
        return (int)root_.size() - 1;
    }
    int erase(int ver, long long x) {
        if (count(ver, 0, x) == 0) return -1;
        int old = root_[ver];
        int cur = copy_node(old, -1);
        root_.push_back(cur);
        for (int b = bits_ - 1; b >= 0; --b) {
            const int d = (int)((x >> b) & 1);
            const int oc = nodes_[old].c[d];
            const int nn = copy_node(oc, -1);
            nodes_[cur].c[d] = nn;
            cur = nn, old = oc;
        }
        return (int)root_.size() - 1;
    }
    int num_versions() const { return (int)root_.size(); }
    int size(int vr, int vl) const { return nodes_[root_[vr]].cnt - nodes_[root_[vl]].cnt; }
    int count(int vr, int vl, long long x) const {
        if (x < 0 || x >= lim()) return 0;
        int a = root_[vr], b = root_[vl];
        for (int bit = bits_ - 1; bit >= 0; --bit) {
            const int d = (int)((x >> bit) & 1);
            a = nodes_[a].c[d], b = nodes_[b].c[d];
        }
        return nodes_[a].cnt - nodes_[b].cnt;
    }
    int count_less(int vr, int vl, long long x) const { return count_xor_less(vr, vl, 0, x); }
    int count_xor_less(int vr, int vl, long long x, long long y) const {
        int a = root_[vr], b = root_[vl];
        if (y <= 0) return 0;
        if (y >= lim()) return nodes_[a].cnt - nodes_[b].cnt;
        int res = 0;
        for (int bit = bits_ - 1; bit >= 0; --bit) {
            const int xb = (int)((x >> bit) & 1);
            if ((y >> bit) & 1) {  // (a xor x) のこのビットが 0 の側は全部 y 未満
                res += nodes_[nodes_[a].c[xb]].cnt - nodes_[nodes_[b].c[xb]].cnt;
                a = nodes_[a].c[xb ^ 1], b = nodes_[b].c[xb ^ 1];
            } else {
                a = nodes_[a].c[xb], b = nodes_[b].c[xb];
            }
        }
        return res;
    }
    long long kth(int vr, int vl, long long k) const { return kth_xor(vr, vl, 0, k); }
    long long kth_xor(int vr, int vl, long long x, long long k) const {
        int a = root_[vr], b = root_[vl];
        if (k < 0 || k >= nodes_[a].cnt - nodes_[b].cnt) return -1;
        long long res = 0;
        for (int bit = bits_ - 1; bit >= 0; --bit) {
            const int xb = (int)((x >> bit) & 1);
            const int ca = nodes_[a].c[xb], cb = nodes_[b].c[xb];
            const long long c = nodes_[ca].cnt - nodes_[cb].cnt;
            if (k < c) {
                a = ca, b = cb;
            } else {
                k -= c;
                a = nodes_[a].c[xb ^ 1], b = nodes_[b].c[xb ^ 1];
                res |= 1LL << bit;
            }
        }
        return res;
    }
    long long max_xor(int vr, int vl, long long x) const { return best_xor(vr, vl, x, true); }
    long long min_xor(int vr, int vl, long long x) const { return best_xor(vr, vl, x, false); }

   private:
    struct Node {
        int c[2];
        int cnt;
    };
    int bits_;
    std::vector<Node> nodes_;
    std::vector<int> root_;
    long long lim() const { return 1LL << bits_; }
    int copy_node(int v, int add) {
        Node nd = nodes_[v];
        nd.cnt += add;
        nodes_.push_back(nd);
        return (int)nodes_.size() - 1;
    }
    long long best_xor(int vr, int vl, long long x, bool want_max) const {
        int a = root_[vr], b = root_[vl];
        if (nodes_[a].cnt - nodes_[b].cnt <= 0) return -1;
        long long res = 0;
        for (int bit = bits_ - 1; bit >= 0; --bit) {
            int d = (int)((x >> bit) & 1);
            if (want_max) d ^= 1;  // 最大: xor が 1 になる側を優先 / 最小: 0 になる側を優先
            if (nodes_[nodes_[a].c[d]].cnt - nodes_[nodes_[b].c[d]].cnt > 0) {
                a = nodes_[a].c[d], b = nodes_[b].c[d];
                if (want_max) res |= 1LL << bit;
            } else {
                a = nodes_[a].c[d ^ 1], b = nodes_[b].c[d ^ 1];
                if (!want_max) res |= 1LL << bit;
            }
        }
        return res;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace ptrie_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define PT_CHECK(...)                                                                                        \
    do {                                                                                                     \
        if (!(__VA_ARGS__)) {                                                                                \
            std::cerr << "[ds_persistent_binary_trie] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                                    \
        }                                                                                                    \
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

// 多重集合 D（ソート済み配列）に対する全問い合わせを愚直と比べる
static long long check_all(const PersistentBinaryTrie& t, int vr, int vl, const std::vector<ll>& D, int bits, std::mt19937_64& rng) {
    const ll lim = 1LL << bits;
    long long cases = 0;
    PT_CHECK(t.size(vr, vl) == (int)D.size());
    for (int q = 0; q < 6; ++q) {
        // x は範囲内。値の候補は D の要素・端・ランダム
        ll x = rnd(rng, 0, lim - 1);
        if (q == 0) x = 0;
        if (q == 1) x = lim - 1;
        // count / count_less（範囲外も含む）
        ll v = rnd(rng, -3, lim + 3);
        if (q % 2 == 0 && !D.empty()) v = D[rng() % D.size()];
        PT_CHECK(t.count(vr, vl, v) == (int)std::count(D.begin(), D.end(), v));
        PT_CHECK(t.count_less(vr, vl, v) == (int)std::count_if(D.begin(), D.end(), [&](ll a) { return a < v; }));
        // xor 系
        std::vector<ll> X;
        for (ll a : D) X.push_back(a ^ x);
        std::sort(X.begin(), X.end());
        const ll y = rnd(rng, -2, lim + 2);
        PT_CHECK(t.count_xor_less(vr, vl, x, y) == (int)std::count_if(X.begin(), X.end(), [&](ll a) { return a < y; }));
        PT_CHECK(t.count_xor_less(vr, vl, x, 0) == 0);
        PT_CHECK(t.count_xor_less(vr, vl, x, lim) == (int)D.size());
        for (ll k = -1; k <= (ll)D.size(); ++k) {
            const ll want = (k < 0 || k >= (ll)D.size()) ? -1 : X[k];
            PT_CHECK(t.kth_xor(vr, vl, x, k) == want);
            PT_CHECK(t.kth(vr, vl, k) == ((k < 0 || k >= (ll)D.size()) ? -1 : D[k]));
        }
        PT_CHECK(t.max_xor(vr, vl, x) == (D.empty() ? -1 : X.back()));
        PT_CHECK(t.min_xor(vr, vl, x) == (D.empty() ? -1 : X.front()));
        cases += 7;
    }
    return cases;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const int bit_list[] = {1, 3, 6, 10, 30, 62};
    // (A) 配列から作る: 版 r と版 l の差 = a[l, r)
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int bits = bit_list[it % 6];
        const ll lim = 1LL << bits;
        const int n = (int)rnd(rng, 0, 12);
        std::vector<ll> a(n);
        const int mode = it % 4;  // 0: ランダム 1: 全部同じ 2: 小さい値だけ 3: 最大値付近
        const ll same = rnd(rng, 0, lim - 1);
        for (auto& v : a) {
            if (mode == 0) v = rnd(rng, 0, lim - 1);
            else if (mode == 1) v = same;
            else if (mode == 2) v = rnd(rng, 0, std::min<ll>(lim - 1, 3));
            else v = lim - 1 - rnd(rng, 0, std::min<ll>(lim - 1, 3));
        }
        PersistentBinaryTrie t(a, bits);
        PT_CHECK(t.num_versions() == n + 1);
        for (int l = 0; l <= n; ++l)
            for (int r = l; r <= n; ++r) {
                std::vector<ll> D(a.begin() + l, a.begin() + r);
                std::sort(D.begin(), D.end());
                cases += check_all(t, r, l, D, bits, rng);
            }
    }
    // (B) insert / erase で枝分かれ。vl = 0、または「insert だけでたどれる祖先」
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int bits = bit_list[it % 6];
        const ll lim = 1LL << bits;
        PersistentBinaryTrie t(bits);
        std::vector<std::vector<ll>> ms(1);            // 版ごとのソート済み多重集合
        std::vector<std::vector<int>> anc(1, {0});     // insert だけで戻れる祖先版（自分を含む）
        const int ops = (int)rnd(rng, 1, 25);
        for (int s = 0; s < ops; ++s) {
            const int ver = (int)rnd(rng, 0, (int)ms.size() - 1);
            const bool do_erase = rng() % 3 == 0;
            ll x = rnd(rng, 0, std::min<ll>(lim - 1, 6));
            if (rng() % 4 == 0) x = rnd(rng, 0, lim - 1);
            if (do_erase) {
                const bool has = std::binary_search(ms[ver].begin(), ms[ver].end(), x);
                const int nv = t.erase(ver, x);
                if (!has) {
                    PT_CHECK(nv == -1);
                    PT_CHECK(t.num_versions() == (int)ms.size());
                } else {
                    PT_CHECK(nv == (int)ms.size());
                    std::vector<ll> m = ms[ver];
                    m.erase(std::lower_bound(m.begin(), m.end(), x));
                    ms.push_back(m);
                    anc.push_back({nv});
                }
            } else {
                const int nv = t.insert(ver, x);
                PT_CHECK(nv == (int)ms.size());
                std::vector<ll> m = ms[ver];
                m.insert(std::upper_bound(m.begin(), m.end(), x), x);
                ms.push_back(m);
                std::vector<int> an = anc[ver];
                an.push_back(nv);
                anc.push_back(an);
            }
            cases += 1;
        }
        for (int v = 0; v < (int)ms.size(); ++v) {
            cases += check_all(t, v, 0, ms[v], bits, rng);
            const int vl = anc[v][rng() % anc[v].size()];
            std::vector<ll> D;
            std::set_difference(ms[v].begin(), ms[v].end(), ms[vl].begin(), ms[vl].end(), std::back_inserter(D));
            cases += check_all(t, v, vl, D, bits, rng);
        }
    }
    std::cout << "[ds_persistent_binary_trie] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_persistent_binary_trie] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    std::vector<ll> a(N);
    for (auto& v : a) v = rnd(rng, 0, (1LL << 30) - 1);
    const auto t0 = std::chrono::steady_clock::now();
    PersistentBinaryTrie t(a, 30);
    const long long t_build = elapsed_ms(t0);
    const auto t1 = std::chrono::steady_clock::now();
    long long chk = 0;
    for (int i = 0; i < N; ++i) {
        int l = (int)rnd(rng, 0, N), r = (int)rnd(rng, 0, N);
        if (l > r) std::swap(l, r);
        const ll x = rnd(rng, 0, (1LL << 30) - 1);
        chk += t.max_xor(r, l, x) + t.count_less(r, l, x) + t.kth_xor(r, l, x, (r - l) / 2);
    }
    std::cout << "[ds_persistent_binary_trie] benchmark: N = " << N << "  構築（insert " << N << " 回, bits = 30） " << t_build << " ms / max_xor・count_less・kth_xor を "
              << N << " 回ずつ " << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace ptrie_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace ptrie_demo {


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
#define SHOW(expr, comment) ptrie_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    ptrie_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("永続 Binary Trie（ds_persistent_binary_trie） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  PersistentBinaryTrie t(bits) / t(a, bits): insert / erase / num_versions\n"
              << "  問い合わせ（版 vr − 版 vl）: size / count / count_less / count_xor_less / kth / kth_xor / max_xor / min_xor\n";

    api("【1】 PersistentBinaryTrie t(a, bits)", "—", "版 i = a[0, i) を入れたもの（版 0 〜 N）。区間 [l, r) は 版 r − 版 l", "O(N bits)");
    RUN(std::vector<long long> a = {5, 3, 9, 3, 12});
    RUN(PersistentBinaryTrie t(a, 4));  // 値は 0 〜 15
    SHOW(t.num_versions(), "版 0 〜 5");
    SHOW(t.size(5, 0), "全体の個数");
    SHOW(t.size(4, 1), "a[1, 4) = {3, 9, 3} の個数");

    api("【2】 t.max_xor(vr, vl, x) / t.min_xor(vr, vl, x)", "long long", "区間の a_i のうち (a_i xor x) が最大・最小の値（空なら −1）。a_i 自身は 返り値 xor x", "O(bits)");
    SHOW(t.max_xor(4, 1, 6), "a[1, 4) = {3, 9, 3}: 3^6 = 5, 9^6 = 15");
    SHOW(t.max_xor(4, 1, 6) ^ 6, "そのときの a_i は 9");
    SHOW(t.min_xor(4, 1, 6), "3 ^ 6 = 5");
    SHOW(t.max_xor(2, 2, 6), "空の区間は −1");

    api("【3】 t.count(vr, vl, x) / t.count_less(vr, vl, x) / t.count_xor_less(vr, vl, x, y)", "int", "x の個数 / x 未満の個数 / (a_i xor x) < y の個数", "O(bits)");
    SHOW(t.count(5, 0, 3), "3 は 2 個");
    SHOW(t.count_less(5, 0, 9), "3, 3, 5 の 3 個");
    SHOW(t.count_less(5, 2, 9), "a[2, 5) = {9, 3, 12} で 9 未満は 3 の 1 個");
    SHOW(t.count_xor_less(5, 0, 1, 4), "xor 1 して 4 未満: 3^1 = 2 が 2 個");

    api("【4】 t.kth(vr, vl, k) / t.kth_xor(vr, vl, x, k)", "long long", "区間の k 番目に小さい値（0 始まり）/ (a_i xor x) を小さい順に並べた k 番目の値（範囲外は −1）", "O(bits)");
    SHOW(t.kth(5, 0, 2), "{3, 3, 5, 9, 12} の 2 番目");
    SHOW(t.kth(5, 0, 5), "範囲外");
    SHOW(t.kth_xor(5, 0, 5, 1), "xor 5: {6, 6, 0, 12, 9} → 小さい順 0, 6, 6, 9, 12 の 1 番目");

    api("【5】 t.insert(ver, x) / t.erase(ver, x) / t.num_versions()", "int", "x を足した新しい版の番号 / x を 1 個除いた新しい版（無ければ −1）/ 版の数", "O(bits)");
    RUN(PersistentBinaryTrie u(4));
    RUN(int p1 = u.insert(0, 7));
    RUN(int p2 = u.insert(p1, 2));
    RUN(int p3 = u.erase(p2, 7));
    RUN(int p4 = u.insert(p1, 11));  // 版 1 から枝分かれ
    SHOW(u.size(p2, 0), "{7, 2}");
    SHOW(u.kth(p3, 0, 0), "7 を除いたので {2}");
    SHOW(u.size(p4, 0), "{7, 11}");
    SHOW(u.erase(p3, 7), "もう無いので −1（版は増えない）");
    SHOW(u.size(p4, p1), "差分は {11} だけ（p1 は p4 の祖先）");
    SHOW(u.num_versions(), "版 0 〜 4");
}

}  // namespace ptrie_demo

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
    ptrie_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    ptrie_test::benchmark();    // 速度計測
    ptrie_demo::demo();         // 使い方デモ
    return 0;
}
