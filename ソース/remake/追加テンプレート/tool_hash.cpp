// =============================================================================
//  高速ハッシュ（撃墜されにくい FastHash ＋ オープンアドレス法の HashMap / HashSet）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  splitmix64 ＋ 実行ごとの乱数で作るハッシュ（FastHash）と、それを使う自前のハッシュマップ・ハッシュ集合。
//  std::unordered_map の「ハッシュ衝突で TLE させられる」「pair が使えない」「遅い」を避けたいときに使う
//    例: 座標 (x, y) → 値 の連想配列、巨大な値（10^18 まで）の出現回数、文字列・vector をキーにした dp のメモ化
//        unordered_map<pair<int,int>, int, FastHash> のようにそのまま標準コンテナにも渡せる
//
//  機能一覧（K はキー型。整数・pair・tuple・array・vector・string とそれらの入れ子）            計算量
//    FastHash                            ハッシュ関数オブジェクト。h(x) が size_t を返す          O(キーの大きさ)
//                                        対応: 整数（bool・char・enum・__int128 含む）/ pair / tuple /
//                                              array / vector / basic_string（string）と入れ子
//    HashMap<K, V> m                     空のハッシュマップ（V は既定構築できること）
//    HashMap<K, V> m(n)                  n 個入る分を最初に確保
//    m[k]                                値への参照（無ければ V() で作る）                         期待 O(1)
//    m.find(k)                           値へのポインタ（無ければ nullptr）                        期待 O(1)
//    m.contains(k) / m.count(k)          あるか(bool) / 0 か 1                                    期待 O(1)
//    m.get(k, 既定値)                    値のコピー（無ければ既定値。挿入しない）                  期待 O(1)
//    m.erase(k)                          消す。消したら true                                      期待 O(1)
//    m.size() / m.empty()                要素数 / 空か                                            O(1)
//    m.clear()                           全部消す                                                O(容量)
//    m.reserve(n)                        n 個入る分を確保（再配置を減らす）                        O(容量)
//    m.for_each(f)                       全要素に f(key, value) を呼ぶ（value は書き換え可・順序不定）  O(容量)
//    m.items()                           vector<pair<K, V>> に全部出す（順序不定）                  O(容量)
//    HashSet<K> s                        ハッシュ集合
//    s.insert(k)                         入れる。新しく入ったら true                              期待 O(1)
//    s.contains(k) / s.count(k)          あるか / 0 か 1                                          期待 O(1)
//    s.erase(k)                          消す。消したら true                                      期待 O(1)
//    s.size() / s.empty() / s.clear() / s.reserve(n)        HashMap と同じ
//    s.for_each(f)                       全要素に f(key) を呼ぶ（順序不定）                        O(容量)
//    s.to_vector()                       vector<K> に全部出す（順序不定）                          O(容量)
//
//  注意: 線形探査・負荷率 1/2 以下（超えると 2 倍）・削除は後ろ詰め（墓石なし）。find が返すポインタは次の
//        挿入（m[k] を含む）・erase・reserve で無効になる。for_each の中で要素の追加・削除はしない。
//        キーは == で比べられること。K, V は既定構築・ムーブできること。実行ごとに乱数が変わるので、
//        for_each / items / to_vector の順序は実行ごとに違う（順序に依存しない）。
//  速さの目安: 10^6 個の 60 bit 乱数キーで 挿入(m[k]++) 約 0.06 秒・検索 約 0.03 秒・半分削除 約 0.03 秒
//              （同条件で std::unordered_map + FastHash は 約 0.36 秒 / 0.07 秒 / 0.13 秒）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    hash_test::random_test()   … std::map・std::set との突き合わせ（整数・pair・tuple・array・vector・string のキー）
//    hash_test::benchmark()     … 速度計測（std::unordered_map との比較）
//    hash_demo::demo()          … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace tool_hash_internal {

inline unsigned long long splitmix64(unsigned long long x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
// 実行ごとに変わる乱数（時刻とアドレス）。入力に合わせた衝突攻撃をされないようにする
inline unsigned long long random_seed() {
    static const unsigned long long r = [] {
        int local = 0;
        static int dummy = 0;
        unsigned long long t = (unsigned long long)std::chrono::steady_clock::now().time_since_epoch().count();
        unsigned long long u = (unsigned long long)std::chrono::system_clock::now().time_since_epoch().count();
        return splitmix64(t ^ splitmix64(u) ^ splitmix64((unsigned long long)(std::uintptr_t)&local) ^
                          splitmix64((unsigned long long)(std::uintptr_t)&dummy));
    }();
    return r;
}
// 順序つきで混ぜる（combine(a, b) と combine(b, a) は別の値になる）
inline unsigned long long combine(unsigned long long s, unsigned long long v) {
    return splitmix64(s ^ (v + 0x9e3779b97f4a7c15ULL + (s << 6) + (s >> 2)));
}

template <class T, class = void>
struct Hasher {
    static unsigned long long get(const T& x) {
        static_assert(std::is_integral<T>::value || std::is_enum<T>::value, "FastHash: この型は未対応");
        return splitmix64((unsigned long long)x + random_seed());
    }
};
template <>
struct Hasher<__int128, void> {
    static unsigned long long get(const __int128& x) {
        const unsigned __int128 u = (unsigned __int128)x;
        return combine(splitmix64((unsigned long long)u + random_seed()), (unsigned long long)(u >> 64));
    }
};
template <>
struct Hasher<unsigned __int128, void> {
    static unsigned long long get(const unsigned __int128& x) {
        return combine(splitmix64((unsigned long long)x + random_seed()), (unsigned long long)(x >> 64));
    }
};
template <class A, class B>
struct Hasher<std::pair<A, B>, void> {
    static unsigned long long get(const std::pair<A, B>& p) {
        return combine(Hasher<A>::get(p.first), Hasher<B>::get(p.second));
    }
};
template <class... Ts>
struct Hasher<std::tuple<Ts...>, void> {
    template <std::size_t... I>
    static unsigned long long run(const std::tuple<Ts...>& t, std::index_sequence<I...>) {
        unsigned long long s = splitmix64(sizeof...(Ts) + random_seed());
        ((s = combine(s, Hasher<std::tuple_element_t<I, std::tuple<Ts...>>>::get(std::get<I>(t)))), ...);
        return s;
    }
    static unsigned long long get(const std::tuple<Ts...>& t) { return run(t, std::index_sequence_for<Ts...>{}); }
};
template <class T, std::size_t N>
struct Hasher<std::array<T, N>, void> {
    static unsigned long long get(const std::array<T, N>& a) {
        unsigned long long s = splitmix64(N + random_seed());
        for (const auto& e : a) s = combine(s, Hasher<T>::get(e));
        return s;
    }
};
template <class T, class Al>
struct Hasher<std::vector<T, Al>, void> {
    static unsigned long long get(const std::vector<T, Al>& v) {
        unsigned long long s = splitmix64(v.size() + random_seed());
        for (const auto& e : v) s = combine(s, Hasher<T>::get(e));
        return s;
    }
};
template <class C, class Tr, class Al>
struct Hasher<std::basic_string<C, Tr, Al>, void> {
    static unsigned long long get(const std::basic_string<C, Tr, Al>& v) {
        unsigned long long s = splitmix64(v.size() + random_seed());
        for (const C e : v) s = combine(s, Hasher<C>::get(e));
        return s;
    }
};

// 線形探査・負荷率 1/2 以下・後ろ詰め削除のハッシュ表（HashMap と HashSet の共通部分）
struct Empty {};
template <class K, class V, class H>
struct Table {
    static constexpr std::size_t npos = ~std::size_t(0);
    std::size_t n_ = 0, mask_ = 0;  // 容量は mask_ + 1（2 のべき）
    std::vector<K> key_;
    std::vector<V> val_;
    std::vector<unsigned char> used_;
    H hf_;
    Table() { alloc(8); }
    void alloc(std::size_t cap) {
        mask_ = cap - 1;
        key_.assign(cap, K());
        val_.assign(cap, V());
        used_.assign(cap, 0);
    }
    std::size_t home(const K& k) const { return (std::size_t)hf_(k) & mask_; }
    std::size_t find_pos(const K& k) const {
        for (std::size_t i = home(k);; i = (i + 1) & mask_) {
            if (!used_[i]) return npos;
            if (key_[i] == k) return i;
        }
    }
    void rehash(std::size_t cap) {
        std::vector<K> ok(std::move(key_));
        std::vector<V> ov(std::move(val_));
        std::vector<unsigned char> ou(std::move(used_));
        alloc(cap);
        for (std::size_t j = 0; j < ou.size(); ++j) {
            if (!ou[j]) continue;
            std::size_t i = home(ok[j]);
            while (used_[i]) i = (i + 1) & mask_;
            used_[i] = 1;
            key_[i] = std::move(ok[j]);
            val_[i] = std::move(ov[j]);
        }
    }
    // k の場所を返す（無ければ作る）。second は新しく作ったか
    std::pair<std::size_t, bool> slot(const K& k) {
        std::size_t i = home(k);
        for (;; i = (i + 1) & mask_) {
            if (!used_[i]) break;
            if (key_[i] == k) return {i, false};
        }
        if ((n_ + 1) * 2 > mask_ + 1) {
            rehash((mask_ + 1) * 2);
            i = home(k);
            while (used_[i]) i = (i + 1) & mask_;
        }
        used_[i] = 1;
        key_[i] = k;
        ++n_;
        return {i, true};
    }
    bool erase(const K& k) {
        std::size_t i = find_pos(k);
        if (i == npos) return false;
        std::size_t j = i;
        for (;;) {  // 後ろ詰め：本来の位置が i 以前にある要素を i に移す
            j = (j + 1) & mask_;
            if (!used_[j]) break;
            const std::size_t h = home(key_[j]);
            if (((j - h) & mask_) >= ((j - i) & mask_)) {
                key_[i] = std::move(key_[j]);
                val_[i] = std::move(val_[j]);
                i = j;
            }
        }
        used_[i] = 0;
        key_[i] = K();
        val_[i] = V();
        --n_;
        return true;
    }
    void clear() {
        n_ = 0;
        alloc(8);
    }
    void reserve(std::size_t n) {
        std::size_t cap = 8;
        while (cap < n * 2) cap *= 2;
        if (cap > mask_ + 1) rehash(cap);
    }
};

}  // namespace tool_hash_internal

struct FastHash {
    template <class T>
    std::size_t operator()(const T& x) const {
        return (std::size_t)tool_hash_internal::Hasher<T>::get(x);
    }
};

template <class K, class V, class H = FastHash>
struct HashMap {
    HashMap() = default;
    explicit HashMap(std::size_t n) { t_.reserve(n); }
    V& operator[](const K& k) { return t_.val_[t_.slot(k).first]; }
    V* find(const K& k) {
        const std::size_t i = t_.find_pos(k);
        return i == Table::npos ? nullptr : &t_.val_[i];
    }
    const V* find(const K& k) const {
        const std::size_t i = t_.find_pos(k);
        return i == Table::npos ? nullptr : &t_.val_[i];
    }
    bool contains(const K& k) const { return t_.find_pos(k) != Table::npos; }
    int count(const K& k) const { return contains(k) ? 1 : 0; }
    V get(const K& k, const V& def) const {
        const V* p = find(k);
        return p ? *p : def;
    }
    bool erase(const K& k) { return t_.erase(k); }
    std::size_t size() const { return t_.n_; }
    bool empty() const { return t_.n_ == 0; }
    void clear() { t_.clear(); }
    void reserve(std::size_t n) { t_.reserve(n); }
    template <class F>
    void for_each(F f) {
        for (std::size_t i = 0; i <= t_.mask_; ++i)
            if (t_.used_[i]) f(t_.key_[i], t_.val_[i]);
    }
    std::vector<std::pair<K, V>> items() const {
        std::vector<std::pair<K, V>> r;
        r.reserve(t_.n_);
        for (std::size_t i = 0; i <= t_.mask_; ++i)
            if (t_.used_[i]) r.emplace_back(t_.key_[i], t_.val_[i]);
        return r;
    }

   private:
    using Table = tool_hash_internal::Table<K, V, H>;
    Table t_;
};

template <class K, class H = FastHash>
struct HashSet {
    HashSet() = default;
    explicit HashSet(std::size_t n) { t_.reserve(n); }
    bool insert(const K& k) { return t_.slot(k).second; }
    bool contains(const K& k) const { return t_.find_pos(k) != Table::npos; }
    int count(const K& k) const { return contains(k) ? 1 : 0; }
    bool erase(const K& k) { return t_.erase(k); }
    std::size_t size() const { return t_.n_; }
    bool empty() const { return t_.n_ == 0; }
    void clear() { t_.clear(); }
    void reserve(std::size_t n) { t_.reserve(n); }
    template <class F>
    void for_each(F f) const {
        for (std::size_t i = 0; i <= t_.mask_; ++i)
            if (t_.used_[i]) f(t_.key_[i]);
    }
    std::vector<K> to_vector() const {
        std::vector<K> r;
        r.reserve(t_.n_);
        for (std::size_t i = 0; i <= t_.mask_; ++i)
            if (t_.used_[i]) r.push_back(t_.key_[i]);
        return r;
    }

   private:
    using Table = tool_hash_internal::Table<K, tool_hash_internal::Empty, H>;
    Table t_;
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace hash_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define TH_CHECK(...)                                                                    \
    do {                                                                                 \
        if (!(__VA_ARGS__)) {                                                            \
            std::cerr << "[tool_hash] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                \
        }                                                                                \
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
static long long g_cases = 0;

// 整数キーの HashMap を std::map と突き合わせる。キーは gen() で作る
template <class K, class Gen>
static void test_map(std::mt19937_64& rng, int ops, Gen gen) {
    HashMap<K, ll> m;
    std::map<K, ll> ref;
    for (int t = 0; t < ops; ++t) {
        const K k = gen();
        const int c = (int)rnd(rng, 0, 99);
        if (c < 40) {
            const ll d = rnd(rng, -5, 5);
            m[k] += d;
            ref[k] += d;
        } else if (c < 60) {
            TH_CHECK(m.erase(k) == (ref.erase(k) > 0));
        } else if (c < 80) {
            const ll* p = m.find(k);
            auto it = ref.find(k);
            TH_CHECK((p != nullptr) == (it != ref.end()));
            if (p) TH_CHECK(*p == it->second);
            TH_CHECK(m.contains(k) == (it != ref.end()));
            TH_CHECK(m.count(k) == (it != ref.end() ? 1 : 0));
            TH_CHECK(m.get(k, 777) == (it != ref.end() ? it->second : 777));
        } else if (c == 80 && rnd(rng, 0, 20) == 0) {
            m.clear();
            ref.clear();
        } else if (c == 81 && rnd(rng, 0, 20) == 0) {
            m.reserve((std::size_t)rnd(rng, 0, 100));
        } else if (c == 82 && rnd(rng, 0, 5) == 0) {
            auto items = m.items();
            std::sort(items.begin(), items.end());
            TH_CHECK(items == std::vector<std::pair<K, ll>>(ref.begin(), ref.end()));
            std::size_t cnt = 0;
            m.for_each([&](const K& key, ll& v) {
                ++cnt;
                TH_CHECK(ref.count(key) && ref[key] == v);
            });
            TH_CHECK(cnt == ref.size());
        }
        TH_CHECK(m.size() == ref.size() && m.empty() == ref.empty());
        ++g_cases;
    }
    for (const auto& kv : ref) TH_CHECK(m.find(kv.first) && *m.find(kv.first) == kv.second);
}
template <class K, class Gen>
static void test_set(std::mt19937_64& rng, int ops, Gen gen) {
    HashSet<K> s;
    std::set<K> ref;
    for (int t = 0; t < ops; ++t) {
        const K k = gen();
        const int c = (int)rnd(rng, 0, 99);
        if (c < 45) {
            TH_CHECK(s.insert(k) == ref.insert(k).second);
        } else if (c < 70) {
            TH_CHECK(s.erase(k) == (ref.erase(k) > 0));
        } else if (c < 98) {
            TH_CHECK(s.contains(k) == (ref.count(k) > 0));
            TH_CHECK(s.count(k) == (int)ref.count(k));
        } else {
            auto v = s.to_vector();
            std::sort(v.begin(), v.end());
            TH_CHECK(v == std::vector<K>(ref.begin(), ref.end()));
            std::size_t cnt = 0;
            s.for_each([&](const K& key) {
                ++cnt;
                TH_CHECK(ref.count(key) == 1);
            });
            TH_CHECK(cnt == ref.size());
            if (rnd(rng, 0, 3) == 0) s.clear(), ref.clear();
        }
        TH_CHECK(s.size() == ref.size() && s.empty() == ref.empty());
        ++g_cases;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    const int S = TEST_SCALE;

    // --- FastHash の性質 ---
    {
        FastHash h;
        TH_CHECK(h(5) == h(5) && h(5LL) == h(5LL) && h(std::string("ab")) == h(std::string("ab")));
        TH_CHECK(h(std::make_pair(1, 2)) == h(std::make_pair(1, 2)));
        TH_CHECK(h(std::make_pair(1, 2)) != h(std::make_pair(2, 1)));
        TH_CHECK(h(std::vector<int>{1, 2}) != h(std::vector<int>{2, 1}));
        TH_CHECK(h(std::vector<int>{}) != h(std::vector<int>{0}));
        TH_CHECK(h(std::string("")) != h(std::string(1, '\0')));
        TH_CHECK(h((__int128)1 << 100) != h((__int128)1 << 101));
        TH_CHECK(h((__int128)-1) == h((__int128)-1));
        TH_CHECK(h(std::make_tuple(1, 2LL, 'c')) == h(std::make_tuple(1, 2LL, 'c')));
        TH_CHECK(h(std::array<int, 3>{1, 2, 3}) != h(std::array<int, 3>{1, 3, 2}));
        TH_CHECK(h(std::vector<std::pair<int, std::string>>{{1, "a"}, {2, "b"}}) ==
                 h(std::vector<std::pair<int, std::string>>{{1, "a"}, {2, "b"}}));
        // 格子点・2 のべき・連番が全部別の値になる（64 bit なので衝突しないはず）
        std::set<std::size_t> seen;
        int n = 0;
        for (int i = 0; i < 100 * S; ++i)
            for (int j = 0; j < 100; ++j) seen.insert(h(std::make_pair(i, j))), ++n;
        for (int i = 0; i < 62; ++i) seen.insert(h(1LL << i)), ++n;
        for (int i = 0; i < 20000 * S; ++i) seen.insert(h(std::vector<int>{i, i / 7})), ++n;
        TH_CHECK((int)seen.size() == n);
        g_cases += 12 + n;
        // unordered_map にそのまま渡せる
        std::unordered_map<std::pair<int, int>, int, FastHash> um;
        std::map<std::pair<int, int>, int> ref;
        for (int i = 0; i < 3000 * S; ++i) {
            const std::pair<int, int> k((int)rnd(rng, -20, 20), (int)rnd(rng, -20, 20));
            um[k] += i, ref[k] += i;
        }
        TH_CHECK(um.size() == ref.size());
        for (auto& kv : ref) TH_CHECK(um.at(kv.first) == kv.second);
        g_cases += (long long)ref.size();
    }

    // --- HashMap / HashSet（いろいろなキー型）---
    for (int it = 0; it < 30 * S; ++it) {
        const int ops = (int)rnd(rng, 1, 400);
        const ll range = std::vector<ll>{1, 2, 10, 60, 1000}[rnd(rng, 0, 4)];
        test_map<ll>(rng, ops, [&] { return rnd(rng, -range, range); });
        test_map<int>(rng, ops, [&] { return (int)rnd(rng, 0, range); });
        test_map<ll>(rng, ops, [&] { return rnd(rng, LLONG_MIN, LLONG_MAX); });                // 最大値付近
        test_map<ll>(rng, ops, [&] { return rnd(rng, 0, range) << 32; });                      // 下位 32 bit が全部 0
        test_map<ll>(rng, ops, [&] { return rnd(rng, 0, range) * 1024; });                     // 2 のべきの倍数
        test_map<unsigned long long>(rng, ops, [&] { return (unsigned long long)rnd(rng, 0, range) * 0x100000001ULL; });
        test_map<std::pair<int, int>>(rng, ops, [&] { return std::make_pair((int)rnd(rng, -range, range), (int)rnd(rng, 0, 3)); });
        test_map<std::tuple<int, ll, char>>(rng, ops, [&] {
            return std::make_tuple((int)rnd(rng, 0, 3), rnd(rng, 0, range), (char)('a' + rnd(rng, 0, 2)));
        });
        test_map<std::array<int, 3>>(rng, ops, [&] {
            return std::array<int, 3>{(int)rnd(rng, 0, 3), (int)rnd(rng, 0, 3), (int)rnd(rng, 0, range)};
        });
        test_map<std::vector<int>>(rng, ops, [&] {
            std::vector<int> v((std::size_t)rnd(rng, 0, 4));
            for (auto& x : v) x = (int)rnd(rng, 0, std::min<ll>(range, 3));
            return v;
        });
        test_map<std::string>(rng, ops, [&] {
            std::string s((std::size_t)rnd(rng, 0, 5), 'a');
            for (auto& c : s) c = (char)('a' + rnd(rng, 0, 2));
            return s;
        });
        test_map<std::pair<std::string, std::vector<int>>>(rng, ops, [&] {
            std::vector<int> v((std::size_t)rnd(rng, 0, 2), (int)rnd(rng, 0, 2));
            return std::make_pair(std::string((std::size_t)rnd(rng, 0, 2), 'x'), v);
        });
        test_map<__int128>(rng, ops, [&] { return ((__int128)rnd(rng, -range, range) << 70) + rnd(rng, 0, 1); });
        test_map<bool>(rng, ops, [&] { return rnd(rng, 0, 1) == 1; });
        test_set<ll>(rng, ops, [&] { return rnd(rng, -range, range); });
        test_set<std::pair<int, int>>(rng, ops, [&] { return std::make_pair((int)rnd(rng, 0, range), (int)rnd(rng, 0, range)); });
        test_set<std::string>(rng, ops, [&] {
            std::string s((std::size_t)rnd(rng, 0, 4), 'a');
            for (auto& c : s) c = (char)('a' + rnd(rng, 0, 1));
            return s;
        });
    }

    // --- 大量の挿入と削除（再配置・後ろ詰めを何度も通る）---
    {
        HashMap<ll, ll> m(5);  // 小さく確保 → 何度も 2 倍になる
        std::map<ll, ll> ref;
        const int N = 20000 * S;
        for (int i = 0; i < N; ++i) {
            const ll k = rnd(rng, 0, N / 2);
            m[k] += i, ref[k] += i;
        }
        TH_CHECK(m.size() == ref.size());
        for (ll k = 0; k <= N / 2; ++k) {
            if (k % 3 != 0) TH_CHECK(m.erase(k) == (ref.erase(k) > 0));
        }
        TH_CHECK(m.size() == ref.size());
        for (ll k = -5; k <= N / 2 + 5; ++k) {
            auto it = ref.find(k);
            const ll* p = m.find(k);
            TH_CHECK((p != nullptr) == (it != ref.end()));
            if (p) TH_CHECK(*p == it->second);
        }
        for (ll k = 0; k <= N / 2; ++k) m.erase(k), ref.erase(k);
        TH_CHECK(m.size() == 0 && m.empty());
        g_cases += N + N / 2 * 2;
    }
    std::cout << "[tool_hash] random_test: OK (" << g_cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[tool_hash] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 1000000;
    std::vector<ll> keys(N);
    for (auto& k : keys) k = (ll)(rng() >> 4);
    ll chk = 0;
    {
        auto t0 = std::chrono::steady_clock::now();
        HashMap<ll, int> m;
        for (ll k : keys) m[k]++;
        const ll t_ins = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        for (ll k : keys) chk += *m.find(k);
        const ll t_find = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; i += 2) m.erase(keys[i]);
        const ll t_erase = elapsed_ms(t0);
        chk += (ll)m.size();
        std::cout << "[tool_hash] benchmark: HashMap<ll,int> N=" << N << "  挿入 " << t_ins << " ms / 検索 " << t_find << " ms / 半分削除 " << t_erase << " ms\n";
    }
    {
        auto t0 = std::chrono::steady_clock::now();
        std::unordered_map<ll, int, FastHash> m;
        for (ll k : keys) m[k]++;
        const ll t_ins = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        for (ll k : keys) chk += m.find(k)->second;
        const ll t_find = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; i += 2) m.erase(keys[i]);
        const ll t_erase = elapsed_ms(t0);
        chk += (ll)m.size();
        std::cout << "[tool_hash] benchmark: unordered_map<ll,int,FastHash> 同条件  挿入 " << t_ins << " ms / 検索 " << t_find << " ms / 半分削除 " << t_erase << " ms\n";
    }
    {
        const int M = TEST_SCALE == 1 ? 20000 : 1000000;
        auto t0 = std::chrono::steady_clock::now();
        HashMap<std::pair<int, int>, int> m(M);
        for (int i = 0; i < M; ++i) m[{(int)(keys[i] % 2000), (int)(keys[i] / 7 % 2000)}]++;
        const ll a = elapsed_ms(t0);
        t0 = std::chrono::steady_clock::now();
        std::unordered_map<std::pair<int, int>, int, FastHash> u;
        for (int i = 0; i < M; ++i) u[{(int)(keys[i] % 2000), (int)(keys[i] / 7 % 2000)}]++;
        const ll b = elapsed_ms(t0);
        chk += (ll)m.size() + (ll)u.size();
        std::cout << "[tool_hash] benchmark: pair<int,int> キー " << M << " 回挿入  HashMap " << a << " ms / unordered_map " << b << " ms  (check " << chk % 1000 << ")\n";
    }
    {
        // 衝突攻撃っぽいキー（2^32 の倍数・連番）でも遅くならない
        const int M = TEST_SCALE == 1 ? 20000 : 1000000;
        auto t0 = std::chrono::steady_clock::now();
        HashMap<ll, int> m;
        for (int i = 0; i < M; ++i) m[(ll)i << 32]++;
        for (int i = 0; i < M; ++i) m[(ll)i * 1048576]++;
        std::cout << "[tool_hash] benchmark: 2 のべき倍のキー " << 2 * M << " 回挿入 " << elapsed_ms(t0) << " ms  (size " << m.size() << ")\n";
    }
}

}  // namespace hash_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace hash_demo {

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
#define SHOW(expr, comment) hash_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    hash_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("高速ハッシュ（tool_hash） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  FastHash h: h(x)（整数・pair・tuple・array・vector・string と入れ子）\n"
              << "  HashMap<K, V> m: m[k] / find / contains / count / get / erase / size / empty / clear / reserve / for_each / items\n"
              << "  HashSet<K> s:    insert / contains / count / erase / size / empty / clear / reserve / for_each / to_vector\n";

    api("【1】 FastHash h; h(x)", "size_t", "実行ごとに値が変わるハッシュ。unordered_map の第 3 テンプレート引数にそのまま渡せる", "O(キーの大きさ)");
    RUN(FastHash h);
    SHOW(h(std::make_pair(1, 2)) == h(std::make_pair(1, 2)), "同じ値なら同じハッシュ");
    SHOW(h(std::make_pair(1, 2)) == h(std::make_pair(2, 1)), "順序が違えば別（衝突は 2^-64 程度）");
    SHOW(h(std::vector<int>{1, 2, 3}) == h(std::vector<int>{1, 2, 3}), "vector もそのまま");
    RUN(std::unordered_map<std::pair<int, int>, int, FastHash> um);
    RUN(um[{3, 4}] = 5);
    SHOW(um.at(std::make_pair(3, 4)), "標準コンテナでも pair がキーにできる");

    api("【2】 HashMap<K, V> m; m[k] / m.find(k) / m.get(k, def)", "V& / V* / V", "参照（無ければ作る）/ ポインタ（無ければ nullptr）/ コピー（無ければ既定値）", "期待 O(1)");
    RUN(HashMap<long long, int> m);
    RUN(m[1000000000000000000LL] += 3; m[7] += 1; m[7] += 1);
    SHOW(m[7], "出現回数を数える使い方");
    SHOW(m.find(7) != nullptr, "あるときはポインタ");
    SHOW(m.find(8) == nullptr, "無いときは nullptr");
    SHOW(m.get(8, -1), "挿入せずに既定値");
    SHOW(m.size(), "m[8] を書いていないので 2 つのまま");

    api("【3】 m.contains(k) / m.count(k) / m.erase(k)", "bool / int / bool", "あるか / 0 か 1 / 消す（消したら true）", "期待 O(1)");
    SHOW(m.contains(7), "");
    SHOW(m.count(8), "");
    SHOW(m.erase(7), "消せた");
    SHOW(m.erase(7), "もう無い");
    SHOW(m.size(), "");

    api("【4】 m.size() / m.empty() / m.clear() / m.reserve(n) / HashMap<K, V> m(n)", "size_t / bool / void / void", "要素数 / 空か / 全部消す / 事前に n 個分確保", "O(1) / O(1) / O(容量) / O(容量)");
    RUN(m.reserve(1000));
    SHOW(m.empty(), "");
    RUN(m.clear());
    SHOW(m.empty(), "");

    api("【5】 m.for_each(f) / m.items()", "void / vector<pair<K, V>>", "全要素を回す（f(key, value)。順序不定）/ まとめて取り出す", "O(容量)");
    RUN(HashMap<std::pair<int, int>, int> g);
    RUN(g[{0, 0}] = 1; g[{0, 1}] = 2; g[{5, 5}] = 3);
    RUN(long long total = 0; g.for_each([&](const std::pair<int, int>&, int& v) { total += v; }));
    SHOW(total, "値の合計");
    RUN(auto it = g.items(); std::sort(it.begin(), it.end()));
    SHOW(it, "順序は不定なので使う前に sort する");

    api("【6】 HashSet<K> s; s.insert(k) / contains / erase / count", "bool", "入れる（新しく入ったら true）/ あるか / 消す / 0 か 1", "期待 O(1)");
    RUN(HashSet<std::string> s);
    SHOW(s.insert("abc"), "新しく入った");
    SHOW(s.insert("abc"), "もう入っている");
    SHOW(s.contains("abc"), "");
    SHOW(s.count("xyz"), "");
    SHOW(s.erase("abc"), "");
    SHOW(s.size(), "");

    api("【7】 s.size() / s.empty() / s.clear() / s.reserve(n) / s.for_each(f) / s.to_vector()", "size_t / bool / void / void / void / vector<K>", "HashMap と同じ。for_each は f(key)、to_vector は順序不定", "O(容量)");
    RUN(HashSet<long long> t(10));
    RUN(t.insert(30); t.insert(10); t.insert(20));
    RUN(long long sum = 0; t.for_each([&](long long x) { sum += x; }));
    SHOW(sum, "");
    RUN(auto tv = t.to_vector(); std::sort(tv.begin(), tv.end()));
    SHOW(tv, "");
    SHOW(t.size(), "");
    RUN(t.clear());
    SHOW(t.empty(), "");
}

}  // namespace hash_demo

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
    hash_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    hash_test::benchmark();    // 速度計測
    hash_demo::demo();         // 使い方デモ
    return 0;
}
