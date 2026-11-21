// =============================================================================
//  点更新ありの区間 k 番目（オフライン Wavelet Matrix + 各段 Fenwick。区間で x 未満の個数・和も出せる）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  配列 a の要素の更新（a[i] = x）が混ざる中で、区間 [l, r) の「k 番目に小さい値」「x 未満の個数・和」を答える。
//  先に「各位置に入りうる値」（初期値と、更新で入る値）をすべて (位置, 値) の組として登録しておく（オフライン）。
//  組を位置順に並べた列の上に Wavelet Matrix を作り、各段に「その段で bit が 0 の要素」の有効・無効を持つ Fenwick を載せる。
//  更新は「古い組を無効、新しい組を有効」にするだけ。
//    例: 「点更新あり・区間の中央値（k 番目）」「区間で x 未満の要素の個数と和」「区間のうち小さい方から k 個の和」
//
//  使い方: DynamicKth dk(n);
//          dk.add_candidate(i, x [, true]);   … 位置 i に値 x が入りうることを登録（true なら初期値としてすでに入っている）
//          dk.build();                        … 登録を打ち切って構築。以後 set / erase / 各クエリ
//
//  機能一覧（添字は 0 始まり・区間は [l, r)・値は long long。0 ≤ l ≤ r ≤ n）                         計算量
//    DynamicKth dk(n)                    位置 0..n−1 の空の集合（どの位置にも値がまだ入っていない）
//    dk.add_candidate(i, x, active=false) (i, x) を登録。active = true なら構築後に a[i] = x の状態（同じ位置に複数あれば最後のもの）  O(1)
//    dk.build()                          構築。登録した組の数を M、異なる値の数を D として                 O(M log D)
//    dk.set(i, x)                        a[i] = x にする。登録済みの (i, x) だけ可。登録がなければ何もせず false を返す   O(log D · log M)
//    dk.erase(i)                         位置 i の値を無しにする                                           O(log D · log M)
//    dk.has(i) / dk.get(i)               位置 i に値があるか / その値（無ければ NONE）                       O(1)
//    dk.count(l, r)                      [l, r) に入っている（値のある）要素の数                           O(log N)
//    dk.kth(l, r, k)                     [l, r) の値のうち小さい方から k 番目（k は 0 始まり。範囲外なら NONE）  O(log D · log M)
//    dk.count_less(l, r, x)              [l, r) の値のうち x 未満の個数                                    O(log D · log M)
//    dk.count_range(l, r, lo, hi)        [l, r) の値のうち lo ≤ 値 < hi の個数
//    dk.sum_less(l, r, x)                [l, r) の値のうち x 未満の値の和                                  O(log D · log M)
//    dk.sum_range(l, r, lo, hi)          [l, r) の値のうち lo ≤ 値 < hi の和
//    dk.sum_smallest(l, r, k)            [l, r) の値のうち小さい方から k 個の和（k は個数以下に丸める）       O(log D · log M)
//    dk.size()                           n
//
//  注意: NONE = LLONG_MAX（「該当なし」。値としては使わない）。build() の前に set やクエリは呼べず、build() の後に add_candidate はできない。
//        メモリは (M の個数) × (D のビット数) × 12 バイトほど（M = 4×10^5, D = 4×10^5 で約 90 MB）。
//        和は long long のまま足す（あふれない範囲で使う）。同じ位置の同じ値を何度登録してもよい。
//  速さの目安: N = 2×10^5、更新 Q = 2×10^5（登録 4×10^5 組）で、build と、set + kth を Q 回ずつ 約 3.0 秒（うち build 0.7 秒。Fenwick を各段で引くのでメモリアクセスが多く、重い）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dkth_test::random_test()  … 配列を持って毎回ソートする愚直解との突き合わせ
//    dkth_test::benchmark()    … 速度計測
//    dkth_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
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
struct DynamicKth {
    static constexpr long long NONE = LLONG_MAX;
    DynamicKth() : DynamicKth(0) {}
    explicit DynamicKth(int n) : n_(n) {}
    int size() const { return n_; }
    void add_candidate(int i, long long x, bool active = false) { cand_.push_back({i, x, active}); }
    void build() {
        // 登録された組を (位置, 値) の昇順に並べて重複を除く
        std::vector<std::pair<int, long long>> items;
        std::vector<long long> init_val(n_, 0);
        std::vector<char> init_has(n_, 0);
        items.reserve(cand_.size());
        for (const Cand& c : cand_) {
            items.push_back({c.pos, c.val});
            vs_.push_back(c.val);
            if (c.active) init_val[c.pos] = c.val, init_has[c.pos] = 1;
        }
        std::sort(items.begin(), items.end());
        items.erase(std::unique(items.begin(), items.end()), items.end());
        std::sort(vs_.begin(), vs_.end());
        vs_.erase(std::unique(vs_.begin(), vs_.end()), vs_.end());
        m_ = (int)items.size();
        const int D = (int)vs_.size();
        log_ = 1;
        while ((1 << log_) <= D) ++log_;  // 0..D が log_ ビットに入る
        start_.assign(n_ + 1, 0);
        rk_.resize(m_);
        for (int k = 0; k < m_; ++k) {
            ++start_[items[k].first + 1];
            rk_[k] = (int)(std::lower_bound(vs_.begin(), vs_.end(), items[k].second) - vs_.begin());
        }
        for (int i = 0; i < n_; ++i) start_[i + 1] += start_[i];
        cur_.assign(n_, -1);
        std::vector<char> act(m_, 0);
        pos_f_.assign(n_ + 1, 0);
        for (int i = 0; i < n_; ++i) {
            if (!init_has[i]) continue;
            const int it = find_item(i, init_val[i]);
            cur_[i] = it, act[it] = 1, pos_f_[i + 1] = 1;
        }
        for (int i = 1; i <= n_; ++i) {
            const int j = i + (i & -i);
            if (j <= n_) pos_f_[j] += pos_f_[i];
        }
        // Wavelet Matrix（上位ビットから）
        const size_t W = (size_t)m_ + 1;
        bits_.assign(log_, std::vector<uint64_t>((m_ >> 6) + 1, 0));
        blk_.assign(log_, std::vector<int>((m_ >> 6) + 2, 0));
        zeros_.assign(log_, 0);
        cnt_f_.assign((size_t)log_ * W, 0);
        sum_f_.assign((size_t)log_ * W, 0);
        std::vector<int> ord(m_), nxt(m_);
        for (int k = 0; k < m_; ++k) ord[k] = k;
        for (int d = 0; d < log_; ++d) {
            int* cf = cnt_f_.data() + d * W;
            long long* sf = sum_f_.data() + d * W;
            int z = 0;
            for (int p = 0; p < m_; ++p) {
                const int id = ord[p];
                if ((rk_[id] >> (log_ - 1 - d)) & 1) {
                    bits_[d][p >> 6] |= 1ULL << (p & 63);
                } else {
                    ++z;
                    if (act[id]) cf[p + 1] = 1, sf[p + 1] = vs_[rk_[id]];
                }
            }
            for (int b = 0; b <= (m_ >> 6); ++b) blk_[d][b + 1] = blk_[d][b] + __builtin_popcountll(bits_[d][b]);
            zeros_[d] = z;
            for (int i = 1; i <= m_; ++i) {
                const int j = i + (i & -i);
                if (j <= m_) cf[j] += cf[i], sf[j] += sf[i];
            }
            int a0 = 0, a1 = z;
            for (int p = 0; p < m_; ++p) nxt[((rk_[ord[p]] >> (log_ - 1 - d)) & 1) ? a1++ : a0++] = ord[p];
            ord.swap(nxt);
        }
    }
    bool has(int i) const { return cur_[i] >= 0; }
    long long get(int i) const { return cur_[i] < 0 ? NONE : vs_[rk_[cur_[i]]]; }
    bool set(int i, long long x) {  // 登録済みの (i, x) だけ。無ければ false
        const auto it = std::lower_bound(vs_.begin(), vs_.end(), x);
        if (it == vs_.end() || *it != x) return false;
        const int item = find_item(i, x);
        if (item < 0) return false;
        if (cur_[i] == item) return true;
        if (cur_[i] >= 0) toggle(cur_[i], -1);
        else pos_add(i, 1);
        toggle(item, 1);
        cur_[i] = item;
        return true;
    }
    void erase(int i) {
        if (cur_[i] < 0) return;
        toggle(cur_[i], -1);
        pos_add(i, -1);
        cur_[i] = -1;
    }
    long long count(int l, int r) const { return pos_sum(r) - pos_sum(l); }
    long long kth(int l, int r, long long k) const {  // 小さい方から k 番目（0 始まり）
        if (k < 0 || k >= count(l, r)) return NONE;
        int L = start_[l], R = start_[r], res = 0;
        for (int d = 0; d < log_; ++d) {
            const int* cf = cnt_f_.data() + (size_t)d * ((size_t)m_ + 1);
            const long long z = fsum(cf, R) - fsum(cf, L);
            if (k < z) {
                L = L - rank1(d, L), R = R - rank1(d, R);
            } else {
                k -= z, res |= 1 << (log_ - 1 - d);
                L = zeros_[d] + rank1(d, L), R = zeros_[d] + rank1(d, R);
            }
        }
        return vs_[res];
    }
    long long count_less(int l, int r, long long x) const { return less_impl(l, r, x).first; }
    long long sum_less(int l, int r, long long x) const { return less_impl(l, r, x).second; }
    long long count_range(int l, int r, long long lo, long long hi) const { return lo >= hi ? 0 : count_less(l, r, hi) - count_less(l, r, lo); }
    long long sum_range(int l, int r, long long lo, long long hi) const { return lo >= hi ? 0 : sum_less(l, r, hi) - sum_less(l, r, lo); }
    long long sum_smallest(int l, int r, long long k) const {  // 小さい方から k 個の和
        k = std::min<long long>(k, count(l, r));
        if (k <= 0) return 0;
        int L = start_[l], R = start_[r], res = 0;
        long long ans = 0;
        for (int d = 0; d < log_; ++d) {
            const size_t base = (size_t)d * ((size_t)m_ + 1);
            const int* cf = cnt_f_.data() + base;
            const long long* sf = sum_f_.data() + base;
            const long long z = fsum(cf, R) - fsum(cf, L);
            if (k <= z) {
                L = L - rank1(d, L), R = R - rank1(d, R);
            } else {
                ans += fsum(sf, R) - fsum(sf, L), k -= z, res |= 1 << (log_ - 1 - d);
                L = zeros_[d] + rank1(d, L), R = zeros_[d] + rank1(d, R);
            }
        }
        return ans + k * vs_[res];  // 残りは同じ値 vs_[res] の k 個
    }

   private:
    struct Cand {
        int pos;
        long long val;
        bool active;
    };
    int n_, m_ = 0, log_ = 1;
    std::vector<Cand> cand_;
    std::vector<long long> vs_;                 // 値の昇順（重複なし）
    std::vector<int> start_, rk_, cur_;         // 位置ごとの組の開始番号 / 組の値の順位 / 位置 → 今入っている組（無ければ −1）
    std::vector<int> pos_f_;                    // 位置ごとの「値があるか」の Fenwick
    std::vector<std::vector<uint64_t>> bits_;   // 各段の bit 列
    std::vector<std::vector<int>> blk_;         // 各段の 64 個ごとの 1 の累積個数
    std::vector<int> zeros_;                    // 各段の 0 の個数
    std::vector<int> cnt_f_;                    // 各段の Fenwick（bit が 0 で有効な組の個数）。段 d は d*(M+1) から
    std::vector<long long> sum_f_;              // 同じく値の和
    int rank1(int d, int p) const { return blk_[d][p >> 6] + __builtin_popcountll(bits_[d][p >> 6] & ((1ULL << (p & 63)) - 1)); }
    template <class T>
    static T fsum(const T* f, int p) {  // [0, p) の和
        T s = 0;
        for (; p > 0; p -= p & -p) s += f[p];
        return s;
    }
    template <class T>
    static void fadd(T* f, int m, int p, T v) {
        for (++p; p <= m; p += p & -p) f[p] += v;
    }
    int pos_sum(int p) const { return fsum(pos_f_.data(), p); }
    void pos_add(int i, int v) { fadd(pos_f_.data(), n_, i, v); }
    int find_item(int i, long long x) const {  // 位置 i の組のうち値 x のもの（無ければ −1）
        const int rank = (int)(std::lower_bound(vs_.begin(), vs_.end(), x) - vs_.begin());
        const auto b = rk_.begin() + start_[i], e = rk_.begin() + start_[i + 1];
        const auto it = std::lower_bound(b, e, rank);
        return (it == e || *it != rank) ? -1 : (int)(it - rk_.begin());
    }
    void toggle(int item, int sign) {  // 組 item を有効（+1）/ 無効（−1）にする
        const int rank = rk_[item];
        const long long val = vs_[rank] * sign;
        int p = item;
        for (int d = 0; d < log_; ++d) {
            if ((rank >> (log_ - 1 - d)) & 1) {
                p = zeros_[d] + rank1(d, p);
            } else {
                const size_t base = (size_t)d * ((size_t)m_ + 1);
                fadd(cnt_f_.data() + base, m_, p, sign);
                fadd(sum_f_.data() + base, m_, p, val);
                p -= rank1(d, p);
            }
        }
    }
    std::pair<long long, long long> less_impl(int l, int r, long long x) const {  // {x 未満の個数, 和}
        const int t = (int)(std::lower_bound(vs_.begin(), vs_.end(), x) - vs_.begin());  // 順位が t 未満
        long long c = 0, s = 0;
        if (t == 0 || l >= r) return {0, 0};
        int L = start_[l], R = start_[r];
        for (int d = 0; d < log_; ++d) {
            if ((t >> (log_ - 1 - d)) & 1) {
                const size_t base = (size_t)d * ((size_t)m_ + 1);
                const int* cf = cnt_f_.data() + base;
                const long long* sf = sum_f_.data() + base;
                c += fsum(cf, R) - fsum(cf, L), s += fsum(sf, R) - fsum(sf, L);
                L = zeros_[d] + rank1(d, L), R = zeros_[d] + rank1(d, R);
            } else {
                L = L - rank1(d, L), R = R - rank1(d, R);
            }
        }
        return {c, s};
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dkth_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DKTH_CHECK(...)                                                                          \
    do {                                                                                         \
        if (!(__VA_ARGS__)) {                                                                    \
            std::cerr << "[ds_dynamic_kth] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                        \
        }                                                                                        \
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

// 愚直な状態: 位置ごとの値（無しは NONE）
static void check_queries(const DynamicKth& dk, const std::vector<ll>& a, std::mt19937_64& rng, ll lo, ll hi, ll& cases) {
    const int n = (int)a.size();
    for (int i = 0; i < n; ++i) {
        DKTH_CHECK(dk.has(i) == (a[i] != DynamicKth::NONE));
        DKTH_CHECK(dk.get(i) == a[i]);
    }
    for (int q = 0; q < 8; ++q) {
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        std::vector<ll> v;
        for (int i = l; i < r; ++i)
            if (a[i] != DynamicKth::NONE) v.push_back(a[i]);
        std::sort(v.begin(), v.end());
        const int c = (int)v.size();
        DKTH_CHECK(dk.count(l, r) == c);
        for (int k = -1; k <= c; ++k) DKTH_CHECK(dk.kth(l, r, k) == (k < 0 || k >= c ? DynamicKth::NONE : v[k]));
        const ll x = rnd(rng, lo - 2, hi + 2), y = rnd(rng, lo - 2, hi + 2);
        ll cl = 0, sl = 0, cr = 0, sr = 0;
        for (ll e : v) {
            if (e < x) ++cl, sl += e;
            if (x <= e && e < y) ++cr, sr += e;
        }
        DKTH_CHECK(dk.count_less(l, r, x) == cl);
        DKTH_CHECK(dk.sum_less(l, r, x) == sl);
        DKTH_CHECK(dk.count_range(l, r, x, y) == cr);
        DKTH_CHECK(dk.sum_range(l, r, x, y) == sr);
        ll pre = 0;
        for (int k = -1; k <= c + 1; ++k) {
            if (k >= 1 && k <= c) pre += v[k - 1];
            DKTH_CHECK(dk.sum_smallest(l, r, k) == pre);
        }
        cases += 6 + c;
    }
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const ll ranges[3][2] = {{-3, 3}, {-1000000000, 1000000000}, {-100000000000000000LL, 100000000000000000LL}};
    for (int it = 0; it < 600 * TEST_SCALE; ++it) {
        const ll lo = ranges[it % 3][0], hi = ranges[it % 3][1];
        const int n = (int)rnd(rng, 0, it % 7 == 0 ? 3 : 12);
        std::vector<ll> a(n, DynamicKth::NONE);
        std::vector<std::vector<ll>> cand(n);
        DynamicKth dk(n);
        const int nc = (int)rnd(rng, 0, 3 * n + 1);
        for (int c = 0; c < nc && n > 0; ++c) {
            const int i = (int)rnd(rng, 0, n - 1);
            const ll x = rnd(rng, lo, hi);
            const bool act = rnd(rng, 0, 2) == 0;
            dk.add_candidate(i, x, act);
            cand[i].push_back(x);
            if (act) a[i] = x;  // 同じ位置は最後に登録した active が勝つ
        }
        dk.build();
        DKTH_CHECK(dk.size() == n);
        check_queries(dk, a, rng, lo, hi, cases);
        for (int q = 0; q < 25 && n > 0; ++q) {
            const int i = (int)rnd(rng, 0, n - 1);
            const int k = (int)rnd(rng, 0, 4);
            if (k == 0) {
                dk.erase(i);
                a[i] = DynamicKth::NONE;
            } else {
                // 登録済みの値か、登録のない値を set する
                ll x = (!cand[i].empty() && rnd(rng, 0, 3) != 0) ? cand[i][rnd(rng, 0, (ll)cand[i].size() - 1)] : rnd(rng, lo, hi);
                const bool known = std::find(cand[i].begin(), cand[i].end(), x) != cand[i].end();
                DKTH_CHECK(dk.set(i, x) == known);
                if (known) a[i] = x;
            }
            check_queries(dk, a, rng, lo, hi, cases);
        }
    }
    std::cout << "[ds_dynamic_kth] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_dynamic_kth] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000, Q = N;
    const auto t0 = std::chrono::steady_clock::now();
    DynamicKth dk(N);
    std::vector<std::pair<int, ll>> upd(Q);
    for (int i = 0; i < N; ++i) dk.add_candidate(i, rnd(rng, 0, 1000000000), true);
    for (auto& u : upd) u = {(int)rnd(rng, 0, N - 1), rnd(rng, 0, 1000000000)}, dk.add_candidate(u.first, u.second);
    dk.build();
    const ll t_build = elapsed_ms(t0);
    ll chk = 0;
    for (const auto& u : upd) {
        dk.set(u.first, u.second);
        int l = (int)rnd(rng, 0, N - 1), r = (int)rnd(rng, 0, N - 1);
        if (l > r) std::swap(l, r);
        ++r;
        chk += dk.kth(l, r, (r - l) / 2);
    }
    std::cout << "[ds_dynamic_kth] benchmark: build " << t_build << " ms、set と kth を " << Q << " 回ずつ 計 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace dkth_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dkth_demo {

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
#define SHOW(expr, comment) dkth_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    dkth_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("点更新ありの区間 k 番目（ds_dynamic_kth） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  DynamicKth dk(n): add_candidate(i, x, active) → build() の順。set / erase / has / get / count / kth /\n"
              << "                    count_less / count_range / sum_less / sum_range / sum_smallest / size\n"
              << "  「各位置に入りうる値」を先にすべて登録しておく（オフライン）。NONE = LLONG_MAX が「該当なし」\n";

    api("【1】 add_candidate(i, x, active) / build()", "void", "位置 i に入りうる値 x を登録（active = true なら最初から入っている）/ 構築", "O(1) / O(M log D)");
    RUN(DynamicKth dk(5));
    RUN(dk.add_candidate(0, 5, true); dk.add_candidate(1, 3, true); dk.add_candidate(2, 8, true); dk.add_candidate(3, 1, true); dk.add_candidate(4, 6, true));
    RUN(dk.add_candidate(2, 2); dk.add_candidate(4, 10));
    RUN(dk.build());
    SHOW(dk.size(), "要素数 n");

    api("【2】 kth(l, r, k) / count(l, r)", "long long", "[l, r) の値のうち小さい方から k 番目（0 始まり。範囲外は NONE）/ 値のある要素の数", "O(log D · log M) / O(log N)");
    SHOW(dk.kth(0, 5, 0), "a = [5, 3, 8, 1, 6] の最小");
    SHOW(dk.kth(0, 5, 2), "3 番目に小さい値（中央値）");
    SHOW(dk.kth(1, 4, 1), "[3, 8, 1] の 2 番目");
    SHOW(dk.kth(0, 5, 5) == DynamicKth::NONE, "k が個数以上なら NONE");
    SHOW(dk.count(0, 5), "値のある要素数");

    api("【3】 set(i, x) / erase(i) / has(i) / get(i)", "bool / void / bool / long long", "a[i] = x（登録済みのみ。未登録なら false）/ 値を無しにする / 値があるか / 値（無ければ NONE）", "O(log D · log M) / O(1)");
    SHOW(dk.set(2, 2), "a[2] = 2（登録済み）");
    SHOW(dk.kth(0, 5, 2), "a = [5, 3, 2, 1, 6] の中央値");
    SHOW(dk.set(2, 99), "登録していない値は false（何も変わらない）");
    RUN(dk.erase(0));
    SHOW(dk.has(0), "位置 0 は無しになった");
    SHOW(dk.get(0) == DynamicKth::NONE, "get は NONE");
    SHOW(dk.get(2), "位置 2 の値");
    SHOW(dk.count(0, 5), "値のある要素数は 4");

    api("【4】 count_less / count_range / sum_less / sum_range", "long long", "[l, r) の値のうち x 未満（lo ≤ 値 < hi）の個数 / 和", "O(log D · log M)");
    SHOW(dk.count_less(0, 5, 3), "a = [無, 3, 2, 1, 6] で 3 未満（2, 1）");
    SHOW(dk.sum_less(0, 5, 4), "4 未満の和（3 + 2 + 1）");
    SHOW(dk.count_range(0, 5, 2, 7), "2 ≤ 値 < 7（3, 2, 6）");
    SHOW(dk.sum_range(0, 5, 2, 7), "3 + 2 + 6");

    api("【5】 sum_smallest(l, r, k)", "long long", "[l, r) の値のうち小さい方から k 個の和（k は個数以下に丸める）", "O(log D · log M)");
    SHOW(dk.sum_smallest(0, 5, 2), "1 + 2");
    SHOW(dk.sum_smallest(0, 5, 100), "全部の和 = 12");
}

}  // namespace dkth_demo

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
    dkth_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dkth_test::benchmark();    // 速度計測
    dkth_demo::demo();         // 使い方デモ
    return 0;
}
