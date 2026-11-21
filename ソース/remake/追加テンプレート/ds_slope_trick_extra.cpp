// =============================================================================
//  Slope trick 拡張版（下に凸な区分線形関数：一次関数 c·x の加算・重み付き |x − a|・累積 min・平行移動・slide_min・傾きの列・凸共役）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  f(x) = A + B·x + Σ_i w_i·max(0, x − p_i)（w_i > 0）の形（B = 左の無限遠の傾き、傾きは折れ点 p_i で w_i ずつ増える）で持つ。
//  折れ点は (位置, 個数) の平衡二分木（treap。位置に遅延加算つき）に入れるので、全部の操作が O(log N)
//  1 つ前の版（ds_slope_trick）との違い: 無限遠の傾きが 0 でなくてよい（c·x を足せる）、重み w を付けられる、
//  最小が無い関数（右下がりのまま・右上がりのまま）も持てる、傾きの列を取り出せる、eval が O(log N)
//    例: 重み付きの「数列を広義単調増加にする Σ w_i |a_i − b_i| の最小」、ABC217 H（Snuketoon）など「各時刻に位置の関数を足し、1 秒で動ける幅が決まる」DP
//        直線上の点と穴のマッチング（人を相異なる穴へ。距離の総和の最小）を、人数の差 k の関数 f(k) の DP として解く
//
//  機能一覧（値・座標は long long。w ≥ 0）                                                    計算量
//    SlopeTrickExtra st                    f(x) = 0
//    st.add_all(a)                         f(x) += a                                                  O(1)
//    st.add_linear(c)                      f(x) += c·x（c は負でもよい。無限遠の傾きが c 変わる）           O(1)
//    st.add_x_minus_a(a, w = 1)            f(x) += w·max(0, x − a)                                    O(log N)
//    st.add_a_minus_x(a, w = 1)            f(x) += w·max(0, a − x)                                    O(log N)
//    st.add_abs(a, w = 1)                  f(x) += w·|x − a|                                          O(log N)
//    st.clear_right()                      f(x) ← min_{y ≤ x} f(y)（累積 min）。左の無限遠の傾き B > 0（下に無限）なら false（変更なし） O(log N)
//    st.clear_left()                       f(x) ← min_{y ≥ x} f(y)。右の無限遠の傾きが負なら false（変更なし）  O(log N)
//    st.shift(a)                           f(x) ← f(x − a)（右へ a ずらす）                              O(1)
//    st.slide_min(a, b)                    f(x) ← min_{x − b ≤ y ≤ x − a} f(y)（a ≤ b。最小が無ければ false） O(log N)
//    st.has_min()                          最小値が存在するか（B ≤ 0 ≤ 右の無限遠の傾き）                    O(1)
//    st.get_min()                          最小値（最小が無いとき −INF）                                  O(log N)
//    st.argmin_range()                     最小になる x の範囲 optional{lo, hi}（端が無限に伸びるとき ∓INF。最小が無いとき nullopt） O(log N)
//    st.eval(x)                            f(x)                                                       O(log N)
//    st.slope_left() / st.slope_right()    左の無限遠の傾き B / 右の無限遠の傾き                          O(1)
//    st.breakpoints()                      折れ点の列 {位置, 個数}（位置の小さい順。同じ位置はまとめる）       O(N)
//    st.slopes()                           傾きの列 {位置 x_i, (x_i, x_{i+1}) の傾き}（小さい順。x_0 の左の傾きは slope_left()） O(N)
//    st.legendre()                         凸共役 f*(y) = max_x (x·y − f(x)) の頂点列 {y, f*(y)}（y の小さい順。定義域は [slope_left, slope_right]） O(N)
//
//  注意: INF = 4×10^18。値・w×距離の総和は long long に収まること。折れ点の位置は整数
//        凸共役 f*(y) は定義域が有限区間 [B, 右の傾き] で外は +∞ なので、同じ型には戻せず頂点列で返す
//        （頂点の間は線形補間。頂点の間の傾きは折れ点の位置、つまり整数なので整数の y で値は整数）
//        clear_right / clear_left / slide_min が false を返したら関数は変わっていない
//        メモリ: 操作 1 回につき折れ点が高々 2 つ増える（捨てた折れ点は再利用しない）
//        再帰の深さは treap の高さ（期待値 O(log N)）
//  速さの目安: N = 2×10^5 で add_abs（重み付き）と clear_right を N 回ずつ 約 0.23 秒。add_abs・add_linear・shift・slide_min・eval を N 回ずつ 約 0.8 秒。
//              点と穴のマッチング n = 10^5（イベント 2×10^5 個）で 約 0.24 秒。ds_slope_trick（ヒープ版）より数倍遅いので、c·x・重み・slide_min が要らないならそちらを使う
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    slopex_test::random_test()  … 整数の点ごとに関数の値を持つ愚直解・折れ点の配列の愚直解・マッチングの DP との突き合わせ
//    slopex_test::benchmark()    … 速度計測
//    slopex_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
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
struct SlopeTrickExtra {
    static constexpr long long INF = 4000000000000000000LL;
    SlopeTrickExtra() : k_(1, 0), w_(1, 0), sw_(1, 0), swp_(1, 0), tag_(1, 0), l_(1, 0), r_(1, 0), pr_(1, 0) {}

    void add_all(long long a) { A_ += a; }
    void add_linear(long long c) { B_ += c; }
    void add_x_minus_a(long long a, long long w = 1) {  // w·max(0, x − a)
        if (w > 0) insert(a, w);
    }
    void add_a_minus_x(long long a, long long w = 1) {  // w·max(0, a − x) = w·(a − x) + w·max(0, x − a)
        if (w > 0) A_ += w * a, B_ -= w, insert(a, w);
    }
    void add_abs(long long a, long long w = 1) {  // w·|x − a| = w·(a − x) + 2w·max(0, x − a)
        if (w > 0) A_ += w * a, B_ -= w, insert(a, 2 * w);
    }
    long long slope_left() const { return B_; }
    long long slope_right() const { return B_ + sw_[root_]; }
    bool has_min() const { return B_ <= 0 && slope_right() >= 0; }

    bool clear_right() {  // f(x) ← min_{y ≤ x} f(y)
        if (B_ > 0) return false;
        if (B_ == 0) return root_ = 0, true;  // 左が平らで右上がり → 全部平ら
        if (slope_right() <= 0) return true;  // もともと右下がり
        int a, m, b;
        const long long need = -B_;
        split_w(root_, need, a, m, b);  // m = 傾きが 0 以上になる折れ点
        w_[m] = need - sw_[a], upd(m);  // 傾きがちょうど 0 になる重みに減らし、右は捨てる
        root_ = merge(a, m);
        return true;
    }
    bool clear_left() {  // f(x) ← min_{y ≥ x} f(y)
        const long long sR = slope_right();
        if (sR < 0) return false;
        if (sR == 0) return A_ -= swp_[root_], B_ = 0, root_ = 0, true;  // 右が平ら → 全部平ら（値 = 右の無限遠の値）
        if (B_ >= 0) return true;                                        // もともと右上がり
        int a, m, b;
        split_w(root_, -B_, a, m, b);
        const long long p = k_[m];
        A_ += B_ * p + p * sw_[a] - swp_[a];  // f(p)
        const long long rest = B_ + sw_[a] + w_[m];  // p の右の傾き
        B_ = 0;
        if (rest > 0) w_[m] = rest, upd(m), root_ = merge(m, b);
        else root_ = b;
        return true;
    }
    void shift(long long a) {  // f(x) ← f(x − a)
        apply(root_, a);
        A_ -= B_ * a;
    }
    bool slide_min(long long a, long long b) {  // f(x) ← min_{x−b ≤ y ≤ x−a} f(y)
        if (a > b) std::swap(a, b);
        if (!has_min()) return false;
        if (B_ == 0) return apply(root_, b), true;  // 左は平ら（最小が左へ無限に伸びる）。全部右へ b
        int x, m, y;
        const long long need = -B_;
        split_w(root_, need, x, m, y);
        const long long p = k_[m], u = need - sw_[x], rest = w_[m] - u;  // m を、傾き 0 までの u（左）と、残り rest（右）に分ける
        w_[m] = u, upd(m);
        int left = merge(x, m), right = y;
        if (rest > 0) right = merge(newnode(p, rest), y);
        apply(left, a), apply(right, b);
        root_ = merge(left, right);
        A_ -= B_ * a;
        return true;
    }
    long long get_min() const {
        if (!has_min()) return -INF;
        const auto r = argmin_range();
        if (r->first > -INF) return eval(r->first);
        if (r->second < INF) return eval(r->second);
        return A_;  // 定数関数
    }
    std::optional<std::pair<long long, long long>> argmin_range() const {  // 最小になる x の範囲 [lo, hi]
        if (!has_min()) return std::nullopt;
        long long lo = -INF, hi = INF, pos = 0, before = 0, wt = 0;
        if (B_ < 0) find_ge(-B_, pos, before, wt), lo = pos;  // 傾きが初めて 0 以上になる折れ点
        if (slope_right() > 0) find_ge(-B_ + 1, pos, before, wt), hi = pos;  // 傾きが初めて正になる折れ点
        return std::make_pair(lo, hi);
    }
    long long eval(long long x) const {
        long long sw = 0, swp = 0, acc = 0;  // x より小さい折れ点の Σw と Σw·p
        for (int t = root_; t;) {
            const long long key = k_[t] + acc, nacc = acc + tag_[t];
            if (key < x) {
                sw += sw_[l_[t]] + w_[t];
                swp += swp_[l_[t]] + nacc * sw_[l_[t]] + w_[t] * key;
                t = r_[t];
            } else {
                t = l_[t];
            }
            acc = nacc;
        }
        return (long long)((__int128)A_ + (__int128)B_ * x + (__int128)sw * x - swp);
    }
    std::vector<std::pair<long long, long long>> breakpoints() const {  // {位置, 個数}
        std::vector<std::pair<long long, long long>> raw, res;
        collect(root_, 0, raw);
        for (const auto& pr : raw) {
            if (!res.empty() && res.back().first == pr.first) res.back().second += pr.second;
            else res.push_back(pr);
        }
        return res;
    }
    std::vector<std::pair<long long, long long>> slopes() const {  // {位置 x_i, (x_i, x_{i+1}) の傾き}
        auto v = breakpoints();
        long long s = B_;
        for (auto& pr : v) s += pr.second, pr.second = s;
        return v;
    }
    std::vector<std::pair<long long, long long>> legendre() const {  // 凸共役 f*(y) の頂点 {y, f*(y)}
        const auto bp = breakpoints();
        std::vector<std::pair<long long, long long>> res;
        if (bp.empty()) return res.push_back({B_, -A_}), res;  // f = A + B·x → f*(B) = −A（それ以外は +∞）
        long long s = B_, fx = A_ + B_ * bp[0].first;          // fx = f(bp[i].first)
        res.push_back({s, s * bp[0].first - fx});
        for (size_t i = 0; i < bp.size(); ++i) {
            s += bp[i].second;
            res.push_back({s, s * bp[i].first - fx});
            if (i + 1 < bp.size()) fx += s * (bp[i + 1].first - bp[i].first);
        }
        return res;
    }

   private:
    long long A_ = 0, B_ = 0;
    int root_ = 0;
    unsigned long long rs_ = 88172645463325252ULL;
    // treap（0 番は空）。k_ = 位置、w_ = 個数、sw_ = 部分木の Σw、swp_ = 部分木の Σw·位置、tag_ = 子に未反映の位置の加算
    std::vector<long long> k_, w_, sw_, swp_, tag_;
    std::vector<int> l_, r_;
    std::vector<unsigned long long> pr_;
    int newnode(long long key, long long w) {
        rs_ ^= rs_ << 7, rs_ ^= rs_ >> 9;
        k_.push_back(key), w_.push_back(w), sw_.push_back(w), swp_.push_back(w * key), tag_.push_back(0);
        l_.push_back(0), r_.push_back(0), pr_.push_back(rs_);
        return (int)k_.size() - 1;
    }
    void apply(int t, long long d) {  // 部分木の位置を全部 d だけ動かす
        if (!t || d == 0) return;
        k_[t] += d, swp_[t] += d * sw_[t], tag_[t] += d;
    }
    void push(int t) {
        if (tag_[t]) apply(l_[t], tag_[t]), apply(r_[t], tag_[t]), tag_[t] = 0;
    }
    void upd(int t) {
        sw_[t] = sw_[l_[t]] + sw_[r_[t]] + w_[t];
        swp_[t] = swp_[l_[t]] + swp_[r_[t]] + w_[t] * k_[t];
    }
    int merge(int a, int b) {
        if (!a || !b) return a ? a : b;
        if (pr_[a] > pr_[b]) return push(a), r_[a] = merge(r_[a], b), upd(a), a;
        return push(b), l_[b] = merge(a, l_[b]), upd(b), b;
    }
    void split_key(int t, long long x, int& a, int& b) {  // a = 位置 < x、b = 位置 ≥ x
        if (!t) {
            a = b = 0;
            return;
        }
        push(t);
        if (k_[t] < x) {
            int y = 0;
            split_key(r_[t], x, y, b);
            r_[t] = y, upd(t), a = t;
        } else {
            int y = 0;
            split_key(l_[t], x, a, y);
            l_[t] = y, upd(t), b = t;
        }
    }
    // 小さい順に重みを足して初めて need 以上になる折れ点を m に切り出す（a = それより前、b = それより後）。無ければ m = b = 0
    void split_w(int t, long long need, int& a, int& m, int& b) {
        if (!t) {
            a = m = b = 0;
            return;
        }
        push(t);
        const long long sl = sw_[l_[t]];
        if (sl >= need) {
            int y = 0;
            split_w(l_[t], need, a, m, y);
            l_[t] = y, upd(t), b = t;
        } else if (sl + w_[t] < need) {
            int y = 0;
            split_w(r_[t], need - sl - w_[t], y, m, b);
            r_[t] = y, upd(t), a = t;
        } else {
            a = l_[t], b = r_[t], m = t;
            l_[t] = r_[t] = 0, upd(t);
        }
    }
    void insert(long long a, long long w) {
        int x, y;
        split_key(root_, a, x, y);
        root_ = merge(merge(x, newnode(a, w)), y);
    }
    // 重みの累積が初めて need 以上になる折れ点の {位置, その手前までの累積, 個数}
    bool find_ge(long long need, long long& pos, long long& before, long long& wt) const {
        long long acc = 0, cum = 0;
        for (int t = root_; t;) {
            const long long nacc = acc + tag_[t], sl = sw_[l_[t]];
            if (cum + sl >= need) {
                t = l_[t];
            } else if (cum + sl + w_[t] >= need) {
                return pos = k_[t] + acc, before = cum + sl, wt = w_[t], true;
            } else {
                cum += sl + w_[t], t = r_[t];
            }
            acc = nacc;
        }
        return false;
    }
    void collect(int t, long long acc, std::vector<std::pair<long long, long long>>& out) const {
        if (!t) return;
        const long long nacc = acc + tag_[t];
        collect(l_[t], nacc, out);
        out.push_back({k_[t] + acc, w_[t]});
        collect(r_[t], nacc, out);
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace slopex_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define SX_CHECK(...)                                                                                          \
    do {                                                                                                       \
        if (!(__VA_ARGS__)) {                                                                                  \
            std::cerr << "[ds_slope_trick_extra] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";   \
            std::exit(1);                                                                                      \
        }                                                                                                      \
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
static const ll INF = SlopeTrickExtra::INF;

// ---- 愚直 1：整数の点 [−D, D] ごとに値を持つ（範囲の外は端の直線で延長する）----
struct Table {
    static const int D = 1500;
    std::vector<ll> f = std::vector<ll>(2 * D + 1, 0);
    ll ls() const { return f[1] - f[0]; }
    ll rs() const { return f[2 * D] - f[2 * D - 1]; }
    ll get(ll y) const {
        if (y < -D) return f[0] + ls() * (y + D);
        if (y > D) return f[2 * D] + rs() * (y - D);
        return f[y + D];
    }
    ll at(ll x) const { return f[x + D]; }
    ll& at(ll x) { return f[x + D]; }
};

// ---- 愚直 2：折れ点を配列に持ち、操作を素直に書く（座標が大きいときの突き合わせ用）----
struct Model {
    ll A = 0, B = 0;
    std::vector<std::pair<ll, ll>> v;  // (位置, 個数)
    ll sumw() const {
        ll s = 0;
        for (auto& p : v) s += p.second;
        return s;
    }
    ll sR() const { return B + sumw(); }
    ll eval(ll x) const {
        ll s = A + B * x;
        for (auto& p : v) s += p.second * std::max(0LL, x - p.first);
        return s;
    }
    void sort_v() { std::sort(v.begin(), v.end()); }
    void add_x_minus_a(ll a, ll w) {
        if (w > 0) v.push_back({a, w});
    }
    void add_a_minus_x(ll a, ll w) {
        if (w > 0) A += w * a, B -= w, v.push_back({a, w});
    }
    void add_abs(ll a, ll w) {
        if (w > 0) A += w * a, B -= w, v.push_back({a, 2 * w});
    }
    void shift(ll d) {
        for (auto& p : v) p.first += d;
        A -= B * d;
    }
    bool clear_right() {
        if (B > 0) return false;
        if (B == 0) return v.clear(), true;
        if (sR() <= 0) return true;
        sort_v();
        ll cum = B;
        std::vector<std::pair<ll, ll>> nv;
        for (auto& p : v) {
            if (cum + p.second >= 0) {
                nv.push_back({p.first, -cum});
                break;
            }
            cum += p.second, nv.push_back(p);
        }
        v = nv;
        return true;
    }
    bool clear_left() {
        const ll sr = sR();
        if (sr < 0) return false;
        if (sr == 0) {
            ll mx = 0;
            for (auto& p : v) mx = std::max(mx, p.first);
            const ll val = v.empty() ? A : eval(mx);
            A = val, B = 0, v.clear();
            return true;
        }
        if (B >= 0) return true;
        sort_v();
        ll cum = B;
        size_t i = 0;
        for (; i < v.size(); ++i) {
            if (cum + v[i].second >= 0) break;
            cum += v[i].second;
        }
        const ll p = v[i].first, val = eval(p), rest = cum + v[i].second;
        std::vector<std::pair<ll, ll>> nv;
        if (rest > 0) nv.push_back({p, rest});
        for (size_t j = i + 1; j < v.size(); ++j) nv.push_back(v[j]);
        A = val, B = 0, v = nv;
        return true;
    }
    bool slide_min(ll a, ll b) {
        if (a > b) std::swap(a, b);
        if (!(B <= 0 && sR() >= 0)) return false;
        if (B == 0) {
            for (auto& p : v) p.first += b;
            return true;
        }
        sort_v();
        ll cum = B;
        size_t i = 0;
        for (; i < v.size(); ++i) {
            if (cum + v[i].second >= 0) break;
            cum += v[i].second;
        }
        std::vector<std::pair<ll, ll>> nv;
        for (size_t j = 0; j < i; ++j) nv.push_back({v[j].first + a, v[j].second});
        nv.push_back({v[i].first + a, -cum});
        if (cum + v[i].second > 0) nv.push_back({v[i].first + b, cum + v[i].second});
        for (size_t j = i + 1; j < v.size(); ++j) nv.push_back({v[j].first + b, v[j].second});
        A -= B * a;
        v = nv;
        return true;
    }
    std::optional<std::pair<ll, ll>> argmin() {
        if (!(B <= 0 && sR() >= 0)) return std::nullopt;
        sort_v();
        ll lo = -INF, hi = INF;
        ll cum = B;
        if (B < 0)
            for (auto& p : v) {
                cum += p.second;
                if (cum >= 0) {
                    lo = p.first;
                    break;
                }
            }
        cum = B;
        if (sR() > 0)
            for (auto& p : v) {
                cum += p.second;
                if (cum > 0) {
                    hi = p.first;
                    break;
                }
            }
        return std::make_pair(lo, hi);
    }
    std::vector<std::pair<ll, ll>> merged() {
        sort_v();
        std::vector<std::pair<ll, ll>> res;
        for (auto& p : v) {
            if (!res.empty() && res.back().first == p.first) res.back().second += p.second;
            else res.push_back(p);
        }
        return res;
    }
};

// ---- 点と穴のマッチング：人を相異なる穴へ（穴の方が多くてよい）。距離の総和の最小 ----
static ll matching_slope(std::vector<ll> persons, std::vector<ll> holes, ll M) {
    std::vector<std::pair<ll, int>> ev;  // 種類 0 = 人、1 = 穴
    for (ll p : persons) ev.push_back({p, 0});
    for (ll h : holes) ev.push_back({h, 1});
    std::sort(ev.begin(), ev.end());
    SlopeTrickExtra f;
    f.add_abs(0, M);  // 最初の k（人 − 使った穴）は 0 のはず。0 でなければ 1 あたり M の罰金
    ll prev = ev.empty() ? 0 : ev[0].first;
    for (auto& e : ev) {
        f.add_abs(0, e.first - prev);  // 次の点までの間、|k| 人（または穴）が距離を進む
        prev = e.first;
        if (e.second == 0) f.shift(1);        // 人が来て k + 1
        else (void)f.slide_min(-1, 0);        // 穴は使わない（k のまま）か使う（k − 1）
    }
    return f.eval(0);
}
static ll matching_brute(std::vector<ll> p, std::vector<ll> h) {
    std::sort(p.begin(), p.end()), std::sort(h.begin(), h.end());
    const int n = (int)p.size(), m = (int)h.size();
    std::vector<std::vector<ll>> dp(n + 1, std::vector<ll>(m + 1, (ll)1e18));
    for (int j = 0; j <= m; ++j) dp[0][j] = 0;
    for (int i = 1; i <= n; ++i)
        for (int j = 1; j <= m; ++j) dp[i][j] = std::min(dp[i][j - 1], dp[i - 1][j - 1] + std::abs(p[i - 1] - h[j - 1]));
    return dp[n][m];
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    const int D = Table::D, W = 300;

    // ---- 整数の点ごとに値を持つ愚直解との突き合わせ ----
    for (int it = 0; it < 250 * TEST_SCALE; ++it) {
        SlopeTrickExtra st;
        Table tb;
        const int ops = (int)rnd(rng, 1, 20);
        for (int t = 0; t < ops; ++t) {
            const int k = (int)rnd(rng, 0, 9);
            const ll a = rnd(rng, -10, 10), w = rnd(rng, 0, 4), c = rnd(rng, -3, 3);
            const Table old = tb;
            const ll ls = old.ls(), rs = old.rs();
            if (k == 0) {
                st.add_all(a);
                for (auto& v : tb.f) v += a;
            } else if (k == 1) {
                st.add_linear(c);
                for (int x = -D; x <= D; ++x) tb.at(x) += c * x;
            } else if (k == 2) {
                st.add_x_minus_a(a, w);
                for (int x = -D; x <= D; ++x) tb.at(x) += w * std::max(0LL, x - a);
            } else if (k == 3) {
                st.add_a_minus_x(a, w);
                for (int x = -D; x <= D; ++x) tb.at(x) += w * std::max(0LL, a - x);
            } else if (k == 4) {
                st.add_abs(a, w);
                for (int x = -D; x <= D; ++x) tb.at(x) += w * std::abs(x - a);
            } else if (k == 5) {
                const bool ok = st.clear_right();
                SX_CHECK(ok == (ls <= 0));
                if (ok)
                    for (int x = -D + 1; x <= D; ++x) tb.at(x) = std::min(tb.at(x), tb.at(x - 1));
            } else if (k == 6) {
                const bool ok = st.clear_left();
                SX_CHECK(ok == (rs >= 0));
                if (ok)
                    for (int x = D - 1; x >= -D; --x) tb.at(x) = std::min(tb.at(x), tb.at(x + 1));
            } else if (k == 7) {
                st.shift(a);
                for (int x = -D; x <= D; ++x) tb.at(x) = old.get(x - a);
            } else {
                const ll b = a + rnd(rng, 0, 5);
                const bool ok = rnd(rng, 0, 3) ? st.slide_min(a, b) : st.slide_min(b, a);
                SX_CHECK(ok == (ls <= 0 && rs >= 0));
                if (ok)
                    for (int x = -D; x <= D; ++x) {
                        ll m = INF;
                        for (ll y = x - b; y <= x - a; ++y) m = std::min(m, old.get(y));
                        tb.at(x) = m;
                    }
            }
            // 比べる
            const ll nls = tb.ls(), nrs = tb.rs();
            SX_CHECK(st.slope_left() == nls && st.slope_right() == nrs);
            const bool hm = nls <= 0 && nrs >= 0;
            SX_CHECK(st.has_min() == hm);
            if (hm) {
                const ll mn = *std::min_element(tb.f.begin(), tb.f.end());
                ll lo = -INF, hi = INF;
                if (tb.at(-D) != mn) {
                    for (int x = -D; x <= D; ++x)
                        if (tb.at(x) == mn) {
                            lo = x;
                            break;
                        }
                }
                if (tb.at(D) != mn) {
                    for (int x = D; x >= -D; --x)
                        if (tb.at(x) == mn) {
                            hi = x;
                            break;
                        }
                }
                SX_CHECK(st.get_min() == mn);
                SX_CHECK(st.argmin_range() == std::make_optional(std::make_pair(lo, hi)));
            } else {
                SX_CHECK(st.get_min() == -INF && !st.argmin_range());
            }
            for (int x = -W; x <= W; x += 7) SX_CHECK(st.eval(x) == tb.at(x));
            SX_CHECK(st.eval(-W + 1) == tb.at(-W + 1) && st.eval(W) == tb.at(W));
            // 折れ点・傾きの列
            std::vector<std::pair<ll, ll>> bp, sl;
            ll cur = nls;
            for (int x = -D; x < D; ++x) {
                const ll s = tb.at(x + 1) - tb.at(x);
                if (s != cur) bp.push_back({x, s - cur}), cur = s, sl.push_back({x, s});
            }
            SX_CHECK(st.breakpoints() == bp);
            SX_CHECK(st.slopes() == sl);
            cases += 8;
        }
        // 凸共役：頂点の間を線形補間した値が max_x (x·y − f(x)) と一致するか
        if (it % 8 == 0) {
            const auto vt = st.legendre();
            SX_CHECK(!vt.empty() && vt.front().first == tb.ls() && vt.back().first == tb.rs());
            for (size_t i = 1; i < vt.size(); ++i) SX_CHECK(vt[i].first > vt[i - 1].first);
            size_t seg = 0;
            for (ll y = tb.ls(); y <= tb.rs(); ++y) {
                ll best = -INF;
                for (int x = -D; x <= D; ++x) best = std::max(best, (ll)x * y + -tb.at(x));
                while (seg + 1 < vt.size() && vt[seg + 1].first < y) ++seg;
                ll got;
                if (vt.size() == 1) {
                    got = vt[0].second;
                } else {
                    const ll dy = vt[seg + 1].first - vt[seg].first, dg = vt[seg + 1].second - vt[seg].second;
                    SX_CHECK(dg % dy == 0);
                    got = vt[seg].second + dg / dy * (y - vt[seg].first);
                }
                SX_CHECK(got == best);
                ++cases;
            }
        }
    }

    // ---- 折れ点の配列の愚直解との突き合わせ（座標が大きい・個数が大きい）----
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        SlopeTrickExtra st;
        Model md;
        const ll R = it % 3 == 0 ? 1000000000LL : 50, WM = it % 2 ? 1000 : 3;
        const int ops = (int)rnd(rng, 1, 60);
        for (int t = 0; t < ops; ++t) {
            const int k = (int)rnd(rng, 0, 9);
            const ll a = rnd(rng, -R, R), w = rnd(rng, 0, WM), c = rnd(rng, -WM, WM);
            if (k == 0) {
                st.add_all(a), md.A += a;
            } else if (k == 1) {
                st.add_linear(c), md.B += c;
            } else if (k == 2) {
                st.add_x_minus_a(a, w), md.add_x_minus_a(a, w);
            } else if (k == 3) {
                st.add_a_minus_x(a, w), md.add_a_minus_x(a, w);
            } else if (k == 4 || k == 9) {
                st.add_abs(a, w), md.add_abs(a, w);
            } else if (k == 5) {
                SX_CHECK(st.clear_right() == md.clear_right());
            } else if (k == 6) {
                SX_CHECK(st.clear_left() == md.clear_left());
            } else if (k == 7) {
                st.shift(a / 10), md.shift(a / 10);
            } else {
                const ll b = a / 10 + rnd(rng, 0, R / 10);
                SX_CHECK(st.slide_min(a / 10, b) == md.slide_min(a / 10, b));
            }
            SX_CHECK(st.slope_left() == md.B && st.slope_right() == md.sR());
            SX_CHECK(st.breakpoints() == md.merged());
            SX_CHECK(st.argmin_range() == md.argmin());
            for (int q = 0; q < 4; ++q) {
                const ll x = rnd(rng, -3 * R, 3 * R);
                SX_CHECK(st.eval(x) == md.eval(x));
            }
            for (auto& p : md.merged()) SX_CHECK(st.eval(p.first) == md.eval(p.first) && st.eval(p.first + 1) == md.eval(p.first + 1));
            if (st.has_min()) {
                const auto r = *md.argmin();
                const ll want = r.first > -INF ? md.eval(r.first) : (r.second < INF ? md.eval(r.second) : md.A);
                SX_CHECK(st.get_min() == want);
            } else {
                SX_CHECK(st.get_min() == -INF);
            }
            cases += 7;
        }
    }

    // ---- 点と穴のマッチング（slide_min・shift・重み付き add_abs の組み合わせ）----
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 7), m = n + (int)rnd(rng, 0, 4);
        std::vector<ll> p(n), h(m);
        const ll R = it % 4 == 0 ? 1000000 : 15;
        for (auto& v : p) v = rnd(rng, 0, R);
        for (auto& v : h) v = rnd(rng, 0, R);
        if (it % 11 == 0) std::fill(h.begin(), h.end(), 3), std::fill(p.begin(), p.end(), 3);
        SX_CHECK(matching_slope(p, h, 1000000000000LL) == matching_brute(p, h));
        ++cases;
    }
    std::cout << "[ds_slope_trick_extra] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_slope_trick_extra] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    ll chk = 0;
    {  // 重み付きの単調化（累積 min と add_abs）
        const auto t0 = std::chrono::steady_clock::now();
        SlopeTrickExtra st;
        for (int i = 0; i < N; ++i) st.add_abs(rnd(rng, -1000000000, 1000000000), rnd(rng, 1, 1000)), (void)st.clear_right();
        chk += st.get_min() % 1000;
        std::cout << "[ds_slope_trick_extra] benchmark: add_abs（重み付き）と clear_right を " << N << " 回ずつ " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
    {  // 1 秒で ±1 動ける DP（add_abs・slide_min・add_linear・eval）
        const auto t0 = std::chrono::steady_clock::now();
        SlopeTrickExtra st;
        for (int i = 0; i < N; ++i) {
            st.add_abs(rnd(rng, -1000000000, 1000000000), rnd(rng, 1, 1000));
            st.add_linear(rnd(rng, -1, 1));
            st.shift(rnd(rng, -3, 3));
            (void)st.slide_min(-1, 1);
            chk += st.eval(rnd(rng, -1000000000, 1000000000)) % 1000;
        }
        chk += st.get_min() % 1000;
        std::cout << "[ds_slope_trick_extra] benchmark: add_abs・add_linear・shift・slide_min・eval を " << N << " 回ずつ " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
        const auto t1 = std::chrono::steady_clock::now();
        chk += (ll)st.breakpoints().size() + (ll)st.slopes().size() + st.legendre().back().second % 1000;
        std::cout << "[ds_slope_trick_extra] benchmark: breakpoints・slopes・legendre（折れ点 " << st.breakpoints().size() << " 個）" << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
    }
    {  // 点と穴のマッチング（人 n 人・穴 n 個）
        const int n = TEST_SCALE == 1 ? 10000 : 100000;
        std::vector<ll> p(n), h(n);
        for (auto& v : p) v = rnd(rng, 0, 1000000);
        for (auto& v : h) v = rnd(rng, 0, 1000000);
        const auto t0 = std::chrono::steady_clock::now();
        chk += matching_slope(p, h, 1000000000000LL) % 1000;
        std::cout << "[ds_slope_trick_extra] benchmark: 点と穴のマッチング n = " << n << " " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
}

}  // namespace slopex_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace slopex_demo {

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
#define SHOW(expr, comment) slopex_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    slopex_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("Slope trick 拡張版（ds_slope_trick_extra） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  SlopeTrickExtra st: add_all / add_linear / add_x_minus_a / add_a_minus_x / add_abs（重み w 付き）\n"
              << "                      clear_right / clear_left / shift / slide_min\n"
              << "                      has_min / get_min / argmin_range / eval / slope_left / slope_right / breakpoints / slopes / legendre\n";

    api("【1】 add_abs(a, w) / get_min() / argmin_range() / eval(x)", "void / long long / optional<pair> / long long", "f(x) += w·|x − a| / 最小値 / 最小になる x の範囲 / f(x)", "O(log N)");
    RUN(SlopeTrickExtra st);
    RUN(st.add_abs(1, 2); st.add_abs(5, 1); st.add_abs(3, 3));
    SHOW(st.get_min(), "重み 2・1・3 の |x − 1|・|x − 5|・|x − 3|。x = 3 で 4 + 2 + 0");
    SHOW(st.argmin_range(), "重み付き中央値は 3");
    SHOW(st.eval(0), "f(0) = 2·1 + 1·5 + 3·3");
    SHOW(st.breakpoints(), "折れ点 {位置, 個数}（add_abs は 2w 個ずつ）");

    api("【2】 add_linear(c) / add_x_minus_a(a, w) / add_a_minus_x(a, w)", "void", "f(x) += c·x（無限遠の傾きが変わる）/ w·max(0, x − a) / w·max(0, a − x)", "O(1) / O(log N)");
    RUN(SlopeTrickExtra g);
    RUN(g.add_x_minus_a(2, 3));
    RUN(g.add_a_minus_x(-1, 1));
    SHOW(g.slopes(), "傾きの列 {位置, 右の傾き}");
    SHOW(g.slope_left(), "左の無限遠の傾き（−1）");
    SHOW(g.slope_right(), "右の無限遠の傾き（3）");
    RUN(g.add_linear(2));
    SHOW(g.slope_left(), "c = 2 を足すと全部の傾きが 2 増える");
    SHOW(g.slopes(), "");
    SHOW(g.has_min(), "左の傾きが正になったので下に無限（最小が無い）");
    SHOW(g.get_min(), "最小が無いときは −INF");
    SHOW(g.argmin_range(), "最小が無いので nullopt");

    api("【3】 clear_right() / clear_left()", "bool", "f(x) ← min_{y ≤ x} f(y)（累積 min）/ min_{y ≥ x} f(y)。最小が無いとき false で変更なし", "O(log N)");
    {
        // 重み付きの「広義単調増加にする Σ w_i |a_i − b_i| の最小」：dp_i(x) = min_{y ≤ x} dp_{i−1}(y) + w_i |x − a_i|
        const std::vector<long long> a = {3, 1, 4, 1, 5}, w = {1, 5, 1, 2, 1};
        SlopeTrickExtra t;
        for (size_t i = 0; i < a.size(); ++i) (void)t.clear_right(), t.add_abs(a[i], w[i]);
        note("a = " + to_s(a) + "、重み w = " + to_s(w) + " → 広義単調増加にする最小コスト " + to_s(t.get_min()));
    }
    RUN(SlopeTrickExtra h);
    RUN(h.add_abs(2, 1); h.add_abs(6, 1));
    RUN(bool ok = h.clear_right());
    SHOW(ok, "右の無限遠が平らになる");
    SHOW(h.slope_right(), "右は傾き 0");
    SHOW(h.eval(100), "f(100) = 最小値のまま");

    api("【4】 shift(a) / slide_min(a, b)", "void / bool", "f(x) ← f(x − a) / f(x) ← min_{x−b ≤ y ≤ x−a} f(y)（1 歩で a〜b 動ける）", "O(1) / O(log N)");
    RUN(SlopeTrickExtra s);
    RUN(s.add_abs(0, 2));
    RUN(s.slide_min(-1, 1));
    SHOW(s.argmin_range(), "最小の範囲が [−1, 1] に広がる");
    RUN(s.add_abs(5, 2));
    SHOW(s.get_min(), "1 まで動いて 2·|1 − 5| = 8");
    RUN(s.shift(10));
    SHOW(s.argmin_range(), "全体が右へ 10");

    api("【5】 legendre()：凸共役 f*(y) = max_x (x·y − f(x))", "vector<pair>", "頂点 {y, f*(y)}（頂点の間は線形補間。定義域は [slope_left, slope_right]、外は +∞）", "O(N)");
    RUN(SlopeTrickExtra c);
    RUN(c.add_abs(2, 1); c.add_abs(5, 1));
    SHOW(c.legendre(), "f(x) = |x − 2| + |x − 5|。傾き −2 〜 2 で f*(−2) = −7 など");

    api("【6】 点と穴のマッチング：人を相異なる穴へ（穴のほうが多い）。距離の総和の最小", "long long", "位置順に見て k = （人の数 − 使った穴の数）の関数 f(k) を持つ。人は shift(1)、穴は slide_min(−1, 0)、次の点までの距離 d は add_abs(0, d)", "O(N log N)");
    {
        const std::vector<long long> people = {1, 6, 10}, holes = {0, 4, 7, 12, 20};
        std::vector<std::pair<long long, int>> ev;  // 種類 0 = 人、1 = 穴
        for (long long x : people) ev.push_back({x, 0});
        for (long long x : holes) ev.push_back({x, 1});
        std::sort(ev.begin(), ev.end());
        SlopeTrickExtra f;
        f.add_abs(0, 1000000000000LL);  // 最初は k = 0（外れたら 1 あたり 10^12 の罰金）
        long long prev = ev[0].first;
        for (auto& e : ev) {
            f.add_abs(0, e.first - prev), prev = e.first;
            if (e.second == 0) f.shift(1);
            else (void)f.slide_min(-1, 0);
        }
        note("人 " + to_s(people) + "、穴 " + to_s(holes) + " → 最小の距離の総和 " + to_s(f.eval(0)) + "（最後は k = 0 の値）");
        note("手で確かめる: 1→0（1）、6→7（1）、10→12（2）で合計 4");
    }
}

}  // namespace slopex_demo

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
    slopex_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    slopex_test::benchmark();    // 速度計測
    slopex_demo::demo();         // 使い方デモ
    return 0;
}
