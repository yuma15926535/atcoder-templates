// =============================================================================
//  K-D 木（2 次元の点：最近傍・矩形内の個数/和/最小・列挙・重みの更新・矩形内の一括加算）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  座標 (x, y)・重み w を持つ N 個の点を、静的な K-D 木（中央値で交互に分ける。各ノードは部分木の外接矩形を持つ）にしておく。
//  点の追加・削除はできない（重みの更新と矩形内への一括加算はできる）。点には 0 〜 N−1 の番号（入力順）が付く
//    例: 「最も近い点との距離」「矩形内の点の個数・重みの和・最小」「平面上の点への区間加算」
//        （オフラインで分割統治・平面走査が使えるなら BIT・セグ木のほうが速い。K-D 木は強制オンラインや点への加算に使う）
//
//  機能一覧（座標・重みは long long。矩形は半開区間 [x1, x2) × [y1, y2)）                             計算量
//    KdTree2D kd(xs, ys, ws)             点 i = (xs[i], ys[i]) 重み ws[i]（ws を省略すると全部 0）            O(N log N)
//    kd.size()                           点の数                                                          O(1)
//    kd.nearest(qx, qy)                  {最も近い点の番号, その二乗距離}（同じ距離が複数あればどれか。点が無ければ {−1, LLONG_MAX}） O(√N) 程度（ならし・平均 O(log N)）
//    kd.nearest_other(i)                 点 i 自身を除いて最も近い点 {番号, 二乗距離}（他に点が無ければ {−1, LLONG_MAX}）  同上
//    kd.count(x1, x2, y1, y2)            矩形内の点の個数                                                O(√N)
//    kd.sum(x1, x2, y1, y2)              矩形内の重みの和                                                O(√N)
//    kd.min_weight(x1, x2, y1, y2)       矩形内の重みの最小（点が無ければ LLONG_MAX）                      O(√N)
//    kd.enumerate(x1, x2, y1, y2)        矩形内の点の番号の列（順不同）                                   O(√N + 出力数)
//    kd.get(i)                           点 i の現在の重み                                               O(log N)
//    kd.set(i, w)                        点 i の重みを w にする                                          O(log N)
//    kd.add(x1, x2, y1, y2, w)           矩形内の全点の重みに w を足す（遅延）                              O(√N)
//
//  注意: 二乗距離がオーバーフローしないよう、点と問い合わせの座標は絶対値 10^9 程度まで（距離の二乗は最大 8×10^18）。
//        矩形の端は何でもよい（x1 ≥ x2 や y1 ≥ y2 は空）。重みの和は long long（あふれない範囲で）
//  速さの目安: N = 2×10^5 で構築 約 0.1 秒、nearest 2×10^5 回 約 0.3 秒、sum・min_weight・count を 10^5 回ずつ（一辺が最大 座標範囲の 1/4 の矩形）約 2.8 秒、add 10^5 回 約 1.8 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    kd_test::random_test()  … 全点を総当たりする愚直解との突き合わせ
//    kd_test::benchmark()    … 速度計測
//    kd_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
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
class KdTree2D {
   public:
    KdTree2D() = default;
    KdTree2D(const std::vector<long long>& xs, const std::vector<long long>& ys, const std::vector<long long>& ws = {}) {
        const int n = (int)xs.size();
        nodes_.resize(n);
        pos_.assign(n, 0);
        for (int i = 0; i < n; ++i) {
            Node& nd = nodes_[i];
            nd.x = xs[i], nd.y = ys[i];
            nd.w = nd.sum = nd.mn = ws.empty() ? 0 : ws[i];
            nd.lz = 0;
            nd.id = i;
            nd.axis = 0;
        }
        build(0, n);
        for (int i = 0; i < n; ++i) pos_[nodes_[i].id] = i;
    }
    int size() const { return (int)nodes_.size(); }
    // 最も近い点 {番号, 二乗距離}。点が無ければ {−1, LLONG_MAX}
    std::pair<int, long long> nearest(long long qx, long long qy) const { return nearest_impl(qx, qy, -1); }
    // 点 i 自身を除いて最も近い点
    std::pair<int, long long> nearest_other(int i) const {
        const Node& nd = nodes_[pos_[i]];
        return nearest_impl(nd.x, nd.y, i);
    }
    int count(long long x1, long long x2, long long y1, long long y2) const {
        Agg g = query(x1, x2, y1, y2);
        return (int)g.cnt;
    }
    long long sum(long long x1, long long x2, long long y1, long long y2) const { return query(x1, x2, y1, y2).sum; }
    long long min_weight(long long x1, long long x2, long long y1, long long y2) const { return query(x1, x2, y1, y2).mn; }
    std::vector<int> enumerate(long long x1, long long x2, long long y1, long long y2) const {
        std::vector<int> res;
        if (x1 >= x2 || y1 >= y2 || nodes_.empty()) return res;
        Rect q{x1, x2, y1, y2};
        collect(0, (int)nodes_.size(), q, res);
        return res;
    }
    long long get(int i) const {
        const int p = pos_[i];
        int l = 0, r = (int)nodes_.size();
        long long add = 0;
        for (;;) {
            const int m = (l + r) >> 1;
            if (m == p) return nodes_[m].w + add;
            add += nodes_[m].lz;
            if (p < m) r = m;
            else l = m + 1;
        }
    }
    void set(int i, long long w) {
        const int p = pos_[i];
        int pl[64], pr[64], depth = 0;
        int l = 0, r = (int)nodes_.size();
        for (;;) {
            const int m = (l + r) >> 1;
            push(m, l, r);
            if (m == p) {
                nodes_[m].w = w;
                pull(m, l, r);
                break;
            }
            pl[depth] = l, pr[depth] = r, ++depth;
            if (p < m) r = m;
            else l = m + 1;
        }
        while (depth-- > 0) pull((pl[depth] + pr[depth]) >> 1, pl[depth], pr[depth]);
    }
    void add(long long x1, long long x2, long long y1, long long y2, long long w) {
        if (x1 >= x2 || y1 >= y2 || nodes_.empty()) return;
        add_rec(0, (int)nodes_.size(), Rect{x1, x2, y1, y2}, w);
    }

   private:
    struct Node {
        long long mnx, mxx, mny, mxy;  // 部分木の外接矩形（閉区間）
        long long x, y;                // このノードの点
        long long w, sum, mn, lz;      // w: 自分の重み / sum, mn: 部分木の和・最小 / lz: 子の部分木に残っている加算
        int id, axis;                  // 元の番号 / 分けた軸（0: x, 1: y）
    };
    struct Rect {
        long long x1, x2, y1, y2;
    };
    struct Agg {
        long long cnt = 0, sum = 0, mn = LLONG_MAX;
    };
    std::vector<Node> nodes_;  // 区間 [l, r) の根は位置 (l + r) / 2 に置く（子へのポインタが要らない）
    std::vector<int> pos_;
    static bool inside_rect(const Rect& q, long long x, long long y) { return q.x1 <= x && x < q.x2 && q.y1 <= y && y < q.y2; }
    void apply(int i, long long v, int cnt) {
        Node& nd = nodes_[i];
        nd.w += v, nd.sum += v * cnt, nd.mn += v, nd.lz += v;
    }
    void push(int m, int l, int r) {
        Node& nd = nodes_[m];
        if (nd.lz == 0) return;
        if (m > l) apply((l + m) >> 1, nd.lz, m - l);
        if (m + 1 < r) apply((m + 1 + r) >> 1, nd.lz, r - m - 1);
        nd.lz = 0;
    }
    void pull(int m, int l, int r) {
        Node& nd = nodes_[m];
        nd.sum = nd.mn = nd.w;
        if (m > l) {
            const Node& c = nodes_[(l + m) >> 1];
            nd.sum += c.sum, nd.mn = std::min(nd.mn, c.mn);
        }
        if (m + 1 < r) {
            const Node& c = nodes_[(m + 1 + r) >> 1];
            nd.sum += c.sum, nd.mn = std::min(nd.mn, c.mn);
        }
    }
    void build(int l, int r) {
        if (l >= r) return;
        long long mnx = LLONG_MAX, mxx = LLONG_MIN, mny = LLONG_MAX, mxy = LLONG_MIN;
        for (int i = l; i < r; ++i) {
            mnx = std::min(mnx, nodes_[i].x), mxx = std::max(mxx, nodes_[i].x);
            mny = std::min(mny, nodes_[i].y), mxy = std::max(mxy, nodes_[i].y);
        }
        const int m = (l + r) >> 1;
        const int axis = (mxx - mnx >= mxy - mny) ? 0 : 1;  // 広がりが大きい軸で分ける
        if (axis == 0) std::nth_element(nodes_.begin() + l, nodes_.begin() + m, nodes_.begin() + r, [](const Node& a, const Node& b) { return a.x < b.x; });
        else std::nth_element(nodes_.begin() + l, nodes_.begin() + m, nodes_.begin() + r, [](const Node& a, const Node& b) { return a.y < b.y; });
        nodes_[m].mnx = mnx, nodes_[m].mxx = mxx, nodes_[m].mny = mny, nodes_[m].mxy = mxy;
        nodes_[m].axis = axis;
        build(l, m);
        build(m + 1, r);
        pull(m, l, r);
    }
    std::pair<int, long long> nearest_impl(long long qx, long long qy, int excl) const {
        std::pair<int, long long> best{-1, LLONG_MAX};
        if (!nodes_.empty()) nn(0, (int)nodes_.size(), qx, qy, excl, best);
        return best;
    }
    void nn(int l, int r, long long qx, long long qy, int excl, std::pair<int, long long>& best) const {
        const int m = (l + r) >> 1;
        const Node& nd = nodes_[m];
        const long long dx = std::max(std::max(nd.mnx - qx, qx - nd.mxx), 0LL);
        const long long dy = std::max(std::max(nd.mny - qy, qy - nd.mxy), 0LL);
        if (dx * dx + dy * dy >= best.second) return;  // 外接矩形までの距離が今の最良以上なら見ない
        if (nd.id != excl) {
            const long long ex = nd.x - qx, ey = nd.y - qy;
            const long long d = ex * ex + ey * ey;
            if (d < best.second) best = {nd.id, d};
        }
        const bool left_first = nd.axis == 0 ? qx < nd.x : qy < nd.y;
        if (left_first) {
            if (m > l) nn(l, m, qx, qy, excl, best);
            if (m + 1 < r) nn(m + 1, r, qx, qy, excl, best);
        } else {
            if (m + 1 < r) nn(m + 1, r, qx, qy, excl, best);
            if (m > l) nn(l, m, qx, qy, excl, best);
        }
    }
    Agg query(long long x1, long long x2, long long y1, long long y2) const {
        Agg g;
        if (x1 >= x2 || y1 >= y2 || nodes_.empty()) return g;
        query_rec(0, (int)nodes_.size(), 0, Rect{x1, x2, y1, y2}, g);
        return g;
    }
    // add: 祖先に残っている加算の合計（まだこの部分木の値には入っていない）
    void query_rec(int l, int r, long long add, const Rect& q, Agg& g) const {
        const int m = (l + r) >> 1;
        const Node& nd = nodes_[m];
        if (nd.mxx < q.x1 || nd.mnx >= q.x2 || nd.mxy < q.y1 || nd.mny >= q.y2) return;
        if (nd.mnx >= q.x1 && nd.mxx < q.x2 && nd.mny >= q.y1 && nd.mxy < q.y2) {
            g.cnt += r - l, g.sum += nd.sum + add * (r - l), g.mn = std::min(g.mn, nd.mn + add);
            return;
        }
        if (inside_rect(q, nd.x, nd.y)) g.cnt += 1, g.sum += nd.w + add, g.mn = std::min(g.mn, nd.w + add);
        add += nd.lz;
        if (m > l) query_rec(l, m, add, q, g);
        if (m + 1 < r) query_rec(m + 1, r, add, q, g);
    }
    void collect(int l, int r, const Rect& q, std::vector<int>& res) const {
        const int m = (l + r) >> 1;
        const Node& nd = nodes_[m];
        if (nd.mxx < q.x1 || nd.mnx >= q.x2 || nd.mxy < q.y1 || nd.mny >= q.y2) return;
        if (nd.mnx >= q.x1 && nd.mxx < q.x2 && nd.mny >= q.y1 && nd.mxy < q.y2) {
            for (int i = l; i < r; ++i) res.push_back(nodes_[i].id);
            return;
        }
        if (inside_rect(q, nd.x, nd.y)) res.push_back(nd.id);
        if (m > l) collect(l, m, q, res);
        if (m + 1 < r) collect(m + 1, r, q, res);
    }
    void add_rec(int l, int r, const Rect& q, long long v) {
        const int m = (l + r) >> 1;
        Node& nd = nodes_[m];
        if (nd.mxx < q.x1 || nd.mnx >= q.x2 || nd.mxy < q.y1 || nd.mny >= q.y2) return;
        if (nd.mnx >= q.x1 && nd.mxx < q.x2 && nd.mny >= q.y1 && nd.mxy < q.y2) {
            apply(m, v, r - l);
            return;
        }
        push(m, l, r);
        if (inside_rect(q, nd.x, nd.y)) nd.w += v;
        if (m > l) add_rec(l, m, q, v);
        if (m + 1 < r) add_rec(m + 1, r, q, v);
        pull(m, l, r);
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace kd_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define KD_CHECK(...)                                                                                \
    do {                                                                                             \
        if (!(__VA_ARGS__)) {                                                                        \
            std::cerr << "[ds_kd_tree] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";    \
            std::exit(1);                                                                            \
        }                                                                                            \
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

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;
    // 空の木
    {
        KdTree2D e(std::vector<ll>{}, std::vector<ll>{});
        KD_CHECK(e.size() == 0);
        KD_CHECK(e.nearest(1, 2) == std::make_pair(-1, LLONG_MAX));
        KD_CHECK(e.count(-5, 5, -5, 5) == 0 && e.sum(-5, 5, -5, 5) == 0 && e.min_weight(-5, 5, -5, 5) == LLONG_MAX);
        KD_CHECK(e.enumerate(-5, 5, -5, 5).empty());
        e.add(-5, 5, -5, 5, 3);
        ++cases;
    }
    for (int it = 0; it < 250 * TEST_SCALE; ++it) {
        // 座標の範囲: 小さい（重複あり）/ 大きい（±10^9）/ 一直線
        const int mode = it % 5;
        const ll R = mode == 0 ? 3 : mode == 1 ? 8 : mode == 2 ? 1000000000 : 30;
        const int n = (int)rnd(rng, 1, mode == 3 ? 1 : 40);
        std::vector<ll> xs(n), ys(n), ws(n);
        for (int i = 0; i < n; ++i) {
            xs[i] = rnd(rng, -R, R);
            ys[i] = mode == 4 ? 7 : rnd(rng, -R, R);  // mode 4: y が全部同じ
            ws[i] = rnd(rng, -20, 20);
        }
        const bool no_w = it % 7 == 0;
        KdTree2D kd = no_w ? KdTree2D(xs, ys) : KdTree2D(xs, ys, ws);
        if (no_w) std::fill(ws.begin(), ws.end(), 0);
        KD_CHECK(kd.size() == n);
        for (int step = 0; step < 14; ++step) {
            const int k = (int)rnd(rng, 0, 5);
            auto rr = [&]() { return rnd(rng, -R - 2, R + 2); };
            ll x1 = rr(), x2 = rr(), y1 = rr(), y2 = rr();
            if (rng() % 8 != 0) {  // たいていは x1 < x2, y1 < y2 にする（逆順も少し混ぜる）
                if (x1 > x2) std::swap(x1, x2);
                if (y1 > y2) std::swap(y1, y2);
            }
            if (rng() % 20 == 0) x1 = -4000000000000000000LL, x2 = 4000000000000000000LL;
            if (k == 0) {  // 最近傍
                const ll qx = rnd(rng, -R, R), qy = rnd(rng, -R, R);
                ll bd = LLONG_MAX;
                for (int i = 0; i < n; ++i) bd = std::min(bd, (xs[i] - qx) * (xs[i] - qx) + (ys[i] - qy) * (ys[i] - qy));
                const auto [id, d] = kd.nearest(qx, qy);
                KD_CHECK(d == bd && id >= 0 && id < n);
                KD_CHECK((xs[id] - qx) * (xs[id] - qx) + (ys[id] - qy) * (ys[id] - qy) == d);
                // 点 i 自身を除く
                const int s = (int)rnd(rng, 0, n - 1);
                ll bd2 = LLONG_MAX;
                for (int i = 0; i < n; ++i)
                    if (i != s) bd2 = std::min(bd2, (xs[i] - xs[s]) * (xs[i] - xs[s]) + (ys[i] - ys[s]) * (ys[i] - ys[s]));
                const auto [id2, d2] = kd.nearest_other(s);
                KD_CHECK(d2 == bd2);
                if (n == 1) KD_CHECK(id2 == -1);
                else KD_CHECK(id2 >= 0 && id2 < n && id2 != s && (xs[id2] - xs[s]) * (xs[id2] - xs[s]) + (ys[id2] - ys[s]) * (ys[id2] - ys[s]) == d2);
                cases += 2;
            } else if (k == 1) {  // 矩形の問い合わせ全部
                int c = 0;
                ll sm = 0, mn = LLONG_MAX;
                std::vector<int> ids;
                for (int i = 0; i < n; ++i)
                    if (x1 <= xs[i] && xs[i] < x2 && y1 <= ys[i] && ys[i] < y2) ++c, sm += ws[i], mn = std::min(mn, ws[i]), ids.push_back(i);
                KD_CHECK(kd.count(x1, x2, y1, y2) == c);
                KD_CHECK(kd.sum(x1, x2, y1, y2) == sm);
                KD_CHECK(kd.min_weight(x1, x2, y1, y2) == mn);
                auto got = kd.enumerate(x1, x2, y1, y2);
                std::sort(got.begin(), got.end());
                KD_CHECK(got == ids);
                cases += 4;
            } else if (k == 2 || k == 3) {  // 矩形に加算
                const ll v = rnd(rng, -10, 10);
                kd.add(x1, x2, y1, y2, v);
                for (int i = 0; i < n; ++i)
                    if (x1 <= xs[i] && xs[i] < x2 && y1 <= ys[i] && ys[i] < y2) ws[i] += v;
                ++cases;
            } else if (k == 4) {  // 1 点の更新
                const int i = (int)rnd(rng, 0, n - 1);
                const ll w = rnd(rng, -30, 30);
                kd.set(i, w);
                ws[i] = w;
                ++cases;
            } else {  // 全点の get と、全体の和・最小
                for (int i = 0; i < n; ++i) KD_CHECK(kd.get(i) == ws[i]);
                ll sm = 0, mn = LLONG_MAX;
                for (ll w : ws) sm += w, mn = std::min(mn, w);
                KD_CHECK(kd.sum(-4000000000000000000LL, 4000000000000000000LL, -4000000000000000000LL, 4000000000000000000LL) == sm);
                KD_CHECK(kd.min_weight(-4000000000000000000LL, 4000000000000000000LL, -4000000000000000000LL, 4000000000000000000LL) == mn);
                cases += n + 2;
            }
        }
    }
    std::cout << "[ds_kd_tree] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[ds_kd_tree] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 5000 : 200000;
    const ll C = 1000000000;
    std::vector<ll> xs(N), ys(N), ws(N);
    for (int i = 0; i < N; ++i) xs[i] = rnd(rng, 0, C - 1), ys[i] = rnd(rng, 0, C - 1), ws[i] = rnd(rng, 0, 1000);
    const auto t0 = std::chrono::steady_clock::now();
    KdTree2D kd(xs, ys, ws);
    const long long t_build = elapsed_ms(t0);
    const auto t1 = std::chrono::steady_clock::now();
    long long chk = 0;
    for (int i = 0; i < N; ++i) chk += kd.nearest(rnd(rng, 0, C - 1), rnd(rng, 0, C - 1)).second % 1000;
    const long long t_nn = elapsed_ms(t1);
    const auto t2 = std::chrono::steady_clock::now();
    const int Q = N / 2;
    for (int i = 0; i < Q; ++i) {
        const ll x = rnd(rng, 0, C - 1), y = rnd(rng, 0, C - 1), w = rnd(rng, 1, C / 4);  // 一辺が最大 C / 4 の矩形
        const ll h = rnd(rng, 1, C / 4);
        chk += kd.sum(x, x + w, y, y + h) % 1000 + kd.min_weight(x, x + w, y, y + h) % 1000 + kd.count(x, x + w, y, y + h);
    }
    const long long t_q = elapsed_ms(t2);
    const auto t3 = std::chrono::steady_clock::now();
    for (int i = 0; i < Q; ++i) {
        const ll x = rnd(rng, 0, C - 1), y = rnd(rng, 0, C - 1), w = rnd(rng, 1, C / 4), h = rnd(rng, 1, C / 4);
        kd.add(x, x + w, y, y + h, 1);
    }
    const long long t_add = elapsed_ms(t3);
    std::cout << "[ds_kd_tree] benchmark: N = " << N << "  構築 " << t_build << " ms / nearest " << N << " 回 " << t_nn << " ms / sum・min_weight・count " << Q
              << " 回ずつ（矩形は一辺 最大 C/4） " << t_q << " ms / add " << Q << " 回 " << t_add << " ms  (check " << chk % 1000 << ")\n";
}

}  // namespace kd_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace kd_demo {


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
#define SHOW(expr, comment) kd_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    kd_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__


static void demo() {
    banner("K-D 木（ds_kd_tree） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  KdTree2D kd(xs, ys, ws): size / nearest / nearest_other / count / sum / min_weight / enumerate\n"
              << "                           get / set / add\n";

    api("【1】 KdTree2D kd(xs, ys, ws) / kd.size()", "—", "点 i = (xs[i], ys[i]) 重み ws[i]（ws 省略で全部 0）。番号は入力順", "O(N log N)");
    RUN(std::vector<long long> xs = {0, 4, 5, 9, 2});
    RUN(std::vector<long long> ys = {0, 3, 8, 1, 6});
    RUN(std::vector<long long> ws = {10, 20, 30, 40, 50});
    RUN(KdTree2D kd(xs, ys, ws));
    SHOW(kd.size(), "点の数");

    api("【2】 kd.nearest(qx, qy) / kd.nearest_other(i)", "pair<int, long long>", "最も近い点の {番号, 二乗距離}。nearest_other は点 i 自身を除く（点が無ければ {−1, LLONG_MAX}）", "O(√N) 程度");
    SHOW(kd.nearest(5, 2), "点 1 (4, 3) まで 1 + 1 = 2");
    SHOW(kd.nearest(100, 100), "右上に遠く離れた点からは点 2 (5, 8) が最も近い");
    SHOW(kd.nearest_other(0), "点 0 に最も近い他の点: 点 4 (2, 6) は 40、点 1 (4, 3) は 25");
    SHOW(kd.nearest_other(3), "点 3 (9, 1) に最も近い他の点は点 1 (4, 3): 25 + 4 = 29");

    api("【3】 kd.count / kd.sum / kd.min_weight (x1, x2, y1, y2)", "int / long long / long long", "矩形 [x1, x2) × [y1, y2) 内の点の個数 / 重みの和 / 重みの最小（無ければ LLONG_MAX）", "O(√N)");
    SHOW(kd.count(0, 5, 0, 7), "点 0 (0, 0)・点 1 (4, 3)・点 4 (2, 6) の 3 個（x < 5 なので点 2 は外）");
    SHOW(kd.sum(0, 5, 0, 7), "10 + 20 + 50");
    SHOW(kd.min_weight(0, 5, 0, 7), "");
    SHOW(kd.min_weight(100, 200, 0, 7), "点が無い矩形");

    api("【4】 kd.enumerate(x1, x2, y1, y2)", "vector<int>", "矩形内の点の番号（順不同）", "O(√N + 出力数)");
    {
        auto v = kd.enumerate(0, 10, 0, 4);
        std::sort(v.begin(), v.end());
        note("kd.enumerate(0, 10, 0, 4) を sort -> " + to_s(v) + "    // 点 0 (0, 0)・点 1 (4, 3)・点 3 (9, 1)");
    }

    api("【5】 kd.get(i) / kd.set(i, w)", "long long / void", "点 i の現在の重み / 点 i の重みを w にする", "O(log N)");
    RUN(kd.set(2, 7));
    SHOW(kd.get(2), "7 になった");
    SHOW(kd.sum(5, 6, 8, 9), "点 2 (5, 8) だけの矩形");

    api("【6】 kd.add(x1, x2, y1, y2, w)", "void", "矩形内の全点の重みに w を足す（遅延）", "O(√N)");
    RUN(kd.add(0, 5, 0, 7, 100));
    SHOW(kd.get(1), "点 1 は矩形内: 20 + 100");
    SHOW(kd.get(3), "点 3 は矩形外: 40 のまま");
    SHOW(kd.sum(0, 10, 0, 10), "全体の和: 110 + 120 + 7 + 40 + 150");
    SHOW(kd.min_weight(0, 10, 0, 10), "全体の最小");
}

}  // namespace kd_demo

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
    kd_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    kd_test::benchmark();    // 速度計測
    kd_demo::demo();         // 使い方デモ
    return 0;
}
