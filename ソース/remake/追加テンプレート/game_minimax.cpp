// =============================================================================
//  ミニマックス探索（2 人ゼロサムゲームの最適値・最善手：メモ化付き negamax・αβ 枝刈り・状態が整数なら配列版）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  交互に動く 2 人ゼロサムゲームで、状態数が小さいとき（状態 10^6〜10^7 程度）に「手番の人が最適に動いたときの値」を求める。
//  値は「手番の人から見た（自分の得点 − 相手の得点）」。手ごとの得点 gain と、終局の評価（terminal）を関数で渡す
//    値(s) = 終局なら terminal(s)、そうでなければ max（手 m について gain(m) − 値(m の行き先)）。動ける手が無い終局は 0
//    例: 数列の両端から交互に取る・三目並べ・ビット集合で状態を持つ取り合い（1〜n を重複なく取り、合計が T 以上にした方が勝ち 等）
//  先手の得点 − 後手の得点 = 初期状態の値（先手が最大化、後手が最小化の形になる）
//
//  機能一覧                                                                          計算量
//    MinimaxMove<State>{to, gain}         1 つの手 = 行き先の状態 to と、この手で手番の人が得る点 gain（0 でもよい）
//    MinimaxSolver<State, Hash> sv(moves, terminal)   状態は何でもよい（Hash = 状態のハッシュ。既定は std::hash）。unordered_map でメモ化
//        moves(s, out)                    s から行ける手を out（vector<MinimaxMove<State>>、空の状態で渡る）に push_back する関数
//        terminal(s)                      終局なら手番の人から見た値を optional で返す関数（省略可。終局でなければ nullopt を返す）
//    MinimaxSolverIndexed sv(n, moves, terminal)      状態が 0〜n−1 の整数のとき用。配列でメモ化（unordered_map より速い。1 状態 16 バイト）
//    sv.solve(s)                          状態 s の値（手番の人から見た）                              αβ + メモ化。状態数 × 手数
//    sv.best_move(s)                      最善手 optional<MinimaxMove>（終局・手が無いなら nullopt。値が同じなら最初の手）
//    sv.move_values(s)                    moves(s) の順に「その手を選んだときの値」（gain − 行き先の値）の一覧。解析・デバッグ用
//    sv.principal_variation(s)            最善手を続けたときの状態の列（s から終局まで）
//    sv.nodes() / sv.memo_size() / sv.clear_memo()   展開した状態数 / メモの大きさ（配列版は O(n)）/ メモを捨てる
//
//  注意: ゲームの状態が戻らない（循環がない = DAG）前提。循環があると再帰が終わらない
//        再帰の深さ = ゲームの長さ（手数）。数千手くらいまで（再帰が深いとスタックを超える）
//        値は絶対値 10^18 以下（途中で ±4×10^18 を「無限」に使う）。gain・terminal も同じ範囲
//        moves / terminal は std::function で呼ぶ。状態は手番も含めて（盤面から決まるなら不要）一意に決まること
//        同じ solver で何度 solve してもよい（メモを使い回す）。ルールの関数が変わったら clear_memo() か作り直す
//  速さの目安: 三目並べ（空の盤）が 1 回 約 0.5 ms。数列の両端から取る n = 2000（状態 約 2×10^6）で 約 0.2 秒（配列版）、
//              1〜20 の取り合い（状態 2^20）で 約 0.1 秒。unordered_map 版は同じゲーム n = 700（状態 約 2.5×10^5）で 約 0.06 秒（1 状態あたり配列版の 2〜3 倍遅い）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    minimax_test::random_test()  … αβ なし・メモ化なしの全探索と、定義どおりの DP との突き合わせ
//    minimax_test::benchmark()    … 速度計測
//    minimax_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <deque>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
template <class State>
struct MinimaxMove {
    State to;           // 行き先の状態
    long long gain;     // この手で手番の人が得る点
};

namespace minimax_internal {
constexpr long long INF = 4000000000000000000LL;
struct Entry {  // 真の値は [lo, hi] の中（lo == hi なら確定）
    long long lo = -INF, hi = INF;
};
template <class State, class Hash>
struct MapMemo {
    std::unordered_map<State, Entry, Hash> m;
    Entry& get(const State& s) { return m[s]; }
    size_t size() const { return m.size(); }
    void clear() { m.clear(); }
};
struct ArrayMemo {
    std::vector<Entry> v;
    explicit ArrayMemo(int n) : v(n) {}
    Entry& get(int s) { return v[s]; }
    size_t size() const {
        size_t c = 0;
        for (const Entry& e : v) c += (e.lo != -INF || e.hi != INF);
        return c;
    }
    void clear() { std::fill(v.begin(), v.end(), Entry()); }
};

template <class State, class Memo>
struct Core {
    using Move = MinimaxMove<State>;
    using MovesFn = std::function<void(const State&, std::vector<Move>&)>;
    using TerminalFn = std::function<std::optional<long long>(const State&)>;

    long long solve(const State& s) { return search(s, -INF, INF, 0); }
    std::optional<Move> best_move(const State& s) {
        if (is_terminal(s)) return std::nullopt;
        std::vector<Move>& mv = pool_at(0);
        mv.clear();
        moves_(s, mv);
        long long best = -INF;
        int idx = -1;
        for (int i = 0; i < (int)mv.size(); ++i) {
            const long long v = mv[i].gain - search(mv[i].to, mv[i].gain - INF, mv[i].gain - best, 1);
            if (v > best) best = v, idx = i;
        }
        if (idx < 0) return std::nullopt;
        return mv[idx];
    }
    std::vector<long long> move_values(const State& s) {
        std::vector<long long> res;
        if (is_terminal(s)) return res;
        std::vector<Move>& mv = pool_at(0);
        mv.clear();
        moves_(s, mv);
        for (int i = 0; i < (int)mv.size(); ++i) res.push_back(mv[i].gain - search(mv[i].to, -INF, INF, 1));
        return res;
    }
    std::vector<State> principal_variation(const State& s) {
        std::vector<State> path = {s};
        while (true) {
            const auto m = best_move(path.back());
            if (!m) break;
            path.push_back(m->to);
        }
        return path;
    }
    long long nodes() const { return nodes_; }
    size_t memo_size() const { return memo_.size(); }
    void clear_memo() { memo_.clear(), nodes_ = 0; }

   protected:
    template <class... Args>
    Core(MovesFn moves, TerminalFn terminal, Args&&... args) : moves_(std::move(moves)), terminal_(std::move(terminal)), memo_(std::forward<Args>(args)...) {}

   private:
    MovesFn moves_;
    TerminalFn terminal_;
    Memo memo_;
    long long nodes_ = 0;
    std::deque<std::vector<Move>> pool_;  // 深さごとの手の一覧（deque なので伸びても参照が壊れない）
    std::vector<Move>& pool_at(int d) {
        while ((int)pool_.size() <= d) pool_.emplace_back();
        return pool_[d];
    }
    bool is_terminal(const State& s) const { return terminal_ && terminal_(s).has_value(); }
    // (alpha, beta) の窓での fail-soft αβ。返り値 ≤ alpha なら「真の値 ≤ 返り値」、≥ beta なら「真の値 ≥ 返り値」、間なら確定
    long long search(const State& s, long long alpha, long long beta, int depth) {
        if (terminal_) {
            const std::optional<long long> t = terminal_(s);
            if (t) return *t;
        }
        Entry& e = memo_.get(s);
        if (e.lo == e.hi) return e.lo;
        if (e.lo >= beta) return e.lo;
        if (e.hi <= alpha) return e.hi;
        alpha = std::max(alpha, e.lo), beta = std::min(beta, e.hi);
        ++nodes_;
        std::vector<Move>& mv = pool_at(depth);
        mv.clear();
        moves_(s, mv);
        long long best = -INF, a = alpha;
        if (mv.empty()) {
            e.lo = e.hi = 0;
            return 0;
        }
        for (int i = 0; i < (int)mv.size(); ++i) {
            const long long g = mv[i].gain;
            const long long v = g - search(mv[i].to, g - beta, g - a, depth + 1);
            if (v > best) best = v;
            if (best > a) a = best;
            if (a >= beta) break;
        }
        if (best <= alpha) e.hi = std::min(e.hi, best);
        else if (best >= beta) e.lo = std::max(e.lo, best);
        else e.lo = e.hi = best;
        return best;
    }
};
}  // namespace minimax_internal

template <class State, class Hash = std::hash<State>>
struct MinimaxSolver : minimax_internal::Core<State, minimax_internal::MapMemo<State, Hash>> {
    using Base = minimax_internal::Core<State, minimax_internal::MapMemo<State, Hash>>;
    explicit MinimaxSolver(typename Base::MovesFn moves, typename Base::TerminalFn terminal = nullptr) : Base(std::move(moves), std::move(terminal)) {}
};

struct MinimaxSolverIndexed : minimax_internal::Core<int, minimax_internal::ArrayMemo> {  // 状態は 0〜n−1 の整数
    using Base = minimax_internal::Core<int, minimax_internal::ArrayMemo>;
    MinimaxSolverIndexed(int n, Base::MovesFn moves, Base::TerminalFn terminal = nullptr) : Base(std::move(moves), std::move(terminal), n) {}
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace minimax_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define MM_CHECK(...)                                                                                       \
    do {                                                                                                    \
        if (!(__VA_ARGS__)) {                                                                               \
            std::cerr << "[game_minimax] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n";        \
            std::exit(1);                                                                                   \
        }                                                                                                   \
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
struct PairHash {
    size_t operator()(const std::pair<int, int>& p) const { return std::hash<long long>()((long long)p.first * 1000003LL + p.second); }
};

// ---- 三目並べ（状態 = x の集合 | o の集合 << 9。値は「勝ちは 1 + 空きマス数」の形）----
static const int LINES[8] = {0x007, 0x038, 0x1C0, 0x049, 0x092, 0x124, 0x111, 0x054};
static bool has_line(int m) {
    for (int l : LINES)
        if ((m & l) == l) return true;
    return false;
}
static void ttt_moves(const int& s, std::vector<MinimaxMove<int>>& out) {
    const int x = s & 511, o = s >> 9;
    const bool xt = __builtin_popcount(x) == __builtin_popcount(o);
    for (int c = 0; c < 9; ++c)
        if (!(((x | o) >> c) & 1)) out.push_back({xt ? (s | (1 << c)) : (s | (1 << (9 + c))), 0});
}
static std::optional<ll> ttt_terminal(const int& s) {
    const int x = s & 511, o = s >> 9;
    const bool xt = __builtin_popcount(x) == __builtin_popcount(o);
    const int empties = 9 - __builtin_popcount(x | o);
    if (has_line(xt ? o : x)) return -(1 + empties);  // 前の人が揃えた → 手番の人の負け
    if (empties == 0) return 0;
    return std::nullopt;
}
static ll ttt_calls;
static ll ttt_brute(int* b, int turn) {  // 愚直：先手 X（+）の視点の値。X が最大化・O が最小化。turn = 1 が X の番
    ++ttt_calls;
    int empties = 0;
    for (int i = 0; i < 9; ++i) empties += b[i] == 0;
    for (int l = 0; l < 8; ++l) {
        int xm = 0, om = 0;
        for (int i = 0; i < 9; ++i) {
            if (b[i] == 1) xm |= 1 << i;
            if (b[i] == -1) om |= 1 << i;
        }
        if ((xm & LINES[l]) == LINES[l]) return 1 + empties;
        if ((om & LINES[l]) == LINES[l]) return -(1 + empties);
    }
    if (empties == 0) return 0;
    ll best = turn == 1 ? -100 : 100;
    for (int i = 0; i < 9; ++i)
        if (b[i] == 0) {
            b[i] = turn;
            const ll v = ttt_brute(b, -turn);
            b[i] = 0;
            best = turn == 1 ? std::max(best, v) : std::min(best, v);
        }
    return best;
}

// ---- 数列の両端から取る ----
static ll seq_brute(const std::vector<ll>& a, int l, int r) {
    if (l == r) return 0;
    return std::max(a[l] - seq_brute(a, l + 1, r), a[r - 1] - seq_brute(a, l, r - 1));
}
template <class Solver, class Enc>
static void seq_check(Solver& sv, const std::vector<ll>& a, std::mt19937_64& rng, Enc enc, long long& cases) {
    const int n = (int)a.size();
    for (int t = 0; t < 6; ++t) {
        int l = (int)rnd(rng, 0, n), r = (int)rnd(rng, 0, n);
        if (l > r) std::swap(l, r);
        const ll want = seq_brute(a, l, r);
        MM_CHECK(sv.solve(enc(l, r)) == want);
        const auto mvs = sv.move_values(enc(l, r));
        const auto bm = sv.best_move(enc(l, r));
        if (l == r) {
            MM_CHECK(mvs.empty() && !bm);
            ++cases;
            continue;
        }
        MM_CHECK(mvs.size() == 2);
        MM_CHECK(mvs[0] == a[l] - seq_brute(a, l + 1, r) && mvs[1] == a[r - 1] - seq_brute(a, l, r - 1));
        MM_CHECK(bm.has_value() && bm->gain - seq_brute(a, (bm->to == enc(l + 1, r) ? l + 1 : l), (bm->to == enc(l + 1, r) ? r : r - 1)) == want);
        MM_CHECK(bm->gain == a[l] || bm->gain == a[r - 1]);
        // 最善手を続けた手順で、手番ごとに (+, −) を交互に足した合計が値になる
        const auto pv = sv.principal_variation(enc(l, r));
        MM_CHECK((int)pv.size() == r - l + 1 && pv[0] == enc(l, r));
        ll sum = 0, sgn = 1;
        int cl = l, cr = r;
        for (size_t i = 1; i < pv.size(); ++i) {
            if (pv[i] == enc(cl + 1, cr)) sum += sgn * a[cl], ++cl;
            else sum += sgn * a[cr - 1], --cr;
            sgn = -sgn;
        }
        MM_CHECK(sum == want);
        cases += 6;
    }
}

// ---- 1〜n を重複なく取り、合計が T 以上にした方が勝ち（ビット集合）----
static int win_brute(int n, int T, int mask, int sum) {  // 手番の人の勝ち 1・負け −1・引き分け 0（全部使っても届かない）
    if (sum >= T) return -1;
    int best = -2;
    for (int i = 0; i < n; ++i)
        if (!((mask >> i) & 1)) best = std::max(best, -win_brute(n, T, mask | (1 << i), sum + i + 1));
    return best == -2 ? 0 : best;
}

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // ---- 三目並べ：先手・後手の視点で書いた別の愚直解（全部の手順を数える）と比べる ----
    {
        int b[9] = {};
        ttt_calls = 0;
        const ll want = ttt_brute(b, 1);
        MinimaxSolverIndexed sv(1 << 18, ttt_moves, ttt_terminal);
        MM_CHECK(sv.solve(0) == want && want == 0);
        MM_CHECK(sv.nodes() < ttt_calls / 4);  // 枝刈り・メモ化が効いている
        MM_CHECK(sv.memo_size() <= 5478);
        MinimaxSolver<int> sm(ttt_moves, ttt_terminal);
        MM_CHECK(sm.solve(0) == want);
        const auto pv = sv.principal_variation(0);
        MM_CHECK(pv.size() == 10 && ttt_terminal(pv.back()) == std::optional<ll>(0));  // 引き分けまで 9 手
        ++cases;
        for (int it = 0; it < 150 * TEST_SCALE; ++it) {
            int bb[9] = {};
            int s = 0, turn = 1;
            const int k = (int)rnd(rng, 0, 8);
            for (int t = 0; t < k; ++t) {
                if (ttt_terminal(s)) break;
                std::vector<MinimaxMove<int>> mv;
                ttt_moves(s, mv);
                const int to = mv[rnd(rng, 0, (ll)mv.size() - 1)].to;
                const int diff = to ^ s;
                const int bit = __builtin_ctz(diff);
                bb[bit % 9] = turn;
                turn = -turn;
                s = to;
            }
            const ll xv = ttt_brute(bb, turn);
            const ll mine = turn == 1 ? xv : -xv;
            MM_CHECK(sv.solve(s) == mine);
            MM_CHECK(sm.solve(s) == mine);
            const auto bm = sv.best_move(s);
            if (ttt_terminal(s)) {
                MM_CHECK(!bm);
            } else {
                MM_CHECK(bm.has_value());
                const auto mvs = sv.move_values(s);
                MM_CHECK(*std::max_element(mvs.begin(), mvs.end()) == mine);
                MM_CHECK(bm->gain - sv.solve(bm->to) == mine);
            }
            cases += 4;
        }
    }
    // ---- 数列の両端から取る（値の大きいもの・負のものも）----
    for (int it = 0; it < 120 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 0, 12);
        std::vector<ll> a(n);
        const ll mag = it % 5 == 0 ? 1000000000000000LL : 9;
        for (auto& v : a) v = rnd(rng, it % 3 == 0 ? -mag : 0, mag);
        if (it % 7 == 0) std::fill(a.begin(), a.end(), 5);  // 全部同じ値
        MinimaxSolver<std::pair<int, int>, PairHash> sm(
            [&](const std::pair<int, int>& s, std::vector<MinimaxMove<std::pair<int, int>>>& out) {
                if (s.first == s.second) return;
                out.push_back({{s.first + 1, s.second}, a[s.first]});
                out.push_back({{s.first, s.second - 1}, a[s.second - 1]});
            });
        MinimaxSolverIndexed si((n + 1) * (n + 1), [&](const int& s, std::vector<MinimaxMove<int>>& out) {
            const int l = s / (n + 1), r = s % (n + 1);
            if (l == r) return;
            out.push_back({(l + 1) * (n + 1) + r, a[l]});
            out.push_back({l * (n + 1) + r - 1, a[r - 1]});
        });
        seq_check(sm, a, rng, [](int l, int r) { return std::make_pair(l, r); }, cases);
        seq_check(si, a, rng, [&](int l, int r) { return l * (n + 1) + r; }, cases);
    }
    // ---- 1〜n を重複なく取る（ビット集合の状態。終局は terminal で渡す）----
    for (int it = 0; it < 60 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 9), T = (int)rnd(rng, 1, n * (n + 1) / 2 + 3);
        auto sum_of = [&](int mask) {
            int s = 0;
            for (int i = 0; i < n; ++i)
                if ((mask >> i) & 1) s += i + 1;
            return s;
        };
        MinimaxSolverIndexed sv(
            1 << n,
            [&](const int& m, std::vector<MinimaxMove<int>>& out) {
                for (int i = 0; i < n; ++i)
                    if (!((m >> i) & 1)) out.push_back({m | (1 << i), 0});
            },
            [&](const int& m) -> std::optional<ll> { return sum_of(m) >= T ? std::optional<ll>(-1) : std::nullopt; });
        for (int q = 0; q < 8; ++q) {
            const int m = (int)rnd(rng, 0, (1 << n) - 1);
            MM_CHECK(sv.solve(m) == win_brute(n, T, m, sum_of(m)));
            ++cases;
        }
        MM_CHECK(sv.solve(0) == win_brute(n, T, 0, 0));
        ++cases;
    }
    // ---- 一般の DAG（手の得点は負もあり、終局の評価が途中の状態にもある）：下から順に定義どおり計算した値と比べる ----
    for (int it = 0; it < 150 * TEST_SCALE; ++it) {
        const int n = (int)rnd(rng, 1, 60);
        const ll mag = it % 4 == 0 ? 1000000000000000LL : 6;
        struct Edge { int to; ll gain; };
        std::vector<std::vector<Edge>> g(n);
        std::vector<std::optional<ll>> tv(n);
        std::vector<ll> val(n, 0);
        for (int v = 0; v < n; ++v) {
            if (v > 0) {
                const int k = (int)rnd(rng, 0, 4);
                for (int j = 0; j < k; ++j) g[v].push_back({(int)rnd(rng, 0, v - 1), rnd(rng, -mag, mag)});
            }
            if (rnd(rng, 0, 4) == 0) tv[v] = rnd(rng, -mag, mag);
            if (tv[v]) val[v] = *tv[v];
            else if (!g[v].empty()) {
                ll best = std::numeric_limits<ll>::min();
                for (auto& e : g[v]) best = std::max(best, e.gain - val[e.to]);
                val[v] = best;
            }
        }
        auto moves = [&](const int& s, std::vector<MinimaxMove<int>>& out) {
            for (auto& e : g[s]) out.push_back({e.to, e.gain});
        };
        auto term = [&](const int& s) { return tv[s]; };
        MinimaxSolverIndexed si(n, moves, term);
        MinimaxSolver<int> sm(moves, term);
        std::vector<int> order(n);
        for (int i = 0; i < n; ++i) order[i] = i;
        std::shuffle(order.begin(), order.end(), rng);
        for (int v : order) {
            MM_CHECK(si.solve(v) == val[v]);
            MM_CHECK(sm.solve(v) == val[v]);
            const auto bm = si.best_move(v);
            const auto mvs = sm.move_values(v);
            if (tv[v] || g[v].empty()) {
                MM_CHECK(!bm && mvs.empty());
            } else {
                MM_CHECK(bm.has_value());
                MM_CHECK(bm->gain - val[bm->to] == val[v]);
                MM_CHECK(mvs.size() == g[v].size());
                ll mx = std::numeric_limits<ll>::min();
                for (size_t j = 0; j < mvs.size(); ++j) {
                    MM_CHECK(mvs[j] == g[v][j].gain - val[g[v][j].to]);
                    mx = std::max(mx, mvs[j]);
                }
                MM_CHECK(mx == val[v]);
                const auto pv = si.principal_variation(v);
                MM_CHECK(pv[0] == v);
                MM_CHECK(pv.size() >= 2 && pv[1] == bm->to);
            }
            cases += 5;
        }
        // メモを捨てても同じ答え
        si.clear_memo();
        MM_CHECK(si.memo_size() == 0 && si.nodes() == 0);
        MM_CHECK(si.solve(order[0]) == val[order[0]]);
    }
    std::cout << "[game_minimax] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[game_minimax] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    ll chk = 0;
    {  // 三目並べ（空の盤から）を 100 回（作り直して）
        const int R = TEST_SCALE == 1 ? 3 : 100;
        const auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < R; ++r) {
            MinimaxSolverIndexed sv(1 << 18, ttt_moves, ttt_terminal);
            chk += sv.solve(0) + sv.nodes();
        }
        std::cout << "[game_minimax] benchmark: 三目並べ（配列版）を " << R << " 回 " << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
    {  // 数列の両端から取る n = 2000（状態 約 2×10^6）
        const int n = TEST_SCALE == 1 ? 600 : 2000;
        std::vector<ll> a(n);
        for (auto& v : a) v = rnd(rng, 1, 1000000000);
        const auto t0 = std::chrono::steady_clock::now();
        MinimaxSolverIndexed sv((n + 1) * (n + 1), [&](const int& s, std::vector<MinimaxMove<int>>& out) {
            const int l = s / (n + 1), r = s % (n + 1);
            if (l == r) return;
            out.push_back({(l + 1) * (n + 1) + r, a[l]});
            out.push_back({l * (n + 1) + r - 1, a[r - 1]});
        });
        chk += sv.solve(n);
        std::cout << "[game_minimax] benchmark: 数列の両端から取る n = " << n << "（配列版）" << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
        if (TEST_SCALE > 1) {  // 同じゲームを unordered_map 版で（n = 700）
            const int m = 700;
            const auto t1 = std::chrono::steady_clock::now();
            MinimaxSolver<std::pair<int, int>, PairHash> sm([&](const std::pair<int, int>& s, std::vector<MinimaxMove<std::pair<int, int>>>& out) {
                if (s.first == s.second) return;
                out.push_back({{s.first + 1, s.second}, a[s.first]});
                out.push_back({{s.first, s.second - 1}, a[s.second - 1]});
            });
            chk += sm.solve({0, m});
            std::cout << "[game_minimax] benchmark: 同じゲーム n = " << m << "（unordered_map 版）" << elapsed_ms(t1) << " ms  (check " << chk % 1000 << ")\n";
        }
    }
    {  // 1〜n を取り合う（ビット集合）n = 20（状態 約 10^6）
        const int n = TEST_SCALE == 1 ? 15 : 20, T = n * (n + 1) / 2 * 2 / 3;
        std::vector<int> sums(1 << n, 0);
        for (int m = 1; m < (1 << n); ++m) sums[m] = sums[m & (m - 1)] + __builtin_ctz(m) + 1;
        const auto t0 = std::chrono::steady_clock::now();
        MinimaxSolverIndexed sv(
            1 << n,
            [&](const int& m, std::vector<MinimaxMove<int>>& out) {
                for (int i = 0; i < n; ++i)
                    if (!((m >> i) & 1)) out.push_back({m | (1 << i), 0});
            },
            [&](const int& m) -> std::optional<ll> { return sums[m] >= T ? std::optional<ll>(-1) : std::nullopt; });
        chk += sv.solve(0);
        std::cout << "[game_minimax] benchmark: 1〜" << n << " を取り合う（合計 " << T << " 以上で勝ち。配列版）" << elapsed_ms(t0) << " ms  (check " << chk % 1000 << ")\n";
    }
}

}  // namespace minimax_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace minimax_demo {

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
#define SHOW(expr, comment) minimax_demo::show(#expr, (expr), comment)
#define RUN(...)                     \
    minimax_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("ミニマックス探索（game_minimax） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  MinimaxMove<State>{to, gain}\n"
              << "  MinimaxSolver<State, Hash> sv(moves, terminal)      状態が何でもよい版（unordered_map）\n"
              << "  MinimaxSolverIndexed sv(n, moves, terminal)         状態が 0〜n−1 の整数の版（配列）\n"
              << "  sv.solve(s) / best_move(s) / move_values(s) / principal_variation(s) / nodes() / memo_size() / clear_memo()\n";

    api("【1】 数列の両端から交互に取る（MinimaxSolver・状態は pair）", "long long", "手番の人から見た（自分の合計 − 相手の合計）の最適値", "状態数 × 手数");
    RUN(const std::vector<long long> a = {3, 9, 1, 2, 7});
    RUN(auto moves = [&](const std::pair<int, int>& s, std::vector<MinimaxMove<std::pair<int, int>>>& out) {
        if (s.first == s.second) return;                      // 取り終わり（手なし）
        out.push_back({{s.first + 1, s.second}, a[s.first]});  // 左端を取る
        out.push_back({{s.first, s.second - 1}, a[s.second - 1]});  // 右端を取る
    });
    RUN(struct H { size_t operator()(const std::pair<int, int>& p) const { return (size_t)p.first * 1000003u + (size_t)p.second; } });
    RUN(MinimaxSolver<std::pair<int, int>, H> sv(moves));
    SHOW(sv.solve({0, 5}), "先手の合計 − 後手の合計（合計 22 を 11 ずつに分け合う）");

    api("【2】 best_move(s) / move_values(s) / principal_variation(s)", "optional<MinimaxMove> / vector<ll> / vector<State>", "最善手 / 各手を選んだときの値 / 最善手を続けた状態の列", "上と同じ");
    {
        const auto bm = sv.best_move({0, 5});
        note("best_move({0, 5}) -> 行き先 (" + to_s(bm->to.first) + ", " + to_s(bm->to.second) + ")、この手の得点 " + to_s(bm->gain));
    }
    SHOW(sv.move_values({0, 5}), "左端 3 を取る・右端 7 を取るときの値");
    SHOW(sv.principal_variation({0, 5}), "最後は空の区間 (l, l)");

    api("【3】 三目並べ（MinimaxSolverIndexed・状態 = x の集合 | o の集合 << 9）", "long long", "配列でメモ化する版。終局の評価は terminal で渡す（勝ち = 1 + 空きマス数）", "状態数 × 手数");
    RUN(MinimaxSolverIndexed ttt(1 << 18, minimax_test::ttt_moves, minimax_test::ttt_terminal));
    SHOW(ttt.solve(0), "空の盤は引き分け（0）");
    SHOW(ttt.solve(0x3 | (0x18 << 9)), "x が 0, 1 番・o が 3, 4 番で x の番：2 番に置いて勝ち（1 + 空き 4）");
    SHOW(ttt.nodes(), "展開した状態数（αβ 枝刈りとメモ化の効果）");
    SHOW(ttt.memo_size(), "メモの数（配列版は O(n) で数える）");
    RUN(ttt.clear_memo());
    SHOW(ttt.memo_size(), "メモを捨てた");

    api("【4】 ビット集合：1〜n を重複なく取り、合計が T 以上にした方が勝ち", "long long", "終局（terminal）は「前の人が届かせた = 手番の人の負け」で −1", "状態 2^n × n");
    {
        const int n = 6, T = 12;
        MinimaxSolverIndexed bs(
            1 << n,
            [&](const int& m, std::vector<MinimaxMove<int>>& out) {
                for (int i = 0; i < n; ++i)
                    if (!((m >> i) & 1)) out.push_back({m | (1 << i), 0});
            },
            [&](const int& m) -> std::optional<long long> {
                int s = 0;
                for (int i = 0; i < n; ++i)
                    if ((m >> i) & 1) s += i + 1;
                return s >= T ? std::optional<long long>(-1) : std::nullopt;
            });
        note("n = 6, T = 12 で solve(0) = " + to_s(bs.solve(0)) + "（1 = 先手必勝、−1 = 先手必敗）");
    }
}

}  // namespace minimax_demo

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
    minimax_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    minimax_test::benchmark();    // 速度計測
    minimax_demo::demo();         // 使い方デモ
    return 0;
}
