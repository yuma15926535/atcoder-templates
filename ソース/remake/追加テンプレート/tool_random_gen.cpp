// =============================================================================
//  ランダム入力生成器（愚直解との突き合わせ用：整数・列・順列・文字列・区間・木・グラフ・DAG・二部グラフ・グリッド・点集合）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  WA の原因を探すときに、小さいランダム入力を大量に作って愚直解と比べるための生成器。RandomGen rng(seed) を 1 つ作って使う（seed 省略で時刻）。
//  同じ seed なら同じ入力になる（再現できる）。頂点は 0 始まり。区間は半開区間 [l, r)、閉区間版は名前の最後に _closed。
//  グラフは辺リスト vector<pair<int,int>>（RandomGen::Edge）、重み付きは vector<tuple<int,int,long long>>（RandomGen::WEdge）。
//  AtCoder の入力形式の文字列にする関数もある。条件に合わない引数（m が多すぎるなど）は std::invalid_argument を投げる。
//    例: for (seed = 0; ; ++seed) { RandomGen rng(seed); 入力を作る; 愚直解と本解を比べる; 違ったら入力を出して終了 }
//
//  機能一覧（l, r は long long、n・頂点数は int）                                              計算量
//    RandomGen rng(seed) / rng()         seed 指定 / 時刻から。rng.set_seed(seed)                O(1)
//    rng.next_u64()                      64 ビットの乱数                                         O(1)
//    --- 整数・実数 ---
//    rng.range(l, r) / range_closed(l, r)     整数 [l, r) / [l, r]（l ≥ r などは例外）            O(1)
//    rng.real(l, r) -> double            実数 [l, r)                                            O(1)
//    rng.coin(p = 0.5) -> bool           確率 p で true                                         O(1)
//    --- 列 ---
//    rng.vec(n, l, r) / vec_closed(n, l, r)   n 個の乱数列（値は [l, r) / [l, r]）                O(n)
//    rng.vec_distinct(n, l, r)                相異なる n 個（r − l < n なら例外）。順序はランダム    O(n)
//    rng.vec_sorted(n, l, r)                  昇順にそろえた n 個（重複あり）                      O(n log n)
//    rng.vec_sorted_distinct(n, l, r)         相異なる n 個を昇順に                               O(n log n)
//    rng.real_vec(n, l, r)                    実数の列                                           O(n)
//    rng.permutation(n)                       0..n−1 の順列（一様）                              O(n)
//    rng.shuffle(v)                           vector をシャッフル                                O(n)
//    rng.subset(n, k)                         {0..n−1} の k 要素部分集合（昇順の vector<int>）      O(k)〜O(n)
//    rng.subset_bits(n, p)                    各要素を確率 p で入れた部分集合（vector<char> の 0/1）  O(n)
//    rng.sample_distinct(total, k)            [0, total) から相異なる k 個（vector<long long>・順序ランダム）  O(k)〜O(total)
//    rng.partition_nonneg(S, k)               和が S の k 個の非負整数（重複組合せから一様）          O(k log k)
//    rng.partition_pos(S, k)                  和が S の k 個の正整数（S ≥ k）                     O(k log k)
//    --- 文字列 ---
//    rng.str(len, chars)                      chars の文字から len 文字                          O(len)
//    rng.str_kinds(len, kinds, base = 'a')    base から kinds 種類の文字だけ（'a', 'b', ...）        O(len)
//    --- 区間 ---
//    rng.interval(n, allow_empty = false)     [0, n) の部分区間 [l, r)（pair<int,int>）            O(1)
//    rng.intervals(q, n, allow_empty = false) 区間の列                                          O(q)
//    --- 木（辺 n−1 本・頂点 0..n−1。relabel = true で頂点番号・辺の向き・辺の順をシャッフル）    ---
//    rng.tree(n)                              一様ランダムな木（Prüfer 列）                       O(n)
//    rng.tree_path(n, relabel = true)         パス状                                            O(n)
//    rng.tree_star(n, relabel = true)         星状                                              O(n)
//    rng.tree_binary(n, relabel = true)       二分木っぽい（各頂点の子が高々 2 つのランダムな木）     O(n)
//    rng.tree_deep(n, width = 3, relabel = true)   深い木（頂点 i の親は直前の width 個から選ぶ）   O(n)
//      relabel = false のときは辺が (親, 子) で親 < 子の順（頂点 0 が根）
//    --- グラフ（辺の端点は (u, v)。多重辺・自己ループなし。辺の順・向きはランダム）---
//    rng.connected_graph(n, m)                連結な単純無向グラフ（n−1 ≤ m ≤ n(n−1)/2。木 + 辺追加）   O(n + m)
//    rng.graph(n, m)                          単純無向グラフ（連結とは限らない）                     O(n + m)
//    rng.dag(n, m, relabel = true)            DAG（ランダムなトポロジカル順に沿った有向辺 (u→v)）     O(n + m)
//      relabel = false のときは辺が必ず u < v
//    rng.bipartite(a, b, m)                   二部グラフ（左 [0, a)・右 [0, b) を別々に番号付け。辺は (左, 右)）  O(m)
//    --- 重み付き（重みは [l, r)）---
//    rng.with_weights(edges, l, r)            辺リストに重みを付ける                              O(m)
//    rng.tree_weighted(n, l, r) / connected_graph_weighted(n, m, l, r) / graph_weighted(n, m, l, r)
//    rng.dag_weighted(n, m, l, r, relabel = true) / bipartite_weighted(a, b, m, l, r)
//    --- グリッド・点 ---
//    rng.grid(h, w, wall_ratio, wall = '#', empty = '.')   vector<string>（各マスが確率 wall_ratio で壁）  O(hw)
//    rng.points(n, xl, xr, yl, yr)            重複しない点 n 個（x ∈ [xl, xr)・y ∈ [yl, yr)）       O(n)
//    --- 入力形式の文字列（RandomGen::～ の static 関数。最後は改行）---
//    graph_to_string(n, edges, one_indexed = true, header = true)   「n m」と各辺「u v」(重み付きなら「u v w」)
//    vec_to_string(v, sep = " ") / grid_to_string(g, header = true)  列を 1 行に / 「h w」と各行
//
//  注意: 乱数は mt19937_64。値の範囲は一様（範囲の幅が 2^64 に近くても偏りは 2^-30 未満）。n が大きいと辺の追加は O(m) のメモリを使う
//  速さの目安: N = 2×10^5 で tree 約 0.01 秒、connected_graph(N, 2N) 約 0.14 秒、graph / dag(N, 2N) 約 0.07 秒、vec_distinct 約 0.03 秒、permutation は一瞬、graph_to_string 約 0.03 秒
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    rgen_test::random_test()  … 生成物が性質（連結・DAG・単純・範囲・一様性）を満たすかを大量に検査（愚直な判定と突き合わせ）
//    rgen_test::benchmark()    … 速度計測
//    rgen_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
struct RandomGen {
    using Edge = std::pair<int, int>;
    using WEdge = std::tuple<int, int, long long>;

    explicit RandomGen(unsigned long long seed) : eng_(seed) {}
    RandomGen() : eng_(time_seed()) {}
    void set_seed(unsigned long long seed) { eng_.seed(seed); }
    unsigned long long next_u64() { return eng_(); }

    // ---------- 整数・実数 ----------
    long long range(long long l, long long r) {  // [l, r)
        if (!(l < r)) throw std::invalid_argument("RandomGen::range: l < r required");
        return (long long)((unsigned long long)l + below((unsigned long long)r - (unsigned long long)l));
    }
    long long range_closed(long long l, long long r) {  // [l, r]
        if (!(l <= r)) throw std::invalid_argument("RandomGen::range_closed: l <= r required");
        const unsigned long long w = (unsigned long long)r - (unsigned long long)l + 1ULL;  // 全範囲のとき 0
        return (long long)((unsigned long long)l + (w == 0 ? eng_() : below(w)));
    }
    double real(double l, double r) { return l + (r - l) * ((double)(eng_() >> 11) * (1.0 / 9007199254740992.0)); }
    bool coin(double p = 0.5) { return real(0.0, 1.0) < p; }

    // ---------- 列 ----------
    std::vector<long long> vec(int n, long long l, long long r) {
        std::vector<long long> v(check_n(n));
        for (auto& x : v) x = range(l, r);
        return v;
    }
    std::vector<long long> vec_closed(int n, long long l, long long r) {
        std::vector<long long> v(check_n(n));
        for (auto& x : v) x = range_closed(l, r);
        return v;
    }
    std::vector<long long> vec_distinct(int n, long long l, long long r) {
        check_n(n);
        if (n == 0) return {};
        if (!(l < r)) throw std::invalid_argument("RandomGen::vec_distinct: l < r required");
        const unsigned long long w = (unsigned long long)r - (unsigned long long)l;
        if (w > (unsigned long long)LLONG_MAX || (unsigned long long)n > w) throw std::invalid_argument("RandomGen::vec_distinct: range too narrow");
        std::vector<long long> v = sample_distinct((long long)w, n);
        for (auto& x : v) x = (long long)((unsigned long long)l + (unsigned long long)x);
        return v;
    }
    std::vector<long long> vec_sorted(int n, long long l, long long r) {
        std::vector<long long> v = vec(n, l, r);
        std::sort(v.begin(), v.end());
        return v;
    }
    std::vector<long long> vec_sorted_distinct(int n, long long l, long long r) {
        std::vector<long long> v = vec_distinct(n, l, r);
        std::sort(v.begin(), v.end());
        return v;
    }
    std::vector<double> real_vec(int n, double l, double r) {
        std::vector<double> v(check_n(n));
        for (auto& x : v) x = real(l, r);
        return v;
    }
    template <class T>
    void shuffle(std::vector<T>& v) {
        for (size_t i = v.size(); i > 1; --i) std::swap(v[i - 1], v[(size_t)below(i)]);
    }
    std::vector<int> permutation(int n) {
        std::vector<int> p(check_n(n));
        std::iota(p.begin(), p.end(), 0);
        shuffle(p);
        return p;
    }
    // [0, total) から相異なる k 個（順序はランダム）
    std::vector<long long> sample_distinct(long long total, long long k) {
        if (k < 0 || total < 0 || k > total) throw std::invalid_argument("RandomGen::sample_distinct: 0 <= k <= total required");
        std::vector<long long> res;
        if (k == 0) return res;
        res.reserve((size_t)k);
        if ((unsigned __int128)total <= (unsigned __int128)k * 4 + 16) {  // 部分 Fisher–Yates
            std::vector<long long> a((size_t)total);
            std::iota(a.begin(), a.end(), 0LL);
            for (long long i = 0; i < k; ++i) {
                const size_t j = (size_t)i + (size_t)below((unsigned long long)(total - i));
                std::swap(a[(size_t)i], a[j]);
                res.push_back(a[(size_t)i]);
            }
        } else {  // Floyd の方法
            std::unordered_set<long long> s;
            s.reserve((size_t)k * 2);
            for (long long j = total - k; j < total; ++j) {
                const long long t = range_closed(0, j);
                if (s.insert(t).second) res.push_back(t);
                else s.insert(j), res.push_back(j);
            }
            shuffle(res);
        }
        return res;
    }
    std::vector<int> subset(int n, int k) {
        std::vector<long long> s = sample_distinct(n, k);
        std::sort(s.begin(), s.end());
        return std::vector<int>(s.begin(), s.end());
    }
    std::vector<char> subset_bits(int n, double p) {
        std::vector<char> b(check_n(n));
        for (auto& x : b) x = coin(p) ? 1 : 0;
        return b;
    }
    // 和が S の k 個の非負整数（星と棒。全部の組から一様）
    std::vector<long long> partition_nonneg(long long S, int k) {
        if (S < 0 || k < 0 || (k == 0 && S != 0)) throw std::invalid_argument("RandomGen::partition_nonneg: invalid arguments");
        std::vector<long long> a;
        if (k == 0) return a;
        std::vector<long long> bars = sample_distinct(S + k - 1, k - 1);
        std::sort(bars.begin(), bars.end());
        a.reserve((size_t)k);
        long long prev = -1;
        for (long long b : bars) a.push_back(b - prev - 1), prev = b;
        a.push_back(S + k - 1 - prev - 1);
        return a;
    }
    std::vector<long long> partition_pos(long long S, int k) {
        if (k < 0 || S < k) throw std::invalid_argument("RandomGen::partition_pos: S >= k required");
        std::vector<long long> a = partition_nonneg(S - k, k);
        for (auto& x : a) ++x;
        return a;
    }

    // ---------- 文字列 ----------
    std::string str(int len, const std::string& chars) {
        if (chars.empty()) throw std::invalid_argument("RandomGen::str: chars is empty");
        std::string s((size_t)check_n(len), ' ');
        for (auto& c : s) c = chars[(size_t)below(chars.size())];
        return s;
    }
    std::string str_kinds(int len, int kinds, char base = 'a') {
        if (kinds < 1) throw std::invalid_argument("RandomGen::str_kinds: kinds >= 1 required");
        std::string s((size_t)check_n(len), ' ');
        for (auto& c : s) c = (char)(base + (int)below((unsigned long long)kinds));
        return s;
    }

    // ---------- 区間 ----------
    std::pair<int, int> interval(int n, bool allow_empty = false) {  // [0, n) の部分区間 [l, r)
        if (n < 1) throw std::invalid_argument("RandomGen::interval: n >= 1 required");
        if (allow_empty) {  // 2 点を引いて並べ替える
            int a = (int)below((unsigned long long)n + 1), b = (int)below((unsigned long long)n + 1);
            if (a > b) std::swap(a, b);
            return {a, b};
        }
        int a = (int)below((unsigned long long)n + 1), b = (int)below((unsigned long long)n);  // 相異なる 2 点（一様）
        if (b >= a) ++b;
        if (a > b) std::swap(a, b);
        return {a, b};
    }
    std::vector<std::pair<int, int>> intervals(int q, int n, bool allow_empty = false) {
        std::vector<std::pair<int, int>> v;
        v.reserve((size_t)check_n(q));
        for (int i = 0; i < q; ++i) v.push_back(interval(n, allow_empty));
        return v;
    }

    // ---------- 木 ----------
    std::vector<Edge> tree(int n) {  // Prüfer 列から（ラベル付きの木を一様に）
        std::vector<Edge> e;
        if (check_n(n) <= 1) return e;
        e.reserve((size_t)n - 1);
        std::vector<int> seq((size_t)n - 2), deg((size_t)n, 1);
        for (auto& x : seq) x = (int)below((unsigned long long)n), ++deg[(size_t)x];
        int ptr = 0;
        while (deg[(size_t)ptr] != 1) ++ptr;
        int leaf = ptr;
        for (int x : seq) {
            e.push_back({leaf, x});
            if (--deg[(size_t)x] == 1 && x < ptr) {
                leaf = x;
            } else {
                ++ptr;
                while (deg[(size_t)ptr] != 1) ++ptr;
                leaf = ptr;
            }
        }
        e.push_back({leaf, n - 1});
        shuffle_edges(e);
        return e;
    }
    std::vector<Edge> tree_path(int n, bool relabel = true) {
        std::vector<Edge> e;
        for (int i = 1; i < check_n(n); ++i) e.push_back({i - 1, i});
        return finish_tree(e, n, relabel);
    }
    std::vector<Edge> tree_star(int n, bool relabel = true) {
        std::vector<Edge> e;
        for (int i = 1; i < check_n(n); ++i) e.push_back({0, i});
        return finish_tree(e, n, relabel);
    }
    std::vector<Edge> tree_binary(int n, bool relabel = true) {
        std::vector<Edge> e;
        std::vector<int> avail{0}, cnt((size_t)std::max(check_n(n), 1), 0);  // 子が 2 つ未満の頂点
        for (int i = 1; i < n; ++i) {
            const size_t j = (size_t)below(avail.size());
            const int p = avail[j];
            e.push_back({p, i});
            if (++cnt[(size_t)p] == 2) avail[j] = avail.back(), avail.pop_back();
            avail.push_back(i);
        }
        return finish_tree(e, n, relabel);
    }
    std::vector<Edge> tree_deep(int n, int width = 3, bool relabel = true) {
        if (width < 1) throw std::invalid_argument("RandomGen::tree_deep: width >= 1 required");
        std::vector<Edge> e;
        for (int i = 1; i < check_n(n); ++i) e.push_back({i - 1 - (int)below((unsigned long long)std::min(i, width)), i});
        return finish_tree(e, n, relabel);
    }

    // ---------- グラフ ----------
    std::vector<Edge> connected_graph(int n, long long m) {
        if (n == 0 && m == 0) return {};
        const long long T = pairs_of(n);
        if (n < 1 || m < n - 1 || m > T) throw std::invalid_argument("RandomGen::connected_graph: n-1 <= m <= n(n-1)/2 required");
        std::vector<Edge> e = tree(n);
        long long extra = m - (n - 1);
        if (extra == 0) return e;
        std::unordered_set<long long> used;
        used.reserve((size_t)m * 2);
        for (const Edge& p : e) used.insert(pair_index(p.first, p.second));
        if (T <= 3 * m + 16) {  // 密: 使っていない組を全部並べて選ぶ
            std::vector<long long> rest;
            rest.reserve((size_t)(T - (n - 1)));
            for (long long idx = 0; idx < T; ++idx)
                if (!used.count(idx)) rest.push_back(idx);
            for (long long i = 0; i < extra; ++i) {
                const size_t j = (size_t)i + (size_t)below((unsigned long long)((long long)rest.size() - i));
                std::swap(rest[(size_t)i], rest[j]);
                e.push_back(decode_pair(rest[(size_t)i]));
            }
        } else {  // 疎: 引き直し（期待 1.5 回以下）
            while (extra > 0) {
                const long long idx = (long long)below((unsigned long long)T);
                if (used.insert(idx).second) e.push_back(decode_pair(idx)), --extra;
            }
        }
        shuffle_edges(e);
        return e;
    }
    std::vector<Edge> graph(int n, long long m) {
        const long long T = pairs_of(n);
        if (m < 0 || m > T) throw std::invalid_argument("RandomGen::graph: 0 <= m <= n(n-1)/2 required");
        std::vector<Edge> e;
        e.reserve((size_t)m);
        for (long long idx : sample_distinct(T, m)) e.push_back(decode_pair(idx));
        for (auto& p : e)
            if (coin()) std::swap(p.first, p.second);
        return e;
    }
    std::vector<Edge> dag(int n, long long m, bool relabel = true) {
        const long long T = pairs_of(n);
        if (m < 0 || m > T) throw std::invalid_argument("RandomGen::dag: 0 <= m <= n(n-1)/2 required");
        std::vector<int> perm;
        if (relabel) perm = permutation(n);
        std::vector<Edge> e;
        e.reserve((size_t)m);
        for (long long idx : sample_distinct(T, m)) {
            Edge p = decode_pair(idx);  // p.first < p.second がトポロジカル順
            if (relabel) p = {perm[(size_t)p.first], perm[(size_t)p.second]};
            e.push_back(p);
        }
        return e;
    }
    std::vector<Edge> bipartite(int a, int b, long long m) {
        check_n(a), check_n(b);
        const long long T = (long long)a * b;
        if (m < 0 || m > T) throw std::invalid_argument("RandomGen::bipartite: 0 <= m <= a*b required");
        std::vector<Edge> e;
        e.reserve((size_t)m);
        for (long long idx : sample_distinct(T, m)) e.push_back({(int)(idx / b), (int)(idx % b)});
        return e;
    }

    // ---------- 重み付き ----------
    std::vector<WEdge> with_weights(const std::vector<Edge>& e, long long l, long long r) {
        std::vector<WEdge> w;
        w.reserve(e.size());
        for (const Edge& p : e) w.emplace_back(p.first, p.second, range(l, r));
        return w;
    }
    std::vector<WEdge> tree_weighted(int n, long long l, long long r) { return with_weights(tree(n), l, r); }
    std::vector<WEdge> connected_graph_weighted(int n, long long m, long long l, long long r) { return with_weights(connected_graph(n, m), l, r); }
    std::vector<WEdge> graph_weighted(int n, long long m, long long l, long long r) { return with_weights(graph(n, m), l, r); }
    std::vector<WEdge> dag_weighted(int n, long long m, long long l, long long r, bool relabel = true) { return with_weights(dag(n, m, relabel), l, r); }
    std::vector<WEdge> bipartite_weighted(int a, int b, long long m, long long l, long long r) { return with_weights(bipartite(a, b, m), l, r); }

    // ---------- グリッド・点 ----------
    std::vector<std::string> grid(int h, int w, double wall_ratio, char wall = '#', char empty = '.') {
        std::vector<std::string> g((size_t)check_n(h), std::string((size_t)check_n(w), empty));
        for (auto& row : g)
            for (auto& c : row)
                if (coin(wall_ratio)) c = wall;
        return g;
    }
    std::vector<std::pair<long long, long long>> points(int n, long long xl, long long xr, long long yl, long long yr) {
        check_n(n);
        if (n == 0) return {};
        if (!(xl < xr) || !(yl < yr)) throw std::invalid_argument("RandomGen::points: empty range");
        const unsigned __int128 area = (unsigned __int128)((unsigned long long)xr - (unsigned long long)xl) * ((unsigned long long)yr - (unsigned long long)yl);
        if (area > (unsigned __int128)LLONG_MAX || (unsigned __int128)n > area) throw std::invalid_argument("RandomGen::points: range too narrow");
        const long long H = (long long)((unsigned long long)yr - (unsigned long long)yl);
        std::vector<std::pair<long long, long long>> p;
        p.reserve((size_t)n);
        for (long long idx : sample_distinct((long long)area, n)) p.push_back({xl + idx / H, yl + idx % H});
        return p;
    }

    // ---------- 入力形式の文字列 ----------
    static std::string graph_to_string(int n, const std::vector<Edge>& e, bool one_indexed = true, bool header = true) {
        std::string s;
        if (header) s += std::to_string(n) + " " + std::to_string(e.size()) + "\n";
        const int d = one_indexed ? 1 : 0;
        for (const Edge& p : e) s += std::to_string(p.first + d) + " " + std::to_string(p.second + d) + "\n";
        return s;
    }
    static std::string graph_to_string(int n, const std::vector<WEdge>& e, bool one_indexed = true, bool header = true) {
        std::string s;
        if (header) s += std::to_string(n) + " " + std::to_string(e.size()) + "\n";
        const int d = one_indexed ? 1 : 0;
        for (const WEdge& p : e) s += std::to_string(std::get<0>(p) + d) + " " + std::to_string(std::get<1>(p) + d) + " " + std::to_string(std::get<2>(p)) + "\n";
        return s;
    }
    template <class T>
    static std::string vec_to_string(const std::vector<T>& v, const std::string& sep = " ") {
        std::ostringstream os;
        for (size_t i = 0; i < v.size(); ++i) os << (i ? sep : std::string()) << v[i];
        return os.str() + "\n";
    }
    static std::string grid_to_string(const std::vector<std::string>& g, bool header = true) {
        std::string s;
        if (header) s += std::to_string(g.size()) + " " + std::to_string(g.empty() ? 0 : g[0].size()) + "\n";
        for (const auto& row : g) s += row + "\n";
        return s;
    }

   private:
    std::mt19937_64 eng_;
    static unsigned long long time_seed() {
        return (unsigned long long)std::chrono::steady_clock::now().time_since_epoch().count() * 0x9E3779B97F4A7C15ULL + (unsigned long long)std::random_device{}();
    }
    unsigned long long below(unsigned long long w) {  // [0, w)（w ≥ 1）
        return (unsigned long long)(((unsigned __int128)eng_() * w) >> 64);
    }
    static int check_n(int n) {
        if (n < 0) throw std::invalid_argument("RandomGen: negative size");
        return n;
    }
    static long long pairs_of(int n) { return (long long)check_n(n) * (n - 1) / 2; }
    static long long pair_index(int u, int v) {  // u != v → 0..n(n-1)/2−1
        if (u > v) std::swap(u, v);
        return (long long)v * (v - 1) / 2 + u;
    }
    static Edge decode_pair(long long idx) {  // pair_index の逆（first < second）
        long long v = (long long)((1.0 + std::sqrt(1.0 + 8.0 * (double)idx)) / 2.0);
        while (v * (v - 1) / 2 > idx) --v;
        while ((v + 1) * v / 2 <= idx) ++v;
        return {(int)(idx - v * (v - 1) / 2), (int)v};
    }
    void shuffle_edges(std::vector<Edge>& e) {  // 辺の順と向きをランダムに
        shuffle(e);
        for (auto& p : e)
            if (coin()) std::swap(p.first, p.second);
    }
    std::vector<Edge> finish_tree(std::vector<Edge> e, int n, bool relabel) {
        if (!relabel) return e;
        const std::vector<int> perm = permutation(n);
        for (auto& p : e) p = {perm[(size_t)p.first], perm[(size_t)p.second]};
        shuffle_edges(e);
        return e;
    }
};
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace rgen_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define RG_CHECK(...)                                                                                  \
    do {                                                                                               \
        if (!(__VA_ARGS__)) {                                                                          \
            std::cerr << "[tool_random_gen] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                              \
        }                                                                                              \
    } while (0)

using ll = long long;
using Edge = RandomGen::Edge;
using WEdge = RandomGen::WEdge;

[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

static long long g_cases = 0;

template <class F>
static bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

// ---- 愚直な判定 ----
static bool all_in_range(const std::vector<ll>& v, ll l, ll r) {
    for (ll x : v)
        if (x < l || x >= r) return false;
    return true;
}
static bool is_distinct(std::vector<ll> v) {
    std::sort(v.begin(), v.end());
    return std::adjacent_find(v.begin(), v.end()) == v.end();
}
// 単純（自己ループなし・多重辺なし・範囲内）か。directed = false なら (u, v) と (v, u) も同じ辺とみなす
static bool is_simple(int n, const std::vector<Edge>& e, bool directed) {
    std::set<Edge> s;
    for (Edge p : e) {
        if (p.first < 0 || p.first >= n || p.second < 0 || p.second >= n || p.first == p.second) return false;
        if (!directed && p.first > p.second) std::swap(p.first, p.second);
        if (!s.insert(p).second) return false;
    }
    return true;
}
static int components(int n, const std::vector<Edge>& e) {  // BFS
    std::vector<std::vector<int>> g((size_t)n);
    for (const Edge& p : e) g[(size_t)p.first].push_back(p.second), g[(size_t)p.second].push_back(p.first);
    std::vector<char> seen((size_t)n, 0);
    int c = 0;
    for (int s = 0; s < n; ++s) {
        if (seen[(size_t)s]) continue;
        ++c;
        std::queue<int> q;
        q.push(s), seen[(size_t)s] = 1;
        while (!q.empty()) {
            const int v = q.front();
            q.pop();
            for (int to : g[(size_t)v])
                if (!seen[(size_t)to]) seen[(size_t)to] = 1, q.push(to);
        }
    }
    return c;
}
static bool is_tree(int n, const std::vector<Edge>& e) {
    return (int)e.size() == std::max(n - 1, 0) && is_simple(n, e, false) && (n == 0 || components(n, e) == 1);
}
static bool is_dag(int n, const std::vector<Edge>& e) {  // Kahn 法
    std::vector<std::vector<int>> g((size_t)n);
    std::vector<int> indeg((size_t)n, 0);
    for (const Edge& p : e) g[(size_t)p.first].push_back(p.second), ++indeg[(size_t)p.second];
    std::vector<int> st;
    for (int v = 0; v < n; ++v)
        if (indeg[(size_t)v] == 0) st.push_back(v);
    int done = 0;
    while (!st.empty()) {
        const int v = st.back();
        st.pop_back();
        ++done;
        for (int to : g[(size_t)v])
            if (--indeg[(size_t)to] == 0) st.push_back(to);
    }
    return done == n;
}
static std::vector<int> degrees(int n, const std::vector<Edge>& e) {
    std::vector<int> d((size_t)n, 0);
    for (const Edge& p : e) ++d[(size_t)p.first], ++d[(size_t)p.second];
    return d;
}
// 回数 cnt[i] がどれも期待値 mean の ±ratio 以内か
static bool near_uniform(const std::vector<ll>& cnt, double mean, double ratio) {
    for (ll c : cnt)
        if (c < mean * (1 - ratio) || c > mean * (1 + ratio)) return false;
    return true;
}
static std::vector<Edge> normalized(std::vector<Edge> e) {
    for (auto& p : e)
        if (p.first > p.second) std::swap(p.first, p.second);
    std::sort(e.begin(), e.end());
    return e;
}

static void random_test() {
    const int S = TEST_SCALE;
    RandomGen rng(20261118);

    // ---- 整数・実数 ----
    for (int it = 0; it < 3000 * S; ++it) {
        const ll a = rng.range(-20, 20), b = a + rng.range(1, 10);
        const ll x = rng.range(a, b), y = rng.range_closed(a, b);
        RG_CHECK(a <= x && x < b && a <= y && y <= b);
        const double d = rng.real(-3.5, 7.25);
        RG_CHECK(-3.5 <= d && d < 7.25);
        g_cases += 3;
    }
    RG_CHECK(rng.range(5, 6) == 5 && rng.range_closed(5, 5) == 5);
    for (int i = 0; i < 1000; ++i) {  // 範囲がほぼ 2^64 でも壊れない
        const ll x = rng.range(LLONG_MIN, LLONG_MAX), y = rng.range_closed(LLONG_MIN, LLONG_MAX);
        const ll z = rng.range(LLONG_MAX - 1, LLONG_MAX), w = rng.range_closed(LLONG_MIN, LLONG_MIN);
        RG_CHECK(x < LLONG_MAX && z == LLONG_MAX - 1 && w == LLONG_MIN && (y == y));
        ++g_cases;
    }
    RG_CHECK(throws([&] { rng.range(3, 3); }));
    RG_CHECK(throws([&] { rng.range_closed(4, 3); }));
    RG_CHECK(throws([&] { rng.vec(-1, 0, 1); }));
    g_cases += 3;
    {  // 一様性（[0, 5) 各値 20000 回中 約 4000）
        std::vector<ll> cnt(5, 0);
        for (int i = 0; i < 20000; ++i) ++cnt[(size_t)rng.range(0, 5)];
        RG_CHECK(near_uniform(cnt, 4000, 0.12));
        std::vector<ll> cnt2(6, 0);
        for (int i = 0; i < 24000; ++i) ++cnt2[(size_t)rng.range_closed(0, 5)];
        RG_CHECK(near_uniform(cnt2, 4000, 0.12));
        ll heads = 0;
        for (int i = 0; i < 20000; ++i) heads += rng.coin(0.25);
        RG_CHECK(heads > 4500 && heads < 5500);
        RG_CHECK(!rng.coin(0.0) && rng.coin(1.0));
        double sum = 0;
        for (int i = 0; i < 20000; ++i) sum += rng.real(0, 1);
        RG_CHECK(sum > 9700 && sum < 10300);
        g_cases += 5;
    }
    {  // 再現性
        RandomGen a(777), b(777), c(778);
        bool same = true, diff = false;
        for (int i = 0; i < 100; ++i) {
            const ll x = a.range(0, 1000000000), y = b.range(0, 1000000000), z = c.range(0, 1000000000);
            same &= (x == y), diff |= (x != z);
        }
        RG_CHECK(same && diff);
        const auto t1 = a.tree(50);
        a.set_seed(777), b.set_seed(777);
        RG_CHECK(a.tree(50) == b.tree(50) && t1.size() == 49);
        RandomGen t1g, t2g;  // 時刻 seed でも動く
        RG_CHECK(t1g.range(0, 10) < 10 && t2g.range(0, 10) < 10);
        g_cases += 4;
    }

    // ---- 列 ----
    for (int it = 0; it < 1500 * S; ++it) {
        const int n = (int)rng.range(0, 12);
        const ll l = rng.range(-30, 30), r = l + rng.range(1, 40);
        auto v = rng.vec(n, l, r);
        RG_CHECK((int)v.size() == n && all_in_range(v, l, r));
        auto vc = rng.vec_closed(n, l, r);
        RG_CHECK((int)vc.size() == n && all_in_range(vc, l, r + 1));
        auto vs = rng.vec_sorted(n, l, r);
        RG_CHECK((int)vs.size() == n && all_in_range(vs, l, r) && std::is_sorted(vs.begin(), vs.end()));
        const int nd = (int)std::min<ll>(n, r - l);
        auto vd = rng.vec_distinct(nd, l, r);
        RG_CHECK((int)vd.size() == nd && all_in_range(vd, l, r) && is_distinct(vd));
        auto vsd = rng.vec_sorted_distinct(nd, l, r);
        RG_CHECK((int)vsd.size() == nd && all_in_range(vsd, l, r) && is_distinct(vsd) && std::is_sorted(vsd.begin(), vsd.end()));
        auto rv = rng.real_vec(n, -1.5, 2.5);
        RG_CHECK((int)rv.size() == n);
        for (double d : rv) RG_CHECK(-1.5 <= d && d < 2.5);
        // 範囲ぴったり: 値域全体の順列になる
        auto full = rng.vec_distinct((int)(r - l), l, r);
        std::sort(full.begin(), full.end());
        for (ll i = 0; i < r - l; ++i) RG_CHECK(full[(size_t)i] == l + i);
        g_cases += 6;
    }
    RG_CHECK(rng.vec(0, 0, 1).empty() && rng.vec_distinct(0, 5, 5).empty());
    RG_CHECK(throws([&] { rng.vec_distinct(3, 0, 2); }));
    RG_CHECK(throws([&] { rng.vec_distinct(1, 4, 4); }));
    {
        auto big = rng.vec_distinct(500, LLONG_MIN / 2, LLONG_MAX / 2);  // 値域が巨大
        RG_CHECK(is_distinct(big) && all_in_range(big, LLONG_MIN / 2, LLONG_MAX / 2));
        auto neg = rng.vec_distinct(100, -1000000000000000000LL, 1000000000000000000LL);
        RG_CHECK(is_distinct(neg));
        g_cases += 5;
    }
    for (int it = 0; it < 800 * S; ++it) {
        const int n = (int)rng.range(0, 10);
        auto p = rng.permutation(n);
        auto q = p;
        std::sort(q.begin(), q.end());
        for (int i = 0; i < n; ++i) RG_CHECK(q[(size_t)i] == i);
        auto sh = rng.vec(n, 0, 5);
        auto sh2 = sh;
        rng.shuffle(sh);
        std::sort(sh.begin(), sh.end()), std::sort(sh2.begin(), sh2.end());
        RG_CHECK(sh == sh2);
        const int k = (int)rng.range(0, n + 1);
        auto sub = rng.subset(n, k);
        RG_CHECK((int)sub.size() == k && std::is_sorted(sub.begin(), sub.end()) && std::adjacent_find(sub.begin(), sub.end()) == sub.end());
        for (int x : sub) RG_CHECK(0 <= x && x < n);
        auto bits = rng.subset_bits(n, 0.5);
        RG_CHECK((int)bits.size() == n);
        for (char c : bits) RG_CHECK(c == 0 || c == 1);
        const auto none = rng.subset_bits(n, 0.0);
        RG_CHECK(std::count(none.begin(), none.end(), 1) == 0);
        const auto all1 = rng.subset_bits(n, 1.0);
        RG_CHECK((int)std::count(all1.begin(), all1.end(), 1) == n);
        g_cases += 4;
    }
    {  // sample_distinct: 引数の確認・両方の方式（部分 Fisher–Yates / Floyd）の一様性
        RG_CHECK(rng.sample_distinct(0, 0).empty() && rng.sample_distinct(5, 0).empty());
        RG_CHECK(throws([&] { rng.sample_distinct(3, 4); }) && throws([&] { rng.sample_distinct(3, -1); }));
        for (int it = 0; it < 500 * S; ++it) {
            const ll total = rng.range(1, 80), k = rng.range(0, total + 1);
            auto s = rng.sample_distinct(total, k);
            RG_CHECK((ll)s.size() == k && all_in_range(s, 0, total) && is_distinct(s));
            ++g_cases;
        }
        std::vector<ll> cnt(30, 0);  // total = 30, k = 2 → Floyd。各要素が出る確率 2/30
        for (int i = 0; i < 30000; ++i)
            for (ll x : rng.sample_distinct(30, 2)) ++cnt[(size_t)x];
        RG_CHECK(near_uniform(cnt, 2000, 0.15));
        // total = 6, k = 3 → 部分 Fisher–Yates。全 20 通りの集合が均等
        std::map<std::vector<ll>, ll> sets;
        for (int i = 0; i < 20000; ++i) {
            auto s = rng.sample_distinct(6, 3);
            std::sort(s.begin(), s.end());
            ++sets[s];
        }
        RG_CHECK(sets.size() == 20);
        for (auto& kv : sets) RG_CHECK(kv.second > 750 && kv.second < 1250);
        // total = 40, k = 2 は 4k+16 = 24 < 40 なので Floyd。各要素の出る確率 2/40
        std::vector<ll> m40(40, 0);
        for (int i = 0; i < 40000; ++i)
            for (ll x : rng.sample_distinct(40, 2)) ++m40[(size_t)x];
        RG_CHECK(near_uniform(m40, 2000, 0.15));
        g_cases += 4;
    }
    for (int it = 0; it < 1500 * S; ++it) {  // 分割
        const int k = (int)rng.range(0, 7);
        const ll Sm = k == 0 ? 0 : rng.range(0, 12);
        auto a = rng.partition_nonneg(Sm, k);
        RG_CHECK((int)a.size() == k && std::accumulate(a.begin(), a.end(), 0LL) == Sm);
        for (ll x : a) RG_CHECK(x >= 0);
        if (k >= 1) {
            const ll Sp = k + rng.range(0, 12);
            auto b = rng.partition_pos(Sp, k);
            RG_CHECK((int)b.size() == k && std::accumulate(b.begin(), b.end(), 0LL) == Sp);
            for (ll x : b) RG_CHECK(x >= 1);
        }
        g_cases += 2;
    }
    {
        RG_CHECK(rng.partition_nonneg(0, 0).empty() && rng.partition_nonneg(7, 1) == std::vector<ll>({7}));
        RG_CHECK(rng.partition_pos(4, 4) == std::vector<ll>({1, 1, 1, 1}));
        RG_CHECK(throws([&] { rng.partition_nonneg(3, 0); }) && throws([&] { rng.partition_pos(2, 3); }) && throws([&] { rng.partition_nonneg(-1, 2); }));
        const auto huge = rng.partition_nonneg(1000000000000000000LL, 5);
        RG_CHECK(std::accumulate(huge.begin(), huge.end(), 0LL) == 1000000000000000000LL);
        std::map<std::vector<ll>, ll> c1, c2;
        for (int i = 0; i < 10000; ++i) ++c1[rng.partition_nonneg(3, 3)];
        RG_CHECK(c1.size() == 10);  // C(5,2) = 10 通りが均等
        for (auto& kv : c1) RG_CHECK(kv.second > 780 && kv.second < 1220);
        for (int i = 0; i < 6000; ++i) ++c2[rng.partition_pos(5, 3)];
        RG_CHECK(c2.size() == 6);  // C(4,2) = 6 通り
        for (auto& kv : c2) RG_CHECK(kv.second > 800 && kv.second < 1200);
        std::map<std::vector<int>, ll> perms;
        for (int i = 0; i < 6000; ++i) ++perms[rng.permutation(3)];
        RG_CHECK(perms.size() == 6);
        for (auto& kv : perms) RG_CHECK(kv.second > 800 && kv.second < 1200);
        g_cases += 8;
    }

    // ---- 文字列・区間 ----
    for (int it = 0; it < 1000 * S; ++it) {
        const int len = (int)rng.range(0, 10);
        const int kinds = (int)rng.range(1, 6);
        const std::string s = rng.str_kinds(len, kinds);
        RG_CHECK((int)s.size() == len);
        for (char c : s) RG_CHECK('a' <= c && c < 'a' + kinds);
        const std::string t = rng.str_kinds(len, 2, 'X');
        for (char c : t) RG_CHECK(c == 'X' || c == 'Y');
        const std::string u = rng.str(len, "x#7");
        for (char c : u) RG_CHECK(c == 'x' || c == '#' || c == '7');
        const int n = (int)rng.range(1, 8);
        for (bool emp : {false, true}) {
            const auto iv = rng.interval(n, emp);
            RG_CHECK(0 <= iv.first && iv.second <= n && (emp ? iv.first <= iv.second : iv.first < iv.second));
            const auto ivs = rng.intervals(5, n, emp);
            RG_CHECK(ivs.size() == 5);
            for (auto& p : ivs) RG_CHECK(0 <= p.first && p.second <= n && (emp ? p.first <= p.second : p.first < p.second));
        }
        g_cases += 4;
    }
    RG_CHECK(rng.str(0, "a").empty() && rng.str_kinds(5, 1) == "aaaaa");
    RG_CHECK(throws([&] { rng.str(3, ""); }) && throws([&] { rng.str_kinds(3, 0); }) && throws([&] { rng.interval(0); }));
    {
        std::map<Edge, ll> cnt;  // n = 3 の空でない区間は C(4,2) = 6 通りが均等
        for (int i = 0; i < 6000; ++i) ++cnt[rng.interval(3)];
        RG_CHECK(cnt.size() == 6);
        for (auto& kv : cnt) RG_CHECK(kv.second > 800 && kv.second < 1200);
        std::map<Edge, ll> cnt2;
        for (int i = 0; i < 6000; ++i) ++cnt2[rng.interval(2, true)];
        RG_CHECK(cnt2.size() == 6);  // [0,0],[0,1],[0,2],[1,1],[1,2],[2,2]
        g_cases += 2;
    }

    // ---- 木 ----
    for (int n = 0; n <= 40; ++n) {
        for (int rep = 0; rep < 12 * S; ++rep) {
            const auto t = rng.tree(n);
            RG_CHECK(is_tree(n, t));
            for (bool relabel : {true, false}) {
                const auto p = rng.tree_path(n, relabel);
                RG_CHECK(is_tree(n, p));
                auto dp = degrees(n, p);
                RG_CHECK(n <= 2 || (*std::max_element(dp.begin(), dp.end()) == 2 && std::count(dp.begin(), dp.end(), 1) == 2));
                const auto s = rng.tree_star(n, relabel);
                RG_CHECK(is_tree(n, s));
                auto ds = degrees(n, s);
                RG_CHECK(n <= 1 || *std::max_element(ds.begin(), ds.end()) == n - 1);
                const auto b = rng.tree_binary(n, relabel);
                RG_CHECK(is_tree(n, b));
                auto db = degrees(n, b);
                RG_CHECK(n == 0 || *std::max_element(db.begin(), db.end()) <= 3);
                const int width = 1 + rep % 4;
                const auto d = rng.tree_deep(n, width, relabel);
                RG_CHECK(is_tree(n, d));
                if (!relabel) {  // (親, 子) で親 < 子、親は直前の width 個の中
                    for (int i = 0; i < (int)d.size(); ++i) RG_CHECK(d[(size_t)i].second == i + 1 && d[(size_t)i].second - d[(size_t)i].first <= width && d[(size_t)i].first < d[(size_t)i].second);
                    for (int i = 0; i < (int)b.size(); ++i) RG_CHECK(b[(size_t)i].first < b[(size_t)i].second);
                    std::vector<int> ch((size_t)std::max(n, 1), 0);
                    for (auto& e : b) RG_CHECK(++ch[(size_t)e.first] <= 2);
                }
                g_cases += 4;
            }
            RG_CHECK(rng.tree_deep(n, 1, false).size() == (size_t)std::max(n - 1, 0));
            ++g_cases;
        }
    }
    RG_CHECK(throws([&] { rng.tree(-1); }) && throws([&] { rng.tree_deep(3, 0); }));
    {
        const auto deep = rng.tree_deep(1000, 1, false);  // 幅 1 はパス
        for (int i = 0; i < 999; ++i) RG_CHECK(deep[(size_t)i] == Edge(i, i + 1));
        std::map<std::vector<Edge>, ll> cnt;  // n = 4 のラベル付き木は 4^2 = 16 通りが均等
        for (int i = 0; i < 16000; ++i) ++cnt[normalized(rng.tree(4))];
        RG_CHECK(cnt.size() == 16);
        for (auto& kv : cnt) RG_CHECK(kv.second > 750 && kv.second < 1250);
        std::map<std::vector<Edge>, ll> cnt5;  // n = 5 は 125 通り
        for (int i = 0; i < 25000; ++i) ++cnt5[normalized(rng.tree(5))];
        RG_CHECK(cnt5.size() == 125);
        for (auto& kv : cnt5) RG_CHECK(kv.second > 100 && kv.second < 300);
        g_cases += 4;
    }

    // ---- グラフ ----
    for (int n = 0; n <= 12; ++n) {
        const ll T = (ll)n * (n - 1) / 2;
        // m = 全部（完全グラフ）でも全ての方式を通す
        for (ll m : {0LL, 1LL, T / 2, T - 1, T}) {
            if (m < 0 || m > T) continue;
            const auto g = rng.graph(n, m);
            RG_CHECK((ll)g.size() == m && is_simple(n, g, false));
            if (m == T) {  // 完全グラフ
                RG_CHECK((ll)normalized(g).size() == T);
                const auto q = rng.dag(n, m);
                RG_CHECK((ll)q.size() == T && is_simple(n, q, false) && is_dag(n, q));
            }
            ++g_cases;
        }
    }
    for (int it = 0; it < 3000 * S; ++it) {
        const int n = (int)rng.range(1, 13);
        const ll T = (ll)n * (n - 1) / 2;
        const ll m = rng.range(n - 1, T + 1);
        const auto cg = rng.connected_graph(n, m);
        RG_CHECK((ll)cg.size() == m && is_simple(n, cg, false) && components(n, cg) == 1);
        const ll m2 = rng.range(0, T + 1);
        const auto g = rng.graph(n, m2);
        RG_CHECK((ll)g.size() == m2 && is_simple(n, g, false));
        for (bool relabel : {true, false}) {
            const auto d = rng.dag(n, m2, relabel);
            RG_CHECK((ll)d.size() == m2 && is_simple(n, d, true) && is_dag(n, d));
            RG_CHECK(is_simple(n, d, false));  // (u→v) と (v→u) が両方出ることはない
            if (!relabel)
                for (auto& p : d) RG_CHECK(p.first < p.second);
        }
        const int a = (int)rng.range(0, 7), b = (int)rng.range(0, 7);
        const ll mb = rng.range(0, (ll)a * b + 1);
        const auto bp = rng.bipartite(a, b, mb);
        RG_CHECK((ll)bp.size() == mb);
        std::set<Edge> sb(bp.begin(), bp.end());
        RG_CHECK((ll)sb.size() == mb);
        for (auto& p : bp) RG_CHECK(0 <= p.first && p.first < a && 0 <= p.second && p.second < b);
        g_cases += 4;
    }
    RG_CHECK(rng.connected_graph(0, 0).empty() && rng.connected_graph(1, 0).empty());
    RG_CHECK(throws([&] { rng.connected_graph(5, 3); }) && throws([&] { rng.connected_graph(4, 7); }) && throws([&] { rng.connected_graph(0, 1); }));
    RG_CHECK(throws([&] { rng.graph(4, 7); }) && throws([&] { rng.dag(4, 7); }) && throws([&] { rng.bipartite(2, 3, 7); }) && throws([&] { rng.graph(4, -1); }));
    {
        // 大きめ（疎・密・ちょうど木・ほぼ完全）
        const int n = 300;
        const ll T = (ll)n * (n - 1) / 2;
        for (ll m : {(ll)n - 1, (ll)n, 2LL * n, T / 2, T - 5, T}) {
            const auto cg = rng.connected_graph(n, m);
            RG_CHECK((ll)cg.size() == m && is_simple(n, cg, false) && components(n, cg) == 1);
            const auto g = rng.graph(n, m);
            RG_CHECK((ll)g.size() == m && is_simple(n, g, false));
            const auto d = rng.dag(n, m);
            RG_CHECK((ll)d.size() == m && is_dag(n, d));
            g_cases += 3;
        }
        const auto bp = rng.bipartite(300, 200, 59999);
        RG_CHECK(bp.size() == 59999 && std::set<Edge>(bp.begin(), bp.end()).size() == 59999);
        const auto sparse = rng.graph(2000, 5);  // 疎（Floyd）
        RG_CHECK(sparse.size() == 5 && is_simple(2000, sparse, false));
        g_cases += 2;
        // 一様性: n = 4, m = 2 の単純グラフは C(6,2) = 15 通り
        std::map<std::vector<Edge>, ll> cnt;
        for (int i = 0; i < 15000; ++i) ++cnt[normalized(rng.graph(4, 2))];
        RG_CHECK(cnt.size() == 15);
        for (auto& kv : cnt) RG_CHECK(kv.second > 750 && kv.second < 1250);
        // 連結グラフ n = 4, m = 4: 辺 4 本の組 C(6,4) = 15 通りは全部連結 → 全部出る
        std::map<std::vector<Edge>, ll> cc;
        for (int i = 0; i < 6000; ++i) ++cc[normalized(rng.connected_graph(4, 4))];
        RG_CHECK(cc.size() == 15);
        // 向きがランダム（u < v のみにならない）
        bool rev = false, fwd = false;
        for (auto& p : rng.graph(50, 200)) (p.first > p.second ? rev : fwd) = true;
        RG_CHECK(rev && fwd);
        g_cases += 3;
    }

    // ---- 重み付き ----
    for (int it = 0; it < 500 * S; ++it) {
        const int n = (int)rng.range(1, 10);
        const ll l = rng.range(-5, 5), r = l + rng.range(1, 8);
        const ll T = (ll)n * (n - 1) / 2;
        auto check_w = [&](const std::vector<WEdge>& w) {
            for (auto& x : w) RG_CHECK(std::get<2>(x) >= l && std::get<2>(x) < r);
        };
        const auto t = rng.tree_weighted(n, l, r);
        check_w(t);
        std::vector<Edge> te;
        for (auto& x : t) te.push_back({std::get<0>(x), std::get<1>(x)});
        RG_CHECK(is_tree(n, te));
        const ll m = rng.range(n - 1, T + 1);
        const auto c = rng.connected_graph_weighted(n, m, l, r);
        check_w(c);
        std::vector<Edge> ce;
        for (auto& x : c) ce.push_back({std::get<0>(x), std::get<1>(x)});
        RG_CHECK((ll)c.size() == m && is_simple(n, ce, false) && components(n, ce) == 1);
        const auto g = rng.graph_weighted(n, rng.range(0, T + 1), l, r);
        check_w(g);
        const auto d = rng.dag_weighted(n, rng.range(0, T + 1), l, r, it % 2 == 0);
        check_w(d);
        std::vector<Edge> de;
        for (auto& x : d) de.push_back({std::get<0>(x), std::get<1>(x)});
        RG_CHECK(is_dag(n, de));
        const auto b = rng.bipartite_weighted(3, 4, rng.range(0, 13), l, r);
        check_w(b);
        const auto ww = rng.with_weights(rng.tree_star(n), l, r);
        RG_CHECK((int)ww.size() == std::max(n - 1, 0));
        check_w(ww);
        g_cases += 6;
    }

    // ---- グリッド・点 ----
    for (int it = 0; it < 500 * S; ++it) {
        const int h = (int)rng.range(0, 8), w = (int)rng.range(0, 8);
        for (double p : {0.0, 0.3, 1.0}) {
            const auto g = rng.grid(h, w, p, '#', '.');
            RG_CHECK((int)g.size() == h);
            for (auto& row : g) {
                RG_CHECK((int)row.size() == w);
                for (char c : row) RG_CHECK(c == '#' || c == '.');
                if (p == 0.0) RG_CHECK(row.find('#') == std::string::npos);
                if (p == 1.0) RG_CHECK(row.find('.') == std::string::npos);
            }
            ++g_cases;
        }
        const ll xl = rng.range(-5, 5), yl = rng.range(-5, 5), xr = xl + rng.range(1, 6), yr = yl + rng.range(1, 6);
        const ll area = (xr - xl) * (yr - yl);
        const int n = (int)rng.range(0, std::min<ll>(area, 20) + 1);
        const auto pts = rng.points(n, xl, xr, yl, yr);
        RG_CHECK((int)pts.size() == n && std::set<std::pair<ll, ll>>(pts.begin(), pts.end()).size() == (size_t)n);
        for (auto& p : pts) RG_CHECK(xl <= p.first && p.first < xr && yl <= p.second && p.second < yr);
        const auto full = rng.points((int)area, xl, xr, yl, yr);  // 全マス
        RG_CHECK(std::set<std::pair<ll, ll>>(full.begin(), full.end()).size() == (size_t)area);
        g_cases += 2;
    }
    {
        ll walls = 0;
        const auto g = rng.grid(200, 200, 0.3);
        for (auto& row : g) walls += std::count(row.begin(), row.end(), '#');
        RG_CHECK(walls > 11000 && walls < 13000);
        RG_CHECK(rng.grid(2, 3, 1.0, '@', '_') == std::vector<std::string>({"@@@", "@@@"}));
        RG_CHECK(throws([&] { rng.points(5, 0, 2, 0, 2); }) && throws([&] { rng.points(1, 3, 3, 0, 2); }));
        RG_CHECK(throws([&] { rng.points(100, -2000000000LL, 2000000000LL, -2000000000LL, 2000000000LL); }));  // 面積 1.6×10^19 は long long を超える → 例外
        const auto wide = rng.points(100, 0, 1000000000LL, 0, 1000000000LL);  // 面積 10^18 は可
        RG_CHECK(wide.size() == 100);
        g_cases += 4;
    }

    // ---- 文字列化（読み戻して比べる）----
    for (int it = 0; it < 500 * S; ++it) {
        const int n = (int)rng.range(1, 9);
        const ll T = (ll)n * (n - 1) / 2;
        const auto e = rng.graph(n, rng.range(0, T + 1));
        for (bool one : {true, false}) {
            for (bool hd : {true, false}) {
                std::istringstream is(RandomGen::graph_to_string(n, e, one, hd));
                int nn = n;
                size_t mm = e.size();
                if (hd) is >> nn >> mm;
                RG_CHECK(nn == n && mm == e.size());
                for (size_t i = 0; i < mm; ++i) {
                    int u, v;
                    is >> u >> v;
                    RG_CHECK(u - (one ? 1 : 0) == e[i].first && v - (one ? 1 : 0) == e[i].second);
                }
                std::string rest;
                RG_CHECK(!(is >> rest));
            }
        }
        const auto w = rng.with_weights(e, -50, 50);
        std::istringstream is(RandomGen::graph_to_string(n, w));
        int nn;
        size_t mm;
        is >> nn >> mm;
        RG_CHECK(nn == n && mm == w.size());
        for (size_t i = 0; i < mm; ++i) {
            int u, v;
            ll c;
            is >> u >> v >> c;
            RG_CHECK(u - 1 == std::get<0>(w[i]) && v - 1 == std::get<1>(w[i]) && c == std::get<2>(w[i]));
        }
        const auto v = rng.vec(n, -9, 100);
        std::istringstream iv(RandomGen::vec_to_string(v));
        for (ll x : v) {
            ll y;
            iv >> y;
            RG_CHECK(x == y);
        }
        g_cases += 4;
    }
    RG_CHECK(RandomGen::vec_to_string(std::vector<int>{1, 2, 3}) == "1 2 3\n" && RandomGen::vec_to_string(std::vector<int>{}) == "\n");
    RG_CHECK(RandomGen::vec_to_string(std::vector<int>{1, 2, 3}, ",") == "1,2,3\n");
    RG_CHECK(RandomGen::graph_to_string(3, std::vector<Edge>{{0, 1}, {1, 2}}) == "3 2\n1 2\n2 3\n");
    RG_CHECK(RandomGen::grid_to_string({"#.", ".#", ".."}) == "3 2\n#.\n.#\n..\n" && RandomGen::grid_to_string({"ab"}, false) == "ab\n");
    g_cases += 4;

    std::cout << "[tool_random_gen] random_test: OK (" << g_cases << " cases)\n";
}

static void benchmark() {
    if (TEST_SCALE == 1) std::cout << "[tool_random_gen] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int N = TEST_SCALE == 1 ? 20000 : 200000;
    RandomGen rng(1);
    std::ostringstream os;
    size_t sink = 0;
    auto time = [&](const char* name, auto f) {
        const auto t0 = std::chrono::steady_clock::now();
        sink += f();
        os << " " << name << " " << elapsed_ms(t0) << "ms";
    };
    time("tree", [&] { return rng.tree(N).size(); });
    time("tree_path", [&] { return rng.tree_path(N).size(); });
    time("connected(2N)", [&] { return rng.connected_graph(N, 2LL * N).size(); });
    time("connected(密 n=2000)", [&] { return rng.connected_graph(2000, 1999000LL).size(); });
    time("graph(2N)", [&] { return rng.graph(N, 2LL * N).size(); });
    time("dag(2N)", [&] { return rng.dag(N, 2LL * N).size(); });
    time("vec_distinct", [&] { return rng.vec_distinct(N, 0, 1000000000).size(); });
    time("permutation", [&] { return rng.permutation(N).size(); });
    time("points", [&] { return rng.points(N, 0, 1000000, 0, 1000000).size(); });
    const auto e = rng.connected_graph(N, 2LL * N);
    time("graph_to_string", [&] { return RandomGen::graph_to_string(N, e).size(); });
    std::cout << "[tool_random_gen] benchmark: N = " << N << " :" << os.str() << "  (check " << sink % 1000 << ")\n";
}

}  // namespace rgen_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace rgen_demo {

[[maybe_unused]] static std::string to_s(bool b) { return b ? "true" : "false"; }
[[maybe_unused]] static std::string to_s(const std::string& s) {
    std::string t = "\"";
    for (char c : s) t += (c == '\n' ? std::string("\\n") : std::string(1, c));
    return t + "\"";
}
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
template <class A, class B, class C>
static std::string to_s(const std::tuple<A, B, C>& p);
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
template <class A, class B, class C>
static std::string to_s(const std::tuple<A, B, C>& p) {
    return "(" + to_s(std::get<0>(p)) + ", " + to_s(std::get<1>(p)) + ", " + to_s(std::get<2>(p)) + ")";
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
#define SHOW(expr, comment) rgen_demo::show(#expr, (expr), comment)
#define RUN(...)                    \
    rgen_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

static void demo() {
    banner("ランダム入力生成器（tool_random_gen） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  RandomGen rng(seed): set_seed / next_u64 / range / range_closed / real / coin\n"
              << "                       vec / vec_closed / vec_distinct / vec_sorted / vec_sorted_distinct / real_vec / shuffle / permutation\n"
              << "                       sample_distinct / subset / subset_bits / partition_nonneg / partition_pos / str / str_kinds / interval / intervals\n"
              << "                       tree / tree_path / tree_star / tree_binary / tree_deep / connected_graph / graph / dag / bipartite\n"
              << "                       with_weights / tree_weighted / connected_graph_weighted / graph_weighted / dag_weighted / bipartite_weighted\n"
              << "                       grid / points / graph_to_string / vec_to_string / grid_to_string\n";

    RUN(RandomGen rng(12345));
    api("【1】 rng.range(l, r) / range_closed(l, r) / real(l, r) / coin(p) / set_seed(s) / next_u64()", "long long / double / bool", "整数 [l, r) / [l, r]・実数 [l, r)・確率 p で true", "O(1)");
    SHOW(rng.range(0, 10), "0〜9");
    SHOW(rng.range_closed(1, 6), "サイコロ 1〜6");
    SHOW(rng.real(0, 1), "[0, 1) の実数");
    SHOW(rng.coin(0.3), "30% で true");
    SHOW(rng.next_u64() % 1000, "64 ビット乱数（そのまま使うことは少ない）");
    RUN(rng.set_seed(1));
    note("同じ seed を入れ直すと同じ列が出る（再現用）。RandomGen rng; のように seed を省くと実行ごとに変わる");

    api("【2】 rng.vec(n, l, r) / vec_closed / vec_distinct / vec_sorted / vec_sorted_distinct / real_vec", "vector<long long> / vector<double>", "乱数列。distinct は相異なる値（r − l < n なら例外）", "O(n) 〜 O(n log n)");
    SHOW(rng.vec(6, 1, 10), "[1, 10) の 6 個");
    SHOW(rng.vec_closed(6, 1, 10), "[1, 10] の 6 個");
    SHOW(rng.vec_distinct(5, 1, 10), "相異なる 5 個（順序ランダム）");
    SHOW(rng.vec_sorted(6, 1, 10), "昇順（重複あり）");
    SHOW(rng.vec_sorted_distinct(5, 1, 10), "昇順で相異なる");
    SHOW(rng.real_vec(3, 0, 1), "実数の列");

    api("【3】 rng.permutation(n) / shuffle(v) / subset(n, k) / subset_bits(n, p) / sample_distinct(total, k)", "vector", "順列・シャッフル・部分集合・[0, total) から相異なる k 個", "O(n)");
    SHOW(rng.permutation(6), "0..5 の順列");
    RUN(std::vector<int> a = {1, 2, 3, 4, 5}; rng.shuffle(a));
    SHOW(a, "シャッフル後");
    SHOW(rng.subset(10, 4), "{0..9} の 4 要素（昇順）");
    SHOW(rng.subset_bits(8, 0.5), "各要素を 1/2 で入れた 0/1");
    SHOW(rng.sample_distinct(1000000000000LL, 3), "巨大な範囲から相異なる 3 個");

    api("【4】 rng.partition_nonneg(S, k) / partition_pos(S, k)", "vector<long long>", "和が S の k 個の非負整数 / 正整数（一様）", "O(k log k)");
    SHOW(rng.partition_nonneg(10, 4), "和が 10 の 4 個（0 を含む）");
    SHOW(rng.partition_pos(10, 4), "和が 10 の 4 個（全部 1 以上）");

    api("【5】 rng.str(len, chars) / str_kinds(len, kinds, base)", "std::string", "指定した文字だけの文字列 / 先頭から kinds 種類の文字だけ", "O(len)");
    SHOW(rng.str(8, "01"), "0 と 1 だけ");
    SHOW(rng.str_kinds(8, 3), "'a' 'b' 'c' だけ");
    SHOW(rng.str_kinds(8, 2, 'x'), "'x' 'y' だけ");

    api("【6】 rng.interval(n, allow_empty) / intervals(q, n, allow_empty)", "pair<int,int> / vector", "[0, n) の部分区間 [l, r)（空区間を許すか）", "O(1) / O(q)");
    SHOW(rng.interval(10), "空でない [l, r)");
    SHOW(rng.interval(10, true), "l == r もありうる");
    SHOW(rng.intervals(4, 5), "区間 4 つ");

    api("【7】 rng.tree(n) / tree_path / tree_star / tree_binary / tree_deep", "vector<pair<int,int>>", "木の辺リスト（n−1 本）。relabel = true で番号・向き・順をシャッフル", "O(n)");
    SHOW(rng.tree(6), "一様ランダムな木");
    SHOW(rng.tree_path(5, false), "relabel なし: 0-1-2-3-4");
    SHOW(rng.tree_star(5), "星状（中心はランダム）");
    SHOW(rng.tree_binary(7, false), "二分木っぽい。(親, 子)");
    SHOW(rng.tree_deep(7, 2, false), "深い木（親は直前 2 個から）");

    api("【8】 rng.connected_graph(n, m) / graph(n, m) / dag(n, m) / bipartite(a, b, m)", "vector<pair<int,int>>", "連結グラフ / 一般の単純グラフ / DAG（有向辺 u→v）/ 二部グラフ（左 [0,a)・右 [0,b)）", "O(n + m)");
    SHOW(rng.connected_graph(5, 6), "連結・多重辺なし");
    SHOW(rng.graph(5, 3), "連結とは限らない");
    SHOW(rng.dag(5, 6), "u → v。トポロジカル順はランダム");
    SHOW(rng.dag(5, 6, false), "relabel なし: 必ず u < v");
    SHOW(rng.bipartite(3, 2, 4), "(左の番号, 右の番号)");

    api("【9】 rng.with_weights(edges, l, r) / tree_weighted / connected_graph_weighted / graph_weighted / dag_weighted / bipartite_weighted", "vector<tuple<int,int,long long>>", "重み [l, r) を付けた辺リスト", "O(m)");
    SHOW(rng.with_weights(rng.tree_path(4, false), 1, 10), "既存の辺リストに重みを付ける");
    SHOW(rng.tree_weighted(4, 1, 100), "重み付きの木");
    SHOW(rng.connected_graph_weighted(4, 5, 1, 10), "重み付きの連結グラフ");
    SHOW(rng.graph_weighted(4, 3, 1, 10), "重み付きの一般グラフ");
    SHOW(rng.dag_weighted(4, 4, 1, 10), "重み付き DAG");
    SHOW(rng.bipartite_weighted(2, 2, 3, 1, 10), "重み付き二部グラフ");

    api("【10】 rng.grid(h, w, wall_ratio, wall, empty) / rng.points(n, xl, xr, yl, yr)", "vector<string> / vector<pair<ll,ll>>", "壁の割合を指定したグリッド / 重複しない点", "O(hw) / O(n)");
    SHOW(rng.grid(3, 5, 0.3), "各マスが 30% で '#'");
    SHOW(rng.points(4, 0, 3, 0, 3), "3×3 のマスから相異なる 4 点");

    api("【11】 RandomGen::graph_to_string(n, edges, one_indexed, header) / vec_to_string(v, sep) / grid_to_string(g, header)", "std::string", "AtCoder の入力形式（既定は 1 始まり・先頭に「n m」）", "O(m)");
    RUN(const auto es = rng.tree_path(4, false));
    SHOW(RandomGen::graph_to_string(4, es), "1 始まり・ヘッダ付き");
    SHOW(RandomGen::graph_to_string(4, es, false, false), "0 始まり・ヘッダなし");
    SHOW(RandomGen::graph_to_string(3, rng.with_weights(std::vector<RandomGen::Edge>{{0, 1}, {1, 2}}, 5, 6)), "重み付きは「u v w」");
    SHOW(RandomGen::vec_to_string(std::vector<int>{3, 1, 4}), "1 行に");
    SHOW(RandomGen::grid_to_string({"#.", ".#"}), "「h w」と各行");

    banner("使い方の例: 愚直解と比べるループ");
    code("for (unsigned long long seed = 0; seed < 100000; ++seed) {");
    code("    RandomGen rng(seed);");
    code("    int n = rng.range(1, 8); auto a = rng.vec(n, 0, 10);");
    code("    if (solve(a) != brute(a)) { 入力を出力; break; }   // seed を出しておくと再現できる");
    code("}");
}

}  // namespace rgen_demo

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
    rgen_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    rgen_test::benchmark();    // 速度計測
    rgen_demo::demo();         // 使い方デモ
    return 0;
}
