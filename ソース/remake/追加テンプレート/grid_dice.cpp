// =============================================================================
//  サイコロ（転がす・回す・24 通りの向きの番号化と、グリッド上を転がして進む BFS）   --- AtCoder 用テンプレート
// -----------------------------------------------------------------------------
//  依存ライブラリ : 標準ライブラリのみ（C++17 以上）
//  文字コード     : UTF-8 (BOM 付き)。Windows のコンソールでも文字化けしないよう main で自動設定
//
//  6 面のサイコロの向きを持つ。転がす（北・南・東・西）と、上から見て回す操作で向きが変わる。
//  向きは 24 通りで、0..23 の番号で表せる。(位置, 向き) の状態の BFS に使う。
//    例: 「サイコロを転がして迷路を進み、上の目が条件を満たす最短手数」「回転の合成が 24 通りの群になるかの確認」
//
//  向きの約束（初期配置は下の表のとおり。目の値は変えられる）
//    方向: 上・下・北・南・東・西。北はグリッドで行が小さい方（上）、東は列が大きい方（右）
//    標準のサイコロ: 上 1・下 6・北 5・南 2・東 3・西 4（向かい合う面の和は 7）
//    roll_north : 上の面が北へ、北の面が下へ、下の面が南へ、南の面が上へ（roll_south などは同じ向きの約束）
//    rotate_cw  : 上から見て時計回り（北 → 東 → 南 → 西 → 北）に 90 度回す。上と下は変わらない
//
//  機能一覧（目の値は int。向きの番号は 0..23）                                                      計算量
//    Dice d(values)                       values = {上, 下, 北, 南, 東, 西}（省略で標準のサイコロ）       O(1)
//    d.at(dir) / top() / bottom() / north() / south() / east() / west()   その方向の面の目（dir は Dice::UP など）  O(1)
//    d.faces()                            {上, 下, 北, 南, 東, 西} の目を並べた配列                      O(1)
//    d.roll_north() / roll_south() / roll_east() / roll_west()   転がす                                 O(1)
//    d.rotate_cw() / d.rotate_ccw()       上から見て回す（上と下は変わらない）                             O(1)
//    d.id()                               向きの番号 0..23（初期の向きは 0。見つからなければ −1）          O(24·6)
//    d.set_id(i)                          向きの番号 i にする（0..23 の外は std::out_of_range）            O(1)
//    d.set_top_south(t, s)                上の目が t、南の目が s になる向きにする（見つかれば true。目が 6 通り違うときは一意）  O(24·6)
//    Dice::all_orientations(values)       24 通りの向きの Dice を番号順に並べた vector                    O(24)
//    d == e / d != e                      向きが同じか（目の値は比べない）                                 O(1)
//    dice_grid_bfs(grid, sr, sc, start_id)  グリッド上を転がす BFS（'#' は通れない）。
//                                         dist[(r*W + c)*24 + id] = その状態への最短手数（届かなければ −1）  O(HW·24)
//
//  注意: 向きの番号は「初期の向きからの BFS の到達順」で、番号の大小に意味はない。
//        d == e は向きだけを見る。目が全部違う値のとき、(上の目, 南の目) と向きが 1 対 1 に対応する。
//        dice_grid_bfs の start_id は向きの番号（Dice::id() の値）。grid は長方形（行の長さが同じ）であること。
//        dice_grid_bfs の配列は H·W·24 要素（メモリに注意。600×600 で約 35 MB）。
//  速さの目安: 転がす・回す 2×10^7 回（id 計算なし）約 820 ms、600×600 のグリッドで dice_grid_bfs 約 430 ms（benchmark で実測・Release）
//
//  ファイル構成
//    [テンプレート本体]  ← 提出時はここだけコピーすればよい
//    dice_test::random_test()  … 24 通りの群の性質、愚直モデル（面の位置を回す）との突き合わせ、グリッド BFS の突き合わせ
//    dice_test::benchmark()    … 速度計測
//    dice_demo::demo()         … 全機能の使い方デモ（日本語の説明付き）
// =============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// ======================= ここからテンプレート本体（コピー範囲） =======================
namespace grid_dice_internal {
// lab[方向] = その方向にある面の番号（面の番号 = 初期にその方向にあった面の番号）
using Lab = std::array<int, 6>;
constexpr int kUp = 0, kDown = 1, kNorth = 2, kSouth = 3, kEast = 4, kWest = 5;

// 北へ転がす: 上の面が北へ、北の面が下へ、下の面が南へ、南の面が上へ
inline Lab roll_north(const Lab& a) {
    Lab b = a;
    b[kUp] = a[kSouth];
    b[kNorth] = a[kUp];
    b[kDown] = a[kNorth];
    b[kSouth] = a[kDown];
    return b;
}
// 南へ転がす
inline Lab roll_south(const Lab& a) {
    Lab b = a;
    b[kUp] = a[kNorth];
    b[kSouth] = a[kUp];
    b[kDown] = a[kSouth];
    b[kNorth] = a[kDown];
    return b;
}
// 東へ転がす
inline Lab roll_east(const Lab& a) {
    Lab b = a;
    b[kUp] = a[kWest];
    b[kEast] = a[kUp];
    b[kDown] = a[kEast];
    b[kWest] = a[kDown];
    return b;
}
// 西へ転がす
inline Lab roll_west(const Lab& a) {
    Lab b = a;
    b[kUp] = a[kEast];
    b[kWest] = a[kUp];
    b[kDown] = a[kWest];
    b[kEast] = a[kDown];
    return b;
}
// 上から見て時計回り（北 → 東 → 南 → 西 → 北）に 90 度回す
inline Lab rotate_cw(const Lab& a) {
    Lab b = a;
    b[kEast] = a[kNorth];
    b[kSouth] = a[kEast];
    b[kWest] = a[kSouth];
    b[kNorth] = a[kWest];
    return b;
}
// 上から見て反時計回りに 90 度回す
inline Lab rotate_ccw(const Lab& a) {
    Lab b = a;
    b[kNorth] = a[kEast];
    b[kEast] = a[kSouth];
    b[kSouth] = a[kWest];
    b[kWest] = a[kNorth];
    return b;
}

// 24 通りの向き。初期の向きから転がして BFS した到達順（0 が初期の向き）
inline const std::vector<Lab>& orientations() {
    static const std::vector<Lab> table = [] {
        std::vector<Lab> list{Lab{0, 1, 2, 3, 4, 5}};
        for (std::size_t i = 0; i < list.size(); ++i) {
            const Lab cur = list[i];  // push_back で再確保されるので値でコピーする
            const Lab nexts[4] = {roll_north(cur), roll_south(cur), roll_east(cur), roll_west(cur)};
            for (const Lab& nxt : nexts)
                if (std::find(list.begin(), list.end(), nxt) == list.end()) list.push_back(nxt);
        }
        return list;
    }();
    return table;
}

// transitions()[id][d] = 向き id から d（0:北 1:南 2:東 3:西）へ転がした後の向きの番号
inline const std::array<std::array<int, 4>, 24>& transitions() {
    static const std::array<std::array<int, 4>, 24> table = [] {
        std::array<std::array<int, 4>, 24> t{};
        const auto& o = orientations();
        for (int i = 0; i < 24; ++i) {
            const Lab nxt[4] = {roll_north(o[i]), roll_south(o[i]), roll_east(o[i]), roll_west(o[i])};
            for (int d = 0; d < 4; ++d) t[i][d] = (int)(std::find(o.begin(), o.end(), nxt[d]) - o.begin());
        }
        return t;
    }();
    return table;
}
}  // namespace grid_dice_internal

struct Dice {
    // 方向の番号
    static constexpr int UP = 0, DOWN = 1, NORTH = 2, SOUTH = 3, EAST = 4, WEST = 5;

    // values = {上, 下, 北, 南, 東, 西} の目。省略時は標準のサイコロ（上 1・南 2・東 3）
    explicit Dice(const std::array<int, 6>& values = {1, 6, 5, 2, 3, 4}) : val_(values), lab_{0, 1, 2, 3, 4, 5} {}

    int at(int dir) const { return val_[lab_[dir]]; }
    int top() const { return at(UP); }
    int bottom() const { return at(DOWN); }
    int north() const { return at(NORTH); }
    int south() const { return at(SOUTH); }
    int east() const { return at(EAST); }
    int west() const { return at(WEST); }
    std::array<int, 6> faces() const { return {top(), bottom(), north(), south(), east(), west()}; }

    void roll_north() { lab_ = grid_dice_internal::roll_north(lab_); }
    void roll_south() { lab_ = grid_dice_internal::roll_south(lab_); }
    void roll_east() { lab_ = grid_dice_internal::roll_east(lab_); }
    void roll_west() { lab_ = grid_dice_internal::roll_west(lab_); }
    void rotate_cw() { lab_ = grid_dice_internal::rotate_cw(lab_); }
    void rotate_ccw() { lab_ = grid_dice_internal::rotate_ccw(lab_); }

    // 向きの番号 0..23
    int id() const {
        const auto& t = grid_dice_internal::orientations();
        for (int i = 0; i < 24; ++i)
            if (t[i] == lab_) return i;
        return -1;
    }
    void set_id(int i) { lab_ = grid_dice_internal::orientations().at(i); }

    // 上の目が t、南の目が s になる向きにする（見つかれば true、見つからなければ変えない）
    bool set_top_south(int t, int s) {
        for (int i = 0; i < 24; ++i) {
            Dice cand = *this;
            cand.set_id(i);
            if (cand.top() == t && cand.south() == s) {
                *this = cand;
                return true;
            }
        }
        return false;
    }

    static std::vector<Dice> all_orientations(const std::array<int, 6>& values) {
        std::vector<Dice> res;
        res.reserve(24);
        for (int i = 0; i < 24; ++i) {
            Dice d(values);
            d.set_id(i);
            res.push_back(d);
        }
        return res;
    }

    bool operator==(const Dice& o) const { return lab_ == o.lab_; }  // 向きだけ比べる
    bool operator!=(const Dice& o) const { return !(*this == o); }

   private:
    std::array<int, 6> val_;  // val_[面] = 目
    std::array<int, 6> lab_;  // lab_[方向] = その方向にある面
};

// グリッド上を転がして進む BFS（'#' は通れない。北 = 行が小さい方、東 = 列が大きい方）
// 状態 (行, 列, 向き) の最短手数を dist[(r*W + c)*24 + id] に入れる（届かなければ −1）。start_id は初期の向き
inline std::vector<int> dice_grid_bfs(const std::vector<std::string>& grid, int sr, int sc, int start_id) {
    const int H = (int)grid.size();
    const int W = H ? (int)grid[0].size() : 0;
    std::vector<int> dist((std::size_t)H * W * 24, -1);
    if (H == 0 || sr < 0 || sr >= H || sc < 0 || sc >= W || grid[sr][sc] == '#') return dist;
    const auto& tr = grid_dice_internal::transitions();
    const int dr[4] = {-1, 1, 0, 0}, dc[4] = {0, 0, 1, -1};
    auto key = [W](int r, int c, int id) { return (r * W + c) * 24 + id; };
    std::vector<int> q;  // 状態の番号を並べた列（キューとして使う）
    q.reserve(dist.size());
    dist[key(sr, sc, start_id)] = 0;
    q.push_back(key(sr, sc, start_id));
    for (std::size_t h = 0; h < q.size(); ++h) {
        const int s = q[h];
        const int id = s % 24, cell = s / 24, r = cell / W, c = cell % W;
        for (int d = 0; d < 4; ++d) {
            const int nr = r + dr[d], nc = c + dc[d];
            if (nr < 0 || nr >= H || nc < 0 || nc >= W || grid[nr][nc] == '#') continue;
            const int t = key(nr, nc, tr[id][d]);
            if (dist[t] >= 0) continue;
            dist[t] = dist[s] + 1;
            q.push_back(t);
        }
    }
    return dist;
}
// ======================= ここまでテンプレート本体 =======================


// =============================================================================
//  ランダムテスト・速度計測
// =============================================================================
namespace dice_test {

#if defined(_DEBUG) || defined(_GLIBCXX_DEBUG) || (defined(__GNUC__) && !defined(__OPTIMIZE__))
[[maybe_unused]] static const int TEST_SCALE = 1;
#else
[[maybe_unused]] static const int TEST_SCALE = 8;
#endif

#define DC_CHECK(...)                                                                               \
    do {                                                                                            \
        if (!(__VA_ARGS__)) {                                                                       \
            std::cerr << "[grid_dice] TEST FAILED  line " << __LINE__ << ": " #__VA_ARGS__ "\n"; \
            std::exit(1);                                                                           \
        }                                                                                           \
    } while (0)

// [lo, hi] の一様乱数
[[maybe_unused]] static long long rnd(std::mt19937_64& rng, long long lo, long long hi) {
    const unsigned long long w = (unsigned long long)hi - (unsigned long long)lo + 1;
    return (long long)((unsigned long long)lo + (w == 0 ? rng() : rng() % w));
}
[[maybe_unused]] static long long elapsed_ms(std::chrono::steady_clock::time_point a) {
    return (long long)std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
}

// 愚直モデル: 方向ごとの単位ベクトルを持ち、各操作の回転行列で「面の目」を動かす（Dice の表の組み方とは独立）
using V3 = std::array<int, 3>;
[[maybe_unused]] static const std::array<V3, 6>& unit_dirs() {
    static const std::array<V3, 6> d = {V3{0, 0, 1}, V3{0, 0, -1}, V3{0, 1, 0}, V3{0, -1, 0}, V3{1, 0, 0}, V3{-1, 0, 0}};
    return d;  // 上・下・北・南・東・西（Dice の方向の番号と同じ順）
}
[[maybe_unused]] static V3 map_north(V3 p) { return {p[0], p[2], -p[1]}; }
[[maybe_unused]] static V3 map_south(V3 p) { return {p[0], -p[2], p[1]}; }
[[maybe_unused]] static V3 map_east(V3 p) { return {p[2], p[1], -p[0]}; }
[[maybe_unused]] static V3 map_west(V3 p) { return {-p[2], p[1], p[0]}; }
[[maybe_unused]] static V3 map_cw(V3 p) { return {p[1], -p[0], p[2]}; }
[[maybe_unused]] static V3 map_ccw(V3 p) { return {-p[1], p[0], p[2]}; }

struct NaiveDice {
    std::array<int, 6> val{};  // val[方向] = 目
    template <class F>
    void apply(F f) {  // 方向 k の面が方向 f(k) へ移る
        std::array<int, 6> nv{};
        for (int k = 0; k < 6; ++k) {
            const V3 t = f(unit_dirs()[k]);
            int j = 0;
            while (unit_dirs()[j] != t) ++j;  // 単位ベクトルなので必ず見つかる
            nv[j] = val[k];
        }
        val = nv;
    }
};

static void random_test() {
    std::mt19937_64 rng(20261118);
    long long cases = 0;

    // [1] 向きの群: 24 通り・番号の往復・回転と転がしの恒等関係
    {
        const auto& table = grid_dice_internal::orientations();
        DC_CHECK(table.size() == 24);
        std::set<std::array<int, 6>> distinct(table.begin(), table.end());
        DC_CHECK(distinct.size() == 24);
        std::set<std::pair<int, int>> top_south;  // 標準のサイコロで (上, 南) の組は 24 通り
        for (int i = 0; i < 24; ++i) {
            Dice d;
            d.set_id(i);
            DC_CHECK(d.id() == i);
            top_south.insert({d.top(), d.south()});
            Dice r = d;
            for (int k = 0; k < 4; ++k) r.rotate_cw();
            DC_CHECK(r == d);
            r.rotate_ccw();
            r.rotate_cw();
            DC_CHECK(r == d);
            Dice s = d;
            for (int k = 0; k < 4; ++k) s.roll_north();
            DC_CHECK(s == d);
            s.roll_south();
            s.roll_north();
            s.roll_east();
            s.roll_west();
            DC_CHECK(s == d);
            Dice e = d;
            for (int k = 0; k < 4; ++k) e.roll_east();
            DC_CHECK(e == d);
            cases += 7;
        }
        DC_CHECK(top_south.size() == 24);
        DC_CHECK(Dice::all_orientations({1, 2, 3, 4, 5, 6}).size() == 24);
        // 初期配置（上 1・南 2・東 3）と既定値
        DC_CHECK((Dice().faces() == std::array<int, 6>{1, 6, 5, 2, 3, 4}));
        cases += 3;
    }

    // [2] 愚直モデル（面の位置を回す）とランダムな操作列を比べる
    for (int it = 0; it < 300 * TEST_SCALE; ++it) {
        std::array<int, 6> values{};
        for (int& v : values) v = (int)rnd(rng, -5, 9);  // 同じ目があってもよい
        Dice d(values);
        NaiveDice nd;
        nd.val = values;
        const int ops = (int)rnd(rng, 0, 40);
        for (int t = 0; t < ops; ++t) {
            switch (rnd(rng, 0, 5)) {
                case 0: d.roll_north(); nd.apply(map_north); break;
                case 1: d.roll_south(); nd.apply(map_south); break;
                case 2: d.roll_east(); nd.apply(map_east); break;
                case 3: d.roll_west(); nd.apply(map_west); break;
                case 4: d.rotate_cw(); nd.apply(map_cw); break;
                default: d.rotate_ccw(); nd.apply(map_ccw); break;
            }
            DC_CHECK(d.faces() == nd.val);
            DC_CHECK(d.id() >= 0 && d.id() < 24);
            Dice copy(values);
            copy.set_id(d.id());
            DC_CHECK(copy == d);
            DC_CHECK(copy.faces() == d.faces());
            cases += 3;
        }
    }

    // [3] 目が 6 通り違うとき、(上, 南) の組から向きが一意に決まる
    for (int it = 0; it < 100 * TEST_SCALE; ++it) {
        std::array<int, 6> values = {1, 2, 3, 4, 5, 6};
        std::shuffle(values.begin(), values.end(), rng);
        Dice d(values);
        d.set_id((int)rnd(rng, 0, 23));
        Dice e(values);
        DC_CHECK(e.set_top_south(d.top(), d.south()));
        DC_CHECK(e == d);
        Dice f = e;
        DC_CHECK(!f.set_top_south(d.top(), d.top()));  // 上と南が同じ目はない
        DC_CHECK(f == e);
        cases += 3;
    }

    // [4] グリッド上の BFS: 状態（位置, 向き）の最短手数を、面の目の組を鍵にした愚直な BFS と比べる
    const int DR[4] = {-1, 1, 0, 0}, DC[4] = {0, 0, 1, -1};
    for (int it = 0; it < 120 * TEST_SCALE; ++it) {
        const int H = (int)rnd(rng, 1, 4), W = (int)rnd(rng, 1, 4);
        std::vector<std::string> grid(H, std::string(W, '.'));
        for (auto& row : grid)
            for (char& ch : row)
                if (rnd(rng, 0, 3) == 0) ch = '#';
        const int sr = (int)rnd(rng, 0, H - 1), sc = (int)rnd(rng, 0, W - 1);
        if (grid[sr][sc] == '#') continue;
        std::array<int, 6> values = {1, 2, 3, 4, 5, 6};
        std::shuffle(values.begin(), values.end(), rng);

        std::map<std::vector<int>, int> naive_dist;  // 鍵 = (行, 列, 6 面の目)
        std::vector<std::vector<int>> q;
        std::vector<int> start = {sr, sc};
        for (int k = 0; k < 6; ++k) start.push_back(values[k]);
        naive_dist[start] = 0;
        q.push_back(start);
        for (std::size_t h = 0; h < q.size(); ++h) {
            const std::vector<int> cur = q[h];
            const int base = naive_dist[cur];
            for (int d = 0; d < 4; ++d) {
                const int nr = cur[0] + DR[d], nc = cur[1] + DC[d];
                if (nr < 0 || nr >= H || nc < 0 || nc >= W || grid[nr][nc] == '#') continue;
                NaiveDice nd;
                for (int k = 0; k < 6; ++k) nd.val[k] = cur[2 + k];
                if (d == 0) nd.apply(map_north);
                else if (d == 1) nd.apply(map_south);
                else if (d == 2) nd.apply(map_east);
                else nd.apply(map_west);
                std::vector<int> key = {nr, nc};
                for (int k = 0; k < 6; ++k) key.push_back(nd.val[k]);
                if (!naive_dist.count(key)) {
                    naive_dist[key] = base + 1;
                    q.push_back(key);
                }
            }
        }
        const auto dist = dice_grid_bfs(grid, sr, sc, 0);
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c) {
                std::vector<int> a, b;
                for (const auto& [key, dd] : naive_dist)
                    if (key[0] == r && key[1] == c) a.push_back(dd);
                for (int id = 0; id < 24; ++id) {
                    const int x = dist[(r * W + c) * 24 + id];
                    if (x >= 0) b.push_back(x);
                }
                std::sort(a.begin(), a.end());
                std::sort(b.begin(), b.end());
                DC_CHECK(a == b);
                ++cases;
            }
    }

    std::cout << "[grid_dice] random_test: OK (" << cases << " cases)\n";
}

static void benchmark() {
    std::mt19937_64 rng(1);
    if (TEST_SCALE == 1) std::cout << "[grid_dice] benchmark: (デバッグビルドなので遅い。速度は Release ビルドで確認する)\n";
    const int OPS = TEST_SCALE == 1 ? 200000 : 20000000;
    Dice d;
    long long acc = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < OPS; ++i) {
        switch (rng() % 4) {
            case 0: d.roll_north(); break;
            case 1: d.roll_east(); break;
            case 2: d.rotate_cw(); break;
            default: d.roll_west(); break;
        }
        acc += d.top();
    }
    const long long ms1 = elapsed_ms(t0);

    const int N = TEST_SCALE == 1 ? 60 : 600;
    std::vector<std::string> grid(N, std::string(N, '.'));
    for (auto& row : grid)
        for (char& ch : row)
            if (rng() % 10 == 0) ch = '#';
    grid[0][0] = '.';
    const auto t1 = std::chrono::steady_clock::now();
    const auto dist = dice_grid_bfs(grid, 0, 0, 0);
    const long long ms2 = elapsed_ms(t1);
    long long reached = 0;
    for (int x : dist)
        if (x >= 0) ++reached;
    std::cout << "[grid_dice] benchmark: 転がす・回す " << OPS << " 回 " << ms1 << " ms（確認値 " << acc % 7 << "）\n";
    std::cout << "[grid_dice] benchmark: " << N << "×" << N << " のグリッドで BFS " << ms2 << " ms、到達した状態 " << reached << "\n";
}

}  // namespace dice_test

// =============================================================================
//  使い方デモ
// =============================================================================
namespace dice_demo {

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
template <class T, size_t N>
static std::string to_s(const std::array<T, N>& v);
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
template <class T, size_t N>
static std::string to_s(const std::array<T, N>& v) {
    std::string s = "[";
    for (size_t i = 0; i < N; ++i) s += (i ? ", " : "") + to_s(v[i]);
    return s + "]";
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
#define SHOW(expr, comment) dice_demo::show(#expr, (expr), comment)
#define RUN(...)                  \
    dice_demo::stmt(#__VA_ARGS__); \
    __VA_ARGS__

// 位置 (r, c) に着くまでの最短手数（top_value が −1 なら向きは問わない。0 以上なら上の目がその値になる状態の中で最小）
[[maybe_unused]] static int min_moves_to(const std::vector<int>& dist, int W, int r, int c, int top_value) {
    int best = -1;
    for (int id = 0; id < 24; ++id) {
        const int x = dist[(r * W + c) * 24 + id];
        if (x < 0) continue;
        Dice tmp;
        tmp.set_id(id);
        if (top_value >= 0 && tmp.top() != top_value) continue;
        if (best < 0 || x < best) best = x;
    }
    return best;
}

static void demo() {
    banner("サイコロ（grid_dice） 使い方デモ    見方:  コード  ->  返り値    // 意味");
    std::cout << "\n■ API 一覧\n"
              << "  Dice d(values) / at / top / bottom / north / south / east / west / faces\n"
              << "  roll_north / roll_south / roll_east / roll_west / rotate_cw / rotate_ccw\n"
              << "  id / set_id / set_top_south / all_orientations / ==, !=\n"
              << "  dice_grid_bfs(grid, sr, sc, start_id)\n";

    api("【1】 Dice d（標準のサイコロ）と各面の目", "int", "方向ごとの目。標準は 上 1・下 6・北 5・南 2・東 3・西 4", "O(1)");
    RUN(Dice d);
    SHOW(d.top(), "上");
    SHOW(d.south(), "南");
    SHOW(d.east(), "東");
    SHOW(d.faces(), "上・下・北・南・東・西 の順");

    api("【2】 roll_north / roll_south / roll_east / roll_west", "void", "その方向へ転がす（転がった先の面が上に来る向きが変わる）", "O(1)");
    RUN(d.roll_north());
    SHOW(d.top(), "北へ転がすと、南の面（2）が上に来る");
    RUN(d.roll_east());
    SHOW(d.faces(), "続けて東へ転がした結果");

    api("【3】 rotate_cw / rotate_ccw", "void", "上から見て時計回り・反時計回りに 90 度回す（上と下は変わらない）", "O(1)");
    RUN(Dice e);
    RUN(e.rotate_cw());
    SHOW(e.east(), "時計回り: 北の面（5）が東に来る");
    SHOW(e.south(), "時計回り: 東の面（3）が南に来る");
    RUN(e.rotate_ccw());
    SHOW(e == Dice(), "反時計回りで元に戻る（向きが同じ）");

    api("【4】 id() / set_id(i) / Dice::all_orientations(values)", "int / void / vector<Dice>", "向きの番号 0..23。初期の向きは 0", "O(1) / O(1) / O(24)");
    RUN(Dice f);
    SHOW(f.id(), "初期の向き");
    RUN(f.roll_north());
    SHOW(f.id(), "転がした後の向き");
    RUN(f.set_id(0));
    SHOW(f.faces(), "番号 0 に戻した");
    RUN(auto all = Dice::all_orientations({1, 2, 3, 4, 5, 6}));
    SHOW(all.size(), "24 通りの向き");

    api("【5】 set_top_south(上の目, 南の目)", "bool", "上の目と南の目を指定して向きを決める（見つかれば true）", "O(24·6)");
    RUN(Dice g);
    RUN(bool ok = g.set_top_south(4, 6));
    SHOW(ok, "上 4・南 6 にできるか");
    SHOW(g.faces(), "変わった後の目");
    SHOW(g.set_top_south(1, 1), "上と南が同じ目は作れない");

    api("【6】 dice_grid_bfs(grid, sr, sc, start_id)", "vector<int>", "グリッド上を転がす BFS。dist[(r*W + c)*24 + 向き] = 最短手数（届かなければ −1）", "O(HW·24)");
    RUN(std::vector<std::string> grid = {"...#", "....", ".#.."});
    note("'#' は通れない。左上 (0, 0) から出発");
    RUN(auto dist = dice_grid_bfs(grid, 0, 0, 0));
    SHOW(min_moves_to(dist, 4, 2, 3, -1), "右下 (2, 3) へ向きを問わず行く最短手数");
    SHOW(min_moves_to(dist, 4, 2, 3, 6), "右下に上の目 6 を向けて着く最短手数");
    SHOW(min_moves_to(dist, 4, 0, 3, -1), "壁の右側 (0, 3) は届かない場合は −1");
}

}  // namespace dice_demo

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
    dice_test::random_test();  // ランダムテスト（失敗したらその行を表示して終了）
    dice_test::benchmark();    // 速度計測
    dice_demo::demo();         // 使い方デモ
    return 0;
}
