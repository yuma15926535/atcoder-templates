// =====================================================================
//  Gen.cpp … ストレステスト用のランダムな入力を作る（テストランナーが「./Gen シード 段階」で呼ぶ）
//  main_base（Main_base.cpp）がそのまま入っているので、rep・print などは Main.cpp と同じように使える
//  その下に「入力生成の道具」と「入力の作り方の例（コメント）」が入っている
//  入力の作り方は一番下の gen() に書く（例をコピーして // を外すだけで、たいていの形に対応できる）
// =====================================================================
#pragma region template
#include <bits/stdc++.h>
#include <atcoder/all>
#include <random>
using namespace std;
using namespace atcoder;
using ll = long long;
using ull = unsigned long long;
#define GET_REP(_1,_2,_3,NAME,...) NAME
#define rep3(i,s,n) for(ll i=(s);i<(n);i++)      // [s,n)
#define rep2(i,n) rep3(i,0,n)
#define rep(...) GET_REP(__VA_ARGS__, rep3, rep2)(__VA_ARGS__)
#define erep3(i,s,n) for(ll i=(s);i<=(n);i++)    // [s,n]
#define erep2(i,n) erep3(i,0,n)
#define erep(...) GET_REP(__VA_ARGS__, erep3, erep2)(__VA_ARGS__)
#define rrep3(i,s,n) for(ll i=(s)-1;i>=(n);i--)  // s-1,s-2,...,n
#define rrep2(i,n) rrep3(i,n,0)
#define rrep(...) GET_REP(__VA_ARGS__, rrep3, rrep2)(__VA_ARGS__)
#define nall(a) a.begin(),a.end()
#define rall(a) a.rbegin(),a.rend()
#define YES cout<<"Yes\n"
#define NO cout<<"No\n"
#define YN {cout<<"Yes\n";}else{cout<<"No\n";}
#define BUFF cin.tie(nullptr);ios::sync_with_stdio(false)
#define next_p(v) next_permutation(v.begin(),v.end())
template<class T> using PQ = priority_queue<T, vector<T>>;//大きい順
template<class T> using PQ_g = priority_queue<T, vector<T>, greater<T>>;//小さい順
template<class T> int sizei(const T& x){return (int)x.size();}
template<class T,class U>bool chmax(T& a,const U& b0){const T& b=b0;return a<b?a=b,1:0;}  // 型が違っても使える（chmax(ans, 0) など）。b は a の型にしてから比べる（今までと同じ）
template<class T,class U>bool chmin(T& a,const U& b0){const T& b=b0;return a>b?a=b,1:0;}
template<class T>int sgn(T x){return (x>0)-(x<0);}
inline int popcnt(long long x){return __builtin_popcountll(x);}
const ll LINF = (1LL<<60);
const int INF = (1<<30);
template<class A, class B> istream& operator>>(istream& is, pair<A, B>& p) { is >> p.first >> p.second; return is; }
//template<class A, class B> ostream& operator<<(ostream& os, const pair<A, B>& p) { os << p.first << " " << p.second; return os; }
template<class T> istream& operator>>(istream& is, vector<T>& v) { for(auto& x : v) is >> x; return is; }
//template<class T> ostream& operator<<(ostream& os, const vector<T>& v) {for(int i = 0; i < (int)v.size(); i++) os << v[i] << (i + 1 == (int)v.size() ? "" : " ");return os;}
//cout<<FIXED(15)<<(double)1/7<<'\n';
#define FIXED(n) fixed << setprecision(n)
// Pre-published templates: https://github.com/yuma15926535/atcoder-templates
// グリッドの方向（0 上 1 右 2 下 3 左 / 4 左上 5 右上 6 右下 7 左下。第二世代の Grid::DI / DJ と同じ番号）
constexpr int DI[8]={-1,0,1,0,-1,-1,1,1};
constexpr int DJ[8]={0,1,0,-1,-1,1,1,-1};
inline bool in_grid(ll i,ll j,ll H,ll W){return 0<=i&&i<H&&0<=j&&j<W;}  // (i, j) が H×W の中か
#pragma endregion
#pragma region int_common
// Int128 / UInt128 の入出力（cout << x・cin >> x・debug(x)）、isqrt、parse_fixed
// 第二世代（数学・幾何）の 00_int_common と同じもの。ガード GG_INT_COMMON があるので、第二世代のテンプレートを貼っても二重定義にならない
#ifndef GG_INT_COMMON
#define GG_INT_COMMON
// ---- 整数の共通部分（数学・幾何の第二世代で共通）  Int128 / UInt128 とその入出力、整数の平方根、小数の入力 ----
__extension__ typedef __int128 Int128;            // 128 ビット整数（途中の計算・大きな答え用。cout << / cin >> できる）
__extension__ typedef unsigned __int128 UInt128;  // 符号なし 128 ビット整数

// ---- 整数の平方根 ----
inline long long isqrt(long long n) {  // ⌊√n⌋（n ≤ 0 なら 0）
    if (n <= 0) return 0;
    long long r = (long long)std::sqrt((long double)n);
    while (r > 0 && (Int128)r * r > n) --r;
    while ((Int128)(r + 1) * (r + 1) <= n) ++r;
    return r;
}
inline long long isqrt_ceil(long long n) {  // ⌈√n⌉（n ≤ 0 なら 0）
    if (n <= 0) return 0;
    const long long r = isqrt(n);
    return (Int128)r * r == n ? r : r + 1;
}

// ---- Int128 / UInt128 の文字列化・読み込み・入出力 ----
inline std::string uint128_to_string(UInt128 u) {
    if (u == 0) return "0";
    std::string s;
    while (u) s += char('0' + (int)(u % 10)), u /= 10;
    std::reverse(s.begin(), s.end());
    return s;
}
inline std::string int128_to_string(Int128 v) {
    if (v == 0) return "0";
    const UInt128 u = v < 0 ? (UInt128)0 - (UInt128)v : (UInt128)v;
    return v < 0 ? "-" + uint128_to_string(u) : uint128_to_string(u);
}
// 10 進の文字列を Int128 に（先頭の + / - を受け付ける）。数として読めない・Int128 に収まらないときは止める
inline Int128 parse_int128(const std::string& s) {
    size_t i = 0;
    const bool neg = !s.empty() && s[0] == '-';
    if (!s.empty() && (s[0] == '+' || s[0] == '-')) ++i;
    if (i == s.size()) { std::cerr << "parse_int128: 数字がない: " << s << "\n"; std::abort(); }
    const UInt128 lim = neg ? (UInt128)1 << 127 : ((UInt128)1 << 127) - 1;
    UInt128 u = 0;
    for (; i < s.size(); ++i) {
        const char c = s[i];
        if (c < '0' || c > '9') { std::cerr << "parse_int128: 数として読めない: " << s << "\n"; std::abort(); }
        if (u > (lim - (UInt128)(c - '0')) / 10) { std::cerr << "parse_int128: Int128 に収まらない: " << s << "\n"; std::abort(); }
        u = u * 10 + (UInt128)(c - '0');
    }
    return neg ? (Int128)((UInt128)0 - u) : (Int128)u;
}
inline UInt128 parse_uint128(const std::string& s) {  // 先頭の + を受け付ける。読めない・収まらないときは止める
    size_t i = (!s.empty() && s[0] == '+') ? 1 : 0;
    if (i == s.size()) { std::cerr << "parse_uint128: 数字がない: " << s << "\n"; std::abort(); }
    UInt128 u = 0;
    for (; i < s.size(); ++i) {
        const char c = s[i];
        if (c < '0' || c > '9') { std::cerr << "parse_uint128: 数として読めない: " << s << "\n"; std::abort(); }
        if (u > (~(UInt128)0 - (UInt128)(c - '0')) / 10) { std::cerr << "parse_uint128: UInt128 に収まらない: " << s << "\n"; std::abort(); }
        u = u * 10 + (UInt128)(c - '0');
    }
    return u;
}
inline std::ostream& operator<<(std::ostream& os, Int128 v) { return os << int128_to_string(v); }
inline std::ostream& operator<<(std::ostream& os, UInt128 v) { return os << uint128_to_string(v); }
inline std::istream& operator>>(std::istream& is, Int128& v) {
    std::string s;
    if (is >> s) v = parse_int128(s);
    return is;
}
inline std::istream& operator>>(std::istream& is, UInt128& v) {
    std::string s;
    if (is >> s) v = parse_uint128(s);
    return is;
}

// ---- 小数の入力 ----
// 小数の文字列を 10^k 倍した整数にする（"-1.5", 2 → -150、"3", 2 → 300、".25", 2 → 25）。誤差なし
// 小数点以下に k 桁を超える 0 でない桁があったら止める（黙って切り捨てないため）。long long に収まらないときも止める
inline long long parse_fixed(const std::string& s, int k) {
    size_t i = 0;
    bool neg = false, any = false;
    if (i < s.size() && (s[i] == '+' || s[i] == '-')) neg = (s[i] == '-'), ++i;
    Int128 v = 0;
    const Int128 lim = (Int128)9223372036854775807LL + (neg ? 1 : 0);
    int frac = -1;  // 小数点以下の桁数（小数点がまだなら -1）
    for (; i < s.size(); ++i) {
        const char c = s[i];
        if (c == '.' && frac < 0) { frac = 0; continue; }
        if (c < '0' || c > '9') { std::cerr << "parse_fixed: 数として読めない: " << s << "\n"; std::abort(); }
        any = true;
        if (frac >= 0) {
            if (frac == k) {
                if (c != '0') { std::cerr << "parse_fixed: 小数点以下が " << k << " 桁を超えている: " << s << "\n"; std::abort(); }
                continue;
            }
            ++frac;
        }
        v = v * 10 + (c - '0');
        if (v > lim) { std::cerr << "parse_fixed: long long に収まらない: " << s << "\n"; std::abort(); }
    }
    if (!any) { std::cerr << "parse_fixed: 数字がない: " << s << "\n"; std::abort(); }
    for (int f = std::max(frac, 0); f < k; ++f) {
        v *= 10;
        if (v > lim) { std::cerr << "parse_fixed: long long に収まらない: " << s << "\n"; std::abort(); }
    }
    return (long long)(neg ? -v : v);
}
inline long long read_fixed(int k) {
    std::string s;
    std::cin >> s;
    return parse_fixed(s, k);
}
#endif  // GG_INT_COMMON
#pragma endregion
#pragma region GraphIO
#define GRAPHIO_DEFINED  // 303E.txt（GraphIO）を貼っても二重定義にならないための目印
struct GraphIO {
    // 非重みグラフ入力
    static vector<vector<int>>
    read_unweighted(
        int n,
        int m,
        vector<int>* indeg = nullptr,   // 必要なら渡す
        vector<int>* outdeg = nullptr,  // 必要なら渡す
        bool directed = false,
        int input_index = 1
    ){
        vector<vector<int>> adj(n);
        if(indeg)  indeg->assign(n, 0);
        if(outdeg) outdeg->assign(n, 0);
        for(int i = 0; i < m; i++){
            int u, v;
            cin >> u >> v;
            u -= input_index;
            v -= input_index;
            adj[u].push_back(v);
            if(outdeg) (*outdeg)[u]++;
            if(indeg)  (*indeg)[v]++;
            if(!directed){
                adj[v].push_back(u);
                if(outdeg) (*outdeg)[v]++;
                if(indeg)  (*indeg)[u]++;
            }
        }
        return adj; // RVOでコピーほぼなし
    }
    // 重み付きグラフ入力
    static vector<vector<pair<int,long long>>>
    read_weighted(
        int n,
        int m,
        vector<int>* indeg = nullptr,
        vector<int>* outdeg = nullptr,
        bool directed = false,
        int input_index = 1
    ){
        vector<vector<pair<int,long long>>> adj(n);
        if(indeg)  indeg->assign(n, 0);
        if(outdeg) outdeg->assign(n, 0);
        for(int i = 0; i < m; i++){
            int u, v;
            long long w;
            cin >> u >> v >> w;
            u -= input_index;
            v -= input_index;
            adj[u].push_back({v, w});
            if(outdeg) (*outdeg)[u]++;
            if(indeg)  (*indeg)[v]++;
            if(!directed){
                adj[v].push_back({u, w});
                if(outdeg) (*outdeg)[v]++;
                if(indeg)  (*indeg)[u]++;
            }
        }
        return adj;
    }
};
#pragma endregion
#pragma region debug
#define DEBUG_TEMPLATE_DEFINED  // DebugTemplate.txt を貼っても二重定義にならないための目印
// ===== debug color =====
#define DBG_RESET "\033[0m"
#define DBG_CYAN "\033[36m"
#define DBG_COLOR DBG_CYAN
template<class T,class=void>struct is_iter:std::false_type{};
template<class T>struct is_iter<T,std::void_t<decltype(begin(std::declval<T>())),decltype(end(std::declval<T>()))>>:std::true_type{};
template<class T>constexpr bool is_iter_v=is_iter<T>::value&&!std::is_same_v<T,std::string>;
// 先にまとめて宣言しておく（入れ子（vector<queue<int>>・map<int, vector<pair<int,int>>> など）でも表示できるように）
template<class A,class B> ostream&operator<<(ostream&os,const pair<A,B>&p);
template<class...Ts> ostream&operator<<(ostream&os,const tuple<Ts...>&t);
template<class T> std::enable_if_t<is_iter_v<T>,ostream&> operator<<(ostream&os,const T&v);
template<class T,class C> ostream&operator<<(ostream&os,queue<T,C> q);
template<class T,class C> ostream&operator<<(ostream&os,stack<T,C> s);
template<class T,class C,class F> ostream&operator<<(ostream&os,priority_queue<T,C,F> q);
template<class A,class B>
ostream&operator<<(ostream&os,const pair<A,B>&p){return os<<p.first<<","<<p.second;}
template<size_t I,class...Ts>
void _tuple_out(ostream&os,const tuple<Ts...>&t){
    if constexpr(I<sizeof...(Ts)){
        if(I) os<<",";
        os<<get<I>(t);
        _tuple_out<I+1>(os,t);
    }
}
template<class...Ts>
ostream&operator<<(ostream&os,const tuple<Ts...>&t){
    _tuple_out<0>(os,t);
    return os;
}
template<class T>
std::enable_if_t<is_iter_v<T>,ostream&>
operator<<(ostream&os,const T&v){
    using V = std::decay_t<decltype(*begin(v))>;
    if constexpr(is_iter_v<V>){
        bool first_row=true;
        os<<"\n";
        for(auto&&row:v){
            if(!first_row) os<<"\n";
            first_row=false;
            bool f=0;
            for(auto&&x:row){
                if(f) os<<" ";
                os<<x;
                f=1;
            }
        }
    }
    else{
        os<<"[";
        bool f=0;
        for(auto&&x:v){
            if(f) os<<", ";
            os<<x;
            f=1;
        }
        os<<"]";
    }
    return os;
}
// queue・stack・priority_queue は取り出す順に表示（コピーしてから取り出すので元は変わらない）
template<class T,class C> ostream&operator<<(ostream&os,queue<T,C> q){
    os<<"[";
    for(bool f=0;!q.empty();q.pop(),f=1){if(f)os<<", ";os<<q.front();}
    return os<<"]";
}
template<class T,class C> ostream&operator<<(ostream&os,stack<T,C> s){
    os<<"[";
    for(bool f=0;!s.empty();s.pop(),f=1){if(f)os<<", ";os<<s.top();}
    return os<<"]";
}
template<class T,class C,class F> ostream&operator<<(ostream&os,priority_queue<T,C,F> q){
    os<<"[";
    for(bool f=0;!q.empty();q.pop(),f=1){if(f)os<<", ";os<<q.top();}
    return os<<"]";
}
// 名前の列を一番外側のカンマで切る（max(a, b) や "a,b" の中のカンマでは切らない）
inline const char*_dbg_comma(const char*s){
    int depth=0;
    char quote=0;
    for(;*s;++s){
        if(quote){ if(*s=='\\'&&s[1]) ++s; else if(*s==quote) quote=0; continue; }
        if(*s=='"'||*s=='\'') quote=*s;
        else if(*s=='('||*s=='['||*s=='{') ++depth;
        else if(*s==')'||*s==']'||*s=='}') --depth;
        else if(*s==','&&depth==0) return s;
    }
    return nullptr;
}
inline void _dbg_out(const char*){}
template<class T,class...U>
void _dbg_out(const char*names,T&&x,U&&...y){
    while(*names==' ') ++names;
    const char*comma=_dbg_comma(names);
    if(!comma){
        cerr<<names<<" = "<<x;
        if constexpr(sizeof...(y)>0){ cerr<<" | "; _dbg_out("?",y...); }
        return;
    }
    cerr.write(names,comma-names)<<" = "<<x<<" | ";
    _dbg_out(comma+1,y...);
}
template<class...T>
void _dbg(int line,const char*names,T&&...x){
    cerr<<DBG_COLOR<<"[L"<<line<<"] ";
    if constexpr(sizeof...(x)==0) cerr<<"========================================";
    else _dbg_out(names,x...);
    cerr<<"\n"<<DBG_RESET;
}
// run.shを引数ありで実行するとdebug有効、なしだと無効
// debug(a, b) → [L行番号] a = 1 | b = 2 と表示。debug() は区切り線
#ifdef LOCAL
#define debug(...) _dbg(__LINE__, #__VA_ARGS__ , ##__VA_ARGS__)
#else
#define debug(...)
#endif
#pragma endregion
#pragma region output
// 答えの出力（cout << vector は debug 用の表示 [1, 2, 3] になるので、答えの出力には下を使う）
//   print(a, b, v)  … 空白区切りで 1 行。vector・set などは中身を空白区切り、pair は「a b」。print() は改行だけ
//   print_lines(v)  … 1 要素 1 行（vector<string> のグリッド、1 行に 1 つずつ出す答えなど）。要素が vector なら空白区切り
template<class A,class B> void _print_one(const pair<A,B>&p);
template<class T> void _print_one(const T&x){
    if constexpr(is_iter_v<T>&&!std::is_convertible_v<const T&,std::string_view>){
        bool f=0;
        for(auto&&y:x){ if(f) cout<<' '; _print_one(y); f=1; }
    }
    else cout<<x;
}
template<class A,class B> void _print_one(const pair<A,B>&p){ _print_one(p.first); cout<<' '; _print_one(p.second); }
template<class...T> void print(const T&...a){ int k=0; ((cout<<(k++?" ":""),_print_one(a)),...); cout<<'\n'; }
template<class T> void print_lines(const T&v){ for(auto&&x:v){ _print_one(x); cout<<'\n'; } }
#pragma endregion
#pragma region gen_tools
// =====================================================================
//  入力生成の道具（Gen.cpp 専用）
//  テストランナーが「./Gen シード 段階」で呼ぶ。シードと段階が同じなら、毎回同じ入力になる
//
//  【段階（STAGE）と大きさの上限】
//    段階は 1〜5。ストレステストの最初は 1（とても小さい）で、時間がたつと 5 まで大きくなる
//    下の N_MAX などは段階に合わせて自動で決まる（表は gen_init の中）。問題に合わせて gen() の最初で上書きしてよい
//      例: 愚直解が N! の全探索なら    N_MAX = min(N_MAX, 8LL);
//          値を 1〜3 に絞って衝突を増やすなら V_MAX = 3;
//    段階  1     2     3     4     5
//    N_MAX 2     4     6     8     10      … 個数（N、文字列の長さなど）
//    V_MAX 3     5     10    100   10^9    … 値の大きさ
//    Q_MAX 2     3     5     8     10      … クエリの個数
//    H_MAX 2     3     4     5     6       … グリッドの行数（W_MAX も同じ）
//    K_MAX 2     3     4     6     10      … K など、ほかのパラメータ
//    CHARS "ab"  "abc" "abc" "abcd" a〜z   … 文字列に使う文字
//
//  【目次】（Ctrl+F で「■」を検索）
//    ■乱数   rnd・rnd_b（端の値が出やすい）・rnd_real・coin・rnd_weighted・pick・shuffled・rnd_n・rnd_v
//    ■数列   rand_vec・rand_vec_distinct・rand_vec_sorted・rand_perm・rand_sum_vec・rand_mat
//    ■区間   rand_lr（閉区間）・rand_lr_half（半開区間）・rand_intervals
//    ■文字列 rand_str・rand_palindrome・rand_paren・rand_balanced・rand_bin
//    ■グリッド rand_grid・rand_grid_chars・put_random
//    ■木     rand_tree・rand_path_tree・rand_star_tree・rand_parents
//    ■グラフ rnd_m・rand_graph・rand_dag・rand_bipartite・rand_functional・add_weights
//    ■点・数 rand_points・rand_prime・rand_big・rand_decimal
//    ■出力   print（main_base のもの。数列を空白区切りで 1 行）・print_lines（1 要素 1 行）・print_edges（辺を 1 本 1 行）
//  頂点番号は、道具の中ではすべて 0 始まり。出力するときに print_edges(e, 1) のように 1 始まりにする
// =====================================================================

mt19937_64 gen_rng(1);
int STAGE = 3;
ll N_MAX = 6, V_MAX = 10, Q_MAX = 5, H_MAX = 4, W_MAX = 4, K_MAX = 4;
string CHARS = "abc";

// 生成の途中で条件がおかしいときに止める（例: 異なる値が N 個取れない）
inline void gen_check(bool ok, const char* msg){ if (!ok) { cerr << "Gen: " << msg << "\n"; exit(1); } }

// gen_init(argc, argv) … シードと段階を受け取って、上限を段階に合わせる（main の最初で呼ぶ）
inline void gen_init(int argc, char* argv[]){
    unsigned long long seed = argc > 1 ? stoull(argv[1]) : (unsigned long long)chrono::steady_clock::now().time_since_epoch().count();
    STAGE = argc > 2 ? stoi(argv[2]) : 3;
    STAGE = max(1, min(5, STAGE));
    gen_rng.seed(seed);
    const int s = STAGE - 1;
    const ll n_[] = {2, 4, 6, 8, 10}, v_[] = {3, 5, 10, 100, 1000000000}, q_[] = {2, 3, 5, 8, 10}, h_[] = {2, 3, 4, 5, 6}, k_[] = {2, 3, 4, 6, 10};
    const char* c_[] = {"ab", "abc", "abc", "abcd", "abcdefghijklmnopqrstuvwxyz"};
    N_MAX = n_[s], V_MAX = v_[s], Q_MAX = q_[s], H_MAX = W_MAX = h_[s], K_MAX = k_[s], CHARS = c_[s];
}

// ---------------------------------------------------------------------
// ■乱数
// ---------------------------------------------------------------------
// rnd(lo, hi) … lo 以上 hi 以下の整数（一様）
inline ll rnd(ll lo, ll hi){ gen_check(lo <= hi, "rnd: lo > hi"); return uniform_int_distribution<ll>(lo, hi)(gen_rng); }
// rnd_b(lo, hi) … lo 以上 hi 以下の整数。1/4 の確率で lo、1/4 で hi（端の値でのバグを見つけやすい）
inline ll rnd_b(ll lo, ll hi){ const ll t = rnd(0, 3); return t == 0 ? lo : t == 1 ? hi : rnd(lo, hi); }
// rnd_real(lo, hi) … lo 以上 hi 未満の実数
inline double rnd_real(double lo, double hi){ return uniform_real_distribution<double>(lo, hi)(gen_rng); }
// coin(p = 0.5) … 確率 p で true
inline bool coin(double p = 0.5){ return rnd_real(0, 1) < p; }
// rnd_weighted(w) … 添字 i を重み w[i] に比例する確率で返す（例: rnd_weighted({3, 1, 1}) → 0 が 60%）
inline int rnd_weighted(const vector<double>& w){ return discrete_distribution<int>(w.begin(), w.end())(gen_rng); }
// pick(v) … v のどれか 1 つ（v は空でないこと）。shuffled(v) … ランダムに並べ替えたコピー
template<class V> auto pick(const V& v){ gen_check(!v.empty(), "pick: 空"); return v[rnd(0, (ll)v.size() - 1)]; }
template<class V> V shuffled(V v){ shuffle(v.begin(), v.end(), gen_rng); return v; }
// rnd_n(lo = 1) … lo 以上 N_MAX 以下。rnd_v(lo = 1) … lo 以上 V_MAX 以下
inline ll rnd_n(ll lo = 1){ return rnd(lo, max(lo, N_MAX)); }
inline ll rnd_v(ll lo = 1){ return rnd(lo, max(lo, V_MAX)); }

// ---------------------------------------------------------------------
// ■数列
// ---------------------------------------------------------------------
// rand_vec(n, lo, hi) … 長さ n、各要素 lo 以上 hi 以下
inline vector<ll> rand_vec(ll n, ll lo, ll hi){ vector<ll> a(n); for (auto& x : a) x = rnd(lo, hi); return a; }
// rand_vec_distinct(n, lo, hi) … 長さ n、各要素 lo 以上 hi 以下で、すべて異なる（並びはランダム）
inline vector<ll> rand_vec_distinct(ll n, ll lo, ll hi){
    gen_check(hi - lo + 1 >= n, "rand_vec_distinct: 範囲が狭くて異なる値が足りない");
    set<ll> s;
    if (hi - lo + 1 <= 4 * n) {
        vector<ll> all;
        for (ll x = lo; x <= hi; x++) all.push_back(x);
        all = shuffled(all);
        all.resize(n);
        return all;
    }
    vector<ll> a;
    while ((ll)a.size() < n) { const ll x = rnd(lo, hi); if (s.insert(x).second) a.push_back(x); }
    return a;
}
// rand_vec_sorted(n, lo, hi, strict = false) … 小さい順に並んだ数列（strict = true なら狭義単調増加）
inline vector<ll> rand_vec_sorted(ll n, ll lo, ll hi, bool strict = false){
    vector<ll> a = strict ? rand_vec_distinct(n, lo, hi) : rand_vec(n, lo, hi);
    sort(a.begin(), a.end());
    return a;
}
// rand_perm(n, base = 1) … base, base+1, …, base+n−1 の順列
inline vector<ll> rand_perm(ll n, ll base = 1){ vector<ll> p(n); iota(p.begin(), p.end(), base); return shuffled(p); }
// rand_sum_vec(n, sum, lo = 0) … 長さ n、合計 sum、各要素 lo 以上（sum ≥ n × lo であること）
inline vector<ll> rand_sum_vec(ll n, ll sum, ll lo = 0){
    gen_check(n >= 1 && sum >= n * lo, "rand_sum_vec: 合計が小さすぎる");
    const ll rest = sum - n * lo;
    vector<ll> cut = rand_vec(n - 1, 0, rest);
    cut.push_back(0), cut.push_back(rest);
    sort(cut.begin(), cut.end());
    vector<ll> a(n);
    for (ll i = 0; i < n; i++) a[i] = cut[i + 1] - cut[i] + lo;
    return a;
}
// rand_mat(h, w, lo, hi) … h 行 w 列、各要素 lo 以上 hi 以下（出力は print_lines(m)）
inline vector<vector<ll>> rand_mat(ll h, ll w, ll lo, ll hi){ vector<vector<ll>> m(h); for (auto& r : m) r = rand_vec(w, lo, hi); return m; }

// ---------------------------------------------------------------------
// ■区間
// ---------------------------------------------------------------------
// rand_lr(lo, hi) … lo ≤ l ≤ r ≤ hi の閉区間 (l, r)（「L R」形式の入力用）
inline pair<ll, ll> rand_lr(ll lo, ll hi){ ll l = rnd(lo, hi), r = rnd(lo, hi); if (l > r) swap(l, r); return {l, r}; }
// rand_lr_half(n) … 0 ≤ l < r ≤ n の半開区間 (l, r)（空でない）
inline pair<ll, ll> rand_lr_half(ll n){ gen_check(n >= 1, "rand_lr_half: n < 1"); ll l = rnd(0, n), r = rnd(0, n - 1); if (r >= l) r++; if (l > r) swap(l, r); return {l, r}; }
// rand_intervals(k, lo, hi) … 閉区間 (l, r) を k 個（重なってよい）
inline vector<pair<ll, ll>> rand_intervals(ll k, ll lo, ll hi){ vector<pair<ll, ll>> v(k); for (auto& p : v) p = rand_lr(lo, hi); return v; }

// ---------------------------------------------------------------------
// ■文字列
// ---------------------------------------------------------------------
// rand_str(n, chars = CHARS) … chars の文字だけでできた長さ n の文字列（例: rand_str(n, "ABC")、rand_str(n, ".#")）
inline string rand_str(ll n, const string& chars = CHARS){ string s(n, ' '); for (auto& c : s) c = pick(chars); return s; }
// rand_palindrome(n, chars = CHARS) … 長さ n の回文
inline string rand_palindrome(ll n, const string& chars = CHARS){ string s = rand_str(n, chars); for (ll i = 0; i < n / 2; i++) s[n - 1 - i] = s[i]; return s; }
// rand_paren(n) … '(' と ')' からなる長さ n の文字列（正しい括弧列とは限らない）
inline string rand_paren(ll n){ return rand_str(n, "()"); }
// rand_balanced(n) … 長さ 2n の正しい括弧列
inline string rand_balanced(ll n){
    string s;
    ll open = 0, close = 0;
    while (open < n || close < n) {
        if (open < n && (close == open || coin())) s += '(', open++;
        else s += ')', close++;
    }
    return s;
}
// rand_bin(n) … '0' と '1' からなる長さ n の文字列
inline string rand_bin(ll n){ return rand_str(n, "01"); }

// ---------------------------------------------------------------------
// ■グリッド（出力は print_lines(g)）
// ---------------------------------------------------------------------
// rand_grid(h, w, p_wall = 0.3, floor = '.', wall = '#') … 各マスが確率 p_wall で wall、それ以外は floor
inline vector<string> rand_grid(ll h, ll w, double p_wall = 0.3, char floor = '.', char wall = '#'){
    vector<string> g(h, string(w, floor));
    for (auto& r : g) for (auto& c : r) if (coin(p_wall)) c = wall;
    return g;
}
// rand_grid_chars(h, w, chars) … 各マスを chars のどれかで埋める（例: rand_grid_chars(H, W, "RGB")）
inline vector<string> rand_grid_chars(ll h, ll w, const string& chars){ vector<string> g(h); for (auto& r : g) r = rand_str(w, chars); return g; }
// put_random(g, c, on = '.') … 文字 on のマスのどれか 1 つを c にして、その位置 (i, j) を返す
//   on のマスがなければ、英字（すでに置いた S など）以外のマスを c にする
//   S と G を置く: put_random(g, 'S'); put_random(g, 'G');
inline pair<ll, ll> put_random(vector<string>& g, char c, char on = '.'){
    vector<pair<ll, ll>> cand;
    for (ll i = 0; i < (ll)g.size(); i++) for (ll j = 0; j < (ll)g[i].size(); j++) if (g[i][j] == on) cand.push_back({i, j});
    if (cand.empty()) for (ll i = 0; i < (ll)g.size(); i++) for (ll j = 0; j < (ll)g[i].size(); j++) if (!isalpha((unsigned char)g[i][j])) cand.push_back({i, j});
    if (cand.empty()) for (ll i = 0; i < (ll)g.size(); i++) for (ll j = 0; j < (ll)g[i].size(); j++) cand.push_back({i, j});
    auto [i, j] = pick(cand);
    g[i][j] = c;
    return {i, j};
}

// ---------------------------------------------------------------------
// ■木（辺 (u, v) の一覧。頂点は 0 始まり、番号と辺の順番はランダム）
// ---------------------------------------------------------------------
// _relabel … 頂点番号をランダムに付け替え、辺の順番と向きもランダムにする
inline vector<pair<int, int>> _relabel(vector<pair<int, int>> e, int n){
    vector<ll> p = rand_perm(n, 0);
    for (auto& [u, v] : e) { u = (int)p[u], v = (int)p[v]; if (coin()) swap(u, v); }
    return shuffled(e);
}
// rand_path_tree(n) … 一直線の木（深い木でのバグを見つける）。rand_star_tree(n) … 1 つの頂点に全部がつながった木
inline vector<pair<int, int>> rand_path_tree(ll n){ vector<pair<int, int>> e; for (int i = 1; i < n; i++) e.push_back({i - 1, i}); return _relabel(e, (int)n); }
inline vector<pair<int, int>> rand_star_tree(ll n){ vector<pair<int, int>> e; for (int i = 1; i < n; i++) e.push_back({0, i}); return _relabel(e, (int)n); }
// rand_tree(n) … ランダムな木（n − 1 本の辺）。いろいろな形（ばらばら・細長い・星形・二分木っぽい）が混ざる
inline vector<pair<int, int>> rand_tree(ll n){
    vector<pair<int, int>> e;
    if (n <= 1) return e;
    const int kind = rnd_weighted({4, 1, 1, 1, 1});
    if (kind == 1) return rand_path_tree(n);
    if (kind == 2) return rand_star_tree(n);
    if (kind == 0) {  // Prüfer 列から（すべての木が同じ確率）
        if (n == 2) return _relabel({{0, 1}}, 2);
        vector<ll> seq = rand_vec(n - 2, 0, n - 1);
        vector<int> deg(n, 1);
        for (ll x : seq) deg[x]++;
        for (ll x : seq) for (int v = 0; v < n; v++) if (deg[v] == 1) { e.push_back({v, (int)x}); deg[v]--, deg[x]--; break; }
        int u = -1, w = -1;
        for (int v = 0; v < n; v++) if (deg[v] == 1) { if (u < 0) u = v; else w = v; }
        e.push_back({u, w});
        return _relabel(e, (int)n);
    }
    for (int i = 1; i < n; i++) {
        int p;
        if (kind == 3) p = (int)rnd(max(0, i - 3), i - 1);  // 細長い
        else p = (i - 1) / 2;                               // 二分木
        e.push_back({p, i});
    }
    return _relabel(e, (int)n);
}
// rand_parents(n, base = 1) … 「p_2 p_3 … p_N（p_i < i）」形式の親の一覧（長さ n − 1。値は base 始まり）
inline vector<ll> rand_parents(ll n, ll base = 1){
    vector<ll> p;
    const int kind = rnd_weighted({3, 1, 1});
    for (ll i = 1; i < n; i++) p.push_back(base + (kind == 0 ? rnd(0, i - 1) : kind == 1 ? i - 1 : rnd(max(0LL, i - 2), i - 1)));
    return p;
}

// ---------------------------------------------------------------------
// ■グラフ（辺 (u, v) の一覧。頂点は 0 始まり）
// ---------------------------------------------------------------------
// max_edges(n, directed, self_loop) … 多重辺なしで張れる辺の最大本数
inline ll max_edges(ll n, bool directed = false, bool self_loop = false){ return (directed ? n * (n - 1) : n * (n - 1) / 2) + (self_loop ? n : 0); }
// rnd_m(n, lo = 0) … 単純な無向グラフで張れる本数の範囲で、lo 以上のランダムな辺の本数（連結にしたいなら lo = n − 1）
inline ll rnd_m(ll n, ll lo = 0){ return rnd(min(lo, max_edges(n)), max_edges(n)); }
// rand_graph(n, m, connected = false, directed = false, self_loop = false, multi = false) … 辺 m 本のランダムなグラフ
//   connected = true なら連結（有向なら向きを無視して連結）。m が多すぎるときは張れる最大本数にする
inline vector<pair<int, int>> rand_graph(ll n, ll m, bool connected = false, bool directed = false, bool self_loop = false, bool multi = false){
    if (!multi) m = min(m, max_edges(n, directed, self_loop));
    if (n == 1 && !self_loop && !multi) m = 0;
    vector<pair<int, int>> e;
    set<pair<int, int>> used;
    auto key = [&](int u, int v){ return directed ? make_pair(u, v) : make_pair(min(u, v), max(u, v)); };
    if (connected && n >= 2) {
        gen_check(m >= n - 1, "rand_graph: 連結にするには辺が n − 1 本以上いる");
        for (auto [u, v] : rand_tree(n)) { e.push_back({u, v}); used.insert(key(u, v)); }
    }
    if (!multi && (ll)e.size() < m && m * 2 > max_edges(n, directed, self_loop)) {  // 密なときは候補を全部並べて選ぶ
        vector<pair<int, int>> cand;
        for (int u = 0; u < n; u++) for (int v = directed ? 0 : u; v < n; v++) {
            if (u == v && !self_loop) continue;
            if (!used.count(key(u, v))) cand.push_back({u, v});
        }
        cand = shuffled(cand);
        for (auto& c : cand) { if ((ll)e.size() >= m) break; e.push_back(c); }
    }
    while ((ll)e.size() < m) {
        int u = (int)rnd(0, n - 1), v = (int)rnd(0, n - 1);
        if (u == v && !self_loop) continue;
        if (!multi && !used.insert(key(u, v)).second) continue;
        e.push_back({u, v});
    }
    for (auto& [u, v] : e) if (!directed && coin()) swap(u, v);
    return shuffled(e);
}
// rand_dag(n, m) … 閉路のない有向グラフ（辺 m 本、多重辺なし。トポロジカル順はランダム）
inline vector<pair<int, int>> rand_dag(ll n, ll m){
    vector<ll> ord = rand_perm(n, 0);
    auto e = rand_graph(n, m);
    for (auto& [u, v] : e) { u = (int)ord[u], v = (int)ord[v]; }
    vector<ll> pos(n);
    for (ll i = 0; i < n; i++) pos[ord[i]] = i;
    for (auto& [u, v] : e) if (pos[u] > pos[v]) swap(u, v);
    return e;
}
// rand_bipartite(n1, n2, m) … 左 n1 頂点・右 n2 頂点の二部グラフの辺 (a, b)（a は 0..n1−1、b は 0..n2−1、多重辺なし）
inline vector<pair<int, int>> rand_bipartite(ll n1, ll n2, ll m){
    m = min(m, n1 * n2);
    vector<pair<int, int>> all;
    for (int a = 0; a < n1; a++) for (int b = 0; b < n2; b++) all.push_back({a, b});
    all = shuffled(all);
    all.resize(m);
    return all;
}
// rand_functional(n, base = 1, no_self = false) … 各 i に行き先 a_i を 1 つ決めた列（a_i は base..base+n−1。no_self なら a_i ≠ i）
inline vector<ll> rand_functional(ll n, ll base = 1, bool no_self = false){
    vector<ll> a(n);
    for (ll i = 0; i < n; i++) {
        if (no_self) { gen_check(n >= 2, "rand_functional: n = 1 で no_self"); ll x = rnd(0, n - 2); if (x >= i) x++; a[i] = x + base; }
        else a[i] = rnd(0, n - 1) + base;
    }
    return a;
}
// add_weights(e, lo, hi) … 辺に lo 以上 hi 以下の重みを付ける（(u, v, w) の一覧）
inline vector<tuple<int, int, ll>> add_weights(const vector<pair<int, int>>& e, ll lo, ll hi){
    vector<tuple<int, int, ll>> r;
    for (auto [u, v] : e) r.push_back({u, v, rnd(lo, hi)});
    return r;
}
// print_edges(e, base = 1) … 辺を 1 本 1 行で出力（頂点番号に base を足す）。重み付き (u, v, w) にも使える
inline void print_edges(const vector<pair<int, int>>& e, int base = 1){ for (auto [u, v] : e) cout << u + base << ' ' << v + base << '\n'; }
inline void print_edges(const vector<tuple<int, int, ll>>& e, int base = 1){ for (auto [u, v, w] : e) cout << u + base << ' ' << v + base << ' ' << w << '\n'; }

// ---------------------------------------------------------------------
// ■点・数
// ---------------------------------------------------------------------
// rand_points(n, lo, hi, distinct = true) … x, y がそれぞれ lo 以上 hi 以下の点を n 個（distinct なら同じ点なし）
inline vector<pair<ll, ll>> rand_points(ll n, ll lo, ll hi, bool distinct = true){
    if (distinct) gen_check((hi - lo + 1) * (hi - lo + 1) >= n, "rand_points: 範囲が狭くて異なる点が足りない");
    set<pair<ll, ll>> s;
    vector<pair<ll, ll>> p;
    while ((ll)p.size() < n) {
        pair<ll, ll> q = {rnd(lo, hi), rnd(lo, hi)};
        if (distinct && !s.insert(q).second) continue;
        p.push_back(q);
    }
    return p;
}
// rand_prime(lo, hi) … lo 以上 hi 以下の素数（範囲に素数があること）
inline ll rand_prime(ll lo, ll hi){
    auto isp = [](ll n){ if (n < 2) return false; for (ll d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; };
    for (int t = 0; t < 100000; t++) { const ll x = rnd(lo, hi); if (isp(x)) return x; }
    for (ll x = lo; x <= hi; x++) if (isp(x)) return x;
    gen_check(false, "rand_prime: 範囲に素数がない");
    return -1;
}
// rand_big(digits) … ちょうど digits 桁の正の整数を文字列で（long long に収まらない大きな数の入力用）
inline string rand_big(ll digits){ string s = rand_str(digits, "0123456789"); if (digits > 1 && s[0] == '0') s[0] = (char)('1' + rnd(0, 8)); if (digits == 1 && s[0] == '0') s[0] = '1'; return s; }
// rand_decimal(lo, hi, k) … lo 以上 hi 以下で、小数点以下ちょうど k 桁の数を文字列で（例: rand_decimal(0, 10, 2) → "3.07"）
inline string rand_decimal(ll lo, ll hi, int k){
    ll p = 1;
    for (int i = 0; i < k; i++) p *= 10;
    const ll x = rnd(lo * p, hi * p);
    const ll ax = x < 0 ? -x : x;
    string s = (x < 0 ? "-" : "") + to_string(ax / p);
    if (k > 0) { string f = to_string(ax % p); s += "." + string(k - f.size(), '0') + f; }
    return s;
}
#pragma endregion
#pragma region gen_examples
// =====================================================================
//  入力の作り方の例（使うものを下の gen() にコピーして、行頭の // を外す。VS Code なら行を選んで Ctrl+/）
//  Ctrl+F で「例」と問題の形（「グリッド」「木」「クエリ」など）を検索すると早い
//  制約に合わせて、範囲（1 以上・V_MAX 以下など）を直すこと
// =====================================================================

// ---- 例1: N と長さ N の数列 ---------------------------------------------------
//  N
//  A_1 … A_N
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_vec(n, 1, V_MAX));

// ---- 例2: N K と長さ N の数列 -------------------------------------------------
//  N K
//  A_1 … A_N
// ll n = rnd_n(), k = rnd(1, n);
// cout << n << ' ' << k << '\n';
// print(rand_vec(n, 1, V_MAX));

// ---- 例3: N と 2 つの数列 -----------------------------------------------------
//  N
//  A_1 … A_N
//  B_1 … B_N
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_vec(n, 1, V_MAX));
// print(rand_vec(n, 1, V_MAX));

// ---- 例4: N M と長さの違う 2 つの数列 -----------------------------------------
//  N M
//  A_1 … A_N
//  B_1 … B_M
// ll n = rnd_n(), m = rnd_n();
// cout << n << ' ' << m << '\n';
// print(rand_vec(n, 1, V_MAX));
// print(rand_vec(m, 1, V_MAX));

// ---- 例5: N 行に 2 つずつの値 --------------------------------------------------
//  N
//  A_1 B_1
//  …
//  A_N B_N
// ll n = rnd_n();
// cout << n << '\n';
// rep(i, n) cout << rnd(1, V_MAX) << ' ' << rnd(1, V_MAX) << '\n';

// ---- 例6: 値がすべて異なる数列 -------------------------------------------------
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_vec_distinct(n, 1, max(V_MAX, n)));

// ---- 例7: 小さい順に並んだ数列（時刻・座標など。狭義なら true） -------------------
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_vec_sorted(n, 1, max(V_MAX, n), true));

// ---- 例8: 順列 P ---------------------------------------------------------------
//  N
//  P_1 … P_N
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_perm(n));

// ---- 例9: 負の数を含む数列 -----------------------------------------------------
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_vec(n, -V_MAX, V_MAX));

// ---- 例10: 端の値が多い数列（0・最大値などでのバグ探し） --------------------------
// ll n = rnd_b(1, N_MAX);
// cout << n << '\n';
// vector<ll> a(n); for (auto& x : a) x = rnd_b(1, V_MAX);
// print(a);

// ---- 例11: 合計が決まっている数列 -----------------------------------------------
// ll n = rnd_n(), s = rnd(n, n * 3);
// cout << n << ' ' << s << '\n';
// print(rand_sum_vec(n, s, 1));

// ---- 例12: 文字列 S -----------------------------------------------------------
//  S
// cout << rand_str(rnd_n()) << '\n';

// ---- 例13: 文字列 2 つ（S と T） ------------------------------------------------
// cout << rand_str(rnd_n()) << '\n';
// cout << rand_str(rnd_n()) << '\n';

// ---- 例14: N と長さ N の文字列（大文字・数字など、使う文字を指定） -------------------
//  N
//  S
// ll n = rnd_n();
// cout << n << '\n' << rand_str(n, "ABC") << '\n';

// ---- 例15: N 個の文字列 --------------------------------------------------------
//  N
//  S_1
//  …
//  S_N
// ll n = rnd_n();
// cout << n << '\n';
// rep(i, n) cout << rand_str(rnd(1, N_MAX)) << '\n';

// ---- 例16: 回文になりやすい文字列 ------------------------------------------------
// cout << (coin() ? rand_palindrome(rnd_n()) : rand_str(rnd_n())) << '\n';

// ---- 例17: 括弧列（正しいもの・そうでないものを半々） ------------------------------
// ll n = rnd(1, N_MAX / 2 + 1);
// cout << (coin() ? rand_balanced(n) : rand_paren(2 * n)) << '\n';

// ---- 例18: 0 と 1 の文字列 -------------------------------------------------------
// cout << rand_bin(rnd_n()) << '\n';

// ---- 例19: グリッド（. と #） -----------------------------------------------------
//  H W
//  S_1
//  …
//  S_H
// ll h = rnd(1, H_MAX), w = rnd(1, W_MAX);
// cout << h << ' ' << w << '\n';
// print_lines(rand_grid(h, w, 0.3));

// ---- 例20: スタート S とゴール G のあるグリッド -------------------------------------
// ll h = rnd(1, H_MAX), w = rnd(1, W_MAX);
// if (h * w < 2) w = 2;
// auto g = rand_grid(h, w, 0.3);
// put_random(g, 'S'); put_random(g, 'G');
// cout << h << ' ' << w << '\n';
// print_lines(g);

// ---- 例21: スタートとゴールを座標で与えるグリッド ------------------------------------
//  H W
//  si sj gi gj（1 始まり）
//  S_1 … S_H
// ll h = rnd(1, H_MAX), w = rnd(1, W_MAX);
// auto g = rand_grid(h, w, 0.3);
// auto [si, sj] = put_random(g, '.'); auto [gi, gj] = put_random(g, '.');
// cout << h << ' ' << w << '\n' << si + 1 << ' ' << sj + 1 << ' ' << gi + 1 << ' ' << gj + 1 << '\n';
// print_lines(g);

// ---- 例22: いろいろな文字のグリッド ------------------------------------------------
// ll h = rnd(1, H_MAX), w = rnd(1, W_MAX);
// cout << h << ' ' << w << '\n';
// print_lines(rand_grid_chars(h, w, "RGB"));

// ---- 例23: 数のグリッド（行列） ---------------------------------------------------
//  H W
//  A_{1,1} … A_{1,W}
//  …
// ll h = rnd(1, H_MAX), w = rnd(1, W_MAX);
// cout << h << ' ' << w << '\n';
// print_lines(rand_mat(h, w, 1, V_MAX));

// ---- 例24: 木（N と N − 1 本の辺） -------------------------------------------------
//  N
//  u_1 v_1
//  …
// ll n = rnd_n();
// cout << n << '\n';
// print_edges(rand_tree(n), 1);

// ---- 例25: 重み付きの木 ------------------------------------------------------------
// ll n = rnd_n();
// cout << n << '\n';
// print_edges(add_weights(rand_tree(n), 1, V_MAX), 1);

// ---- 例26: 根付き木（親の番号 p_2 … p_N、p_i < i） -----------------------------------
//  N
//  p_2 … p_N
// ll n = rnd(2, max(2LL, N_MAX));
// cout << n << '\n';
// print(rand_parents(n));

// ---- 例27: 無向グラフ（単純。連結とは限らない） ----------------------------------------
//  N M
//  u_1 v_1
//  …
// ll n = rnd_n(), m = rnd_m(n);
// cout << n << ' ' << m << '\n';
// print_edges(rand_graph(n, m), 1);

// ---- 例28: 連結な無向グラフ ---------------------------------------------------------
// ll n = rnd_n(), m = rnd_m(n, n - 1);
// cout << n << ' ' << m << '\n';
// print_edges(rand_graph(n, m, true), 1);

// ---- 例29: 重み付きの連結グラフ（最短路など） ------------------------------------------
//  N M
//  u_1 v_1 w_1
// ll n = rnd_n(), m = rnd_m(n, n - 1);
// cout << n << ' ' << m << '\n';
// print_edges(add_weights(rand_graph(n, m, true), 1, V_MAX), 1);

// ---- 例30: 有向グラフ（自己ループ・多重辺なし） -----------------------------------------
// ll n = rnd_n(), m = rnd(0, max_edges(n, true));
// cout << n << ' ' << m << '\n';
// print_edges(rand_graph(n, m, false, true), 1);

// ---- 例31: DAG（閉路のない有向グラフ） ------------------------------------------------
// ll n = rnd_n(), m = rnd_m(n);
// cout << n << ' ' << m << '\n';
// print_edges(rand_dag(n, m), 1);

// ---- 例32: 自己ループ・多重辺ありのグラフ ---------------------------------------------
// ll n = rnd_n(), m = rnd(0, N_MAX);
// cout << n << ' ' << m << '\n';
// print_edges(rand_graph(n, m, false, false, true, true), 1);

// ---- 例33: 各頂点の行き先 A_i（functional graph） ----------------------------------------
//  N
//  A_1 … A_N
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_functional(n));

// ---- 例34: 二部グラフ ----------------------------------------------------------------
//  N1 N2 M
//  a_1 b_1
// ll n1 = rnd_n(), n2 = rnd_n(), m = rnd(0, n1 * n2);
// cout << n1 << ' ' << n2 << ' ' << m << '\n';
// print_edges(rand_bipartite(n1, n2, m), 1);

// ---- 例35: クエリ（種類ごとに形が違う） ------------------------------------------------
//  N Q
//  A_1 … A_N
//  1 x v   … A_x を v にする
//  2 l r   … A_l + … + A_r を答える
// ll n = rnd_n(), q = rnd(1, Q_MAX);
// cout << n << ' ' << q << '\n';
// print(rand_vec(n, 1, V_MAX));
// rep(i, q){
//     ll t = rnd(1, 2);
//     if (t == 1) cout << 1 << ' ' << rnd(1, n) << ' ' << rnd(1, V_MAX) << '\n';
//     else { auto [l, r] = rand_lr(1, n); cout << 2 << ' ' << l << ' ' << r << '\n'; }
// }

// ---- 例36: 区間クエリ（L R が Q 個） ----------------------------------------------------
//  N Q
//  A_1 … A_N
//  L_1 R_1
// ll n = rnd_n(), q = rnd(1, Q_MAX);
// cout << n << ' ' << q << '\n';
// print(rand_vec(n, 1, V_MAX));
// rep(i, q){ auto [l, r] = rand_lr(1, n); cout << l << ' ' << r << '\n'; }

// ---- 例37: 答えを出すクエリが必ず 1 つはある（種類の出やすさを変える） ------------------------
// ll q = rnd(1, Q_MAX);
// cout << q << '\n';
// rep(i, q){
//     ll t = (i == q - 1) ? 3 : rnd_weighted({2, 1, 1}) + 1;  // 1 が出やすい。最後は必ず 3
//     if (t == 1) cout << 1 << ' ' << rnd(1, V_MAX) << '\n';
//     else cout << t << '\n';
// }

// ---- 例38: 文字列とクエリ（1 文字変更・部分文字列の判定） --------------------------------
//  N Q
//  S
//  1 x c
//  2 l r
// ll n = rnd_n(), q = rnd(1, Q_MAX);
// cout << n << ' ' << q << '\n' << rand_str(n) << '\n';
// rep(i, q){
//     if (coin()) cout << 1 << ' ' << rnd(1, n) << ' ' << pick(CHARS) << '\n';
//     else { auto [l, r] = rand_lr(1, n); cout << 2 << ' ' << l << ' ' << r << '\n'; }
// }

// ---- 例39: 複数のテストケース ----------------------------------------------------------
//  T
//  （各ケース）N
//             A_1 … A_N
// ll t = rnd(1, 3);
// cout << t << '\n';
// rep(tc, t){
//     ll n = rnd_n();
//     cout << n << '\n';
//     print(rand_vec(n, 1, V_MAX));
// }

// ---- 例40: 平面上の点 --------------------------------------------------------------------
//  N
//  X_1 Y_1
// ll n = rnd_n();
// cout << n << '\n';
// for (auto [x, y] : rand_points(n, -V_MAX, V_MAX)) cout << x << ' ' << y << '\n';

// ---- 例41: 区間がたくさん（L_i R_i） --------------------------------------------------------
// ll n = rnd_n();
// cout << n << '\n';
// for (auto [l, r] : rand_intervals(n, 1, max(V_MAX, 2LL))) cout << l << ' ' << r << '\n';

// ---- 例42: とても大きな数（文字列で読む問題）----------------------------------------------
// cout << rand_big(rnd(1, 30)) << '\n';

// ---- 例43: 小数の入力（小数点以下 2 桁など） -------------------------------------------------
// ll n = rnd_n();
// cout << n << '\n';
// rep(i, n) cout << rand_decimal(0, 100, 2) << (i + 1 < n ? ' ' : '\n');

// ---- 例44: 1 つの整数だけ（N や X が大きいとき。愚直で間に合う範囲に） -------------------------
// cout << rnd(1, 1000) << '\n';

// ---- 例45: 素数・約数がらみ ------------------------------------------------------------------
// cout << rand_prime(2, 100) << ' ' << rnd(1, 1000) << '\n';

// ---- 例46: 行列（N×N の対称行列・距離など） ---------------------------------------------------
// ll n = rnd_n();
// vector<vector<ll>> d(n, vector<ll>(n, 0));
// rep(i, n) rep(j, i + 1, n) d[i][j] = d[j][i] = rnd(1, V_MAX);
// cout << n << '\n';
// print_lines(d);

// ---- 例47: 上三角だけの入力（D_{1,2} … D_{1,N} / D_{2,3} … のような形） ------------------------
// ll n = rnd(2, max(2LL, N_MAX));
// cout << n << '\n';
// rep(i, n - 1) print(rand_vec(n - 1 - i, 1, V_MAX));

// ---- 例48: 2 つの順列・置換 -------------------------------------------------------------------
// ll n = rnd_n();
// cout << n << '\n';
// print(rand_perm(n));
// print(rand_perm(n));

// ---- 例49: 制約をすべて満たすまで作り直す（条件が複雑なとき） -----------------------------------
// while (true) {
//     ll n = rnd_n();
//     vector<ll> a = rand_vec(n, 1, V_MAX);
//     bool ok = true;   // ← ここに条件を書く（例: ok = accumulate(a.begin(), a.end(), 0LL) % 2 == 0;）
//     if (!ok) continue;
//     cout << n << '\n';
//     print(a);
//     break;
// }

// ---- 例50: 文字種が多い文字列（英小文字すべて） --------------------------------------------------
// cout << rand_str(rnd_n(), "abcdefghijklmnopqrstuvwxyz") << '\n';
#pragma endregion

// =====================================================================
//  入力の作り方はここ（上の「例」からコピーして、行頭の // を外す）
//  ・出力する形は問題の「入力」の欄とそろえる（数列は print、グリッドは print_lines、辺は print_edges）
//  ・制約（1 ≤ N、値の範囲、異なる、連結 など）は必ず守る。守れていない入力では Main と Naive の答えが比べられない
//  ・大きさを変えたいときは、最初に N_MAX = …; などと書く（上の「段階と大きさの上限」を参照）
//  ・今は「例1」が入っている
// =====================================================================
void gen(){
    ll n = rnd_n();
    cout << n << '\n';
    print(rand_vec(n, 1, V_MAX));
}

int main(int argc, char* argv[]){
    BUFF;
    gen_init(argc, argv);  // ランナーから受け取ったシードと段階で準備する（消さない）
    gen();
    return 0;
}
