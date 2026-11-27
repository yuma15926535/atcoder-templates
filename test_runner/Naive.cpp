// =====================================================================
//  Naive.cpp … ストレステスト用の愚直解（テストランナーが Main.cpp と答えを比べる）
//  main_base（Main_base.cpp）がそのまま入っているので、Main.cpp と同じ書き方ができる
//  その下に「愚直解の道具」（全探索・列挙・グリッド・グラフ・分数・多倍長など）が入っている
//  愚直解は一番下の solv() に書く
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
#pragma region naive_tools
// =====================================================================
//  愚直解の道具（Naive.cpp 専用）
//  上の main_base はそのまま入っているので、rep・print・chmax・debug などは Main.cpp と同じように使える
//  ここから下の道具は「速さより、短く・間違えずに書けること」を優先している
//
//  【列挙の関数の共通ルール】
//    for_each_○○(..., f) は、見つけたものを 1 つずつ f に渡す
//    f が bool を返す関数なら、true を返した時点で列挙を打ち切る（void を返す f ならすべて列挙する）
//    関数の返り値は「途中で打ち切ったか」（true = 打ち切った）
//    f に渡す配列は読み取り専用（書き換えたいときはコピーしてから）
//
//  【目次】（Ctrl+F で「■」を検索すると各見出しに飛べる）
//    ■列挙   bit全探索・部分集合・順列・重複順列・組合せ・重複組合せ・集合の分割・整数の分割・和の分け方
//            区間・ペア・3つ組・列の切り方・部分列・文字列・括弧列・ペアの作り方・格子の道順・グリッドの塗り方・ラベル付きの木
//    ■探索   状態のBFS・2人ゲームの勝敗・メモ化再帰
//    ■数学   切り捨て・切り上げの割り算・べき乗・素数・約数・素因数分解・オイラーのφ・nCr・階乗・桁・進数・mex
//    ■分数   Frac（誤差なしの分数。modint への変換つき）
//    ■多倍長 BigInt（桁数の制限なしの整数）
//    ■配列   合計・最大・最小・並べ替え・重複削除・反転・個数・位置・転倒数・累積和・順列か・ランレングス・転置・回転
//    ■文字列 回文・部分列か・出現回数・部分文字列すべて・大文字小文字・共通接頭辞
//    ■グリッド 読み込み・BFS・つながりの個数・文字の位置
//    ■グラフ 隣接リスト・BFS・全点対・Floyd・Dijkstra・連結・成分数・閉路・DAG・トポロジカル順・二部グラフ・木か・親と深さ・単純パスの列挙
//    ■幾何   外積・内積・距離の2乗・線分の交差・多角形の面積
//    ■行列   行列の積・べき乗（modint でも使える）
// =====================================================================

// f を呼び、f が bool を返すならその値を返す（true = 打ち切り）
template<class F, class... A> bool _nv_call(F& f, A&&... a){
    if constexpr (std::is_same_v<std::invoke_result_t<F&, A&&...>, bool>) return f(std::forward<A>(a)...);
    else { f(std::forward<A>(a)...); return false; }
}

// ---------------------------------------------------------------------
// ■列挙
// ---------------------------------------------------------------------

// for_each_mask(n, f(mask))  … 0 〜 2^n − 1 のすべての mask（bit全探索）
//   for_each_mask(N, [&](ll mask){ ll s = 0; rep(i, N) if (mask >> i & 1) s += A[i]; if (s == K) ans++; });
template<class F> bool for_each_mask(int n, F f){
    for (ll m = 0; m < (1LL << n); m++) if (_nv_call(f, (ll)m)) return true;
    return false;
}
// for_each_kbit_mask(n, k, f(mask)) … 0 〜 2^n − 1 のうち、立っている bit がちょうど k 個の mask（小さい順）
template<class F> bool for_each_kbit_mask(int n, int k, F f){
    if (k < 0 || k > n) return false;
    if (k == 0) return _nv_call(f, 0LL);
    for (ll m = (1LL << k) - 1; m < (1LL << n);) {
        if (_nv_call(f, (ll)m)) return true;
        const ll c = m & -m, r = m + c;
        m = (((r ^ m) >> 2) / c) | r;
    }
    return false;
}
// for_each_subset(n, f(idx)) … 0..n−1 から選ぶ選び方すべて（idx = 選んだ添字の一覧、小さい順。空も含む）
//   for_each_subset(N, [&](const vector<int>& idx){ ll s = 0; for (int i : idx) s += A[i]; chmax(ans, s); });
template<class F> bool for_each_subset(int n, F f){
    vector<int> idx;
    for (ll m = 0; m < (1LL << n); m++) {
        idx.clear();
        for (int i = 0; i < n; i++) if (m >> i & 1) idx.push_back(i);
        if (_nv_call(f, (const vector<int>&)idx)) return true;
    }
    return false;
}
// for_each_submask(mask, f(sub)) … mask の部分集合すべて（mask 自身と 0 も含む。大きい順）
template<class F> bool for_each_submask(ll mask, F f){
    for (ll s = mask;; s = (s - 1) & mask) {
        if (_nv_call(f, (ll)s)) return true;
        if (s == 0) break;
    }
    return false;
}

// for_each_perm(n, f(p)) … 0..n−1 の順列すべて（辞書順、n! 個）
//   for_each_perm(N, [&](const vector<int>& p){ ll d = 0; rep(i, N - 1) d += dist[p[i]][p[i + 1]]; chmin(ans, d); });
template<class F> bool for_each_perm(int n, F f){
    vector<int> p(n);
    iota(p.begin(), p.end(), 0);
    do { if (_nv_call(f, (const vector<int>&)p)) return true; } while (next_permutation(p.begin(), p.end()));
    return false;
}
// for_each_perm_of(v, f(p)) … v の並べ替えすべて（同じ値どうしは区別しない。辞書順）。文字列にも使える
//   for_each_perm_of(S, [&](const string& t){ if (is_palindrome(t)) cnt++; });
template<class V, class F> bool for_each_perm_of(V v, F f){
    sort(v.begin(), v.end());
    do { if (_nv_call(f, (const V&)v)) return true; } while (next_permutation(v.begin(), v.end()));
    return false;
}

// for_each_seq(n, lo, hi, f(a)) … 長さ n で、各要素が lo 以上 hi 以下の数列すべて（重複順列。辞書順、(hi−lo+1)^n 個）
//   for_each_seq(N, 1, M, [&](const vector<ll>& a){ if (ok(a)) cnt++; });
template<class F> bool for_each_seq(int n, ll lo, ll hi, F f){
    if (n > 0 && lo > hi) return false;
    vector<ll> a(n, lo);
    while (true) {
        if (_nv_call(f, (const vector<ll>&)a)) return true;
        int i = n - 1;
        while (i >= 0 && a[i] == hi) a[i] = lo, i--;
        if (i < 0) return false;
        a[i]++;
    }
}
// for_each_seq_ranges(r, f(a)) … i 番目の要素が r[i].first 以上 r[i].second 以下の数列すべて（要素ごとに範囲が違うとき）
template<class F> bool for_each_seq_ranges(const vector<pair<ll, ll>>& r, F f){
    const int n = (int)r.size();
    for (auto& [lo, hi] : r) if (lo > hi) return false;
    vector<ll> a(n);
    for (int i = 0; i < n; i++) a[i] = r[i].first;
    while (true) {
        if (_nv_call(f, (const vector<ll>&)a)) return true;
        int i = n - 1;
        while (i >= 0 && a[i] == r[i].second) a[i] = r[i].first, i--;
        if (i < 0) return false;
        a[i]++;
    }
}

// for_each_comb(n, k, f(c)) … 0..n−1 から k 個選ぶ組合せすべて（c は小さい順。辞書順、nCk 個）
template<class F> bool for_each_comb(int n, int k, F f){
    if (k < 0 || k > n) return false;
    vector<int> c(k);
    iota(c.begin(), c.end(), 0);
    while (true) {
        if (_nv_call(f, (const vector<int>&)c)) return true;
        int i = k - 1;
        while (i >= 0 && c[i] == n - k + i) i--;
        if (i < 0) return false;
        c[i]++;
        for (int j = i + 1; j < k; j++) c[j] = c[j - 1] + 1;
    }
}
// for_each_multicomb(n, k, f(c)) … 0..n−1 から重複を許して k 個選ぶ選び方すべて（c は小さい順で、同じ値が続いてよい）
template<class F> bool for_each_multicomb(int n, int k, F f){
    if (k < 0 || (n <= 0 && k > 0)) return false;
    vector<int> c(k, 0);
    while (true) {
        if (_nv_call(f, (const vector<int>&)c)) return true;
        int i = k - 1;
        while (i >= 0 && c[i] == n - 1) i--;
        if (i < 0) return false;
        c[i]++;
        for (int j = i + 1; j < k; j++) c[j] = c[i];
    }
}

// for_each_set_partition(n, f(g, k)) … n 個のものをグループに分ける分け方すべて（ベル数個）
//   g[i] = i 番目が入るグループの番号（0..k−1）、k = グループの数。グループの並び順は区別しない
//   ちょうど K グループにしたいときは f の中で if (k != K) return; とする
template<class F> bool for_each_set_partition(int n, F f){
    vector<int> g(n, 0);
    bool stop = false;
    auto rec = [&](auto&& self, int i, int k) -> void {
        if (stop) return;
        if (i == n) { if (_nv_call(f, (const vector<int>&)g, (int)k)) stop = true; return; }
        for (int c = 0; c <= k && !stop; c++) { g[i] = c; self(self, i + 1, max(k, c + 1)); }
    };
    rec(rec, 0, 0);
    return stop;
}
// for_each_int_partition(n, f(parts)) … n を正の整数の和で表す方法すべて（順番は区別しない。parts は大きい順）
//   例 n = 4 → {4} {3,1} {2,2} {2,1,1} {1,1,1,1}
template<class F> bool for_each_int_partition(ll n, F f){
    vector<ll> parts;
    bool stop = false;
    auto rec = [&](auto&& self, ll rest, ll mx) -> void {
        if (stop) return;
        if (rest == 0) { if (_nv_call(f, (const vector<ll>&)parts)) stop = true; return; }
        for (ll x = min(rest, mx); x >= 1 && !stop; x--) { parts.push_back(x); self(self, rest - x, x); parts.pop_back(); }
    };
    rec(rec, n, n);
    return stop;
}
// for_each_composition(n, k, f(a), lo = 0) … 合計が n になる長さ k の整数列で、各要素が lo 以上のものすべて（順番を区別する）
//   例 n = 2, k = 2 → {0,2} {1,1} {2,0}。正の整数だけにしたいときは lo = 1
template<class F> bool for_each_composition(ll n, int k, F f, ll lo = 0){
    if (k == 0) return n == 0 ? _nv_call(f, (const vector<ll>&)vector<ll>()) : false;
    vector<ll> a(k);
    bool stop = false;
    auto rec = [&](auto&& self, int i, ll rest) -> void {
        if (stop) return;
        if (i == k - 1) { if (rest >= lo) { a[i] = rest; if (_nv_call(f, (const vector<ll>&)a)) stop = true; } return; }
        for (ll x = lo; x <= rest - lo * (k - 1 - i) && !stop; x++) { a[i] = x; self(self, i + 1, rest - x); }
    };
    rec(rec, 0, n);
    return stop;
}

// for_each_interval(n, f(l, r)) … 0 ≤ l < r ≤ n の半開区間 [l, r) すべて（空の区間は含まない。n(n+1)/2 個）
//   for_each_interval(N, [&](int l, int r){ ll s = 0; rep(i, l, r) s += A[i]; if (s == K) ans++; });
template<class F> bool for_each_interval(int n, F f){
    for (int l = 0; l < n; l++) for (int r = l + 1; r <= n; r++) if (_nv_call(f, (int)l, (int)r)) return true;
    return false;
}
// for_each_pair(n, f(i, j))      … 0 ≤ i < j < n のペアすべて
// for_each_triple(n, f(i, j, k)) … 0 ≤ i < j < k < n の 3 つ組すべて
template<class F> bool for_each_pair(int n, F f){
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (_nv_call(f, (int)i, (int)j)) return true;
    return false;
}
template<class F> bool for_each_triple(int n, F f){
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) for (int k = j + 1; k < n; k++)
        if (_nv_call(f, (int)i, (int)j, (int)k)) return true;
    return false;
}
// for_each_split(n, f(segs)) … 長さ n の列を、連続する区間に切り分ける方法すべて（2^(n−1) 個。n = 0 なら空の 1 通り）
//   segs = 区間 [l, r) の一覧（左から順）。例 n = 3 → {[0,3)} {[0,1),[1,3)} {[0,2),[2,3)} {[0,1),[1,2),[2,3)}
template<class F> bool for_each_split(int n, F f){
    vector<pair<int, int>> segs;
    if (n == 0) return _nv_call(f, (const vector<pair<int, int>>&)segs);
    for (ll m = 0; m < (1LL << (n - 1)); m++) {
        segs.clear();
        int l = 0;
        for (int i = 1; i < n; i++) if (m >> (i - 1) & 1) segs.push_back({l, i}), l = i;
        segs.push_back({l, n});
        if (_nv_call(f, (const vector<pair<int, int>>&)segs)) return true;
    }
    return false;
}
// for_each_subseq(v, f(sub)) … v の部分列（飛び飛びでよい）すべて（空も含む 2^n 個。同じ部分列が何回も出ることがある）。文字列にも使える
//   for_each_subseq(S, [&](const string& t){ if (is_palindrome(t)) st.insert(t); });
template<class V, class F> bool for_each_subseq(const V& v, F f){
    const int n = (int)v.size();
    V sub;
    for (ll m = 0; m < (1LL << n); m++) {
        sub.clear();
        for (int i = 0; i < n; i++) if (m >> i & 1) sub.push_back(v[i]);
        if (_nv_call(f, (const V&)sub)) return true;
    }
    return false;
}
// for_each_string(n, chars, f(s)) … chars にある文字だけでできる長さ n の文字列すべて（chars の順の辞書順）
//   for_each_string(N, "ABC", [&](const string& s){ if (ok(s)) cnt++; });
template<class F> bool for_each_string(int n, const string& chars, F f){
    if (chars.empty()) return n == 0 ? _nv_call(f, (const string&)string()) : false;
    vector<int> id(n, 0);
    string s(n, chars[0]);
    while (true) {
        if (_nv_call(f, (const string&)s)) return true;
        int i = n - 1;
        while (i >= 0 && id[i] == (int)chars.size() - 1) id[i] = 0, s[i] = chars[0], i--;
        if (i < 0) return false;
        id[i]++, s[i] = chars[id[i]];
    }
}
// is_balanced(s) … s が正しい括弧列か（'(' と ')' だけを見る。ほかの文字は無視）
inline bool is_balanced(const string& s){
    ll d = 0;
    for (char c : s) { if (c == '(') d++; else if (c == ')') { if (--d < 0) return false; } }
    return d == 0;
}
// for_each_balanced(n, f(s)) … 長さ 2n の正しい括弧列すべて（カタラン数個。辞書順 '(' < ')'）
template<class F> bool for_each_balanced(int n, F f){
    string s;
    bool stop = false;
    auto rec = [&](auto&& self, int open, int close) -> void {
        if (stop) return;
        if (open == n && close == n) { if (_nv_call(f, (const string&)s)) stop = true; return; }
        if (open < n) { s.push_back('('); self(self, open + 1, close); s.pop_back(); }
        if (close < open && !stop) { s.push_back(')'); self(self, open, close + 1); s.pop_back(); }
    };
    rec(rec, 0, 0);
    return stop;
}
// for_each_matching(n, f(pairs)) … 0..n−1（n は偶数）を 2 個ずつの組に分ける方法すべて（(n−1)×(n−3)×…×1 個）
//   pairs の各組は (小さい方, 大きい方)。n が奇数なら何も列挙しない
template<class F> bool for_each_matching(int n, F f){
    if (n % 2) return false;
    vector<pair<int, int>> pairs;
    vector<char> used(n, 0);
    bool stop = false;
    auto rec = [&](auto&& self) -> void {
        if (stop) return;
        int i = 0;
        while (i < n && used[i]) i++;
        if (i == n) { if (_nv_call(f, (const vector<pair<int, int>>&)pairs)) stop = true; return; }
        used[i] = 1;
        for (int j = i + 1; j < n && !stop; j++) if (!used[j]) {
            used[j] = 1, pairs.push_back({i, j});
            self(self);
            used[j] = 0, pairs.pop_back();
        }
        used[i] = 0;
    };
    rec(rec);
    return stop;
}
// for_each_lattice_path(h, w, f(s)) … 下に h 回・右に w 回動く道順すべて（s は 'D'（下）と 'R'（右）の列。C(h+w, h) 個）
template<class F> bool for_each_lattice_path(int h, int w, F f){
    return for_each_perm_of(string(h, 'D') + string(w, 'R'), f);
}
// for_each_grid_fill(H, W, chars, f(g)) … H×W のグリッドの各マスを chars のどれかの文字で埋める方法すべて（|chars|^(HW) 個）
template<class F> bool for_each_grid_fill(int H, int W, const string& chars, F f){
    vector<string> g(H, string(W, ' '));
    return for_each_string(H * W, chars, [&](const string& s) -> bool {
        for (int i = 0; i < H; i++) g[i] = s.substr((size_t)i * W, W);
        return _nv_call(f, (const vector<string>&)g);
    });
}
// prufer_to_edges(seq, n) … Prüfer 列（長さ n−2、値は 0..n−1）から木の辺 (u, v) の一覧を作る
inline vector<pair<int, int>> prufer_to_edges(const vector<ll>& seq, int n){
    vector<pair<int, int>> edges;
    if (n <= 1) return edges;
    if (n == 2) { edges.push_back({0, 1}); return edges; }
    vector<int> deg(n, 1);
    for (ll x : seq) deg[x]++;
    for (ll x : seq) {
        for (int v = 0; v < n; v++) if (deg[v] == 1) { edges.push_back({v, (int)x}); deg[v]--, deg[x]--; break; }
    }
    int u = -1, w = -1;
    for (int v = 0; v < n; v++) if (deg[v] == 1) { if (u < 0) u = v; else w = v; }
    edges.push_back({u, w});
    return edges;
}
// for_each_labeled_tree(n, f(edges)) … 頂点 0..n−1 のラベル付きの木すべて（n^(n−2) 個）。edges は n−1 本の辺 (u, v)
template<class F> bool for_each_labeled_tree(int n, F f){
    if (n <= 2) return _nv_call(f, (const vector<pair<int, int>>&)prufer_to_edges({}, n));
    return for_each_seq(n - 2, 0, n - 1, [&](const vector<ll>& seq) -> bool {
        const auto e = prufer_to_edges(seq, n);
        return _nv_call(f, e);
    });
}

// ---------------------------------------------------------------------
// ■探索
// ---------------------------------------------------------------------

// state_bfs(start, next) … start から、next(状態) が返す状態へ 1 手で移れるとして、各状態までの最短手数（map<状態, ll>）
//   状態は map のキーにできる型（int, ll, pair, tuple, vector, string など）。届かない状態は map に入らない
//   auto d = state_bfs(S, [&](const string& s){ vector<string> nx; rep(i, sizei(s) - 1){ string t = s; swap(t[i], t[i + 1]); nx.push_back(t); } return nx; });
template<class S, class N> map<S, ll> state_bfs(const S& start, N next){
    map<S, ll> dist;
    queue<S> q;
    dist[start] = 0, q.push(start);
    while (!q.empty()) {
        S x = q.front(); q.pop();
        const ll d = dist[x];
        for (auto&& y : next(x)) if (!dist.count(y)) dist[y] = d + 1, q.push(y);
    }
    return dist;
}
// state_dist(start, goal, next) … start から goal までの最短手数（届かなければ −1）。見つかった時点で止める
template<class S, class N> ll state_dist(const S& start, const S& goal, N next){
    if (start == goal) return 0;
    map<S, ll> dist;
    queue<S> q;
    dist[start] = 0, q.push(start);
    while (!q.empty()) {
        S x = q.front(); q.pop();
        const ll d = dist[x];
        for (auto&& y : next(x)) if (!dist.count(y)) {
            if (y == goal) return d + 1;
            dist[y] = d + 1, q.push(y);
        }
    }
    return -1;
}
// game_win(state, moves) … 2 人が交互に動かし「動かせなくなった人が負け」のゲームで、今の手番の人が勝つか（メモ化つき）
//   moves(状態) は 1 手で移れる状態の一覧を返す関数。状態がループする（同じ状態に戻れる）ゲームには使えない
//   bool win = game_win(N, [&](ll n){ vector<ll> nx; for (ll k : {1, 2, 3}) if (n >= k) nx.push_back(n - k); return nx; });
template<class S, class M> bool game_win(const S& start, M moves){
    map<S, bool> memo;
    auto rec = [&](auto&& self, const S& x) -> bool {
        auto it = memo.find(x);
        if (it != memo.end()) return it->second;
        bool w = false;
        for (auto&& y : moves(x)) if (!self(self, (const S&)y)) { w = true; break; }
        memo[x] = w;
        return w;
    };
    return rec(rec, start);
}
// memo_rec<戻り値の型, 引数の型...>(f) … メモ化再帰（同じ引数での呼び出しは 2 回目から計算しない）
//   f は (self, 引数...) を受け取り、中で self(引数...) と書くと再帰呼び出しになる
//   auto dp = memo_rec<ll, int, int>([&](auto& self, int i, int j) -> ll { if (i == 0 || j == 0) return 1; return self(i - 1, j) + self(i, j - 1); });
//   print(dp(3, 3));  // 20
template<class R, class... Args> struct MemoRec {
    function<R(MemoRec&, Args...)> f;
    map<tuple<Args...>, R> memo;
    R operator()(Args... a){
        const auto key = make_tuple(a...);
        auto it = memo.find(key);
        if (it != memo.end()) return it->second;
        R r = f(*this, a...);
        memo.emplace(key, r);
        return r;
    }
};
template<class R, class... Args, class F> MemoRec<R, Args...> memo_rec(F f){
    return MemoRec<R, Args...>{function<R(MemoRec<R, Args...>&, Args...)>(f), {}};
}

// ---------------------------------------------------------------------
// ■数学
// ---------------------------------------------------------------------

// floor_div(a, b) … ⌊a / b⌋、ceil_div(a, b) … ⌈a / b⌉（b ≠ 0。負の数でも数学どおり）
inline ll floor_div(ll a, ll b){ return a / b - ((a % b != 0) && ((a < 0) != (b < 0))); }
inline ll ceil_div(ll a, ll b){ return a / b + ((a % b != 0) && ((a < 0) == (b < 0))); }
// mod_pos(a, m) … a を m で割った余りを 0 以上 m 未満で（a が負でもよい）
inline ll mod_pos(ll a, ll m){ a %= m; return a < 0 ? a + m : a; }
// pow_ll(a, e) … a の e 乗（e ≥ 0。あふれは確かめない。あふれそうなら pow_i128）
inline ll pow_ll(ll a, ll e){ ll r = 1; while (e > 0) { if (e & 1) r *= a; a *= a; e >>= 1; } return r; }
inline Int128 pow_i128(Int128 a, ll e){ Int128 r = 1; while (e > 0) { if (e & 1) r *= a; a *= a; e >>= 1; } return r; }
// pow_mod_ll(a, e, m) … a^e mod m（a が負でもよい。m ≥ 1）
inline ll pow_mod_ll(ll a, ll e, ll m){
    Int128 r = 1 % m, x = mod_pos(a, m);
    while (e > 0) { if (e & 1) r = r * x % m; x = x * x % m; e >>= 1; }
    return (ll)r;
}
// is_prime_naive(n) … n が素数か（√n までの割り算）
inline bool is_prime_naive(ll n){
    if (n < 2) return false;
    for (ll d = 2; d * d <= n; d++) if (n % d == 0) return false;
    return true;
}
// divisors_naive(n) … n（≥ 1）の約数すべて（小さい順）
inline vector<ll> divisors_naive(ll n){
    vector<ll> lo, hi;
    for (ll d = 1; d * d <= n; d++) if (n % d == 0) { lo.push_back(d); if (d != n / d) hi.push_back(n / d); }
    lo.insert(lo.end(), hi.rbegin(), hi.rend());
    return lo;
}
// factorize_naive(n) … n（≥ 1）の素因数分解（(素数, 個数) の一覧、素数の小さい順）
inline vector<pair<ll, int>> factorize_naive(ll n){
    vector<pair<ll, int>> r;
    for (ll p = 2; p * p <= n; p++) if (n % p == 0) { int e = 0; while (n % p == 0) n /= p, e++; r.push_back({p, e}); }
    if (n > 1) r.push_back({n, 1});
    return r;
}
// primes_upto(n) … n 以下の素数すべて（小さい順）
inline vector<ll> primes_upto(ll n){
    vector<ll> r;
    if (n < 2) return r;
    vector<char> comp(n + 1, 0);
    for (ll i = 2; i <= n; i++) if (!comp[i]) { r.push_back(i); for (ll j = i * i; j <= n; j += i) comp[j] = 1; }
    return r;
}
// phi_naive(n) … 1..n のうち n と互いに素な数の個数（オイラーの φ）
inline ll phi_naive(ll n){ ll r = n; for (auto [p, e] : factorize_naive(n)) r = r / p * (p - 1); return r; }
// comb_exact(n, r) … nCr を誤差なしで（Int128。n は 120 くらいまで安全）。r < 0 や r > n なら 0
inline Int128 comb_exact(ll n, ll r){
    if (r < 0 || r > n) return 0;
    r = min(r, n - r);
    Int128 c = 1;
    for (ll i = 1; i <= r; i++) c = c * (n - r + i) / i;
    return c;
}
// factorial_exact(n) … n!（Int128。n ≤ 33）
inline Int128 factorial_exact(int n){ Int128 r = 1; for (int i = 2; i <= n; i++) r *= i; return r; }
// digits_of(n, base = 10) … n（≥ 0）の各桁（上の桁から。0 なら {0}）
inline vector<int> digits_of(ll n, int base = 10){
    vector<int> d;
    do { d.push_back((int)(n % base)); n /= base; } while (n > 0);
    reverse(d.begin(), d.end());
    return d;
}
// digit_sum(n, base = 10) … n（≥ 0）の各桁の和
inline ll digit_sum(ll n, int base = 10){ ll s = 0; do { s += n % base; n /= base; } while (n > 0); return s; }
// to_base(n, base) … n（≥ 0）を base 進数の文字列に（2〜36 進。10 以上の桁は a, b, …）
inline string to_base(ll n, int base){
    string s;
    do { const int d = (int)(n % base); s += char(d < 10 ? '0' + d : 'a' + d - 10); n /= base; } while (n > 0);
    reverse(s.begin(), s.end());
    return s;
}
// from_base(s, base) … base 進数の文字列を数に（大文字・小文字どちらでもよい）
inline ll from_base(const string& s, int base){
    ll n = 0;
    for (char c : s) n = n * base + (isdigit((unsigned char)c) ? c - '0' : tolower((unsigned char)c) - 'a' + 10);
    return n;
}
// mex(v) … v に含まれない最小の 0 以上の整数
template<class V> ll mex(const V& v){
    set<ll> s(v.begin(), v.end());
    ll m = 0;
    while (s.count(m)) m++;
    return m;
}

// ---------------------------------------------------------------------
// ■分数  Frac … 誤差なしの分数（分子・分母は Int128。いつも約分済みで分母 > 0）
//   Frac p(1, 6); p = p + Frac(1, 3); print(p);          // 1/2
//   期待値・確率を mod 998244353 で答える問題: print(p.to_mint<modint998244353>().val());
// ---------------------------------------------------------------------
struct Frac {
    Int128 p = 0, q = 1;
    static Int128 _gcd(Int128 a, Int128 b){ if (a < 0) a = -a; if (b < 0) b = -b; while (b) { Int128 t = a % b; a = b; b = t; } return a; }
    void _norm(){
        if (q == 0) { cerr << "Frac: 分母が 0\n"; abort(); }
        if (q < 0) p = -p, q = -q;
        const Int128 g = _gcd(p, q);
        if (g > 1) p /= g, q /= g;
    }
    Frac() {}
    Frac(Int128 a) : p(a), q(1) {}
    Frac(Int128 a, Int128 b) : p(a), q(b) { _norm(); }
    Frac operator+(const Frac& o) const { return Frac(p * o.q + o.p * q, q * o.q); }
    Frac operator-(const Frac& o) const { return Frac(p * o.q - o.p * q, q * o.q); }
    Frac operator*(const Frac& o) const { return Frac(p * o.p, q * o.q); }
    Frac operator/(const Frac& o) const { return Frac(p * o.q, q * o.p); }
    Frac operator-() const { Frac r = *this; r.p = -r.p; return r; }
    Frac& operator+=(const Frac& o){ return *this = *this + o; }
    Frac& operator-=(const Frac& o){ return *this = *this - o; }
    Frac& operator*=(const Frac& o){ return *this = *this * o; }
    Frac& operator/=(const Frac& o){ return *this = *this / o; }
    bool operator==(const Frac& o) const { return p == o.p && q == o.q; }
    bool operator!=(const Frac& o) const { return !(*this == o); }
    bool operator<(const Frac& o) const { return p * o.q < o.p * q; }
    bool operator>(const Frac& o) const { return o < *this; }
    bool operator<=(const Frac& o) const { return !(o < *this); }
    bool operator>=(const Frac& o) const { return !(*this < o); }
    long double to_ld() const { return (long double)p / (long double)q; }
    string to_string() const { return q == 1 ? int128_to_string(p) : int128_to_string(p) + "/" + int128_to_string(q); }
    // 分子 × 分母の逆元（mod は素数で、分母が mod の倍数でないこと）
    template<class Mint> Mint to_mint() const {
        const Int128 m = Mint::mod();
        Int128 a = p % m; if (a < 0) a += m;
        return Mint((ll)a) / Mint((ll)(q % m));
    }
};
inline ostream& operator<<(ostream& os, const Frac& f){ return os << f.to_string(); }

// ---------------------------------------------------------------------
// ■多倍長  BigInt … 桁数の制限なしの整数（足し算・引き算・掛け算・小さい数での割り算・比較・べき乗）
//   BigInt a("123456789012345678901234567890"), b = 2; a = a * b + BigInt(1); print(a);
//   cin >> a; も使える。big / big の割り算はない（愚直では使わないはず）
// ---------------------------------------------------------------------
struct BigInt {
    static constexpr ll B = 1000000000;
    bool neg = false;
    vector<ll> d;  // 下の桁から 10^9 ずつ。0 は空
    BigInt() {}
    template<class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
    BigInt(I x){ Int128 y = x; if (y < 0) neg = true, y = -y; while (y > 0) d.push_back((ll)(y % B)), y /= B; }
    BigInt(const string& s){
        size_t st = 0;
        if (!s.empty() && (s[0] == '-' || s[0] == '+')) neg = s[0] == '-', st = 1;
        for (ll i = (ll)s.size(); i > (ll)st; i -= 9) {
            const ll l = max((ll)st, i - 9);
            d.push_back(stoll(s.substr(l, i - l)));
        }
        _trim();
    }
    BigInt(const char* s) : BigInt(string(s)) {}
    void _trim(){ while (!d.empty() && d.back() == 0) d.pop_back(); if (d.empty()) neg = false; }
    bool is_zero() const { return d.empty(); }
    static int _cmp_abs(const BigInt& a, const BigInt& b){
        if (a.d.size() != b.d.size()) return a.d.size() < b.d.size() ? -1 : 1;
        for (ll i = (ll)a.d.size() - 1; i >= 0; i--) if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
        return 0;
    }
    static BigInt _add_abs(const BigInt& a, const BigInt& b){
        BigInt r; ll c = 0;
        for (size_t i = 0; i < max(a.d.size(), b.d.size()) || c; i++) {
            ll s = c + (i < a.d.size() ? a.d[i] : 0) + (i < b.d.size() ? b.d[i] : 0);
            r.d.push_back(s % B), c = s / B;
        }
        return r;
    }
    static BigInt _sub_abs(const BigInt& a, const BigInt& b){  // |a| ≥ |b|
        BigInt r; ll c = 0;
        for (size_t i = 0; i < a.d.size(); i++) {
            ll s = a.d[i] - c - (i < b.d.size() ? b.d[i] : 0);
            c = s < 0, r.d.push_back(s < 0 ? s + B : s);
        }
        r._trim();
        return r;
    }
    BigInt operator-() const { BigInt r = *this; if (!r.is_zero()) r.neg = !r.neg; return r; }
    BigInt operator+(const BigInt& o) const {
        if (neg == o.neg) { BigInt r = _add_abs(*this, o); r.neg = neg; r._trim(); return r; }
        if (_cmp_abs(*this, o) >= 0) { BigInt r = _sub_abs(*this, o); r.neg = neg; r._trim(); return r; }
        BigInt r = _sub_abs(o, *this); r.neg = o.neg; r._trim(); return r;
    }
    BigInt operator-(const BigInt& o) const { return *this + (-o); }
    BigInt operator*(const BigInt& o) const {
        if (is_zero() || o.is_zero()) return BigInt();
        vector<unsigned long long> t(d.size() + o.d.size() + 1, 0);
        for (size_t i = 0; i < d.size(); i++) {
            unsigned long long c = 0;
            for (size_t j = 0; j < o.d.size() || c; j++) {
                unsigned long long cur = t[i + j] + c + (j < o.d.size() ? (unsigned long long)d[i] * o.d[j] : 0);
                t[i + j] = cur % B, c = cur / B;
            }
        }
        BigInt r;
        for (auto x : t) r.d.push_back((ll)x);
        r.neg = neg != o.neg;
        r._trim();
        return r;
    }
    // 小さい数 m（1 ≤ |m| < 10^9 くらい）での割り算（0 に向かって切り捨て）と余り
    BigInt operator/(ll m) const {
        BigInt r = *this; Int128 rem = 0; const ll am = m < 0 ? -m : m;
        for (ll i = (ll)r.d.size() - 1; i >= 0; i--) { Int128 cur = r.d[i] + rem * B; r.d[i] = (ll)(cur / am); rem = cur % am; }
        r.neg = neg != (m < 0);
        r._trim();
        return r;
    }
    ll operator%(ll m) const {  // 余りの符号は C++ の % と同じ（*this の符号）
        Int128 rem = 0; const ll am = m < 0 ? -m : m;
        for (ll i = (ll)d.size() - 1; i >= 0; i--) rem = (d[i] + rem * B) % am;
        return neg ? -(ll)rem : (ll)rem;
    }
    BigInt& operator+=(const BigInt& o){ return *this = *this + o; }
    BigInt& operator-=(const BigInt& o){ return *this = *this - o; }
    BigInt& operator*=(const BigInt& o){ return *this = *this * o; }
    BigInt& operator/=(ll m){ return *this = *this / m; }
    bool operator==(const BigInt& o) const { return neg == o.neg && d == o.d; }
    bool operator!=(const BigInt& o) const { return !(*this == o); }
    bool operator<(const BigInt& o) const {
        if (neg != o.neg) return neg;
        const int c = _cmp_abs(*this, o);
        return neg ? c > 0 : c < 0;
    }
    bool operator>(const BigInt& o) const { return o < *this; }
    bool operator<=(const BigInt& o) const { return !(o < *this); }
    bool operator>=(const BigInt& o) const { return !(*this < o); }
    string to_string() const {
        if (is_zero()) return "0";
        string s = std::to_string(d.back());
        for (ll i = (ll)d.size() - 2; i >= 0; i--) { string t = std::to_string(d[i]); s += string(9 - t.size(), '0') + t; }
        return neg ? "-" + s : s;
    }
    static BigInt pow(BigInt a, ll e){ BigInt r(1); while (e > 0) { if (e & 1) r *= a; a *= a; e >>= 1; } return r; }
};
inline ostream& operator<<(ostream& os, const BigInt& x){ return os << x.to_string(); }
inline istream& operator>>(istream& is, BigInt& x){ string s; if (is >> s) x = BigInt(s); return is; }

// ---------------------------------------------------------------------
// ■配列（vector・string どちらにも使えるものが多い）
// ---------------------------------------------------------------------

// vsum(v) … 合計（整数なら long long で足す）
template<class V> auto vsum(const V& v){
    using T = std::decay_t<decltype(*v.begin())>;
    std::conditional_t<std::is_integral_v<T>, ll, T> s{};
    for (auto&& x : v) s += x;
    return s;
}
// vmax(v), vmin(v) … 最大・最小（v は空でないこと）
template<class V> auto vmax(const V& v){ return *max_element(v.begin(), v.end()); }
template<class V> auto vmin(const V& v){ return *min_element(v.begin(), v.end()); }
// sorted(v) / sorted_desc(v) … 並べ替えたコピー（小さい順 / 大きい順）。uniq(v) … 並べ替えて重複を消したコピー
template<class V> V sorted(V v){ sort(v.begin(), v.end()); return v; }
template<class V> V sorted_desc(V v){ sort(v.rbegin(), v.rend()); return v; }
template<class V> V uniq(V v){ sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end()); return v; }
// reversed(v) … 反転したコピー（文字列にも使える）
template<class V> V reversed(V v){ reverse(v.begin(), v.end()); return v; }
// count_of(v, x) … x の個数、index_of(v, x) … 最初に x が出る位置（なければ −1）
template<class V, class T> ll count_of(const V& v, const T& x){ ll c = 0; for (auto&& y : v) if (y == x) c++; return c; }
template<class V, class T> ll index_of(const V& v, const T& x){ ll i = 0; for (auto&& y : v) { if (y == x) return i; i++; } return -1; }
// inversion_count_naive(v) … i < j かつ v[i] > v[j] の組の個数（O(n^2)）
template<class V> ll inversion_count_naive(const V& v){
    ll c = 0;
    for (size_t i = 0; i < v.size(); i++) for (size_t j = i + 1; j < v.size(); j++) if (v[j] < v[i]) c++;
    return c;
}
// prefix_sum(v) … 累積和（長さ n+1。s[i] = v[0] + … + v[i−1]。[l, r) の和は s[r] − s[l]）
template<class V> auto prefix_sum(const V& v){
    using T = std::decay_t<decltype(*v.begin())>;
    using S = std::conditional_t<std::is_integral_v<T>, ll, T>;
    vector<S> s(v.size() + 1, S{});
    for (size_t i = 0; i < v.size(); i++) s[i + 1] = s[i] + v[i];
    return s;
}
// is_perm(v, base = 0) … v が base, base+1, …, base+n−1 の並べ替えか
template<class V> bool is_perm(const V& v, ll base = 0){
    const ll n = (ll)v.size();
    vector<char> seen(n, 0);
    for (auto&& x : v) { const ll i = (ll)x - base; if (i < 0 || i >= n || seen[i]) return false; seen[i] = 1; }
    return true;
}
// run_length(v) … 同じ値が続く部分をまとめる（(値, 続く個数) の一覧）。文字列にも使える
//   run_length(string("aaabcc")) → {('a',3), ('b',1), ('c',2)}
template<class V> auto run_length(const V& v){
    using T = std::decay_t<decltype(*v.begin())>;
    vector<pair<T, ll>> r;
    for (auto&& x : v) { if (!r.empty() && r.back().first == x) r.back().second++; else r.push_back({x, 1}); }
    return r;
}
// transpose(g) … 転置（g[i][j] → r[j][i]）。rotate90(g) … 時計回りに 90 度回す（r[j][H−1−i] = g[i][j]）
//   vector<string> と vector<vector<T>> のどちらにも使える（長方形であること）
template<class G> G transpose(const G& g){
    const size_t H = g.size(), W = H ? g[0].size() : 0;
    G r(W);
    for (size_t j = 0; j < W; j++) { r[j].resize(H); for (size_t i = 0; i < H; i++) r[j][i] = g[i][j]; }
    return r;
}
template<class G> G rotate90(const G& g){
    const size_t H = g.size(), W = H ? g[0].size() : 0;
    G r(W);
    for (size_t j = 0; j < W; j++) { r[j].resize(H); for (size_t i = 0; i < H; i++) r[j][H - 1 - i] = g[i][j]; }
    return r;
}

// ---------------------------------------------------------------------
// ■文字列
// ---------------------------------------------------------------------

// is_palindrome(s) … 回文か（vector にも使える）
template<class V> bool is_palindrome(const V& s){
    for (size_t i = 0, j = s.size(); i + 1 < j; i++, j--) if (s[i] != s[j - 1]) return false;
    return true;
}
// is_subseq(t, s) … t が s の部分列（飛び飛びでよい）か
inline bool is_subseq(const string& t, const string& s){
    size_t i = 0;
    for (char c : s) if (i < t.size() && t[i] == c) i++;
    return i == t.size();
}
// count_occur(s, t) … s の中に t が何回現れるか（重なりも数える。t は空でないこと）
inline ll count_occur(const string& s, const string& t){
    ll c = 0;
    for (size_t i = 0; i + t.size() <= s.size(); i++) if (s.compare(i, t.size(), t) == 0) c++;
    return c;
}
// all_substrings(s) … s の空でない連続部分文字列すべて（重複なし。set なので辞書順）
inline set<string> all_substrings(const string& s){
    set<string> r;
    for (size_t l = 0; l < s.size(); l++) for (size_t len = 1; l + len <= s.size(); len++) r.insert(s.substr(l, len));
    return r;
}
// to_lower_str(s) / to_upper_str(s) … 小文字に / 大文字に
inline string to_lower_str(string s){ for (char& c : s) c = (char)tolower((unsigned char)c); return s; }
inline string to_upper_str(string s){ for (char& c : s) c = (char)toupper((unsigned char)c); return s; }
// common_prefix_len(s, t) … 先頭から何文字一致するか
inline ll common_prefix_len(const string& s, const string& t){
    size_t i = 0;
    while (i < s.size() && i < t.size() && s[i] == t[i]) i++;
    return (ll)i;
}

// ---------------------------------------------------------------------
// ■グリッド（DI・DJ・in_grid は main_base のもの）
// ---------------------------------------------------------------------

// read_grid(H) … H 行の文字列を読む
inline vector<string> read_grid(int H){ vector<string> g(H); for (auto& s : g) cin >> s; return g; }
// grid_bfs(g, si, sj, wall = '#', dirs = 4) … (si, sj) から各マスまでの最短手数（wall の文字のマスは通れない。届かないマスは −1）
//   dirs = 8 にすると斜めにも動ける
inline vector<vector<ll>> grid_bfs(const vector<string>& g, int si, int sj, char wall = '#', int dirs = 4){
    const int H = (int)g.size(), W = H ? (int)g[0].size() : 0;
    vector<vector<ll>> d(H, vector<ll>(W, -1));
    if (!in_grid(si, sj, H, W) || g[si][sj] == wall) return d;
    queue<pair<int, int>> q;
    d[si][sj] = 0, q.push({si, sj});
    while (!q.empty()) {
        auto [i, j] = q.front(); q.pop();
        for (int k = 0; k < dirs; k++) {
            const int ni = i + DI[k], nj = j + DJ[k];
            if (in_grid(ni, nj, H, W) && g[ni][nj] != wall && d[ni][nj] < 0) d[ni][nj] = d[i][j] + 1, q.push({ni, nj});
        }
    }
    return d;
}
// count_regions(g, c, dirs = 4) … 文字 c のマスが上下左右（dirs = 8 なら斜めも）でつながった塊の個数
inline ll count_regions(const vector<string>& g, char c, int dirs = 4){
    const int H = (int)g.size(), W = H ? (int)g[0].size() : 0;
    vector<vector<char>> seen(H, vector<char>(W, 0));
    ll cnt = 0;
    for (int si = 0; si < H; si++) for (int sj = 0; sj < W; sj++) {
        if (g[si][sj] != c || seen[si][sj]) continue;
        cnt++;
        queue<pair<int, int>> q;
        seen[si][sj] = 1, q.push({si, sj});
        while (!q.empty()) {
            auto [i, j] = q.front(); q.pop();
            for (int k = 0; k < dirs; k++) {
                const int ni = i + DI[k], nj = j + DJ[k];
                if (in_grid(ni, nj, H, W) && g[ni][nj] == c && !seen[ni][nj]) seen[ni][nj] = 1, q.push({ni, nj});
            }
        }
    }
    return cnt;
}
// find_char(g, c) … 文字 c が最初に出るマス（なければ (−1, −1)）。find_all(g, c) … 文字 c のマスすべて
inline pair<int, int> find_char(const vector<string>& g, char c){
    for (int i = 0; i < (int)g.size(); i++) for (int j = 0; j < (int)g[i].size(); j++) if (g[i][j] == c) return {i, j};
    return {-1, -1};
}
inline vector<pair<int, int>> find_all(const vector<string>& g, char c){
    vector<pair<int, int>> r;
    for (int i = 0; i < (int)g.size(); i++) for (int j = 0; j < (int)g[i].size(); j++) if (g[i][j] == c) r.push_back({i, j});
    return r;
}

// ---------------------------------------------------------------------
// ■グラフ（頂点は 0 始まり。読み込みは main_base の GraphIO::read_unweighted / read_weighted）
// ---------------------------------------------------------------------

// to_adj(n, edges, directed = false) … 辺 (u, v) の一覧から隣接リストを作る
inline vector<vector<int>> to_adj(int n, const vector<pair<int, int>>& edges, bool directed = false){
    vector<vector<int>> adj(n);
    for (auto [u, v] : edges) { adj[u].push_back(v); if (!directed) adj[v].push_back(u); }
    return adj;
}
// bfs_dist(adj, s) … s から各頂点への最短の辺の本数（届かない頂点は −1）
inline vector<ll> bfs_dist(const vector<vector<int>>& adj, int s){
    vector<ll> d(adj.size(), -1);
    queue<int> q;
    d[s] = 0, q.push(s);
    while (!q.empty()) { int v = q.front(); q.pop(); for (int u : adj[v]) if (d[u] < 0) d[u] = d[v] + 1, q.push(u); }
    return d;
}
// all_pairs_dist(adj) … 全点対の最短の辺の本数（d[s][t]。届かなければ −1）
inline vector<vector<ll>> all_pairs_dist(const vector<vector<int>>& adj){
    vector<vector<ll>> d;
    for (int s = 0; s < (int)adj.size(); s++) d.push_back(bfs_dist(adj, s));
    return d;
}
// floyd(n, edges, directed = false) … 重み付きの辺 (u, v, w) から全点対の最短距離（届かなければ LINF。負の辺も可、負の閉路は不可）
inline vector<vector<ll>> floyd(int n, const vector<tuple<int, int, ll>>& edges, bool directed = false){
    vector<vector<ll>> d(n, vector<ll>(n, LINF));
    for (int i = 0; i < n; i++) d[i][i] = 0;
    for (auto [u, v, w] : edges) { chmin(d[u][v], w); if (!directed) chmin(d[v][u], w); }
    for (int k = 0; k < n; k++) for (int i = 0; i < n; i++) if (d[i][k] < LINF) for (int j = 0; j < n; j++)
        if (d[k][j] < LINF) chmin(d[i][j], d[i][k] + d[k][j]);
    return d;
}
// dijkstra_dist(adj, s) … 重み付きグラフ（GraphIO::read_weighted の形）で s からの最短距離（届かなければ LINF。重みは 0 以上）
inline vector<ll> dijkstra_dist(const vector<vector<pair<int, long long>>>& adj, int s){
    vector<ll> d(adj.size(), LINF);
    PQ_g<pair<ll, int>> pq;
    d[s] = 0, pq.push({0, s});
    while (!pq.empty()) {
        auto [dv, v] = pq.top(); pq.pop();
        if (dv != d[v]) continue;
        for (auto [u, w] : adj[v]) if (chmin(d[u], dv + w)) pq.push({d[u], u});
    }
    return d;
}
// count_components(adj) … 連結成分の個数（無向グラフ）。is_connected(adj) … 連結か
inline ll count_components(const vector<vector<int>>& adj){
    const int n = (int)adj.size();
    vector<char> seen(n, 0);
    ll c = 0;
    for (int s = 0; s < n; s++) {
        if (seen[s]) continue;
        c++;
        vector<int> st = {s};
        seen[s] = 1;
        while (!st.empty()) { int v = st.back(); st.pop_back(); for (int u : adj[v]) if (!seen[u]) seen[u] = 1, st.push_back(u); }
    }
    return c;
}
inline bool is_connected(const vector<vector<int>>& adj){ return count_components(adj) <= 1; }
// has_cycle_undirected(n, edges) … 無向グラフに閉路があるか（自己ループ・多重辺も閉路とみなす）
inline bool has_cycle_undirected(int n, const vector<pair<int, int>>& edges){
    dsu uf(n);
    for (auto [u, v] : edges) { if (uf.same(u, v)) return true; uf.merge(u, v); }
    return false;
}
// topo_order(adj) … 有向グラフのトポロジカル順（閉路があれば空の vector）。is_dag(adj) … 閉路がないか
inline vector<int> topo_order(const vector<vector<int>>& adj){
    const int n = (int)adj.size();
    vector<int> indeg(n, 0), ord;
    for (int v = 0; v < n; v++) for (int u : adj[v]) indeg[u]++;
    queue<int> q;
    for (int v = 0; v < n; v++) if (indeg[v] == 0) q.push(v);
    while (!q.empty()) { int v = q.front(); q.pop(); ord.push_back(v); for (int u : adj[v]) if (--indeg[u] == 0) q.push(u); }
    if ((int)ord.size() != n) ord.clear();
    return ord;
}
inline bool is_dag(const vector<vector<int>>& adj){ return adj.empty() || !topo_order(adj).empty(); }
// is_bipartite(adj) … 二部グラフか（無向グラフ）
inline bool is_bipartite(const vector<vector<int>>& adj){
    const int n = (int)adj.size();
    vector<int> col(n, -1);
    for (int s = 0; s < n; s++) {
        if (col[s] >= 0) continue;
        col[s] = 0;
        queue<int> q; q.push(s);
        while (!q.empty()) {
            int v = q.front(); q.pop();
            for (int u : adj[v]) { if (col[u] < 0) col[u] = col[v] ^ 1, q.push(u); else if (col[u] == col[v]) return false; }
        }
    }
    return true;
}
// is_tree(n, edges) … 頂点 n 個・辺 edges の無向グラフが木か（辺が n−1 本で連結）
inline bool is_tree(int n, const vector<pair<int, int>>& edges){
    return (ll)edges.size() == n - 1 && !has_cycle_undirected(n, edges);
}
// tree_parents(adj, root) … 根 root の木で各頂点の親（根の親は −1）。tree_depths(adj, root) … 各頂点の深さ（根は 0）
inline vector<int> tree_parents(const vector<vector<int>>& adj, int root){
    vector<int> par(adj.size(), -1);
    vector<char> seen(adj.size(), 0);
    vector<int> st = {root};
    seen[root] = 1;
    while (!st.empty()) { int v = st.back(); st.pop_back(); for (int u : adj[v]) if (!seen[u]) seen[u] = 1, par[u] = v, st.push_back(u); }
    return par;
}
inline vector<ll> tree_depths(const vector<vector<int>>& adj, int root){ return bfs_dist(adj, root); }
// for_each_simple_path(adj, s, f(path)) … 頂点 s から出る単純パス（同じ頂点を 2 回通らない）すべて
//   path は通る頂点の列（[s] だけのものも含む）。t で終わるものだけ欲しいときは f の中で if (path.back() != t) return;
template<class F> bool for_each_simple_path(const vector<vector<int>>& adj, int s, F f){
    vector<int> path = {s};
    vector<char> used(adj.size(), 0);
    used[s] = 1;
    bool stop = false;
    auto rec = [&](auto&& self, int v) -> void {
        if (stop) return;
        if (_nv_call(f, (const vector<int>&)path)) { stop = true; return; }
        for (int u : adj[v]) if (!used[u] && !stop) {
            used[u] = 1, path.push_back(u);
            self(self, u);
            used[u] = 0, path.pop_back();
        }
    };
    rec(rec, s);
    return stop;
}

// ---------------------------------------------------------------------
// ■幾何（整数の座標。点は pair<ll, ll>）
// ---------------------------------------------------------------------
using NvPt = pair<ll, ll>;
// cross3(a, b, c) … (b − a) × (c − a)（正なら a→b→c が左回り、0 なら一直線）。dot3(a, b, c) … (b − a)・(c − a)
inline ll cross3(const NvPt& a, const NvPt& b, const NvPt& c){ return (b.first - a.first) * (c.second - a.second) - (b.second - a.second) * (c.first - a.first); }
inline ll dot3(const NvPt& a, const NvPt& b, const NvPt& c){ return (b.first - a.first) * (c.first - a.first) + (b.second - a.second) * (c.second - a.second); }
// dist2(a, b) … 距離の 2 乗
inline ll dist2(const NvPt& a, const NvPt& b){ const ll dx = a.first - b.first, dy = a.second - b.second; return dx * dx + dy * dy; }
// seg_intersect(a, b, c, d) … 線分 ab と線分 cd が共有点を持つか（端点で接する・重なるときも true）
inline bool seg_intersect(const NvPt& a, const NvPt& b, const NvPt& c, const NvPt& d){
    auto sg = [](ll x){ return (x > 0) - (x < 0); };
    const int d1 = sg(cross3(a, b, c)), d2 = sg(cross3(a, b, d)), d3 = sg(cross3(c, d, a)), d4 = sg(cross3(c, d, b));
    if (d1 == 0 && d2 == 0) {  // 一直線上
        auto on = [](const NvPt& p, const NvPt& q, const NvPt& r){ return min(p.first, q.first) <= r.first && r.first <= max(p.first, q.first) && min(p.second, q.second) <= r.second && r.second <= max(p.second, q.second); };
        return on(a, b, c) || on(a, b, d) || on(c, d, a) || on(c, d, b);
    }
    return d1 * d2 <= 0 && d3 * d4 <= 0;
}
// polygon_area2(p) … 多角形（頂点を順に並べたもの）の面積の 2 倍（左回りなら正、右回りなら負）
inline ll polygon_area2(const vector<NvPt>& p){
    ll s = 0;
    for (size_t i = 0; i < p.size(); i++) { const auto& a = p[i]; const auto& b = p[(i + 1) % p.size()]; s += a.first * b.second - a.second * b.first; }
    return s;
}

// ---------------------------------------------------------------------
// ■行列（T は ll・modint など。あふれに注意）
// ---------------------------------------------------------------------
// mat_mul(a, b) … 行列の積。mat_pow(a, e) … a の e 乗（正方行列、e ≥ 0）
template<class T> vector<vector<T>> mat_mul(const vector<vector<T>>& a, const vector<vector<T>>& b){
    const size_t n = a.size(), m = b.size(), k = b.empty() ? 0 : b[0].size();
    vector<vector<T>> c(n, vector<T>(k, T(0)));
    for (size_t i = 0; i < n; i++) for (size_t t = 0; t < m; t++) for (size_t j = 0; j < k; j++) c[i][j] += a[i][t] * b[t][j];
    return c;
}
template<class T> vector<vector<T>> mat_pow(vector<vector<T>> a, ll e){
    const size_t n = a.size();
    vector<vector<T>> r(n, vector<T>(n, T(0)));
    for (size_t i = 0; i < n; i++) r[i][i] = T(1);
    while (e > 0) { if (e & 1) r = mat_mul(r, a); a = mat_mul(a, a); e >>= 1; }
    return r;
}
#pragma endregion

// =====================================================================
//  愚直解はここ（Main.cpp と同じように solv() に書く。上の道具は消さずにそのまま使う）
//   ・入力の読み方は Main.cpp からコピーすると早くて確実
//   ・速さは気にしない。全部試す・素直にシミュレーションする（使える道具は上の目次を参照）
//   ・答えの出し方（Yes / No の書き方・改行・空白）は Main.cpp と同じにする
//   ・ストレステストでは入力が小さいので、2^N や N! の全探索で間に合う
// =====================================================================
void solv(){
    return;
}

int main(){
    BUFF;
    //cout<<FIXED(15)<<(double)1/7<<'\n';
    int T=1;
    //cin>>T;
    while(T--)solv();
    return 0;
}
