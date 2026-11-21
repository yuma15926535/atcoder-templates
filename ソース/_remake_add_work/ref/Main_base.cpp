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