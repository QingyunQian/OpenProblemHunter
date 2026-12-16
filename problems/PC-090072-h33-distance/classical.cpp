// Exhaustive test of the 99 by 297 classical check extracted from PC-90072.
// Build with g++ -std=c++20 -O3 -march=native. Keep assertions enabled.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using W=uint64_t;
using U=__uint128_t;
constexpr W M=(1ULL<<33)-1;
constexpr W rot(W x,int t){return ((x<<t)|(x>>(33-t)))&M;}
W mul(W a,W b){W v=0;for(;a;a&=a-1)v^=rot(b,countr_zero(a));return v;}
int high(U x){return x>>64?127-countl_zero(W(x>>64)):63-countl_zero(W(x));}
int wt(U x){return popcount(W(x))+popcount(W(x>>64));}
U col[297];W blocks[9][3];W sig[297];
int orient[2048];
void start(){
 ifstream in("columns.txt");
 for(int j=0;j<9;j++)for(int k=0;k<3;k++){
   W &s=blocks[j][k];assert(in>>s);assert(s<=M);
   for(int i=0;i<33;i++)col[33*j+i]|=U(rot(s,i))<<(33*k);
 }
 for(int i=0;i<2048;i++){
  int best=-1;
  for(int j=0;j<11;j++){
   int r=(i<<j|i>>(11-j))&2047;
   if(r>best)best=r,orient[i]=j;
  }
 }
}
inline W canonical(W x){
 unsigned f=(x^(x>>11)^(x>>22))&2047;
 if(f==0||f==2047){
  W b=x;for(int i=1;i<33;i++)b=max(b,rot(x,i));
  return b;
 }
 W y=rot(x,orient[f]);
 return max(y,max(rot(y,11),rot(y,22)));
}
struct Eq {U s=0,w=0;};
Eq piv[99];int ff=-1,gg;
vector<U> kernel;
U rotcol(U c,int t){return U(rot(c&M,t))|(U(rot((c>>33)&M,t))<<33)|(U(rot((c>>66)&M,t))<<66);}
void prep(int f,int g){
 ff=f;gg=g;
 W h[3]{};
 for(int i=0;i<3;i++){
  int j=(i+1)%3,k=(i+2)%3;
  h[i]=mul(blocks[f][j],blocks[g][k])^mul(blocks[f][k],blocks[g][j]);
 }
 for(int i=0;i<9;i++){
   W s=0;for(int k=0;k<3;k++)s^=mul(h[k],blocks[i][k]);
   assert((i!=f&&i!=g)||!s);
   for(int j=0;j<33;j++){sig[i*33+j]=rot(s,j);assert(canonical(s)==canonical(rot(s,j)));}
 }
 kernel.clear();fill(piv,piv+99,Eq{});
 for(int i=0;i<66;i++){
  U s=col[i<33?f*33+i:g*33+i-33],w=U(1)<<i;
  while(s){int k=high(s);if(!piv[k].s){piv[k]={s,w};break;}s^=piv[k].s;w^=piv[k].w;}
  if(!s)kernel.push_back(w);
 }
 assert(kernel.size()<=3);
}
W queries=0,inserts=0,matches=0,consistent=0,solutions=0;
void report(W u,W v,int t,U w,int n){
 if(!n||n>17)return;
 cout<<"CLASSICAL WORD "<<n<<" support:";
 for(int i=0;i<66;i++)if((w>>i)&1)cout<<" "<<(i<33?ff*33+i:gg*33+i-33);
 for(;u;u>>=9)cout<<" "<<(u&511)-1;
 for(;v;v>>=9){int q=(v&511)-1;cout<<" "<<q/33*33+(q%33+t)%33;}
 cout<<endl;
 abort();
}
void complete(W u,W v,int t){
 matches++;
 U s=0,w=0;int n=0;
 for(W a=u;a;a>>=9)s^=col[(a&511)-1],n++;
 for(W a=v;a;a>>=9)s^=rotcol(col[(a&511)-1],t),n++;
 while(s){
  const auto &p=piv[high(s)];
  if(!p.s)return;
  s^=p.s;w^=p.w;
 }
 consistent++;
 for(unsigned i=0;i<(1u<<kernel.size());i++){
  if(i)w^=kernel[countr_zero(i)];
  solutions++;report(u,v,t,w,n+wt(w));
 }
}
struct Node{W s,w;unsigned next;};
struct Request{W s,w;unsigned slot;};
vector<Node> nodes;
vector<unsigned> heads;
int bits;
inline unsigned slot(W s){return (canonical(s)*0x9e3779b97f4a7c15ULL)>>(64-bits);}
void init(unsigned n){
 bits=max(5,int(bit_width(n))+1);
 heads.assign(1u<<bits,0);nodes.clear();nodes.reserve(n);
}
inline void insert(W s,W w){
 unsigned i=slot(s);nodes.push_back({s,w,heads[i]});heads[i]=nodes.size();inserts++;
}
inline void readbucket(Request r){
 for(unsigned k=heads[r.slot];k;k=nodes[k-1].next){
  auto &v=nodes[k-1];
  if(canonical(v.s)==canonical(r.s))
   for(int t=0;t<33;t++)if(v.s==rot(r.s,t))complete(v.w,r.w,t);
 }
}
Request qbuf[128];unsigned q=0;
inline void query(W s,W w){
 unsigned key=slot(s);__builtin_prefetch(&heads[key]);
 if(q>=128)readbucket(qbuf[q&127]);
 qbuf[(q++)&127]={s,w,key};queries++;
}
void flush(){for(unsigned i=0;i<min(q,128u);i++)readbucket(qbuf[i]);q=0;}
struct Elem{W s,w;};
vector<Elem> raw[9][6],norm[9][6];
void lists(int i,int t,int d,W s,W w,W b){
 if(d){
  raw[i][d].push_back({s,w});
  if(b&1){
   W m=b;for(int j=1;j<33;j++)m=min(m,rot(b,j));
   if(m==b)norm[i][d].push_back({s,w});
  }
 }
 if(d==5)return;
 for(int j=t;j<33;j++)lists(i,j+1,d+1,s^sig[i*33+j],(w<<9)|(i*33+j+1),b|(1ULL<<j));
}
void reset_lists(){
 for(int i=0;i<9;i++)for(int d=1;d<=5;d++)raw[i][d].clear(),norm[i][d].clear();
}
struct List{vector<Elem>*els;int shift;};
List L[9];
template<bool seek> void stream(int n,W s,W w){
 if(!n){
  if constexpr(seek)query(s,w);else insert(s,w);
  return;
 }
 const auto &p=L[n-1];
 w<<=p.shift;
 if(n==1){
  for(auto v:*p.els){
   if constexpr(seek)query(s^v.s,w|v.w);else insert(s^v.s,w|v.w);
  }
 }else for(auto v:*p.els)stream<seek>(n-1,s^v.s,w|v.w);
}
template<bool seek> void generate(string a){
 assert(a.size()==9);assert(a[ff]=='0'&&a[gg]=='0');
 int j=-1,n=0,sum=0;
 for(int i=0;i<9;i++)if(a[i]>'0'&&(j==-1||a[i]<a[j]))j=i;
 for(int i=0;i<9;i++)if(a[i]>'0'){
  int d=a[i]-'0';assert(d<=5);sum+=d;
  if(raw[i][1].empty())lists(i,0,0,0,0,0);
  L[n++]={i==j?&norm[i][d]:&raw[i][d],9*d};
 }
 assert(sum<=7);
 sort(L,L+n,[](List a,List b){return a.els->size()>b.els->size();});
 stream<seek>(n,0,0);
}
int main(int argc,char**argv){
 start();
 ifstream in("plan.txt");int f,g,k;string a,b;unsigned sq,si;
 int n=0;
 auto print=[&](){cout<<ff<<" "<<gg<<" "<<n<<" "<<queries<<" "<<inserts<<" "<<matches<<" "<<consistent<<" "<<solutions<<endl;};
 while(in>>f>>g>>sq>>si>>a>>k){
  if(argc==3&&(atoi(argv[1])!=f ||atoi(argv[2])!=g)){
   while(k--)in>>b;
   continue;
  }
  if(f!=ff||g!=gg){
   if(ff>=0)print();
   prep(f,g);reset_lists();
  }
  W pre_i=inserts,pre_q=queries;init(si);
  while(k--){assert(in>>b);generate<false>(b);}
  generate<true>(a);flush();
  assert(si==inserts-pre_i&&sq==queries-pre_q);
  n++;
 }
 print();
 if(argc==1)assert(n==7393&&queries==4487023608ULL&&inserts==1827940001ULL);
}
