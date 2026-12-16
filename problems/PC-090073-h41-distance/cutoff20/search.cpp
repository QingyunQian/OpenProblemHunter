// Exhaustive test of the 123 by 328 classical check extracted from PC-90073.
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
constexpr W M=(1ULL<<41)-1;
constexpr W rot(W x,int t){return ((x<<t)|(x>>(41-t)))&M;}
W mul(W a,W b){W v=0;for(;a;a&=a-1)v^=rot(b,countr_zero(a));return v;}
// Packed nonfree column labels are in 1..246. Zero is a terminator.
int expand(W a);
int high(U x){return x>>64?127-countl_zero(W(x>>64)):63-countl_zero(W(x));}
int wt(U x){return popcount(W(x))+popcount(W(x>>64));}
U col[328];W blocks[8][3];W sig[328];

// The residue of a determinant modulo a cyclotomic factor chooses an
// orientation. It suffices to give all rotations the same bucket.
unsigned char orient[1<<20];
unsigned part[3][1<<14];
constexpr unsigned mod=(1u<<20)|(1u<<19)|(1u<<17)|(1u<<16)|(1u<<14)|
         (1u<<11)|(1u<<10)|(1u<<9)|(1u<<6)|(1u<<4)|(1u<<3)|(1u<<1)|1u;
unsigned rem(W x){
 for(int i=41;i>=20;i--)if(x>>i&1)x^=W(mod)<<(i-20);
 return unsigned(x);
}

void start(){
 ifstream in("columns.txt");
 for(int j=0;j<8;j++)for(int k=0;k<3;k++){
   W &s=blocks[j][k];assert(in>>s);assert(s<=M);
   for(int i=0;i<41;i++)col[41*j+i]|=U(rot(s,i))<<(41*k);
 }

 assert(rem((W(1)<<41)|1)==0);
 for(int i=0;i<3;i++)for(int j=0;j<(1<<14);j++)part[i][j]=rem(W(j)<<(14*i));
 for(unsigned i=1;i<(1<<20);i++)if(!orient[i]){
   unsigned c=i;
   for(int j=41;j>0;j--){
    assert(!orient[c]);orient[c]=j;
    c=(c<<1)^(c>>19?mod:0);
   }
   assert(c==i);
 }
}
inline W canonical(W x){
 unsigned v=part[0][x&16383]^part[1][(x>>14)&16383]^part[2][x>>28];
 int j=orient[v];if(j)return rot(x,j);
 W b=x;for(int i=1;i<41;i++)b=min(b,rot(x,i));return b;
}
struct Eq {U s=0,w=0;};
Eq piv[123];int ff=-1,gg;
vector<U> kernel;
U rotcol(U c,int t){return U(rot(c&M,t))|(U(rot((c>>41)&M,t))<<41)|(U(rot((c>>82)&M,t))<<82);}
void prep(int f,int g){
 ff=f;gg=g;
 W h[3]{};
 for(int i=0;i<3;i++){
  int j=(i+1)%3,k=(i+2)%3;
  h[i]=mul(blocks[f][j],blocks[g][k])^mul(blocks[f][k],blocks[g][j]);
 }
 for(int i=0;i<8;i++){
   W s=0;for(int k=0;k<3;k++)s^=mul(h[k],blocks[i][k]);
   assert((i!=f&&i!=g)||!s);
   for(int j=0;j<41;j++){sig[i*41+j]=rot(s,j);assert(canonical(s)==canonical(rot(s,j)));}
 }
 kernel.clear();fill(piv,piv+123,Eq{});
 for(int i=0;i<82;i++){
  U s=col[i<41?f*41+i:g*41+i-41],w=U(1)<<i;
  while(s){int k=high(s);if(!piv[k].s){piv[k]={s,w};break;}s^=piv[k].s;w^=piv[k].w;}
  if(!s)kernel.push_back(w);
 }
 assert(kernel.size()<=3);
}
W queries=0,inserts=0,matches=0,consistent=0,solutions=0;
int expand(W a){
 int x=int(a&255)-1;
 assert(0<=x && x<246);
 if(x>=41*ff)x+=41;
 if(x>=41*gg)x+=41;
 return x;
}
W digest(W a){
 W s=0;
 for(;a;a>>=8)s^=sig[expand(a)];
 return s;
}
void report(W u,W v,int t,U w,int n){
 if(!n||n>20)return;
 cout<<"CLASSICAL WORD "<<n<<" support:";
 for(int i=0;i<82;i++)if((w>>i)&1)cout<<" "<<(i<41?ff*41+i:gg*41+i-41);
 for(;u;u>>=8)cout<<" "<<expand(u);
 for(;v;v>>=8){int q=expand(v);cout<<" "<<q/41*41+(q%41+t)%41;}
 cout<<endl;
 abort();
}
void complete(W u,W v,int t){
 matches++;
 U s=0,w=0;int n=0;
 for(W a=u;a;a>>=8)s^=col[expand(a)],n++;
 for(W a=v;a;a>>=8)s^=rotcol(col[expand(a)],t),n++;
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
// Slot: 32-bit head and a 32-bit membership filter. A node stores the
// full 32-bit hash. Every surviving hit gets exact tests at all 41 shifts.
struct Node{W w; unsigned hash,next;};
struct Request{W s,w;unsigned slot,code;};
vector<Node> nodes;
vector<W> heads;
int bits;
inline unsigned hash_of(W s){return (canonical(s)*0x9e3779b97f4a7c15ULL)>>32;}
void init(unsigned n){
 assert(n<(1u<<28));bits=max(5,int(bit_width(n))-2);
 heads.assign(1u<<bits,0);nodes.clear();nodes.reserve(n);
}
inline void insert(W s,W w){
 unsigned z=hash_of(s),i=z>>(32-bits);W prev=heads[i];
 nodes.push_back({w,z,unsigned(prev)});
 heads[i]=((prev&0xffffffff00000000ULL)|(1ULL<<(32+(z&31))))|nodes.size();inserts++;
}
inline void readbucket(Request r){
 W head=heads[r.slot];if (!(head&(1ULL<<(32+(r.code&31)))))return;
 for(unsigned k=unsigned(head);k;k=nodes[k-1].next){
  auto &v=nodes[k-1];
  if(v.hash==r.code){
   W s=digest(v.w);
   for(int t=0;t<41;t++)if(s==rot(r.s,t))complete(v.w,r.w,t);
  }
 }
}
Request qbuf[128];unsigned q=0;
inline void query(W s,W w){
 unsigned code=hash_of(s),key=code>>(32-bits);__builtin_prefetch(&heads[key]);
 if(q>=128)readbucket(qbuf[q&127]);
 qbuf[(q++)&127]={s,w,key,code};queries++;
}
void flush(){for(unsigned i=0;i<min(q,128u);i++)readbucket(qbuf[i]);q=0;}
struct Elem{W s,w;};
vector<Elem> raw[8][7],norm[8][7];
void lists(int i,int t,int d,W s,W w,W b,int end){
 if(d==end){
  if(d<6)raw[i][d].push_back({s,w});
  if(b&1){
   W m=b;for(int j=1;j<41;j++)m=min(m,rot(b,j));
   if(m==b)norm[i][d].push_back({s,w});
  }
 }
 if(d==end)return;
 for(int j=t;j<41;j++)lists(i,j+1,d+1,s^sig[i*41+j],(w<<8)|((i-(i>ff)-(i>gg))*41+j+1),b|(1ULL<<j),end);
}
void reset_lists(){
 for(int i=0;i<8;i++)for(int d=1;d<=6;d++)raw[i][d].clear(),norm[i][d].clear();
}
struct List{vector<Elem>*els;int shift;};
List L[8];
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
 assert(a.size()==8);assert(a[ff]=='0'&&a[gg]=='0');
 int j=-1,n=0,sum=0;
 for(int i=0;i<8;i++)if(a[i]>'0'&&(j==-1||a[i]<a[j]))j=i;
 for(int i=0;i<8;i++)if(a[i]>'0'){
  int d=a[i]-'0';assert(d<=6);sum+=d;
  assert(i==j||d<6); if(norm[i][d].empty())lists(i,0,0,0,0,0,d);
  L[n++]={i==j?&norm[i][d]:&raw[i][d],8*d};
 }
 assert(sum<=8);
 sort(L,L+n,[](List a,List b){return a.els->size()>b.els->size();});
 stream<seek>(n,0,0);
}
int main(int argc,char**argv){
 start();
 ifstream in("plan20.txt");int f,g,k;string a,b;unsigned sq,si;
 int n=0;
 auto print=[&](){cout<<ff<<" "<<gg<<" "<<n<<" "<<queries<<" "<<inserts<<" "<<matches<<" "<<consistent<<" "<<solutions<<endl;};
 while(in>>f>>g>>sq>>si>>a>>k){
  if(argc>=3&&(atoi(argv[1])!=f ||atoi(argv[2])!=g || (argc==4 && (si>15000000)!=bool(atoi(argv[3]))))){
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
 if(ff>=0)print();

}
