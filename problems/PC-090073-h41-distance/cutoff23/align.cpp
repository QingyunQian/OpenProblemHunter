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

// Adapted from ../classical.cpp. Product indices replace packed lists
// of positions. Each bin retains all members of every collision chain.
#include <chrono>
#include <sstream>
using namespace std;
int threshold;
W queries, inserts, matches, consistent, solutions, batches;
using Word=array<W,8>;

Eq lift[328];
void build_lifts(){
 // Fixed descending elimination is linear even off the free-column span.
 for(int i=0;i<328;i++){
  Eq e{col[i],0};
  for(int j=122;j>=0;j--)if((e.s>>j)&1){
   e.s^=piv[j].s;e.w^=piv[j].w;
  }
  U s=e.s;
  for(int j=0;j<82;j++)if((e.w>>j)&1)
   s^=col[j<41?ff*41+j:gg*41+j-41];
  assert(s==col[i]);
  lift[i]=e;
 }
}
void check(const Word &a,const Word &b,int t){
 ++matches;
 U s=0,w=0;
 int n=0;
 Word support{};
 for(int j=0;j<8;j++){
  assert(!(a[j] && b[j]));
  W bits=a[j]|rot(b[j],t);
  support[j]=bits;
  for(;bits;bits&=bits-1){
   auto &e=lift[41*j+countr_zero(bits)];
   s^=e.s;w^=e.w;++n;
  }
 }
 if(s)return;
 ++consistent;
 for(unsigned i=0;i<(1u<<kernel.size());++i){
  if(i)w^=kernel[countr_zero(i)];
  ++solutions;
  int cost=n+wt(w);
  if(!cost||cost>threshold)continue;
  assert(!support[ff]&&!support[gg]);
  support[ff]=W(w)&M;support[gg]=W(w>>41);
  U test=0;
  cout<<"WORD "<<cost;
  for(int j=0;j<8;j++)for(W r=support[j];r;r&=r-1){
   int q=j*41+countr_zero(r);cout<<" "<<q;test^=col[q];
  }
  cout<<endl;assert(!test);exit(19);
 }
}

vector<W> sites[2][8];
void build_sites(int w,bool reduced,int p=0,W bits=0,int d=0){
 if(d==w){
  if(reduced)for(int j=1;j<41;++j)if(rot(bits,j)<bits)return;
  sites[reduced][w].push_back(bits);return;
 }
 for(int i=p;i<=41-(w-d);++i){
  if(d==0 && reduced && i>0)break;
  build_sites(w,reduced,i+1,bits|(W(1)<<i),d+1);
 }
}
struct List{
 int i,d;
 bool reduced;
 vector<W> sums;
 void make(int pos,int degree,bool norm){
  if(!sums.empty())return;
  i=pos;d=degree;reduced=norm;
  auto &s=sites[norm][d];
  if(s.empty()){
   build_sites(d,norm);
   W c=1;for(int k=1;k<=d;k++)c=c*(42-k)/k;
   assert(s.size()*(norm?41:1)==c);
  }
  sums.reserve(s.size());
  for(W v:s){
   W z=0;
   for(;v;v&=v-1)z^=sig[41*i+countr_zero(v)];
   z|=W(rem(z))<<41;
   sums.push_back(z);
  }
 }
};
List pool[8][2][8];
struct Product{
 const List *v[8]{};
 int size=0;
 W start=0,len=1;
 Product(const string &str,W off):start(off){
  assert(str.size()==8&&str[ff]=='0'&&str[gg]=='0');
  int first=max_element(str.begin(),str.end())-str.begin();
  int weight=0;
  for(int i=0;i<8;i++){
   int d=str[i]-'0';assert(d>=0 && d<=7);
   if(!d)continue;
   bool reduced=i==first;assert(reduced||d<=4);
   auto &a=pool[i][reduced][d];
   a.make(i,d,reduced);
   weight+=d;len*=a.sums.size();v[size++]=&a;
  }
  assert(weight<=9);
  // The fastest-changing digit is a small hot list.
  for(int i=1;i<size;i++)
   if(v[i]->sums.size()<v[0]->sums.size()&&v[i]->sums.size()>=20)swap(v[0],v[i]);
 }
 W decode(W index, Word &positions)const{
  assert(index>=start&&index<start+len);
  index-=start;W syn=0;
  for(int i=0;i<size;i++){
   auto &l=*v[i];
   W id=index%l.sums.size();index/=l.sums.size();
   positions[l.i]=sites[l.reduced][l.d][id];
   syn^=l.sums[id]&M;
  }
  assert(!index);
  return syn;
 }
};
constexpr int k=8,K=1<<k;
constexpr W chunk=1<<29;
struct Item{unsigned key,id;};
static_assert(sizeof(Item)==8 && sizeof(unsigned)==4);
struct Bins{
 vector<Item> part[K];
 void reset(W n){
  for(auto &a:part){a.clear();a.reserve(64+n/K+n/(8*K));}
 }
 inline void put(W s,unsigned id){
  int t=orient[s>>41]; W x=s&M; W y=t?rot(x,t):canonical(x); W key=(y*0x9e3779b97f4a7c15ULL)>>24;
  part[key&(K-1)].push_back({unsigned(key>>k),id});
 }
};
Bins leftBins,rightBins;
vector<Item> slots;
vector<Product> table;
void compare(const Product &query,W u,unsigned v){
 auto it=upper_bound(table.begin(),table.end(),v,[](unsigned j,const Product &p){return j<p.start;});
 assert(it!=table.begin());
 Word a{},b{};
 W x=query.decode(u,a),y=(--it)->decode(v,b);
 int a1=orient[part[0][x&16383]^part[1][(x>>14)&16383]^part[2][x>>28]];
 int b1=orient[part[0][y&16383]^part[1][(y>>14)&16383]^part[2][y>>28]];
 if(a1&&b1){
  int t=(b1-a1+41)%41;
  if(x==rot(y,t))check(a,b,t);
 }else for(int t=0;t<41;t++)if(x==rot(y,t))check(a,b,t);
}

// Filter in both directions. Only exact key matches can matter.
void join(const Product &query,W base){
 static vector<W> leftSeen,rightSeen;
 static vector<Item> keep;
 for(int b=0;b<K;b++){
  auto &l=leftBins.part[b],&r=rightBins.part[b];
  if(l.empty()||r.empty())continue;
  unsigned size=clamp(bit_ceil(unsigned(l.size())),32u,65536u);
  unsigned mask=size-1;
  leftSeen.assign(size,0);rightSeen.assign(size,0);
  auto h=[&](unsigned x){return (x>>6)&mask;};
  auto bit=[](unsigned x){return (W(1)<<(x&63))|(W(1)<<(x>>26));};
  for(auto x:l) leftSeen[h(x.key)]|=bit(x.key);
  keep.clear();
  for(auto x:r)if((leftSeen[h(x.key)]&bit(x.key))==bit(x.key)){
    keep.push_back(x);rightSeen[h(x.key)]|=bit(x.key);
  }
  if(keep.empty())continue;
  unsigned cap=bit_ceil(unsigned(keep.size()*3+1));
  slots.assign(cap,{0,~0u});
  auto bin=[&](unsigned x){return (x*2654435761u)&(cap-1);};
  for(Item a:keep){
   unsigned j=bin(a.key);
   while(slots[j].id!=~0u)j=(j+1)&(cap-1);
   slots[j]=a;
  }
  for(Item a:l)if((rightSeen[h(a.key)]&bit(a.key))==bit(a.key)){
   unsigned j=bin(a.key);
   while(slots[j].id!=~0u){
    if(slots[j].key==a.key)compare(query,base+slots[j].id,a.id);
    j=(j+1)&(cap-1);
   }
  }
 }
}
template<bool probe> struct Generator{
 const Product& p;
 Bins& bins;
 W pos=0,base=0;
 void emit(W syn){
  if constexpr(probe){
   if(pos-base==chunk){
    join(p,base);base=pos;bins.reset(min(chunk,p.len-pos));
   }
  }
  bins.put(syn,unsigned(p.start+pos-base));pos++;
 }
 void rec(int n,W syn){
  if(!n){emit(syn);return;}
  const auto &a=p.v[n-1]->sums;
  if(n==1){for(W x:a)emit(x^syn);}
  else for(W x:a)rec(n-1,x^syn);
 }
 void run(){
  rec(p.size,0);assert(pos==p.len);
  if constexpr(probe)join(p,base);
 }
};
int main(int argc,char **argv){
 assert(argc==4||argc==6);
 threshold=stoi(argv[1]);assert(threshold>=1&&threshold<=24);
 int f=stoi(argv[2]),g=stoi(argv[3]);
 assert(0<=f&&f<g&&g<8);
 int lo=argc==6?stoi(argv[4]):0,hi=argc==6?stoi(argv[5]):10000000;
 assert(lo>=0&&lo<hi);
 start();prep(f,g);build_lifts();
 ifstream file("plan"+to_string(threshold)+".txt");assert(file);
 string line;int idx=0;
 auto time=chrono::steady_clock::now();
 while(getline(file,line)){
  istringstream in(line);int i,j,n;W q,c;string s;
  assert(in>>i>>j>>q>>c>>s>>n);
  if(i!=f||j!=g)continue;
  ++idx;
  if(idx<=lo||idx>hi)continue;
  assert(n>0&&c<~0u);table.clear();W offset=0;
  Product query(s,0);assert(query.len==q);
  leftBins.reset(c);
  for(int r=0;r<n;r++){
   string z;assert(in>>z);
   for(int u=0;u<8;u++)assert(z[u]=='0'||s[u]=='0');
   table.emplace_back(z,offset);
   offset+=table.back().len;assert(offset<=c);
   Generator<false>{table.back(),leftBins}.run();
  }
  in>>ws;assert(in.eof()&&offset==c);
  rightBins.reset(min(chunk,q));Generator<true>{query,rightBins}.run();
  queries+=q;inserts+=c;++batches;
  if(batches%20==0)
   cerr<<f<<" "<<g<<" "<<batches<<" "<<queries<<" "<<inserts<<" "
       <<chrono::duration<double>(chrono::steady_clock::now()-time).count()<<endl;
 }
 assert(batches>0);
 cout<<f<<" "<<g<<" "<<batches<<" "<<queries<<" "<<inserts<<" "
     <<matches<<" "<<consistent<<" "<<solutions<<endl;
}
