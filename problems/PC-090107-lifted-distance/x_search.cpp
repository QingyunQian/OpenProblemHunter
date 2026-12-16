// PC-90107. Independent implementation of free-block elimination and
// outside-syndrome matching, following prior PC-90105, PC-90106.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error "This program requires assertions"
#endif
using namespace std;
using W=uint64_t;
constexpr int G=20, Q=56;
struct Edge {int u,v,a,b,t;};
struct Local {W mask; int weight;};
template<bool X> struct System {
 static constexpr int B=X?16:12, D=B*G, F=X?7:3, Lim=X?39:24;
 static constexpr int V=G-F, N=X?0:56, A=X?154:210, C=X?154:1386;
 static constexpr int NW=(D+63)/64;
 using U=array<W,NW>;
 struct R{
  U y{}; array<W,F> m{}; int t=0;
  R operator^(const R& b)const {
    R a=*this;
    for(int j=0;j<NW;j++) a.y[j]^=b.y[j];
    for(int j=0;j<F;j++) a.m[j]^=b.m[j];
    a.t^=b.t; return a;
  }
  int wt()const {int w=0; for(W v:m) w+=popcount(v);return w;}
 };
 vector<Edge> e[G];
 vector<Local> loc[G];
 vector<R> gen[G];
 vector<R> ker;
 R p[D];
 array<int,V> out;
 array<int,F> in;
 int tags=0;
 struct Word {W h; R r;};
 vector<Word> words=vector<Word>(V*C);
 static R raw(Edge a){
   R r; r.t=a.t; int i=B*a.v;
   r.y[i/64]=W(a.b)<<(i%64);
   if(i%64+B>64)r.y[i/64+1]=W(a.b)>>(64-i%64);
   return r;
 }
 static W hash(U y){
   W s=0x68e31da4eda939b7ULL,t=0;
   for(int i=0;i<NW;i++) for(W v=y[i];v;v&=v-1) {  // Linear map from all syndrome bits.
     W z=s+64*i+countr_zero(v);
     z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
     z=(z^(z>>27))*0x94d049bb133111ebULL;
     t^=z^(z>>31);
   }
   return t;
 }
 void local(int u,int start,W m,int a,int w) {
   if(w>0&&!a){assert(w>=(X?4:3));loc[u].push_back({m,w});}
   if(w==(X?4:6))return;
   for(int j=start;j<Q;j++)local(u,j+1,m|(W(1)<<j),a^e[u][j].a,w+1);
 }
 void init(){
  for(int u=0;u<G;u++) {
    assert(e[u].size()==Q);
    int b[B]={};R d[B];
    for(int i=0;i<Q;i++){
     auto h=e[u][i];
     R r=raw(h);r.m[0]=W(1)<<i;
     int a=h.a;
     while(a){
       int j=bit_width(unsigned(a))-1;
       if(!b[j]){b[j]=a;d[j]=r;break;}
       a^=b[j];r=r^d[j];
     }
     if(!a)gen[u].push_back(r);
    }
    assert(gen[u].size()==Q-B);
    local(u,0,0,0,0);
    sort(loc[u].begin(),loc[u].end(),[](auto a,auto b){
     return a.weight<b.weight||(a.weight==b.weight&&a.mask<b.mask);
    });
    assert(loc[u].size()==(X?154:10794));
    for(unsigned i=0;i<loc[u].size();i++)
       assert(loc[u][i].weight==3+(i>=N)+(i>=A)+(i>=C));
  }
 }
 void add(R r){
   for(int j=NW-1;j>=0;j--)while(W z=r.y[j]){
     int i=j*64+63-countl_zero(z);
     if(!p[i].y[j]){p[i]=r;return;}
     r=r^p[i];
   }
   ker.push_back(r);tags|=r.t;
 }
 R proj(R r){
   for(int j=NW-1;j>=0;j--)for(W z=r.y[j];z;){
     int k=63-countl_zero(z);
     r=r^p[j*64+k];
     z=r.y[j]&((W(1)<<k)-1);
   }
   return r;
 }
 W fits=0,nodes=0,probes=0,sevens=0;
 int nf=0,tagged=0,maxnull=0;
 void test(R r,int w){
   if(!(tags|r.t)||r.y!=U{})return;
   fits++; assert(ker.size()<44);
   W n=W(1)<<ker.size();
   assert(nodes+n>=nodes);nodes+=n;
   for(W i=0;i<n;i++){
      if(i)r=r^ker[countr_zero(i)];
      if(r.t&&r.wt()+w<=Lim){
         cerr<<"Found weight "<<w+r.wt()<<" exterior "<<w<<" free ";
         for(int a:in)cerr<<a<<" ";cerr<<endl;abort();
      }
   }
 }
 void prep(int mask){
   ++nf;ker.clear();tags=0; fill(p,p+D,R{});
   int ni=0,no=0;
   for(int u=0;u<G;u++)
     if(mask>>u&1){
       in[ni]=u;
       for(auto r:gen[u]){swap(r.m[ni],r.m[0]);add(r);}
       ni++;
     }else out[no++]=u;
   assert(ni==F&&no==V);
   if(tags)tagged++;
   maxnull=max(maxnull,int(ker.size()));
   test({},0);
   for(int i=0;i<V;i++){
      int u=out[i];R lin[Q];W key[Q];
      for(int a=0;a<Q;a++) {
        lin[a]=proj(raw(e[u][a]));key[a]=hash(lin[a].y);
      }
      int j=0;
      for(auto [m,w]:loc[u]){
        W h=0;R r;
        for(;m;m&=m-1){int t=countr_zero(m);h^=key[t];r=r^lin[t];}
        if(j<C)words[i*C+j]={h,r};
        if(!h)test(r,w);
        j++;
      }
   }
 }
 struct Entry{W h;unsigned link,id;};
 vector<Entry> a;vector<unsigned> heads;
 unsigned mask;
 void table(unsigned m){
   mask=bit_ceil(m)-1;heads.assign(mask+1,0);a.clear();a.reserve(m);
 }
 void put(W h,unsigned id){auto& f=heads[h&mask];a.push_back({h,f,id});f=a.size();}
 template<class Fn> void find(W h,Fn fn){
   probes++;
   for(unsigned i=heads[h&mask];i;i=a[i-1].link)if(a[i-1].h==h)fn(a[i-1].id);
 }
 template<class... T> void verify(T... ids){
    if(!tags&&!(words[ids].r.t^...))return;
    test((words[ids].r^...),(loc[out[ids/C]][ids%C].weight+...));
 }
 void small(){
   table(V*C);
   for(int i=0;i<V*C;i++){
    find(words[i].h,[&](int j){if(i/C!=j/C)verify(i,j);});
    put(words[i].h,i);
   }
   if constexpr(!X){
     for(int i=0;i<V;i++)for(int j=i+1;j<V;j++)
      for(int x=i*C;x<i*C+A;x++)for(int y=j*C;y<j*C+A;y++)
        find(words[x].h^words[y].h,[&](int k){if(k/C>j&&k%C<A)verify(x,y,k);});
   }
 }
 void four(){
    table((V-2)*(V-3)/2*N*N);
    for(int j=2;j+1<V;j++){
      for(int i=0;i<j-1;i++)
       for(unsigned x=i*C;x<i*C+N;x++)for(unsigned y=(j-1)*C;y<(j-1)*C+N;y++)
         put(words[x].h^words[y].h,(x<<16)|y);
      for(int i=j+1;i<V;i++)
       for(int x=j*C;x<j*C+N;x++)for(int y=i*C;y<i*C+N;y++)
         find(words[x].h^words[y].h,[&](unsigned k){verify(x,y,k>>16,k&65535);});
    }
 }
 void run(){
   init();
   for(int mask=1;mask<(1<<G);mask++)if(popcount(unsigned(mask))==F){
      prep(mask);small();
      if constexpr(!X)four();
      if(nf%(X?5000:100)==0)cerr<<nf<<" "<<fits<<" "<<nodes<<endl;
   }
   cout<<(X?'X':'Z')<<" unrestricted_sets "<<nf<<" tagged_sets "<<tagged
       <<" max_nullity "<<maxnull<<" lookups "<<probes<<" affine_families "<<fits
       <<" Gray_steps "<<nodes<<" counterexamples 0"<<endl;
 }
};
int main(int argc,char**argv){
 assert(argc==3); int side=atoi(argv[2]); assert(side==0||side==1);
 for(char c:{'X','Z'}){
   int g,b,q,k;assert(cin>>g>>b>>q>>k);assert(g==G&&q==Q&&k==4&&b==(c=='X'?16:12));
   vector<Edge> v;
   for(int i=0;i<g*q;i++){
     Edge e;assert(cin>>e.u>>e.v>>e.a>>e.b>>e.t);
     if(side){swap(e.u,e.v);swap(e.a,e.b);}
     assert(0<=e.u&&e.u<G&&0<=e.v&&e.v<G&&e.a>0&&e.a<(1<<b)&&e.b>0&&e.b<(1<<b)&&e.t>=0&&e.t<16);
     v.push_back(e);
   }
   if(c==argv[1][0]){
     auto launch=[&](auto& s){for(auto e:v)s.e[e.u].push_back(e);s.run();};
     if(c=='X'){System<true> s;launch(s);}
     else {System<false> s;launch(s);}
   }
 }
}
