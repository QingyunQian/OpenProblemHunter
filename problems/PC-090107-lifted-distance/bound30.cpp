// PC-90107. Independent implementation of free-block elimination and
// outside-syndrome matching, following prior PC-90105, PC-90106.
#include <algorithm>
#include <chrono>
#include <unordered_map>
#include <iomanip>
#include <cmath>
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
 static constexpr int B=X?16:12, D=B*G, F=X?7:4, Lim=X?39:30;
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
 W nf=0,fit=0,checked=0,nodes=0,nthin=0,dam=0;
 static constexpr int M=210;
 int xmin,mask;
 W wh[V*C];
 int bucket(int m){ return m<N?3:m<A?4:5; }
 struct Samp {array<W,F> m{};int t=0;};
 Samp dir[100],cap[100];
 int ksize;
 inline bool blocked(const Samp& v,int k,int lim,int floor){
   int w=0;
   for(int i=0;i<F;i++)w+=max(floor,popcount(v.m[i]&~cap[k].m[i]));
   return w>lim;
 }
 inline void visit(Samp v,int k,int lim,int floor){
    if(blocked(v,k,lim,floor))return;
    ++nodes;
    if(!k){
      for(int i=0;i<F;i++)if(popcount(v.m[i])<floor)return;
      if(v.t){cerr<<"low weight completion Fmask="<<mask<<" budget="<<lim<<" floor="<<floor<<" tag="<<v.t<<endl;for(auto m:v.m)cerr<<m<<" ";cerr<<endl;abort();}
      return;
    }
    visit(v,k-1,lim,floor);
    for(int b=0;b<F;b++)v.m[b]^=dir[k-1].m[b];
    v.t^=dir[k-1].t;
    visit(v,k-1,lim,floor);
 }
 // Build a low-span kernel basis, preserving all syndrome/physical tag bits.
 void sortbasis(){
    // Gaussian eliminate original kernel on physical bits, then greedy weight descent.
    ksize=ker.size(); assert(ksize<100);
    for(int i=0;i<ksize;i++)dir[i]={ker[i].m,ker[i].t};
    int rk=0;
    for(int at=0;at<Q*F;at++){
     int j=rk; int q=at/Q; W bit=W(1)<<(at%Q);
     while(j<ksize&&!(dir[j].m[q]&bit))j++;
     if(j==ksize)continue;
     swap(dir[j],dir[rk]);
     for(int a=0;a<ksize;a++)if(a!=rk&&(dir[a].m[q]&bit)){
       for(int s=0;s<F;s++)dir[a].m[s]^=dir[rk].m[s];
       dir[a].t^=dir[rk].t;
     }
     rk++;
    }
    assert(rk==ksize);
    bool change=true;
    while(change){change=false;
     for(int i=0;i<ksize;i++)for(int j=0;j<ksize;j++)if(i!=j){
        int d=0; for(int b=0;b<F;b++)d+=popcount(dir[i].m[b]^dir[j].m[b])-popcount(dir[i].m[b]);
        if(d<0){
          for(int b=0;b<F;b++)dir[i].m[b]^=dir[j].m[b];
          dir[i].t^=dir[j].t;change=true;
        }
     }
    }
    for(int i=1;i<=ksize;i++){
      int best=-1,score=999;
      for(int j=i-1;j<ksize;j++){
        int w=0;for(int u=0;u<F;u++)w+=popcount(dir[j].m[u]&~cap[i-1].m[u]);
        if(w<score){best=j;score=w;}
      }
      swap(dir[best],dir[i-1]);
      for(int b=0;b<F;b++)cap[i].m[b]=cap[i-1].m[b]|dir[i-1].m[b];
      cap[i].t=cap[i-1].t|dir[i-1].t;
    }
    assert(cap[ksize].t==tags);
 }
 struct Subspace{
    struct Elem{W key;int ind;int link;};
    static constexpr int BITS=15;
    Samp basis[Q],dir[32],fixed[33];
    int dim,b;
    array<int,1<<BITS> head;
    vector<Elem> elems;
    W table[7][256];
    int idx(W k)const{return (k*0x9e3779b97f4a7c15ULL)>>(64-BITS);}
    void build(int s,vector<R>&ker,const vector<Local>&a){
       fill(basis,basis+Q,Samp{});
       dim=0;b=s;
       for(auto k:ker){
          Samp x{k.m,k.t};
          for(;x.m[b];){
             int j=countr_zero(x.m[b]);
             if(basis[j].m[b]==0){basis[j]=x;break;}
             for(int r=0;r<F;r++)x.m[r]^=basis[j].m[r];x.t^=basis[j].t;
          }
          if(!x.m[b]){
             assert(!x.t);assert(dim<32);dir[dim]=x;
             for(int i=0;i<F;i++)fixed[dim+1].m[i]=fixed[dim].m[i]|x.m[i];
             ++dim;
          }
       }
       for(int byte=0;byte<7;byte++)for(int l=0;l<256;l++){
          W k=(W)l<<(8*byte);
          for(int j=8*byte;j<Q;j++)if((k>>j)&1)k^=basis[j].m[b];
          table[byte][l]=k;
       }
       head.fill(-1);elems.clear();
       for(int j=int(a.size())-1;j>=0;j--){
          W k=proj(a[j].mask);
          auto &h=head[idx(k)];
          elems.push_back({k,j,h});h=elems.size()-1;
       }
    }
    W proj(W m)const{
       W x=0;for(int by=0;by<7;by++){x^=table[by][m&255];m>>=8;}return x;
    }
    int first(W k,int lim,int floor,const vector<Local>&a) const{
       for(int i=head[idx(k)];i>=0;i=elems[i].link)if(elems[i].key==k){
         int d=a[elems[i].ind].weight;if(d>lim)break;if(d>=floor)return i;
       }
       return -1;
    }
    template<class Fn> void solve(Samp v,W k,int h,int lim,const vector<Local>&a,Fn fn){
       for(int ix=h;ix>=0;ix=elems[ix].link)if(k==elems[ix].key){
         auto o=a[elems[ix].ind];if(o.weight>lim)break;
         W diff=v.m[b]^o.mask; Samp u=v;
         while(diff){int j=countr_zero(diff);auto& l=basis[j];
             diff^=l.m[b];for(int m=0;m<F;m++)u.m[m]^=l.m[m];u.t^=l.t;
         }
         if(u.t)fn(u);
       }
    }
 } sub[F];
 void visit3(Samp v,int k,int lim,int floor,Subspace& S){
   int w=0;
   for(int i=0;i<F;i++)w+=max(floor,popcount(v.m[i]&~S.fixed[k].m[i]));
   if(w>lim)return;
   ++nodes;
   if(!k){
     for(int i=0;i<F;i++)if(popcount(v.m[i])<floor)return;
     assert(v.t);
     cerr<<"low weight completion Fmask="<<mask<<" budget="<<lim<<" floor="<<floor<<" tag="<<v.t<<endl;for(auto m:v.m)cerr<<m<<" ";cerr<<endl;abort();
   }
   visit3(v,k-1,lim,floor,S);
   for(int b=0;b<F;b++)v.m[b]^=S.dir[k-1].m[b];
   visit3(v,k-1,lim,floor,S);
 }
 void complete(Samp v,int lim,int floor){
   int h[4],lo[4],sum=0;
   W key[4];
   if(ksize<=10||floor==0){visit(v,ksize,lim,floor);return;}
   for(int i=0;i<F;i++){
     auto& S=sub[i];auto& a=loc[in[i]];
     auto k=key[i]=S.proj(v.m[i]);
     int l=h[i]=S.first(k,6,floor,a);
     lo[i]=(l>=0?a[S.elems[l].ind].weight:7);
     sum+=lo[i];
     if(sum+floor*(F-1-i)>lim)return;
   }
   int which=-1;
   for(int i=0;i<F;i++)if(lim-sum+lo[i]<=6&&(which<0||sub[which].dim>sub[i].dim))which=i;
   for(int i=0;i<F;i++)if((which<0||which==i)&&h[i]>=0){
     auto& S=sub[i];auto& a=loc[in[i]];
     int up=min(which>=0?6:lim/F,6);
     S.solve(v,key[i],h[i],min(up,lim-sum+lo[i]),a,[&](auto u){visit3(u,S.dim,lim,floor,S);});
   }
   if(lim>=28)visit(v,ksize,lim,7);
 }
 // All exterior weights ≤ floor and each free vertex has degree ≥ floor.
 void test(R r,int w,int floor){
     if(!(tags|r.t)||r.y!=U{})return;
     fit++;
     Samp v{r.m,r.t};
     if(blocked(v,ksize,Lim-w,floor))return;
     checked++;
     complete(v,Lim-w,floor);
 }
 int mode;
 void prep(int m){
   mask=m;xmin=countr_zero((unsigned)mask);
   ker.clear();tags=0;fill(p,p+D,R{});
   int ni=0,no=0;
   for(int u=0;u<G;u++)
     if(mask>>u&1){
       in[ni]=u;
       for(auto r:gen[u]){swap(r.m[ni],r.m[0]);add(r);}
       ni++;
     }else out[no++]=u;
   assert(ni==F&&no==V);sortbasis();if(ksize>10)for(int r=0;r<F;r++)sub[r].build(r,ker,loc[in[r]]);
   if(mode==0) test({},0,0);
   for(int i=0;i<V;i++){
      int u=out[i];R lin[Q];W key[Q];
      for(int a=0;a<Q;a++) {
        lin[a]=proj(raw(e[u][a]));key[a]=hash(lin[a].y);
      }
      int j=0;
      for(auto [m,w]:loc[u]){
        if(j>=C&&(mode!=0||i>=in[0]))break;
        W h=0;R r;
        for(;m;m&=m-1){int t=countr_zero(m);h^=key[t];r=r^lin[t];}
        if(j<C){words[i*C+j]={h,r};wh[i*C+j]=h;}
        if(mode==0&&!h)test(r,w,w);
        j++;
      }
   }
 }
 struct Entry{W h;unsigned link,id;};
 vector<Entry> a;vector<unsigned> heads;
 unsigned hmask;
 void table(unsigned m){
   hmask=bit_ceil(m)-1;heads.assign(hmask+1,0);a.clear();a.reserve(m);
 }
 void put(W h,unsigned id){auto& f=heads[h&hmask];a.push_back({h,f,id});f=a.size();}
 template<class Fn> void find(W h,Fn fn){
   for(unsigned i=heads[h&hmask];i;i=a[i-1].link)if(a[i-1].h==h)fn(a[i-1].id);
 }
 template<class... T> void verify(T... ids){
    if(!tags&&!(words[ids].r.t^...))return;
    test((words[ids].r^...),(bucket(ids%C)+...),max({bucket(ids%C)...}));
 }
 // s≤7. The free vertices have the four largest degrees.  Ties are
 // resolved by choosing the greatest mask jointly over all rotations.
 void upto7(){
   int u0=in[0],u2=in[2]-2,u3=in[3]-3;
   // d5≤5 when there are two exterior words. 55 requires 4 tied free.
   table(V*C*2);
   for(int i=0;i<V*C;i++){
      find(wh[i],[&](int j){if(i/C!=j/C&&(i%C<M||j%C<M||i/C<u0))verify(i,j);});
      put(wh[i],i);
   }
   // s7. d5≤4 and d7=4 implies all 444 below u2.
   // Store any single of degree ≤4 only.
   table(V*C*2);
   for(int i=0;i<V;i++)for(int p=i*C;p<i*C+M;p++)put(wh[p],p);
   // 333 and 334 in ascending order of (weight, index).
   for(int i=0;i<V;i++)for(int j=i+1;j<V;j++)
    for(int x=i*C;x<i*C+N;x++)for(int y=j*C;y<j*C+N;y++)
     find(wh[x]^wh[y],[&](unsigned k){
       int b=k/C;if(k%C<N?(b>j):(b!=i&&b!=j))verify(x,y,k);
     });
   // 344. Query a 3 and the smaller 4.
   for(int i=0;i<u3-1;i++)for(int j=0;j<V;j++)if(i!=j)
    for(int x=i*C+N;x<i*C+M;x++)for(int y=j*C;y<j*C+N;y++)
     find(wh[x]^wh[y],[&](unsigned k){
       int b=k/C;if(k%C>=N&&k%C<M&&b>i&&b<u3&&b!=j)verify(x,y,k);
     });
   // 444. All three exterior 4s below u2.
   for(int i=0;i<u2-2;i++)for(int j=i+1;j<u2-1;j++)
    for(int x=i*C+N;x<i*C+M;x++)for(int y=j*C+N;y<j*C+M;y++)
     find(wh[x]^wh[y],[&](unsigned k){
       int b=k/C;if(k%C>=N&&k%C<M&&b>j&&b<u2)verify(x,y,k);
     });
 }
 void four(){
    int u0=in[0],u1=in[1]-1;
    // 3333, 3334 and 3344. Store 33. Add pairs as their second index
    // passes below a query start for the all-three case.
    table(V*(V-1)/2*N*N*2);
    for(int j=1;j<V;j++){
      if(j>=2)for(int i=j+1;i<V;i++){
        for(int x=j*C;x<j*C+N;x++)for(int y=i*C;y<i*C+N;y++)
          find(wh[x]^wh[y],[&](unsigned k){verify(x,y,k>>16,k&65535);});
      }
      for(int i=0;i<j;i++)
       for(unsigned x=i*C;x<i*C+N;x++)for(unsigned y=j*C;y<j*C+N;y++)put(wh[x]^wh[y],(x<<16)|y);
    }
    // d5=4, d6=3. Query 34 with the 3 at the smallest of the three 3s.
    for(int i=0;i<u1;i++)for(int j=0;j<V-2;j++)if(i!=j)
       for(int x=i*C+N;x<i*C+M;x++)for(int y=j*C;y<j*C+N;y++)
        find(wh[x]^wh[y],[&](unsigned k){int a=k>>16,b=k&65535;if(a/C>j&&a/C!=i&&b/C!=i)verify(x,y,a,b);});
    // d5=d6=4, d7=3. Query both 4s below u0.
    for(int i=0;i<u0;i++)for(int j=i+1;j<u0;j++)
       for(int x=i*C+N;x<i*C+M;x++)for(int y=j*C+N;y<j*C+M;y++)
        find(wh[x]^wh[y],[&](unsigned k){int a=k>>16,b=k&65535;if(a/C!=i&&b/C!=i&&a/C!=j&&b/C!=j)verify(x,y,a,b);});
 }
 static inline int orient=0;
 static int rot(int input){
    int p[20]={7,8,9,5,6,13,14,10,11,12,17,18,19,15,16,3,4,0,1,2},n=0;
    int q[20]={6,7,8,9,5,14,10,11,12,13,16,17,18,19,15,4,0,1,2,3};
    for(int i=0;i<G;i++)if((input>>i)&1)n|=1<<(orient?q[i]:p[i]);
    return n;
 }
 static bool canonical(int m){
    int n=m;
    for(int i=0;i<3;i++){n=rot(n);if(n>m)return false;}
    assert(rot(n)==m);return true;
 }
 void run(int side,int id,int step,int stop,int m){
   mode=m;init(); auto t0=chrono::steady_clock::now();
   for(int mask=1;mask<(1<<G);mask++)if(popcount(unsigned(mask))==F&&canonical(mask)){
      int j=nf++;if(j%step!=id||j>=stop)continue;
      nodes=fit=checked=0;
      prep(mask);
      if(mode==0)upto7();else four();
      double t=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
      cout<<j<<" "<<mask<<" "<<ksize<<" "<<tags<<" "<<fit<<" "<<checked<<" "<<nodes<<" "<<fixed<<setprecision(2)<<t<<endl;
   }
   cerr<<"Done "<<nf<<endl;
 }
};
int main(int argc,char**argv){
 assert(argc==6); int side=atoi(argv[5]);assert(side==0||side==1); int id=atoi(argv[1]),step=atoi(argv[2]),stop=atoi(argv[3]),mode=atoi(argv[4]);
 assert(id>=0&&id<step&&step<=2000&&(mode==0||mode==1));
 int g,b,q,k;
 for(int sec=0;sec<2;sec++){
   assert(cin>>g>>b>>q>>k);
   for(int i=0;i<g*q;i++){
     Edge e;assert(cin>>e.u>>e.v>>e.a>>e.b>>e.t);
     if(sec==1){assert(g==20&&b==12&&q==56&&k==4);static System<false> z;z.orient=side;if(side)swap(e.u,e.v),swap(e.a,e.b);z.e[e.u].push_back(e);if(i+1==g*q)z.run(0,id,step,stop,mode);}
   }
 }
}
