// PC-90101, case 7. Exactly four triples and six quadruples.
// Adapted from the binary elimination and matching in verify.cpp.
// GCC / libstdc++ C++20. Mode XR, ZR, XL or ZL. The two optional integers
// restrict the half-open interval of systems. Input is the canonical dat file.
// A successful complete run emits 13260 rows and rejects any logical hit.
#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;
void req(bool b){if(!b) throw runtime_error("check failed");}
template<class Fn> void scan(W x,Fn fn){for(;x;x&=x-1)fn(countr_zero(x));}
// Each reduced vector carries its residual target syndrome, six masks on
// free sources, and the eight logical tests in the low byte of tag.
struct Row{
  bitset<216> a;
  W m[6]={};
  int tag=0;
  Row& operator^=(const Row& y){
    a^=y.a;for(int i=0;i<6;i++)m[i]^=y.m[i];
    tag^=y.tag;return *this;
  }
};
struct Edge{int u,v,a,b,t;};
Edge ed[18][48];
W words[140];
int cnt;
void gen(int i,int d,int syn,W m){
 if(!d){if(!syn)words[cnt++]=m;return;}
 for(int j=i;j<=48-d;j++)gen(j+1,d-1,syn^ed[0][j].a,m|W(1)<<j);
}
// A second triangularization, this time on the physical masks of the
// zero-target-syndrome space, in source order then least-bit order.
struct Slot {
 Row p[48];W keys=0;
 void add(Row& r,int s){
    while(r.m[s]){
      int n=countr_zero(r.m[s]);
      if(p[n].m[s])r^=p[n];else{keys|=W(1)<<n;p[n]=r;return;}
    }
 }
};
// Each bucket packs a 20-bit list head, a 9-bit tag summary (256 = mixed)
// and a 32-bit linear-fingerprint filter. The chained entries retain every
// prefix pair. Matching fingerprint values are always rechecked in full
// when the tag could be nonzero.
struct Filt {
 static constexpr unsigned E=18,M=(1<<E)-1;
 uint64_t lookup[1<<E];
 struct Entry{uint64_t hk;unsigned data,prev;};
 Entry entries[525000+2000];int n;
 void init(){memset(lookup,0,sizeof(lookup));n=0;}
 void put(W h,unsigned ab,unsigned tag){
    int k=h&M;
    W v=lookup[k];
    req(n<525000);
    entries[++n]={h,ab,unsigned(v)&((1<<20)-1)};
    unsigned t=(v&&((v>>20)&511)!=tag)?256:tag;
    lookup[k]=(v&0xffffffff00000000ULL)|(W(1)<<(32+(h>>59)))|(t<<20)|unsigned(n);
 }
 template<class Fn> void find(W h,unsigned tag,Fn fn){
    W v=lookup[h&M];
    if(!(v>>(32+(h>>59))&1)||((v>>20)&511)==tag)return;
    for(unsigned p=v&((1<<20)-1);p;p=entries[p].prev)if(entries[p].hk==h)fn(entries[p].data);
 }
};
Filt table;
W randbit[216];
void init(){
 mt19937_64 r(1234);for(auto& v:randbit)v=r();
}
struct Run {
 Row piv[216],words4[12*108];
 W hash4[12*108];
 Slot slots[6];
 int F[6],E[12];
 int rank=0,nul=0,reach=0;
 W hits=0,checked=0,leaves=0;
 // Pivots in later slots leave earlier slots unchanged. For each allowed
 // local value, solve for the pivot coefficients in this slot. A failed
 // reduction means the value cannot occur in this affine subspace.
 void dfs(Row r,int s){
   if(s>=6){
     req(s==6);
     leaves++;
     if(r.tag){
       cerr<<"nonzero tag "<<r.tag<<"\n";
       for(int t=0;t<6;t++)cerr<<F[t]<<":"<<r.m[t]<<" ";
       cerr<<endl;
       throw runtime_error("witness");
     }
     return;
   }
   auto &p=slots[s];
   if(!p.keys){
     if(popcount(r.m[s])==(s<4?3:4))dfs(r,s+1);
     return;
   }
   for(int j=(s<4?0:32);j<(s<4?32:140);j++){
     W data=r.m[s]^words[j];
     W use=0;
     while(data){
       int x=countr_zero(data);
       if(!(p.keys>>x&1))break;
       data^=p.p[x].m[s];use|=W(1)<<x;
     }
     if(!data){auto y=r;scan(use,[&](int t){y^=p.p[t];});dfs(y,s+1);}
   }
 }
 // Echelon basis for the target equations. Each dependence supplies one
 // null direction. reach is the bitwise OR of their tags.
 void insert(Row r){
   while(r.a.any()){
     int j=r.a._Find_first();
     if(!piv[j].a.any()){piv[j]=r;rank++;return;}
     r^=piv[j];
   }
   nul++;reach|=r.tag;
   for(int i=0;i<6;i++){
     slots[i].add(r,i);
     if(r.m[i])return;
   }
   req(false);
 }
 // Project linearly modulo the target image. _Find_first/_Find_next
 // are the libstdc++ operations for traversing set bits in a bitset.
 void reduce(Row &r){
   for(unsigned j=r.a._Find_first();j<216;j=r.a._Find_next(j))
     if(piv[j].a.any())r^=piv[j];
 }
 // The first four free sources use a separate 6-column B-kernel for
 // each i. Every triple belongs to this span. The last two free sources
 // use their whole 48-column local kernel.
 void prepare(int t,int u){
   int n=0;
   scan(t,[&](int v){F[n++]=v;});
   scan(u,[&](int v){F[n++]=v;});
   req(n==6);n=0;
   scan(((1<<18)-1)^(t|u),[&](int v){E[n++]=v;});
   req(n==12);
   for(int s=0;s<6;s++){
     int in[12]={};Row tmp[12];
     for(int k=0;k<48;k++){
       if(s<4 && k%6==0)fill(in,in+12,0);
       auto e=ed[F[s]][k];
       Row r;r.a=bitset<216>(e.b)<<(12*e.v);r.m[s]=W(1)<<k;r.tag=e.t;
       int y=e.a;
       while(y){
         int j=countr_zero((unsigned)y);
         if(!in[j]){in[j]=y;tmp[j]=r;break;}
         y^=in[j];r^=tmp[j];
       }
       if(!y)insert(r);
     }
   }
   req(rank+nul==168);
   // Before matching, project all 108 weight-four words per exterior
   // source. XOR of their fingerprints is the fingerprint of their sum.
   for(int s=0;s<12;s++){
     Row raw[48];W h[48]={};
     for(int k=0;k<48;k++){
       auto e=ed[E[s]][k];auto& r=raw[k];
       r.a=bitset<216>(e.b)<<(12*e.v);r.tag=e.t;
       reduce(r);
       for(unsigned j=r.a._Find_first();j<216;j=r.a._Find_next(j))h[k]^=randbit[j];
     }
     for(int a=0;a<108;a++){
       int q=s*108+a;
       W y=0;
       scan(words[32+a],[&](int b){words4[q]^=raw[b];y^=h[b];});hash4[q]=y;
     }
   }
 }
 // Split each ordered exterior four-set into its first and last pairs.
 // Immediately before suffixes beginning at j, insert prefixes ending
 // at j-1. Thus no candidate can reuse an exterior source.
 void go(){
   table.init();
   for(int j=2;j<11;j++){
    for(int a=0;a<108*(j-1);a++) for(int b=108*(j-1);b<108*j;b++)table.put(hash4[a]^hash4[b],a|(b<<16),words4[a].tag^words4[b].tag);
    for(int c=108*j;c<108*(j+1);c++) for(int d=108*(j+1);d<108*12;d++)
     table.find(hash4[c]^hash4[d],reach?257:words4[c].tag^words4[d].tag,[&](unsigned z){
       hits++;
       auto a=z&65535,b=z>>16;
       if(!reach && !(words4[a].tag^words4[b].tag^words4[c].tag^words4[d].tag))return;
       auto r=words4[a];r^=words4[b];r^=words4[c];r^=words4[d];
       if(r.a.any())return;
       checked++;dfs(r,0);
     });
   }
   req(table.n==45*108*108);
 }
};
int run(int ac,char**av){
 req(ac==2 || ac==4);
 init();int m,t,g;cin>>m>>t>>g;req(m==18&&t==8&&g==1);
 for(int i=0,x;i<18;i++){cin>>x;req(i==x);}
 int L[18]={};string sec=av[1];
 req(sec=="XR" || sec=="XL" || sec=="ZR" || sec=="ZL");
 for(char sector:{'X','Z'})for(int q=0;q<864;q++){
   Edge e;cin>>e.u>>e.v>>e.a>>e.b>>e.t;
   req(bool(cin) && 0<=e.u && e.u<18 && 0<=e.v && e.v<18);
   req(0<e.a && e.a<4096 && 0<e.b && e.b<4096 && 0<=e.t && e.t<256);
   if(sec[0]!=sector)continue;
   if(sec[1]=='R'){swap(e.u,e.v);swap(e.a,e.b);}
   req(L[e.u]==q/18);
   ed[e.u][L[e.u]++]=e;
   req(bool(cin));
 }
 for(int i=0;i<18;i++)for(int k=0;k<48;k++)req(L[i]==48 && ed[i][k].a==ed[0][k].a);
 gen(0,3,0,0);req(cnt==32);gen(0,4,0,0);req(cnt==140);
 for(int j=0;j<32;j++){int v=countr_zero(words[j])/6;req(!(words[j]&~(W(63)<<(6*v))));}
 int start=ac>2?stoi(av[2]):0,stop=ac>3?stoi(av[3]):13260;
 req(0<=start && start<stop && stop<=13260);
 // The four triple sources have a free order-three translation orbit.
 // Among the remaining 14 vertices, any six include two in the same
 // one of the five residue classes of positions in the sorted list.
 int num=0;
 auto rot=[](int m){return ((m<<6)&262143)|(m>>12);};
 W hit=0,checked=0;
 for(int m=0;m<262144;m++)if(popcount(unsigned(m))==4 && m<rot(m)&&m<rot(rot(m))){
   int v[14],r=0;scan(262143^m,[&](int k){v[r++]=k;});
   for(int j=0;j<14;j++)for(int k=j+5;k<14;k+=5){
      if(num>=stop)return 0;
      if(num++<start)continue;
      int u=(1<<v[j])|(1<<v[k]);
      Run s;s.prepare(m,u);s.go();hit+=s.hits;checked+=s.checked;
      cout<<num-1<<" "<<m<<" "<<u<<" "<<s.rank<<" "<<s.nul<<" "<<s.reach<<" "<<s.hits<<" "<<s.checked<<" "<<s.leaves<<"\n";
      if(num%1000==0)cout.flush(),cerr<<num<<" "<<hit<<" "<<checked<<" "<<clock()*1.0/CLOCKS_PER_SEC<<endl;
   }
 }
 req(num==13260);
 return 0;
}
int main(int argc,char **argv){
 try{return run(argc,argv);}
 catch(const exception &x){cerr<<x.what()<<endl;return 5;}
}
