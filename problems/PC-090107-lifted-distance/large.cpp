// PC-90107. Connected-support exhaustion with >=9 active vertices per side.
// Input: dat, independently regenerated from the fixed matrix.
// Build with g++ -std=c++20 -O3 -march=native large.cpp -o large.
// ./large 30 < dat (or specify 29/31); optional argument selects maximum degree.
// The traversal counts are deterministic, independent of CPU speed.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include<bits/stdc++.h>
using namespace std;
using W=uint64_t;
int cutoff;
#define FORB(i,m) for(W m##_##i=(m),i; m##_##i && ((i=countr_zero(m##_##i)),true); m##_##i&=m##_##i-1)
constexpr W FULL=(1ULL<<56)-1;
int nearV[40][56];
W neighbour[40][40];
int lab[2][56],slack[2][4096];
struct Fam{vector<W> list;int off[10]={};};
Fam one[2][56],two[2][56][56],three[2][56][56][56];
vector<W> all[2][8];
int side(int v){return int(v>=20);}
// A source edge has the same (i,j) pair label at each end.
// slack[s][z] lower-bounds the additional edges needed for syndrome z.
void init(){
 for(int i=0;i<56;i++)for(int g=0;g<20;g++){int u,v,a,b;assert(cin>>u>>v>>a>>b);assert(u==g && v>=0 && v<20 && a>0 && a<4096 && b>0 && b<4096);v+=20;
 nearV[u][i]=v;nearV[v][i]=u;neighbour[u][v]|=1ULL<<i;neighbour[v][u]|=1ULL<<i;lab[0][i]=a;lab[1][i]=b;}
 for(int s=0;s<2;s++){
  int cost[4096];fill(cost,cost+4096,8);cost[0]=0;for(int t=0;t<4;t++)for(int k=0;k<4096;k++)for(int y:lab[s])cost[k^y]=min(cost[k^y],cost[k]+1);copy(cost,cost+4096,slack[s]);
  function<void(int,W,int,int)> rec=[&](int start,W m,int n,int a){
   if(!a&&n)all[s][n].push_back(m);
   if(n+cost[a]>7||n>=7)return;
   for(int u=start;u<56;u++)rec(u+1,m|(1ULL<<u),n+1,a^lab[s][u]);
  };
  rec(0,0,0,0);
  for(int n=3;n<=7;n++){
   for(W m:all[s][n]){
     FORB(i,m){one[s][i].list.push_back(m);W y=m>>(i+1)<<(i+1);FORB(j,y){
       two[s][i][j].list.push_back(m);W z=m>>(j+1)<<(j+1);FORB(k,z)three[s][i][j][k].list.push_back(m);
     }}
   }
   for(int i=0;i<56;i++){auto &X=one[s][i];X.off[n]=X.list.size();
    for(int j=i+1;j<56;j++){auto &Y=two[s][i][j];Y.off[n]=Y.list.size();
     for(int k=j+1;k<56;k++){auto &Z=three[s][i][j][k];Z.off[n]=Z.list.size();}
    }
   }
   cerr<<s<<" "<<n<<" "<<all[s][n].size()<<"\n";
  }
 }
}
int maxdeg;int ord[40],threshold;struct Vertex{W m,ban;int syn=0,lo=0;};
Vertex cur[40];
W active=0,done=0; int tag[56],par=0;W completed=0;
int sumlo[2]={},ns[2]={};W logcount[48],calls=0;
struct Undo{int u;Vertex old;};
// Commit a whole local word at p. Any remaining incident edge is now
// forbidden at its opposite endpoint. Undo exactly these changes after DFS.
bool mark(int p,W m,int d){
 int s=side(p),r=1-s;
 int diff=d-cur[p].lo;if(sumlo[s]+diff+3*max(9,ns[s])>cutoff)return false;
 W act=active;int ns0=ns[r],sl0=sumlo[r];Undo st[7];int t=0;
 W add=m^cur[p].m;bool ok=true;
 FORB(i,add){
   int u=nearV[p][i];auto &a=cur[u];
   st[t++]={u,a};
   active|=1ULL<<u;
   if(!a.m){ns[r]++;if(ns[r]>cutoff/3){ok=false;break;}}
   a.m|=1ULL<<i;a.syn^=lab[r][i];
   int lo=max(0,popcount(a.m)+slack[r][a.syn]-3);
   sumlo[r]+=lo-a.lo;a.lo=lo;
   if(lo+3>maxdeg || (lo+3==maxdeg&&ord[u]<threshold) || sumlo[r]+3*max(ns[r],9)>cutoff){ok=false;break;}
 }
 if(ok){
   int oldpar=par;
   FORB(j,add)par^=tag[j];
   sumlo[s]+=diff;
   done|=1ULL<<p;
   for(int u=r*20;u<(r+1)*20;u++)cur[u].ban|=neighbour[u][p]&~m;
   extern void step();
   step();
   for(int u=r*20;u<(r+1)*20;u++)cur[u].ban&=~neighbour[u][p];
   done^=1ULL<<p;par=oldpar;
   sumlo[s]-=diff;
 }
 while(t){auto e=st[--t];cur[e.u]=e.old;}
 active=act;ns[r]=ns0;sumlo[r]=sl0;
 return true;
}
Fam* get(int s,W m){int i=countr_zero(m);m&=m-1;if(!m)return &one[s][i];
 int j=countr_zero(m);m&=m-1;if(!m)return &two[s][i][j];int k=countr_zero(m);return &three[s][i][j][k];}
void step(){
 calls++;logcount[popcount(done)]++;
 
 W front=active^done;if(!front){if(ns[0]>=9&&ns[1]>=9){completed++; if(par!=0){cerr<<"Logical counterexample"<<endl;abort();}}return;}
 // Heuristic ordering only. No candidate is discarded by its score.
 int best=INT_MAX,p=-1;Fam* cand=nullptr;int lim=0;
 FORB(i,front){
   int s=side(i);auto &a=cur[i];int d=min(maxdeg,cutoff-3*max(ns[s],9)-sumlo[s]+a.lo+3);
   if(ord[i]<threshold && d==maxdeg)d--;
   if(d<a.lo+3)return;
   // Index by up to three forced labels. Check all remaining bits below.
   auto f=get(s,a.m);int n=f->off[d];if(!n)return;
   int cost=f->off[a.lo+3]*100+n;
   if(popcount(a.m)>=2 && a.ban)cost/=2;
   if(cost<best){p=i;best=cost;cand=f;lim=n;}
 }
 auto &a=cur[p];
 
 for(int k=0;k<lim;k++){
   W m=cand->list[k];if((m&a.m)!=a.m || m&a.ban )continue;
   mark(p,m,popcount(m)-3);
 }
}
int main(int argc,char**argv){assert(argc>=2);cutoff=atoi(argv[1]);assert(cutoff>=27&&cutoff<=31);init();for(int i=0;i<56;i++) tag[i]=(i%7==0?(lab[0][i]&0x249):0);

int order[2][20];
for(int i=0;i<20;i++)assert(cin>>order[0][i]);
for(int i=0;i<20;i++)assert(cin>>order[1][i]);
for(int i=0;i<10;i++){
 int p=(i%2)*20+i/2;
 for(int k=0;k<4;k++){ord[p]=i;p=side(p)*20+order[side(p)][p%20];}assert(p==(i%2)*20+i/2);
}
for(int i=0;i<40;i++)cerr<<ord[i]<<' ';cerr<<endl;
for(maxdeg=3;maxdeg<=cutoff-24;maxdeg++){
 if(argc>2&&atoi(argv[2])!=maxdeg)continue;
 for(threshold=0;threshold<10;threshold++){
 int p=(threshold%2)*20+threshold/2;
 active=1ULL<<p;ns[0]=ns[1]=0;ns[side(p)]=1;calls=completed=0;
 W initial=0;
 for(W m:all[side(p)][maxdeg]){
   mark(p,m,maxdeg-3);initial++;
 }
 cout<<maxdeg<<" "<<p<<" "<<initial<<" "<<calls<<" "<<completed<<endl;
 cerr<<"done "<<maxdeg<<" "<<p<<" "<<initial<<" "<<calls<<" "<<completed<<" "<<clock()*1.0/CLOCKS_PER_SEC<<endl;
 }
}
}
