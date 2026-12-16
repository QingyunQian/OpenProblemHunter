// PC-90101: connected-support search for both sides >=11, weight <=36.
// Adapted from PC-90107 frontier.cpp for 18+18 sites, 48 labels,
// 8-bit edge tags and the central order-three translation.
#ifdef NDEBUG
#error "Assertions must remain enabled."
#endif
#include<bits/stdc++.h>
using namespace std;
using W=uint64_t;
#define FORB(i,m) for(W m##_##i=(m),i; m##_##i && ((i=countr_zero(m##_##i)),true); m##_##i&=m##_##i-1)

int nearV[36][48];
W neighbour[36][36];
int lab[2][48],slack[2][4096];
struct Fam{vector<W> list;int off[10]={};};
Fam one[2][48],two[2][48][48],three[2][48][48][48];
vector<W> all[2][8];
int side(int v){return int(v>=18);}
int floor_s=11,cutoff=36,edge_id[36][48],tests[864];
W masks[36];
void init(){
 for(int i=0;i<48;i++){
  W seen[2]={};
  for(int g=0;g<18;g++){
   int u,v,a,b,t;assert(cin>>u>>v>>a>>b>>t);
   assert(u>=0&&u<18&&v>=0&&v<18&&a>0&&a<4096&&b>0&&b<4096&&t>=0&&t<256);
   seen[0]|=1ULL<<u;seen[1]|=1ULL<<v;
   v+=18;
   int q=18*i+g;
   tests[q]=t;
   edge_id[u][i]=edge_id[v][i]=q;
   nearV[u][i]=v;nearV[v][i]=u;
   neighbour[u][v]|=1ULL<<i;neighbour[v][u]|=1ULL<<i;
   if(g)assert(lab[0][i]==a && lab[1][i]==b);
   lab[0][i]=a;lab[1][i]=b;
  }
  assert(popcount(seen[0])==18&&popcount(seen[1])==18);
 }
 for(int s=0;s<2;s++){
  for(int i=0;i<48;i++)for(int j=0;j<i;j++)assert(lab[s][i]!=lab[s][j]);
  int cost[4096];fill(cost,cost+4096,8);cost[0]=0;for(int t=0;t<7;t++)for(int k=0;k<4096;k++)for(int y:lab[s])cost[k^y]=min(cost[k^y],cost[k]+1);copy(cost,cost+4096,slack[s]);
  function<void(int,W,int,int)> rec=[&](int start,W m,int n,int a){
   if(!a&&n)all[s][n].push_back(m);
   if(n+cost[a]>6||n>=6)return;
   for(int u=start;u<48;u++)rec(u+1,m|(1ULL<<u),n+1,a^lab[s][u]);
  };
  rec(0,0,0,0);
  for(int n=3;n<=6;n++){
   for(W m:all[s][n]){
     FORB(i,m){one[s][i].list.push_back(m);W y=m>>(i+1)<<(i+1);FORB(j,y){
       two[s][i][j].list.push_back(m);W z=m>>(j+1)<<(j+1);FORB(k,z)three[s][i][j][k].list.push_back(m);
     }}
   }
   for(int i=0;i<48;i++){auto &X=one[s][i];X.off[n]=X.list.size();
    for(int j=i+1;j<48;j++){auto &Y=two[s][i][j];Y.off[n]=Y.list.size();
     for(int k=j+1;k<48;k++){auto &Z=three[s][i][j][k];Z.off[n]=Z.list.size();}
    }
   }
   assert((all[s][n].size()==array<unsigned,7>{0,0,0,32,108,672,3808}[n]));
   cerr<<s<<" "<<n<<" "<<all[s][n].size()<<"\n";
  }
 }
}
int maxdeg;int ord[36],threshold;struct Vertex{W m,ban;int syn=0,lo=0;};
Vertex cur[36];
W active=0,done=0; int par=0;W completed=0;
int sumlo[2]={},ns[2]={};W calls=0;
struct Undo{int u;Vertex old;};
bool mark(int p,W m,int d){
 int s=side(p),r=1-s;
 int diff=d-cur[p].lo;if(sumlo[s]+diff+3*max(floor_s,ns[s])>cutoff)return false;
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
   if(lo+3>maxdeg || (lo+3==maxdeg&&ord[u]<threshold) || sumlo[r]+3*max(ns[r],floor_s)>cutoff){ok=false;break;}
 }
 if(ok){
   int oldpar=par;
   FORB(j,add){par^=tests[edge_id[p][j]];}
   masks[p]=m;
   sumlo[s]+=diff;
   done|=1ULL<<p;
   for(int u=r*18;u<(r+1)*18;u++)cur[u].ban|=neighbour[u][p]&~m;
   extern void step();
   step();
   for(int u=r*18;u<(r+1)*18;u++)cur[u].ban&=~neighbour[u][p];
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
 calls++;
 W front=active^done;if(!front){if(ns[0]>=floor_s&&ns[1]>=floor_s){completed++;if(par){
 cerr<<"NONZERO TAG "<<par<<"\n";
 for(int j=0;j<18;++j)if(active>>j&1) {W w=masks[j];FORB(k,w)cerr<<edge_id[j][k]<<" ";}
 cerr<<endl;abort();
}}return;}
 int best=INT_MAX,p=-1;Fam* cand=nullptr;int lim=0;
 FORB(i,front){
   int s=side(i);auto &a=cur[i];int d=min(maxdeg,cutoff-3*max(ns[s],floor_s)-sumlo[s]+a.lo+3);
   if(ord[i]<threshold && d==maxdeg)d--;
   if(d<a.lo+3)return;
   auto f=get(s,a.m);int n=f->off[d];if(!n)return;
   int cost=f->off[a.lo+3]*100+n;
   if(popcount(a.m)>=2 && a.ban)cost/=2;
   if(cost<best){p=i;best=cost;cand=f;lim=n;}
 }
 auto &a=cur[p];
 
 for(int k=0;k<lim;k++){
   W m=cand->list[k];if((m&a.m)!=a.m || m&a.ban)continue;
   mark(p,m,popcount(m)-3);
 }
}

int main(int argc,char**argv){
 assert(argc==2 || argc==3);
 int sec=atoi(argv[1]);assert(sec==0||sec==1);
 int q;assert(cin>>q && q==18);
 assert(cin>>q && q==8);
 assert(cin>>q && q==1);
 for(int i=0;i<18;i++)assert(cin>>q && q==i);
 for(int i=0;i<864*sec;i++)for(int j=0;j<5;j++){int dummy;assert(cin>>dummy);}
 init();
 for(int i=0;i<36;i++)ord[i]=(i%6)*2+side(i);
 for(maxdeg=3;maxdeg<=6;maxdeg++){
  if(argc>2&&atoi(argv[2])!=maxdeg)continue;
  for(threshold=0;threshold<12;threshold++){
   int p=(threshold%2)*18+threshold/2;
   active=1ULL<<p;ns[0]=ns[1]=0;ns[side(p)]=1;calls=completed=0;
   W initial=0;
   for(W m:all[side(p)][maxdeg]){
     mark(p,m,maxdeg-3);initial++;
   }
   cout<<sec<<" "<<maxdeg<<" "<<p<<" "<<initial<<" "<<calls<<" "<<completed<<endl;
   cerr<<"done "<<sec<<" "<<maxdeg<<" "<<p<<" "<<initial<<" "<<calls<<" "<<completed<<" "<<clock()*1.0/CLOCKS_PER_SEC<<endl;
  }
 }
}
