#define main oldmain
#include "graphs.cpp"
#undef main
#include <map>
const int P=1009;
using arr=array<int,6>;
struct Model{
 V a;arr m;
};
inline int vtx(int u){return min(u,F-u);}
bool flip(int a){return bool(a);}
int fast(int maxcost){
 int d=F/2;
 static int inv[P]={0,1}; if(inv[2]==0)for(int i=2;i<P;i++)inv[i]=P-P/i*inv[P%i]%P;
 V active(d+1),x(d+1),y(d+1),base(d+1);
 for(int a=1;a<=F/2;a++){
   for(int u:{a,F-a}){
    for(int e=(u-1)&u;e;e=(e-1)&u){
      if(S[e]+S[e^u]==S[a]){x[a]=vtx(e);y[a]=vtx(e^u);break;}
    }
    if(x[a])break;
   }
 }
 int D=0;
 for(int a=1;a<=d;a++)if(!x[a])base[a]=D++;
 if(D>maxcost)return D;
 vector<V> vect(d+1,V(D));
 vector<vector<pair<int,int>>> rep(d+1),piv(D);
 for(int l=1;l<=n/2;l++)for(int i=1;i<=d;i++)if(S[i]==l){
   if(!x[i])vect[i][base[i]]=1;
   else for(int a=0;a<D;a++)vect[i][a]=vect[x[i]][a]+vect[y[i]][a];
   for(int j=0;j<D;j++)if(vect[i][j])rep[i].emplace_back(j,vect[i][j]);
 }
 V row(D);
 int rem=D;
 for(int a=1;a<F;a++){
    for(int b=(a-1)&a;b>a/2;b=(b-1)&a){
       if(S[b]+S[a^b]!=S[a])continue;
       int j=vtx(a),k=vtx(b),l=vtx(a^b);
       if(x[j]==k&&y[j]==l)continue;
       fill(row.begin(),row.end(),0);
       for(auto [u,w]:rep[k])row[u]+=w;
       for(auto [u,w]:rep[l])row[u]+=w;
       for(auto [u,w]:rep[j])row[u]=(row[u]+P-w)%P;
       for(int u=D-1;u>=0;u--)if(row[u]){
          if(piv[u].empty()){
             int mul=inv[row[u]];
             for(int i=u;i>=0;i--)if(row[i])piv[u].emplace_back(i,row[i]*mul%P);
             if(--rem==1)return 1;break;
          }
          int mul=P-row[u];for(auto [i,z]:piv[u])row[i]=(row[i]+mul*z)%P;
       }
    }
 }
 return rem;
}
mt19937 rg;
void lc(V&a,int i){
 for(int e=a[i];e;e&=e-1){
    int j=low(e);a[j]^=a[i]^(1<<j);
 }
}
void extend(Model&m){
 int x=m.a.size();
 for(int i=0;i<x*2;i++)lc(m.a,rg()%x);
 int b=rg()%6;
 int c=m.m[b]; int mask=0;
 for(int e=c;e;e&=e-1)if(rg()%4)mask|=e&-e;
 if(!mask)mask=c;
 m.m[b]|=1<<x;
 for(int e=mask;e;e&=e-1)m.a[low(e)]|=1<<x;
 m.a.push_back(mask);
}
void mix(Model&m){
 int x=m.a.size();
 for(int t=0;t<5*x;t++){
   lc(m.a,rg()%x);
   int b=rg()%6,c=m.m[b],i=rg()%x;
   if(!(c>>i&1)||pop(c)<2)continue;
   int j;
   do{j=rg()%x;}while(j==i||!(c>>j&1));
   m.a[i]^=1<<j;m.a[j]^=1<<i;
 }
}
void pairup(Model&m){
 static vector<pair<int,int>> pairs={{0,2},{0,3},{0,4},{0,5},{1,2},{1,3},{1,4},{1,5},{2,4}};
 int x=m.a.size();
 auto [i,j]=pairs[rg()%pairs.size()];
 m.a.push_back(1<<(x+1));m.a.push_back(1<<x);
 m.m[i]|=1<<x;m.m[j]|=1<<(x+1);
}
int main(int argc,char**argv){
 if(argc!=5 || atoi(argv[1])<6 || atoi(argv[1])>13)return 2;
 n=atoi(argv[1]);F=(1<<n)-1;
 int tries=atoi(argv[2]);rg.seed(atoi(argv[3]));int mode=atoi(argv[4]);
 S.resize(F+1);
 vector<Model> seeds={
 {{46,53,27,53,46,27},{32,16,8,1,2,4}},
 {{88,16,72,101,35,88,45},{72,32,16,1,2,4}},
 {{80,64,96,48,233,92,55,16},{160,64,12,2,1,16}},
 {{260,84,83,80,334,192,62,32,17},{257,160,8,64,6,16}}};
 int best=100000,q=0;
 map<int,int> hist;
 for(int t=0;t<tries;t++){
   Model m=seeds[rg()%min((int)seeds.size(),n-5)];
   while(m.a.size()<n){
      if(mode!=1&&m.a.size()+2<=n&&(mode==2||rg()%2)){pairup(m);mix(m);}
      else extend(m);
   }
   mix(m);N=m.a;
   bool ok=true;
   for(int i=0;i<n&&ok;i++)for(int j=0;j<i;j++)if(rankcut((1<<j)+(1<<i))!=2){ok=false;break;}
   if(!ok)continue;
   entropy();if(find(S.begin()+1,S.end()-1,0)!=S.end()-1)continue;
   auto [a,b,c,d,e,f]=m.m;
   int z=val(a,b,c,d,e,f);
   if(z>=0){cerr<<"invalid "<<z<<endl;return 1;}
   q++;int k=fast(400);
   hist[k]++;
   if(k<best){
      best=k;cout<<"n "<<n<<" trial "<<t<<" def "<<z<<" nullity "<<k<<" graph ";
      for(auto x:N)cout<<x<<" ";cout<<" parties";for(auto b:m.m)cout<<" "<<b;cout<<endl;
      if(k==1)return 0;
   }
 }
 cerr<<"tested "<<q<<endl;
 for(auto [i,x]:hist)if(i<25)cerr<<i<<":"<<x<<" ";cerr<<endl;
 return 0;
}
