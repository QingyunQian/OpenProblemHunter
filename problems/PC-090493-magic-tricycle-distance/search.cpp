#include <bits/stdc++.h>
using namespace std;
constexpr int N=480;
int nh,ns,d,r,k,ks;
int opp[N][12],st[N][12],H[N][12],S[N][12],lab[N];
int maxw,stcnt[N],forbid[N],pick[50],odd[N],where[N],cnt,sz[N],col[N]; long long calls[50];
long long nodes,leaves;
int shard, shards, serial;
ofstream prefixes;
void toggle(int a,int s){
 for(int i=0;i<d;i++){
    int j=H[a][i];
    if(where[j]<0)odd[where[j]=cnt++]=j;
    else{int b=odd[--cnt];odd[where[j]]=b;where[b]=where[j];where[j]=-1;}
 }
 for(int i=0;i<ks;i++) stcnt[S[a][i]]+=s;
}
bool ok(int a){
 for(int i=0;i<ks;i++)if(stcnt[S[a][i]]>=k/2)return false;
 return true;
}
void block(int a,int s){
 forbid[a]+=s;
 for(int i=0;i<d;i++)sz[H[a][i]]-=s;
}

// Price odd checks in units of 1/840. First use reciprocal cover
// degrees, then increase individual prices up to capacity.
int dual(int budget){
 int best=-1,bkey=1000000;
 int lb=0;
 int price[480];const int D=840;
 // Detect an impossible row before touching shared scratch space.
 for(int i=0;i<cnt;i++)if(!sz[odd[i]])return -1;
 for(int i=0;i<cnt;i++){
   int j=odd[i];
   for(int l=0;l<r;l++){
      int a=opp[j][l];if(!forbid[a])col[a]++;
   }
 }
 for(int i=0;i<cnt;i++){
   int j=odd[i],mx=1,sum=0;
   for(int l=0;l<r;l++){int v=col[opp[j][l]];mx=max(mx,v);sum+=v;}
   lb+=(price[i]=840/mx);
   int key=sum;
   if(key<bkey)bkey=key,best=j;
 }
 for(int i=0;i<cnt;i++)for(int l=0;l<r;l++)col[opp[odd[i]][l]]=0;
 if(lb>840*budget)return -1;
 for(int i=0;i<cnt;i++)for(int l=0;l<r;l++)col[opp[odd[i]][l]]+=price[i];
 if(lb<=budget*D)for(int i=0;i<cnt;i++){
    int j=odd[i],mx=0;
    for(int l=0;l<r;l++){int a=opp[j][l];if(!forbid[a])mx=max(mx,col[a]);}
    if(mx==840)continue;
    if((lb+=840-mx)>840*budget)break;
    for(int l=0;l<r;l++)col[opp[j][l]]+=840-mx;
 }

 if(lb<=budget*D){
    // Transfer residual capacity toward t using an even check c.
    // The other seven (or eleven) capacities must all pay for it.
    int cap[N];
    for(int a=0;a<N;a++)cap[a]=forbid[a]?D*16:D-col[a];

    for(int pass=0;pass<1 && lb<=budget*D;pass++)for(int i=0;i<cnt;i++){
       int j=odd[i],lim=210;
       for(int l=0;l<r && lim>0;l++){
          int t=opp[j][l];
          if(cap[t]>=lim)continue;
          if(cap[t]<210){
             for(int h=0;h<d;h++){
                int c=H[t][h];if(where[c]>=0)continue;
                int z=lim-cap[t];
                for(int m=0;m<r;m++){int a=opp[c][m];if(a!=t)z=min(z,cap[a]);}
                if(!z)continue;
                for(int m=0;m<r;m++){int a=opp[c][m];if(a!=t)cap[a]-=z;}
                cap[t]+=z;
                if(cap[t]>=lim)break;
             }
          }
          lim=min(lim,cap[t]);
       }
       // An earlier intersection can have lost capacity since we saw it.
       if(!lim)continue;
       for(int l=0;l<r;l++)lim=min(lim,cap[opp[j][l]]);
       if((lb+=lim)>budget*D)break;
       for(int l=0;l<r;l++)cap[opp[j][l]]-=lim;
    }
 }
 for(int i=0;i<cnt;i++)for(int l=0;l<r;l++)col[opp[odd[i]][l]]=0;
 if(lb>840*budget)return -1;
 return best;
}
void dfs(int lvl,int tag){
 // Fix the branching order above the partition, independently of all
 // subtree visits. Undoing a toggle restores the set, not its storage order.
 if(lvl<=6){
   sort(odd,odd+cnt);
   for(int i=0;i<cnt;i++) where[odd[i]]=i;
 }
 if(lvl==6){
    if(prefixes.is_open()){
        for(int i=0;i<6;i++)prefixes<<pick[i]<<(i==5?'\n':' ');
    }
    if(shard<0){++serial;return;} // serial enumeration of prefixes only
    if((serial++ % shards)!=shard) return;
 }
 if(lvl>=6 || !shard){nodes++;calls[lvl]++;}
 if(!cnt){
    if(lvl>=6 || !shard) leaves++;
    if(tag){
       cout<<"FOUND "<<lvl<<" tag "<<tag<<" :";
       for(int t=0;t<lvl;t++)cout<<" "<<pick[t];
       cout<<endl;exit(2);
    }return;
 }
 if(cnt>(maxw-lvl)*d)return;
 int j=dual(maxw-lvl);
 if(j<0)return;
 int gone[12],g=0;
 for(int i=0;i<r;i++){
   int a=opp[j][i];if(forbid[a])continue;
   gone[g++]=a;block(a,1);
   if(!ok(a))continue;
   pick[lvl]=a;toggle(a,1);dfs(lvl+1,tag^lab[a]);toggle(a,-1);
 }
 while(g)block(gone[--g],-1);
}
int main(int argc,char**argv){
 if(argc!=4 && argc!=5)return 1;
 maxw=stoi(argv[1]);shard=stoi(argv[2]);shards=stoi(argv[3]);
 if(maxw<1||maxw>40||shards<1||shard< -1||shard>=shards)return 1;
 if(argc==5){
    prefixes.exceptions(ios::failbit|ios::badbit);
    prefixes.open(argv[4]);
 }
 if(shard<0 && argc!=5)return 1;
 if(!(cin>>nh>>ns>>r>>k))return 1;
 if(!((nh==480&&ns==160&&r==8&&k==12)||(nh==160&&ns==480&&r==12&&k==8)))return 1;
 d=nh*r/N;ks=ns*k/N;
 int cn[N]={},cs[N]={};
 for(int j=0;j<nh;j++){
    sz[j]=r;where[j]=-1;
    for(int i=0;i<r;i++){
       int a;if(!(cin>>a)||a<0||a>=N||cn[a]>=d||(i&&a<=opp[j][i-1]))return 1;
       opp[j][i]=a;H[a][cn[a]++]=j;
    }
 }
 for(int j=0;j<ns;j++)for(int i=0;i<k;i++){
    int a;if(!(cin>>a)||a<0||a>=N||cs[a]>=ks||(i&&a<=st[j][i-1]))return 1;
    st[j][i]=a; S[a][cs[a]++]=j;
 }
 for(int a=0;a<N;a++)if(!(cin>>lab[a])||cn[a]!=d||cs[a]!=ks)return 1;
 for(int l=0;l<3;l++){
    int root=160*l;
    pick[0]=root;block(root,1);toggle(root,1);dfs(1,lab[root]);toggle(root,-1);
    for(int a=root+1;a<root+160;a++)block(a,1);
 }
 if(prefixes.is_open())prefixes.close();
 cout<<shard<<" "<<shards<<" "<<serial<<" "<<nodes<<" "<<leaves;
 for(int j=1;j<=maxw;j++)cout<<" "<<calls[j];
 cout<<endl;
}
