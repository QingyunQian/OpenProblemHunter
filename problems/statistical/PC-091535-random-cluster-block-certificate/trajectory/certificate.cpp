#include <bits/stdc++.h>
using namespace std;
const int N=12;
struct DS{
 unsigned short block[N];
 int c;
 DS(int n):c(n){for(int i=0;i<N;i++)block[i]=1u<<i;}
 void add(int i,int j){
   if(block[i]==block[j])return;
   --c;int s=block[i]|block[j];
   for(int u=s;u;u&=u-1)block[__builtin_ctz(u)]=s;
 }
};
int n,m,pn,need;
struct Edge{int a,b;}edge[40],query[N*N];
long long D[N*N][N*N][2*N+2];
long long checked,graphs,neg,zero;
void visit(int k,DS r,DS b){
 if(r.c==1 && b.c==1)return;
 if(k<m){
  auto [x,y]=edge[k];DS s=r;s.add(x,y);
  visit(k+1,s,b);
  b.add(x,y);visit(k+1,r,b);
  return;
 }
 int d[N*N],idx[N*N],h=0;
 for(int j=0;j<pn;j++){
  auto [x,y]=query[j]; int diff=((r.block[x]>>y)&1)-((b.block[x]>>y)&1);
  if(diff){idx[h++]=j;d[j]=diff;}
 }
 for(int i=0;i<h;i++)for(int j=0;j<i;j++){
   int x=idx[i],y=idx[j];
   D[x][y][r.c+b.c]+=d[x]*d[y];
 }
}
long long comb[2*N+1][2*N+1];
int main(){
 for(int i=0;i<=2*N;i++){
 comb[i][0]=1;
 for(int j=1;j<=i;j++)comb[i][j]=comb[i-1][j]+comb[i-1][j-1];
 }
 string s;
 while(cin>>s){
  n=s[0]-63; assert(n>=3&&n<=N); assert(s.size()==1+(n*(n-1)/2+5)/6); int a[N]={},k=0;
  m=pn=need=0;
  for(int j=1;j<n;j++)for(int i=0;i<j;i++,k++)if(((s[1+k/6]-63)>>(5-k%6))&1){
   a[i]++;a[j]++;assert(m<28);edge[m++]={i,j};
  }
  assert(n<=8 || m<=n+4 || m<=14);
  for(int i=0;i<n;i++){assert(a[i]>=2);if(a[i]==2)need|=1<<i;}
  int h=__builtin_popcount(need); if(h>4)continue;
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)
   if(__builtin_popcount(need&~((1<<i)|(1<<j)))<=2)query[pn++]={i,j};
  for(int i=0;i<pn;i++)for(int j=0;j<i;j++)fill_n(D[i][j],2*n+1,0);
  DS r(n),b(n);r.add(edge[0].a,edge[0].b);
  visit(1,r,b);
  ++graphs;
  for(int i=0;i<pn;i++)for(int j=0;j<i;j++){
   auto [a1,b1]=query[i];auto [a2,b2]=query[j];if(need&~((1<<a1)|(1<<b1)|(1<<a2)|(1<<b2)))continue;
   ++checked;long long u=0;bool bad=false;assert(2*n>=0);
   for(int l=0;l<=2*n;l++){
    long long x=D[i][j][l];if(x<0)bad=true;
    u+=x;if(u<0) {
 int z=2*n;while(z>0&&!D[i][j][z])--z;
 bool ok=true;
 for(int t=0;t<=z;t++){long long a=0; for(int w=0;w<=t;w++)a+=D[i][j][w]*comb[z-w][t-w];if(a<0)ok=false;}
 if(ok)continue;
 }
 if(u<0){cerr<<"FAIL "<<s<<" "<<a1<<b1<<" "<<a2<<b2<<" ";for(int t=0;t<=2*n;t++)cerr<<D[i][j][t]<<" ";cerr<<endl;return 2;}
   }
   if(bad)neg++;
   if(!u)zero++; assert(u>0);
  }
 }
 cout<<"graphs "<<graphs<<" queries "<<checked<<" negative-coefficient cases "<<neg<<" zero cumulative "<<zero<<endl;
}
