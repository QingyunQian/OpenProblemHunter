"""Exact finite-field enumeration. Standard C++17 compiler, no tables supplied."""
import subprocess, tempfile, sys
src=r"""
#include <algorithm>
#include <cstdlib>
#include <array>
#include <iostream>
#include <vector>
#include <set>
#include <map>
#include <numeric>
#include <string>
#include <stdexcept>
using namespace std;
using V=array<int,9>;
using Mat=array<V,9>;
using Wide=array<int,18>;
int P,Q,K,plusT[170][170],prod[170][170],negT[170],bar[170],invT[170],pw[170],lg[170];
inline int add(int x,int y){return plusT[x][y];}
inline int sub(int x,int y){return plusT[x][negT[y]];}
inline int mul(int x,int y){return prod[x][y];}
inline int divi(int x,int y){if(!y) throw logic_error("div");return prod[x][invT[y]];}
inline int nm(int x){return mul(x,bar[x]);}
void need(bool ok){if(!ok)throw logic_error("invariant");}
void field(int p){
 P=p;Q=p*p;K=P==5?6:9;
 int D=2;
 for(;;D++){int j=1;while(j<p&&j*j%p!=D)j++;if(j==p)break;}
 for(int x=0;x<Q;x++){
  int a=x%p,b=x/p;bar[x]=a+p*((p-b)%p);negT[x]=(p-a)%p+p*((p-b)%p);
  for(int y=0;y<Q;y++){
   int c=y%p,d=y/p;
   plusT[x][y]=(a+c)%p+p*((b+d)%p);
   prod[x][y]=(a*c+D*b*d)%p+p*((a*d+b*c)%p);
  }
 }
 for(int x=1;x<Q;x++)for(int y=1;y<Q;y++)if(mul(x,y)==1)invT[x]=y;
 for(int g=p;g<Q;g++){
  int a=1,t=0;
  do{pw[t]=a;lg[a]=t++;a=mul(g,a);}while(a!=1);
  if(t==Q-1)break;
 }
 cout<<"p D generator "<<p<<" "<<D<<" "<<pw[1]<<endl;
 for(int x=1;x<Q;x++)need(mul(invT[x],x)==1&&pw[lg[x]]==x);
}
int det(Mat m,int n){
 int d=1;
 for(int i=0;i<n;i++){
  int r=i;while(r<n&&!m[r][i])r++;
  if(r==n)return 0;
  if(r!=i){swap(m[i],m[r]);d=negT[d];}
  d=mul(d,m[i][i]);
  for(int j=i+1;j<n;j++){
   int a=divi(m[j][i],m[i][i]);
   for(int t=i+1;t<n;t++)m[j][t]=sub(m[j][t],mul(a,m[i][t]));
  }
 }
 return d;
}
vector<V> subs[10];
void subsets(){
 for(auto &s:subs)s.clear();
 for(int m=1;m<(1<<K);m++){
  V a{};int i=0;
  for(int j=0;j<K;j++)if(m>>j&1)a[i++]=j;
  subs[i].push_back(a);
 }
}
bool mds(const Mat&A,int minr,int maxr,bool trans=false){
 for(int n=minr;n<=maxr;n++)for(auto &r:subs[n]){
  if(trans&&r[0])continue;
  for(auto&c:subs[n]){
   Mat t{};
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)t[i][j]=A[r[i]][c[j]];
   if(!det(t,n))return false;
  }
 }
 return true;
}
void check(const Mat&A){
 for(int i=0;i<K;i++)for(int j=0;j<K;j++){
  int z=i==j;
  for(int k=0;k<K;k++)z=add(z,mul(A[i][k],bar[A[j][k]]));
  need(!z);
 }
 need(mds(A,1,K));
}
int xy(int i,int j){return (i%3+j%3)%3+3*((i/3+j/3)%3);}
int minus3(int i){return xy(i,i);}
int times3(int a,int i){return a==0?0:a==1?i:minus3(i);}
int dots(int i,int j){return (i%3*(j%3)+i/3*(j/3))%3;}
vector<Mat> sols;
void fourier(){
 vector<V> gl;
 for(int i=1;i<9;i++)for(int j=1;j<9;j++)if(j!=i&&j!=minus3(i)){
  V perm{};
  for(int s=0;s<9;s++)perm[s]=xy(times3(s%3,i),times3(s/3,j));
  gl.push_back(perm);
 }
 int N=P==11?12:168,H=N/3,n=P==11?8:4;
 V ix{1,3,4,5,2,6,8,7,0};
 long long tried=0,canonical=0,passed=0;
 int table[9][9][168]{},dif[9][9]{};
 int base=1;while(nm(base)!=P-1)base++;
 for(int s=0;s<9;s++)for(int x=0;x<9;x++){
  dif[s][x]=xy(x,minus3(s));
  for(int u=0;u<N;u++)table[s][x][u]=mul(divi(base,9),pw[(Q-1)/N*((u+H*dots(s,x))%N)]);
 }
 auto go=[&](auto&&self,int k,V a)->void{
  if(k<n){
   for(int u=0;u<(k<2?H:N);u++){
    if(k>=1&&u%H<a[1])continue;
    int s=ix[k];a[s]=u;
    if(n==4){a[minus3(s)]=(N-P*u%N)%N;if(a[minus3(s)]%H<a[1])continue;}
    self(self,k+1,a);
   }
   return;
  }
  tried++;
  for(auto &p:gl){
   int u=a[p[1]],v=a[p[3]];
   if(u%H>a[1]||(u%H==a[1]&&v%H>a[3]))continue;
   for(int j=0;j<n;j++){
    int l=ix[j];
    int e=(a[p[l]]+4*N-(u/H*(l%3)+v/H*(l/3))*H)%N;
    if(e<a[l])return;
    if(e>a[l])break;
   }
  }
  canonical++;
  V b{};Mat A{};
  for(int x=0;x<9;x++){
   int v=0;for(int s=0;s<9;s++)v=add(v,table[s][x][a[s]]);
   if(!v)return;
   b[x]=v;
  }
  for(int i=1;i<9;i++){
   bool seen[170]{};
   for(int x=0;x<9;x++){
    int t=divi(b[dif[i][x]],b[x]);if(seen[t])return;seen[t]=true;
   }
  }
  passed++;
  for(int i=0;i<9;i++)for(int j=0;j<9;j++)A[i][j]=b[dif[i][j]];
  if(mds(A,3,4,true)){
   check(A);sols.push_back(A);
   if(sols.size()<12){cout<<"kernel";for(int v:b)cout<<" "<<v;cout<<endl;}
  }
 };
 go(go,0,V{});
 cout<<"reduced canonical two MDS "<<tried<<" "<<canonical<<" "<<passed<<" "<<sols.size()<<endl;
}
"""
def replay(mode):
    with tempfile.TemporaryDirectory() as d:
        exe=d+"/search"
        subprocess.run(["c++","-O3","-std=c++17","-x","c++","-","-o",exe],input=src+mode,text=True,check=True)
        subprocess.run([exe],check=True)
tag='int main(){for(int p:{11,13}){field(p);subsets();sols.clear();fourier();}}'
if 'trial' in sys.argv: replay(tag)
src+=r"""
V wt{};
Mat R{};
long long nodes[7]{};
int root(int w){for(int i=1;i<Q;i++)if(nm(i)==w)return i;throw logic_error("norm");}
V key(V w){
 V b=w;
 for(int a=1;a<P;a++){
  V t{};for(int j=0;j<7;j++)t[j]=mul(a,w[j]);
  sort(t.begin(),t.begin()+7);b=min(b,t);
 }
 return b;
}
bool normal(V r){
 for(int i=0;i<7;i++)if(wt[i]==wt[0])for(int j=0;j<7;j++)if(j!=i&&wt[j]==wt[1]){
  int m=invT[sub(r[j],r[i])];
  V t{};t[1]=1;
  int l=2;
  for(int k=0;k<7;k++)if(k!=i&&k!=j)t[l++]=mul(m,sub(r[k],r[i]));
  for(int x=2;x<7;){
   int y=x+1;while(y<7&&wt[x]==wt[y])y++;
   sort(t.begin()+x,t.begin()+y);x=y;
  }
  if(t<r)return false;
 }
 return true;
}
int hnorm(V v){int s=0;for(int j=0;j<7;j++)s=add(s,mul(wt[j],nm(v[j])));return s;}
bool pairOK(V r,V t){
 for(int i=0;i<7;i++){
  bool seen[25]{};
  for(int j=i+1;j<7;j++){
   int q=mul(sub(r[j],r[i]),invT[sub(t[j],t[i])]);
   if(seen[q])return false;
   seen[q]=true;
  }
 }
 return true;
}
bool minword(V r,int h){
 for(int i=0;i<7;i++){
  V u{};
  for(int j=0;j<7;j++)u[j]=i==j?negT[h]:mul(wt[j],nm(sub(r[j],r[i])));
  if(key(u)<wt)return false;
 }
 return true;
}
void save5(){
 Mat A{};
 // identity positions 0 and the five outside columns
 int m=invT[root(wt[0])];
 for(int j=1;j<=6;j++){
  A[0][j-1]=mul(m,root(wt[j]));
  for(int i=1;i<=5;i++)A[i][j-1]=divi(mul(root(wt[j]),R[i][j]),root(negT[hnorm(R[i])]));
 }
 if(!mds(A,1,3))return;
 check(A);sols.push_back(A);
}
void grow(int h){
 nodes[h]++;
 if(h==6){save5();return;}
 Mat e{};
 // unknown coordinates [2,6], first h pivots invertible by arc condition
 for(int i=0;i<h;i++)for(int j=1;j<=6;j++)e[i][j]=mul(wt[j],bar[R[i][j]]);
 for(int i=0;i<h;i++){
  int z=i;
  while(z<h&&!e[z][i+2])z++;
  if(z==h)return;
  swap(e[z],e[i]);
  int u=invT[e[i][i+2]];
  for(int j=1;j<=6;j++)e[i][j]=mul(u,e[i][j]);
  for(int l=0;l<h;l++)if(l!=i){
   int f=e[l][i+2];for(int j=1;j<=6;j++)e[l][j]=sub(e[l][j],mul(f,e[i][j]));
  }
 }
 V r{};r[1]=1;
 auto extend=[&](auto&&self,int i,unsigned used)->void{
  if(i<=6){
   for(int j=2;j<Q;j++)if(!(used>>j&1)){r[i]=j;self(self,i+1,used|(1u<<j));}
   return;
  }
  for(int j=0;j<h;j++){
   int v=e[j][1];for(int l=h+2;l<7;l++)v=add(v,mul(e[j][l],r[l]));
   v=negT[v];if(used>>v&1)return;
   used|=1u<<v;r[j+2]=v;
  }
  if(h>2&&r<R[h-1])return;
  if(h==1&&!normal(r))return;
  for(int j=1;j<h;j++)if(!pairOK(r,R[j]))return;
  int u=hnorm(r);
  if(!u||!minword(r,u))return;
  R[h]=r;grow(h+1);
 };
 extend(extend,h+2,3);
}
void five(){
 for(int j=0;j<7;j++)R[0][j]=1;
 auto patterns=[&](auto&&self,int i,int m,int sum)->void{
  if(i<7){for(int j=m;j<5;j++){wt[i]=j;self(self,i+1,j,sum+j);}return;}
  if(sum%5||key(wt)!=wt)return;
  grow(1);
  for(int j=0;j<7;j++)cout<<wt[j];
  cout<<" cumulative";for(int j=1;j<7;j++)cout<<" "<<nodes[j];cout<<" accepted "<<sols.size()<<endl;
 };
 patterns(patterns,0,1,0);
}
"""
if 'five' in sys.argv: replay('int main(){field(5);subsets();five();}')
src+=r"""
using Gen=array<Wide,9>;
Gen generator(const Mat&A){
 Gen M{};
 for(int i=0;i<K;i++){M[i][i]=1;for(int j=0;j<K;j++)M[i][j+K]=A[i][j];}
 return M;
}
// Put the first k points of the given order at the coordinate axes.
Gen axes(const Gen&M,const Wide&ord){
 Gen a{};
 for(int i=0;i<K;i++)for(int j=0;j<2*K;j++)a[i][j]=M[i][ord[j]];
 for(int i=0;i<K;i++){
  int r=i;while(r<K&&!a[r][i])r++;
  need(r<K);swap(a[r],a[i]);int f=invT[a[i][i]];
  for(int j=i;j<2*K;j++)a[i][j]=mul(a[i][j],f);
  for(int t=0;t<K;t++)if(t!=i){
   int x=a[t][i];if(!x)continue;
   for(int j=i;j<2*K;j++)a[t][j]=sub(a[t][j],mul(x,a[i][j]));
  }
 }
 return a;
}
Mat remainder(const Gen&M,const Wide&perm){
 Gen t=axes(M,perm);
 Mat r{};
 for(int j=K+2;j<2*K;j++){
  for(int i=0;i<K;i++)r[j-K-2][i]=divi(t[i][j],t[i][K]);
  int z=invT[r[j-K-2][0]];
  for(int i=0;i<K;i++)r[j-K-2][i]=mul(r[j-K-2][i],z);
 }
 sort(r.begin(),r.begin()+K-2);return r;
}
struct Line{
 int d[11][11];
 Line(const Gen&t){
  for(int i=0;i<K+2;i++)for(int j=0;j<K+2;j++){
   int a=K-2+i,b=K-2+j;
   d[i][j]=sub(mul(t[K-2][a],t[K-1][b]),mul(t[K-1][a],t[K-2][b]));
  }
 }
 Wide order(int a,int b,int c)const{
  // normalized affine coordinates sending a,b,c to infinity,zero,one
  Wide s{};s[0]=a;s[1]=b;s[2]=c;
  int h=3;
  int y=divi(d[c][a],d[c][b]);
  for(int i=0;i<K+2;i++)if(i!=a&&i!=b&&i!=c){
   s[h++]=32*mul(y,divi(d[i][b],d[i][a]))+i;
  }
  sort(s.begin()+3,s.begin()+h);return s;
 }
};
V signature(const Wide&s){
 V v{};for(int i=3;i<K+2;i++)v[i-3]=s[i]/32;return v;
}
Wide other(const Wide&p,const Wide&s){
 Wide order{};
 for(int i=0;i<K+2;i++)order[i]=p[K-2+s[i]%32];
 for(int i=0;i<K-2;i++)order[i+K+2]=p[i];
 return order;
}
struct Match{int id;Mat rest;};
map<V,vector<Match>> indexSet;
void insert_rep(const Gen&M,int id){
 Wide p{};iota(p.begin(),p.end(),0);
 Line line(M);
 for(int i=0;i<K+2;i++)for(int j=0;j<K+2;j++)if(j!=i)
 for(int l=0;l<K+2;l++)if(l!=i&&l!=j){
  auto u=line.order(i,j,l);
  indexSet[signature(u)].push_back({id,remainder(M,other(p,u))});
 }
}
pair<int,int> find_rep(const Gen&M,bool countall){
 int id=-1,c=0;
 for(unsigned m=(1u<<(K-2))-1;m<(1u<<(2*K));){
  Wide p{};int h=0,k=K-2;
  for(int j=0;j<2*K;j++)if(m>>j&1)p[h++]=j;else p[k++]=j;
  auto u=Line(axes(M,p)).order(0,1,2);
  auto it=indexSet.find(signature(u));
  if(it!=indexSet.end()){
   auto r=remainder(M,other(p,u));
   for(auto &z:it->second)if(z.rest==r){
    need(id==-1||id==z.id);id=z.id;c++;
    if(!countall)return {id,c};
   }
  }
  unsigned a=m&-m,b=m+a;
  m=b|(((b^m)>>2)/a);
 }
 return {id,c};
}
void classify(){
 indexSet.clear();vector<int> reps,mult;
 for(int t=0;t<(int)sols.size();t++){
  auto M=generator(sols[t]);
  int id=find_rep(M,false).first;
  if(id<0){
   id=(int)reps.size();reps.push_back(t);mult.push_back(0);insert_rep(M,id);
  }
  mult[id]++;
 }
 cout<<"classes "<<P<<" "<<reps.size()<<endl;
 for(int i=0;i<(int)reps.size();i++){
  auto&A=sols[reps[i]];auto z=find_rep(generator(A),true);
  need(z.first==i&&z.second);
  cout<<"rep "<<P<<" "<<i+1<<" hits "<<mult[i]<<" projective "<<z.second<<" unitary "<<(P+1)*z.second<<" full "<<(Q-1)*z.second;
  for(int j=0;j<(P==5?K:1);j++){
   cout<<" |";for(int l=0;l<K;l++)cout<<" "<<A[j][l];
  }
  cout<<endl;
 }
}
"""
if len(sys.argv)==1 or 'large' in sys.argv:
    replay('int main(){for(int p:{'+('11,13' if 'large' in sys.argv else '5,11,13')+'}){field(p);subsets();sols.clear();if(p==5)five();else fourier();classify();}}')
