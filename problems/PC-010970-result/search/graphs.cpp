#include <algorithm>
#include <array>
#include <numeric>
#include <iostream>
#include <vector>
#include <random>
using namespace std;
using V=vector<int>;
int n,F; V N,S;
inline int pop(int m){return __builtin_popcount(m);}
inline int low(int m){return __builtin_ctz(m);}
int rankcut(int a){
 int t[30]={},r=0;
 for(int e=a;e;e&=e-1){
   int x=N[low(e)] & ~a;
   while(x){
     auto &y=t[low(x)];
     if(!y){y=x;r++;break;}x^=y;
   }
 }
 return r;
}
void entropy(){
 for(int i=1;i<F/2+1;i++)S[i]=S[F-i]=rankcut(i);
}
int ker(){
 int m=F/2;
 const int p=1009;
 V inv(p);inv[1]=1;
 for(int i=2;i<p;i++)inv[i]=p-p/i*inv[p%i]%p;
 vector<vector<pair<int,int>>> piv(m+1);
 V v(m+1);
 int k=m;
 auto var=[](int x){return min(x,F-x);};
 for(int x=1;x<F;x++){
   int a=var(x);
   for(int y=(F^x);y;y=(y-1)&(F^x)){
     if(y>=x||x+y==F||S[x]+S[y]!=S[x+y])continue;
     int b=var(y),c=var(x+y);
     fill(v.begin(),v.end(),0);
     v[a]=1;v[b]=1;v[c]=p-1;
     for(int j=max({a,b,c});j>0;j--)if(v[j]){
       if(piv[j].empty()){
         int mul=inv[v[j]];
         for(int i=j;i>0;i--)if(v[i])piv[j].emplace_back(i,v[i]*mul%p);
         if(--k==1)return k;break;
       }
       int mul=p-v[j];
       for(auto [i,l]:piv[j])v[i]=(v[i]+l*mul)%p;
     }
   }
 }
 return k;
}
vector<array<int,6>> tuples;
void go(int x,int p,int left,array<int,6> &r){
 if(p==5){r[p]=x;tuples.push_back(r);return;}
 for(int v=x;v;v=(v-1)&x)
   if(pop(v)<=left){r[p]=v;go(x^v,p+1,left+1-pop(v),r);}
}
int val(int a,int b,int c,int d,int e,int f){
return S[b+d]+S[c+e]+S[a+b+c]+S[a+b+e]+2*S[a+c+d]+S[a+f]-2*S[a+b]-S[a+c]-S[b+e]-S[c+d]-S[e+f];
}
int main(int argc,char**argv){
 if(argc!=5 || atoi(argv[1])<6 || atoi(argv[1])>9)return 2;
 n=atoi(argv[1]);F=(1<<n)-1;
 int tries=atoi(argv[2]),seed=atoi(argv[3]),mode=atoi(argv[4]);
 mt19937 rng(seed);
 S.resize(F+1);N.resize(n);
 array<int,6> r{};
 go(F,0,n-5,r);cerr<<tuples.size()<<" tuples\n";
 int best=10000,good=0,qual=0,viol=0;
 V hist(1<<n);
 for(int t=0;t<tries;t++){
   fill(N.begin(),N.end(),0);
   int prob=200+rng()%350;
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
     if((int)(rng()%1000)<prob){N[i]+=1<<j;N[j]+=1<<i;}
   bool ok=true;
   for(int i=1;i<=F/2;i++)if(pop(i)<=2||pop(i)>=n-2){
     if(rankcut(i)<min(pop(i),n-pop(i))){ok=false;break;}
   }
   if(!ok&&mode==1)continue;
   entropy();
   if(find(S.begin()+1,S.end()-1,0)!=S.end()-1)continue;
   good++;
   int k=mode==1?ker():0;if(k)hist[k]++;
   if(mode==1&&k!=1&&k>=best)continue;
   qual++;
   for(auto [a,b,c,d,e,f]:tuples){
     int z=val(a,b,c,d,e,f);
     if(z<0){
       viol++;if(!k)k=ker();
       if(k<best){
          best=k;cout<<t<<" defect "<<z<<" nullity "<<k<<" graph ";
          for(auto x:N)cout<<x<<" ";cout<<" parties "<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<e<<" "<<f<<endl;
          if(k==1)return 0;
       }
       break;
     }
   }
 }
 cerr<<"good "<<good<<" tested "<<qual<<" violated "<<viol<<endl;
 for(int i=1;i<min(25,(int)hist.size());i++)if(hist[i])cerr<<i<<":"<<hist[i]<<" ";cerr<<endl;
 return 0;
}
