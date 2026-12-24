// List all low-cost candidates in the sparse-row cases with 5..10 heavy bits.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using W=uint64_t;using U=__uint128_t;constexpr W M=(1ULL<<41)-1;
constexpr W rot(W x,int t){return ((x<<t)|(x>>(41-t)))&M;}
int high(U x){return x>>64?127-countl_zero(W(x>>64)):63-countl_zero(W(x));}
int wt(U x){return popcount(W(x))+popcount(W(x>>64));}
U L[328];W H[123][8];
struct Hash{size_t operator()(U u)const{return W(u)^(W(u>>64)*0x9e3779b97f4a7c15ULL);}};
unordered_map<U,int,Hash> price;
using Triple=array<U,3>;
W tested=0,candidates=0,small=0;
void verify(Triple y){
 int tot=wt(y[0])+wt(y[1])+wt(y[2]);if(!tot||tot>24)return;
 candidates++;
 U z[8]{};
 for(int k=0;k<3;k++)for(U v=y[k];v;v&=v-1){
  int i=high(v&-v);
  for(int j=0;j<8;j++)z[j]^=U(H[i][j])<<(41*k);
 }
 for(int j=0;j<8;j++){
  auto it=price.find(z[j]);tot+=it==price.end()?3:it->second;
 }
 if(tot<=24){
  cout<<"EX "<<tot<<" heavy";
  for(int k=0;k<3;k++)for(int i=0;i<123;i++)if((y[k]>>i)&1)cout<<" "<<2624+41*k+(i/41)*123+i%41;
  cout<<endl;
 }
}
using Layer=array<vector<U>,9>;
U inc[41];
W labels[123],visits=0,paths=0,combos=0;
void listall(W syn,U mask,U allowed,int d,int cap,Layer&o){
 ++visits;
 if(!syn){
   o[d].push_back(mask);
   if(d+2>cap)return;
   for(;allowed;){
     U m=allowed&-allowed;allowed-=m;
     listall(labels[high(m)],mask|m,allowed,d+1,cap,o);
   }
 }else{
   if(d+((popcount(syn)+1)>>1)>cap)return;
   int p=countr_zero(syn);
   U cand=inc[p]&allowed;
   while(cand){
     U m=cand&-cand;cand-=m;allowed^=m;
     listall(syn^labels[high(m)],mask|m,allowed,d+1,cap,o);
   }
 }
}
unsigned zeros(U mask){
 unsigned z=0;
 for(int j=0;j<8;j++){
   W s=0;
   for(U a=mask;a;a&=a-1)s^=H[high(a&-a)][j];
   if(s==0)z|=1<<j;
 }
 return z;
}
void medium(){
 for(int row=0;row<8;row++){
   unordered_map<W,int> cost;
   fill(inc,inc+41,0);
   cost[0]=0;
   for(int i=0;i<123;i++){
      W t=labels[i]=H[i][row];
      assert(t&&popcount(t)<=2);cost.emplace(t,1);
      for(W a=t;a;a&=a-1)inc[countr_zero(a)]|=U(1)<<i;
   }
   for(int i=0;i<123;i++)for(int j=0;j<i;j++)cost.emplace(labels[i]^labels[j],2);
   auto anchor=[&](U u,int num){
     W t[3];int low[3],highs[3]{};int nzero=0;
     for(int i=0;i<3;i++){
        t[i]=W(u>>(41*i))&M;
        nzero+=!t[i];
        low[i]=cost.contains(t[i])?cost[t[i]]:3;
     }
     assert(nzero<=1||(num==0&&nzero==3));
     vector<array<int,3>> profiles;
     for(int a=low[0];a<=10;a++)for(int b=low[1];a+b<=10;b++)for(int c=low[2];a+b+c<=10;c++){
       int w=a+b+c;if(w<5||(num==0&&w>6))continue;
       if(num==2&&w>=9&&(a==1||b==1||c==1))continue;
       int v[]={a,b,c};bool ok=true;
       for(int i=0;i<3;i++)if(!t[i]&&v[i]==1)ok=false;
       if(!ok)continue;
       for(int i=0;i<3;i++){
         assert(v[i]<=8);highs[i]=max(highs[i],v[i]);
       }
       profiles.push_back({a,b,c});
     }
     if(profiles.empty())return;
     Layer lists[3];
     for(int i=0;i<3;i++){
       listall(t[i],0,(U(1)<<123)-1,0,highs[i],lists[i]);
       bool ok=false;for(auto& v:lists[i])ok|=!v.empty(),paths+=v.size();
       if(!ok)return;
     }
     for(auto [a,b,c]:profiles){
       auto&x=lists[0][a];auto&y=lists[1][b];auto&z=lists[2][c];
       if(x.empty()||y.empty()||z.empty())continue;
       if(a+b+c>=9&&num==2){
         vector<unsigned> xx,yy,zz;
         for(auto m:x)xx.push_back(zeros(m));
         for(auto m:y)yy.push_back(zeros(m));
         for(auto m:z)zz.push_back(zeros(m));
         for(int i=0;i<int(x.size());i++)if(xx[i])
          for(int j=0;j<int(y.size());j++)if(xx[i]&yy[j])
           for(int k=0;k<int(z.size());k++)if(xx[i]&yy[j]&zz[k])verify({x[i],y[j],z[k]});
       }else{
         for(auto i:x)for(auto j:y)for(auto k:z)verify({i,j,k});
       }
     }
   };
   anchor(0,0); // weights five or six with a zero row also covers 003
   for(int i=0;i<8;i++)anchor(L[41*i],1);
   cout<<"M01 "<<row<<" "<<visits<<" "<<paths<<" "<<candidates<<endl;
   for(int i=0;i<8;i++){
     for(int j=i;j<8;j++)for(int e=(i==j);e<=(i==j?20:40);e++)
       anchor(L[41*i]^L[41*j+e],2);

   }
   cout<<"M2 "<<row<<" "<<visits<<" "<<paths<<" "<<candidates<<endl;
 }
}

int main(){
 ifstream in("columns.txt"),heavy("heavy.txt");
 for(int i=0;i<8;i++)for(int j=0;j<3;j++){
   W s;assert(in>>s);for(int a=0;a<41;a++)L[41*i+a]|=U(rot(s,a))<<(j*41);
 }
 price[0]=0;for(int i=0;i<328;i++)price.emplace(L[i],1);
 for(int i=0;i<328;i++)for(int j=0;j<i;j++)price.emplace(L[i]^L[j],2);
 for(int i=0;i<3;i++)for(int k=0;k<3;k++)for(int j=0;j<8;j++)for(int l=0;l<3;l++){
  W s;assert(heavy>>s);
  if(l!=k){assert(!s);continue;}
  for(int a=0;a<41;a++){
   W t=rot(s,a);
   if(!k)H[41*i+a][j]=t;else assert(H[41*i+a][j]==t);
  }
 }

medium();
}
