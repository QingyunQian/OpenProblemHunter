// List candidates for heavy weights 1..4 and low-cost triples of light rows.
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
struct Eq{U s,w;};
Eq piv[123];
vector<U> ker;
int setup(int a,int b,int c){
 fill(piv,piv+123,Eq{});
 ker.clear();ker.push_back(0);
 for(int i=0;i<123;i++){
  U v=H[i][a]|(U(H[i][b])<<41)|(U(H[i][c])<<82);
  U y=U(1)<<i;
  while(v){
   int j=high(v);if(!piv[j].s){piv[j]={v,y};break;}
   v^=piv[j].s;y^=piv[j].w;
  }
  if(!v){
   int n=ker.size();for(int j=0;j<n;j++)ker.push_back(ker[j]^y);
  }
 }
 return 123-countr_zero(ker.size());
}
struct R{
 Triple w{};
 U residual{};
 R operator^(const R& q)const{return {{w[0]^q.w[0],w[1]^q.w[1],w[2]^q.w[2]},residual^q.residual};}
};
R single[3][328];
void pre(){
 for(int j=0;j<3;j++)for(int i=0;i<328;i++){
  R r;
  int shift=0;
  for(int k=0;k<3;k++){
   U v=U((L[i]>>(k*41))&M)<<(j*41);
   for(int p=122;p>=0;p--){
    if(piv[p].s){if((v>>p)&1){v^=piv[p].s;r.w[k]^=piv[p].w;}}
    else{
     r.residual|=((v>>p)&1)<<shift;shift++;
    }
   }
  }
  assert(shift<=15);
  single[j][i]=r;
 }
}
void test(const R&r){
 tested++;
 if(r.residual)return;
 U ys[3][32];int n[3]={};
 for(int k=0;k<3;k++){
  for(U t:ker){
   U v=t^r.w[k];
   if(wt(v)<=24)ys[k][n[k]++]=v;
  }
  if(!n[k])return;
 }
 for(int i=0;i<n[0];i++)for(int j=0;j<n[1];j++)for(int k=0;k<n[2];k++)
  verify({ys[0][i],ys[1][j],ys[2][k]});
}
void scan(){
 test({});
 for(int j=0;j<3;j++){
  for(int i=0;i<328;i+=41){
   R first=single[j][i];
   test(first);
   for(int l=0;l<328;l++)if(i!=l)test(first^single[j][l]);
   for(int k=0;k<3;k++)if(k!=j){
    for(int x=0;x<328;x++){
     R two=first^single[k][x];
     if(k>j)test(two);
     for(int b=x+1;b<328;b++)test(two^single[k][b]);
    }
   }
  }
 }
 for(int i=0;i<328;i+=41)for(int j=0;j<328;j++){
  R two=single[0][i]^single[1][j];
  for(int k=0;k<328;k++)test(two^single[2][k]);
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

 auto add=[](Triple y,int i){y[i/123]^=U(1)<<(i%123);return y;};
 // The least occupied heavy polynomial can be rotated to contain bit 0.
 for(int i=0;i<369;i+=41){
  Triple y=add({},i);verify(y);
  for(int j=i+1;j<369;j++){
   auto z=add(y,j);verify(z);
   for(int k=j+1;k<369;k++){
    auto t=add(z,k);verify(t);
    for(int l=k+1;l<369;l++)verify(add(t,l));
   }
  }
 }
 cout<<"Small Y: "<<candidates<<endl;

 int skipped=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<8;c++){
  int rank=setup(a,b,c);
  if(rank<120){skipped++;cout<<"Skip "<<a<<" "<<b<<" "<<c<<" rank "<<rank<<endl;continue;}
  pre();scan();
  cout<<a<<" "<<b<<" "<<c<<" "<<rank<<" "<<tested<<" "<<candidates<<endl;
 }
 assert(skipped==0);
}
