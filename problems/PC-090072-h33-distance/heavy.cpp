// Exclude all words of weight <=17 using at least one heavy column.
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
using W=uint64_t;using U=__uint128_t;constexpr W M=(1ULL<<33)-1;
constexpr W rot(W x,int t){return ((x<<t)|(x>>(33-t)))&M;}
int high(U x){return x>>64?127-countl_zero(W(x>>64)):63-countl_zero(W(x));}
int wt(U x){return popcount(W(x))+popcount(W(x>>64));}
U L[297];W H[99][9];
struct Hash{size_t operator()(U u)const{return W(u)^(W(u>>64)*0x9e3779b97f4a7c15ULL);}};
unordered_map<U,int,Hash> price;
using Triple=array<U,3>;
W tested=0,candidates=0,small=0;
void verify(Triple y){
 int tot=wt(y[0])+wt(y[1])+wt(y[2]);if(!tot||tot>17)return;
 candidates++;
 U z[9]{};
 for(int k=0;k<3;k++)for(U v=y[k];v;v&=v-1){
  int i=high(v&-v);
  for(int j=0;j<9;j++)z[j]^=U(H[i][j])<<(33*k);
 }
 for(int j=0;j<9;j++){
  auto it=price.find(z[j]);tot+=it==price.end()?3:it->second;
 }
 if(tot<=17){
  cout<<"INSUFFICIENT "<<tot<<" heavy";
  for(int k=0;k<3;k++)for(int i=0;i<99;i++)if((y[k]>>i)&1)cout<<" "<<2673+33*k+(i/33)*99+i%33;
  cout<<endl;abort();
 }
}
struct Eq{U s,w;};
Eq piv[99];
vector<U> ker;
int setup(int a,int b,int c){
 fill(piv,piv+99,Eq{});
 ker.clear();ker.push_back(0);
 for(int i=0;i<99;i++){
  U v=H[i][a]|(U(H[i][b])<<33)|(U(H[i][c])<<66);
  U y=U(1)<<i;
  while(v){
   int j=high(v);if(!piv[j].s){piv[j]={v,y};break;}
   v^=piv[j].s;y^=piv[j].w;
  }
  if(!v){
   int n=ker.size();for(int j=0;j<n;j++)ker.push_back(ker[j]^y);
  }
 }
 return 99-countr_zero(ker.size());
}
struct R{
 Triple w{};
 U residual{};
 R operator^(const R& q)const{return {{w[0]^q.w[0],w[1]^q.w[1],w[2]^q.w[2]},residual^q.residual};}
};
R single[3][297];
void pre(){
 for(int j=0;j<3;j++)for(int i=0;i<297;i++){
  R r;
  int shift=0;
  for(int k=0;k<3;k++){
   U v=U((L[i]>>(k*33))&M)<<(j*33);
   for(int p=98;p>=0;p--){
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
   if(wt(v)<=17)ys[k][n[k]++]=v;
  }
  if(!n[k])return;
 }
 for(int i=0;i<n[0];i++)for(int j=0;j<n[1];j++)for(int k=0;k<n[2];k++)
  verify({ys[0][i],ys[1][j],ys[2][k]});
}
void scan(){
 test({});
 for(int j=0;j<3;j++){
  for(int i=0;i<297;i+=33){
   R first=single[j][i];
   test(first);
   for(int l=0;l<297;l++)if(i!=l)test(first^single[j][l]);
   for(int k=0;k<3;k++)if(k!=j){
    for(int x=0;x<297;x++){
     R two=first^single[k][x];
     if(k>j)test(two);
     for(int b=x+1;b<297;b++)test(two^single[k][b]);
    }
   }
  }
 }
 for(int i=0;i<297;i+=33)for(int j=0;j<297;j++){
  R two=single[0][i]^single[1][j];
  for(int k=0;k<297;k++)test(two^single[2][k]);
 }
}
int main(){
 ifstream in("columns.txt"),heavy("heavy.txt");
 for(int i=0;i<9;i++)for(int j=0;j<3;j++){
   W s;assert(in>>s);for(int a=0;a<33;a++)L[33*i+a]|=U(rot(s,a))<<(j*33);
 }
 price[0]=0;for(int i=0;i<297;i++)price.emplace(L[i],1);
 for(int i=0;i<297;i++)for(int j=0;j<i;j++)price.emplace(L[i]^L[j],2);
 for(int i=0;i<3;i++)for(int k=0;k<3;k++)for(int j=0;j<9;j++)for(int l=0;l<3;l++){
  W s;assert(heavy>>s);
  if(l!=k){assert(!s);continue;}
  for(int a=0;a<33;a++){
   W t=rot(s,a);
   if(!k)H[33*i+a][j]=t;else assert(H[33*i+a][j]==t);
  }
 }
 for(int i=0;i<297;i++){
  Triple y{};y[i/99]^=U(1)<<(i%99);verify(y);
  for(int j=0;j<i;j++){auto z=y;z[j/99]^=U(1)<<(j%99);verify(z);}
 }
 cout<<"Small Y: "<<candidates<<endl;
 int skipped=0;for(int a=0;a<9;a++)for(int b=a+1;b<9;b++)for(int c=b+1;c<9;c++){
  int rank=setup(a,b,c);
  if(rank<94){skipped++;cout<<"Skip "<<a<<" "<<b<<" "<<c<<" rank "<<rank<<endl;continue;}
  pre();scan();
  cout<<a<<" "<<b<<" "<<c<<" "<<rank<<" "<<tested<<" "<<candidates<<endl;
 }
 assert(skipped==2);
}
