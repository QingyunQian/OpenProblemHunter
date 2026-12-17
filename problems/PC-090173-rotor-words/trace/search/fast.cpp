#include <cmath>
#include <cstdio>
#include <vector>
#include <random>
#include <map>
#include <string>
#include <algorithm>
using namespace std;
int main(){
 mt19937_64 rng(5); double pi=acos(-1.);
 map<string,int> cnt;
 for(int k=0;k<14;k++){
  double x=0,y=uniform_real_distribution<double>(0,2*pi)(rng),a=uniform_real_distribution<double>(-1,1)(rng),v=sqrt(3.5+2*cos(y)),p=v*sqrt(1-a*a),q=sqrt(3)*v*a;
  string bits,labels="3";
  auto kick=[&](double h){p-=h*sin(x)*(2*cos(x)+cos(y));q-=3*h*cos(x)*sin(y);};
  double co=1/(2-cbrt(2.)),h=.038;
  for(int t=0;t<2000000;t++){
   double X=x,Y=y;
   for(double d:{co*h,(1-2*co)*h,co*h}){
    x+=d*p/2;y+=d*q/2;kick(d);x+=d*p/2;y+=d*q/2;
   }
   auto cr=[&](double a,double b){return floor(a/(2*pi))!=floor(b/(2*pi));};
   vector<pair<double,char>> e;
   auto go=[&](double a,double b,char m){
    if(cr(a,b))e.push_back({(nearbyint(a/(2*pi))*2*pi-a)/(b-a),m});};
   go(2*X,2*x,'3');go(Y-X,y-x,'1');go(Y+X,y+x,'2');
   sort(e.begin(),e.end());
   for(auto [d,j]:e){
    if(labels.size()>1)bits+=labels[labels.size()-2]==j?'0':'1';
    labels+=j;
    if(bits.size()>=10)cnt[bits.substr(bits.size()-10)]++;
   }
  }
 }
 for(int i=1;i<=7;++i){
  printf("gaps k=%d\n",i);
  for(int j=1;j<=4;++j){
   string l=string(j,'0')+string(i,'1');
   for(int z=1;z<=4;++z){
    string s=l+string(z,'0');
    int n=0;for(auto [w,f]:cnt)if(w.find(s)==0)n+=f;
    printf("%8d",n);
   }puts("");
  }
 }
 for(int n=1;n<=10;n++){
  int missing=0;
  for(int a=0;a<1<<n;a++){
   string s;for(int b=a;s.size()<n;b>>=1)s+='0'+(b&1);
   if(s.find("11111")!=string::npos)continue;
   int c=0;for(auto &p:cnt)if(p.first.find(s)==0)c+=p.second;
   if(!c){if(missing<7)printf(" %s",s.c_str());++missing;}
  }
  printf(" missing length %d: %d\n",n,missing);
 }
}
