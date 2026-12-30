// SPDX-License-Identifier: Apache-2.0
// Reproducible finite comparison, unrelated to the historical run generator.
#include <cmath>
#include <fstream>
#include <string>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
#include <iomanip>
#include <random>
using namespace std;
struct V {
 double x,y,z;
 V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
 V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
 V operator*(double u)const{return {x*u,y*u,z*u};}
 double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
 V unit()const{return (*this)*(1/sqrt(dot(*this)));}
};
using X=vector<V>;
X start(int n, uint64_t seed){
 mt19937_64 engine(seed);
 auto u=[&](){return double(engine()>>11)*0x1.0p-53;};
 X x(n);
 for(auto &p:x){double z=2*u()-1,t=6.283185307179586*u(),r=sqrt(1-z*z);p={r*cos(t),r*sin(t),z};}
 return x;
}
double value(const X&x,X&g,bool logmode){
 int n=x.size();double e=0;
 fill(g.begin(),g.end(),V{});
 for(int i=0;i<n;i++){
   double row=0;
   for(int j=0;j<i;j++){
    V r=x[i]-x[j];double z=r.dot(r),u=1/sqrt(z);
    row+=logmode ? -0.5*log(z) : u;
    V h=r*((logmode?1:u)/z);
    g[i]=g[i]-h; g[j]=g[j]+h;
   }
   e+=row;
 }
 for(int i=0;i<n;i++)g[i]=g[i]-x[i]*x[i].dot(g[i]);
 return e;
}
double prod(const X&x,const X&y){
 double a=0;for(size_t i=0;i<x.size();i++)a+=x[i].dot(y[i]);return a;
}
struct Result {double e,rms;int iter;};
Result relax(X&x,bool logmode){
 int n=x.size();
 X g(n),old(n),d(n),y(n),b(n);
 struct Pair { X s,y; double rho; };
 vector<Pair> hist;
 double e=value(x,g,logmode);
 double base=logmode?1./n:2./(n*sqrt(n));
 for(int k=0;k<2200;k++){
   double gg=prod(g,g),rms=sqrt(gg/n);
   if(rms<1.e-5)return {e,rms,k};
   d=g;
   double alpha[12];
   auto add=[&](const X&v,double c){for(int j=0;j<n;j++)d[j]=d[j]+v[j]*c;};
   for(int i=(int)hist.size()-1;i>=0;i--){
    auto &p=hist[i];alpha[i]=prod(d,p.s)*p.rho;add(p.y,-alpha[i]);
   }
   double h0=base;
   if(hist.size()){auto &p=hist.back();h0=1/(p.rho*prod(p.y,p.y));}
   for(auto &v:d)v=v*h0;
   for(size_t i=0;i<hist.size();i++){
    auto &p=hist[i];add(p.s,alpha[i]-prod(d,p.y)*p.rho);
   }
   for(int i=0;i<n;i++)d[i]=x[i]*x[i].dot(d[i])-d[i];
   double slope=prod(g,d);
   if(slope>=0)return {e,rms,-1};
   int h=0;double ey,step=1;
   for(;;){
     for(int i=0;i<n;i++)y[i]=(x[i]+d[i]*step).unit();
     ey=value(y,b,logmode);
     if(ey<=e+1.e-4*slope*step+2.e-14*abs(e))break;
     if(++h>48)return {e,rms,-1};
     step*=.5;
   }
   Pair p{X(n),X(n),0};
   for(int i=0;i<n;i++){p.s[i]=y[i]-x[i];p.y[i]=b[i]-g[i];}
   double sy=prod(p.s,p.y);
   if(sy>1e-18){
     p.rho=1/sy;if(hist.size()==12)hist.erase(hist.begin());hist.push_back(move(p));
   }
   x.swap(y);g.swap(b);e=ey;
 }
 return {e,sqrt(prod(g,g)/n),-1};
}
int main(int argc,char**argv){
 cout<<setprecision(16);
 if(argc==5){
   for(int j=atoi(argv[1]);j<256;j+=atoi(argv[2])){
     int n=400;
     uint64_t seed=421000000+j;
     X x=start(n,seed);Result e=relax(x,true);
     ofstream f(string("extra")+to_string(seed)+".xyz");
     f<<setprecision(17);
     for(V p:x)f<<p.x<<" "<<p.y<<" "<<p.z<<"\n";
     cout<<n<<" "<<seed<<" "<<e.e<<" "<<e.rms<<" "<<e.iter<<endl;
   }
   return 0;
 }
 for(int n:{60,100,160,300,360,400}){
  int trials=n<=160?120:(n==300?160:96);
  for(int i=0;i<trials;i++){
   if(argc==3 && i%atoi(argv[2])!=atoi(argv[1]))continue;
   uint64_t seed=157630000+1000*n+i;
   X x=start(n,seed);
   Result c=relax(x,false),l=relax(x,true);
   X y=start(n,seed+500);Result ref=relax(y,true);
   if(n>=300){
     auto save=[&](const X& points,const char* label){
        ofstream f(string(label)+to_string(seed)+".xyz");
        f<<setprecision(17);
        for(V p:points)f<<p.x<<" "<<p.y<<" "<<p.z<<"\n";
     };
     save(x,"chain");save(y,"direct");
   }
   cout<<n<<" "<<seed;
   for(auto a:{c,l,ref})cout<<" "<<a.e<<" "<<a.rms<<" "<<a.iter;
   cout<<endl;
  }
 }
}
