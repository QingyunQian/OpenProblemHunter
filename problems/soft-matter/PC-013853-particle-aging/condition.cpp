// SPDX-License-Identifier: Apache-2.0
#include <cmath>
#include <iostream>
#include <iomanip>
#include <cassert>
#include <fstream>
#include <string>
#include <vector>
#include <random>
#include <cstdint>
#include <algorithm>
using namespace std;
#ifndef SIZE
#define SIZE 128
#endif
const int n=SIZE;
const int words=(n+63)/64;
constexpr double dt=.16;
struct Vec {
 double x=0,y=0,z=0;
 void add(const Vec& d,double k){x+=k*d.x;y+=k*d.y;z+=k*d.z;}
 double norm2()const{return x*x+y*y+z*z;}
};
struct Pair{int i,j;double r;};
struct Solid{
 double r[n],L,V,g=0,invL,dist=1,macro=0;
 Vec x[n],f[n];
 double stress[n];
 uint64_t bonds[n][words];
 vector<Pair> pairs;
 Vec diff(int i,int j)const{
  Vec q{x[i].x-x[j].x,x[i].y-x[j].y,x[i].z-x[j].z};
  q.y-=nearbyint(q.y*invL)*L;
  q.x+=g*q.y;
  q.x-=nearbyint(q.x*invL)*L;
  q.z-=nearbyint(q.z*invL)*L;
  return q;
 }
 void compute(bool mark=false){
  if(dist>=.15 || mark){
   pairs.clear();dist=0;
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double a=r[i]+r[j];
    if(diff(i,j).norm2()<(a+.34)*(a+.34))pairs.push_back({i,j,a});
   }
  }
  for(int i=0;i<n;i++){
    f[i]=Vec{};stress[i]=0;
    if(mark)for(int z=0;z<words;z++)bonds[i][z]=0;
  }
  for(auto &p:pairs){
   int i=p.i,j=p.j;
   Vec q=diff(i,j);
   double d=q.norm2();
   if(d>=p.r*p.r)continue;
   d=sqrt(d);
   double u=p.r-d;
   double h=u*sqrt(u)/d;
   f[i].add(q,h); f[j].add(q,-h);
   double w=-q.x*q.y*h*(n*.5/V);
   stress[i]+=w;stress[j]+=w;
   if(mark){
    bonds[i][j/64]|=uint64_t(1)<<(j%64);
    bonds[j][i/64]|=uint64_t(1)<<(i%64);
   }
  }
  macro=0;for(double s:stress)macro+=s/n;
 }
 void step(double rate,bool controlled=false){
   compute();
   if(controlled) rate=clamp(3.*(rate-macro),-.02,.02);
   double vmax=0;
   for(int i=0;i<n;i++){
    x[i].add(f[i],dt);
    x[i].x-=dt*g*f[i].y;
    vmax=max(vmax,f[i].norm2());
   }
   dist+=dt*(sqrt(vmax)+1.8*abs(rate));
   g+=rate*dt;
 }
 double init(int seed){
   mt19937_64 rng(seed);
   auto U=[&](){return double(rng()>>11)*0x1p-53;};
   V=0;
   for(int i=0;i<n;i++){
    r[i]=.4+.2*U();
    V+=4*acos(-1)*pow(r[i],3)/3/.84;
   }
   L=cbrt(V);invL=1/L;
   for(auto &v:x)v={L*U(),L*U(),L*U()};
   for(int t=0;t<2000;t++)step(0);
   double flow=0;
   for(int t=0;t<6000;t++){step(.001);if(t>=3000)flow+=macro/3000.;}
   for(int t=0;t<1000;t++)step(0,true);
   return flow;
 }
 double motion(const Solid& old,int i)const{
   Vec q=x[i];q.add(old.x[i],-1); q.x+=g*q.y;
   return sqrt(q.norm2());
 }
};
void test(const Solid& s,double* peaks){
 for(int d:{1,-1}){
  Solid a=s;
  for(int j=1;j<=2400;j++){
   a.step(d*.0008);
   if(!(j%50)){
    a.compute();
    int bin=(d<0?48:0)+j/50-1;
    for(int i=0;i<n;i++)peaks[i*96+bin]=d*a.stress[i];
   }
  }
 }
}
void long_test(const Solid& s,ofstream& later,int seed,int c){
 for(int d:{1,-1}){
  Solid a=s;
  double pk[n],acc[n][3]={};
  for(int j=1;j<=7800;j++){
   a.step(d*.0008);
   if(j==2400){a.compute();for(int i=0;i<n;i++)pk[i]=d*a.stress[i];}
   if(j>4200 && !(j%50)){
     a.compute();
     int col=(j-4201)/1200;
     for(int i=0;i<n;i++)acc[i][col]+=d*a.stress[i]/24.;
   }
  }
  for(int i=0;i<n;i++){
    later<<seed<<" "<<c<<" "<<d<<" "<<i<<" "<<s.stress[i]<<" "<<pk[i];
    for(double g:acc[i])later<<" "<<g;
    later<<"\n";
  }
 }
}
int main(int argc,char**argv){
 int reps=argc>1?atoi(argv[1]):48;
 double amp=argc>2?atof(argv[2]):.004;
 int cycles=argc>3?atoi(argv[3]):32;
 int steps=argc>4?atoi(argv[4]):1600;
 ofstream series,later;
 bool add_series=argc>5 && string(argv[5])!="-";
 bool add_late=argc>6;
 if(add_late){later.open(argv[6]);assert(later);later<<setprecision(7);}
 if(add_series){series.open(argv[5]);assert(series);series<<setprecision(7);}
 cout<<setprecision(7);
 for(int seed=0;seed<reps;seed++){
  Solid a;
  double flow=a.init(9273121+1777*seed);
  a.compute(true);Solid old=a;
  vector<double> peaks(n*96);
  double strain=0;
  Solid prev=old;
  for(int c=0;c<=cycles;c++){
   if(c==1){
      for(int t=0;t<2*steps;t++)
        a.step((seed%4<2?.010:-.010)*sin(2*acos(-1)*t/steps),true);
   }
   if(c){
     double low=1.e10,high=-1.e10;
     for(int t=0;t<steps;t++){
       a.step((seed%2==0?amp:-amp)*sin(2*acos(-1)*t/steps),true);
       low=min(low,a.g); high=max(high,a.g);
     }
     strain=.5*(high-low);
   }
   bool startup=c==0 || (c&(c-1))==0;
   bool extra=(c==1||c==2||c==32);
   if(!add_series && (add_late?!extra:!startup))continue;
   Solid probe=a;
   for(int t=0;t<600;t++)probe.step(0,true);
   probe.compute(true);
   if(extra && add_late)long_test(probe,later,seed,c);
   if(add_series){
     Solid hold=probe;
     for(int t=0;t<600;t++)hold.step(0,true);
     hold.compute(true);
     for(int i=0;i<n;i++){
       int change=0;
       for(int k=0;k<words;k++)
         change+=__builtin_popcountll(prev.bonds[i][k]^probe.bonds[i][k]);
       series<<seed<<" "<<c<<" "<<i<<" "<<probe.stress[i]<<" "
             <<probe.motion(prev,i)<<" "<<change<<" "<<hold.g-probe.g
             <<" "<<hold.macro<<" "<<probe.g-a.g<<" "<<hold.stress[i]<<"\n";
     }
     prev=probe;
   }
   if(!startup || (add_late && !add_series))continue;
   test(probe,peaks.data());
   for(int i=0;i<n;i++){
    int broken=0;
    for(int k=0;k<words;k++)broken+=__builtin_popcountll(old.bonds[i][k]^probe.bonds[i][k]);
    cout<<seed<<" "<<c<<" "<<i<<" "<<probe.stress[i]<<" "<<probe.motion(old,i)<<" "<<broken<<" "<<strain<<" "<<probe.g<<" "<<probe.g-a.g<<" "<<flow;
    for(int k=0;k<96;k++)cout<<" "<<peaks[i*96+k];
    cout<<"\n";
   }
   cout.flush();old=probe;
  }
 }
}
