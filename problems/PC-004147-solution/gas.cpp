// SPDX-License-Identifier: Apache-2.0
// No box. Reveal new Poisson centers only in the fresh part of each swept tube.
// ./gas D first_block past_last_block paths_per_block
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
#include <cassert>
using namespace std;
constexpr double phi=2.4033893518194724;
constexpr int M=5, P=10;
constexpr double lags[M]={.5,1,2,4,8};
using Stats=array<array<double,P>,M>;
template<int D>struct Tracer{
 using V=array<double,D>;
 mt19937_64 eng;
 normal_distribution<double> gaussian;
 struct Segment{ V x,v;double length; };
 vector<V> obs;
 vector<Segment> history;
 double rate=phi*D*exp(lgamma(1+D/2.)-lgamma(.5+D/2.))/sqrt(acos(-1.));
 double U(){return ((eng()>>12)+.5)*0x1p-52;}
 double dot(const V& x,const V& y){double s=0.;for(int j=0;j<D;j++)s+=x[j]*y[j];return s;}
 void add(V&x,const V&y,double w){for(int j=0;j<D;j++)x[j]+=w*y[j];}
 V sphere(){
   V u;for(double& x:u)x=gaussian(eng);
   double a=1./sqrt(dot(u,u));for(double& x:u)x*=a;
   return u;
 }
 // From current start x, enter the unit ball of a known center along v.
 double known(const V& x,const V& v,const V& center){
   V r=center;add(r,x,-1.);
   double u=dot(r,v),h=dot(r,r)-1.;
   assert(h>-1.e-9);
   if(u<=0 || u*u<=h)return 1.e30;
   return h/(u+sqrt(u*u-h));
 }
 // Test candidate against the union of previous capsules, including their end balls.
 bool fresh(const V& y){
   for(auto i=history.rbegin();i!=history.rend();++i){
     V r=y;add(r,i->x,-1.);
     double a=dot(r,i->v),s=clamp(a,0.,i->length);
     if(dot(r,r)+s*(s-2*a)<=1.)return false;
   }
   return true;
 }
 void path(Stats& stats){
   obs.clear();history.clear();
   V x{},v=sphere();
   double time=0.,finaltime=lags[M-1]/sqrt(D);
   int measured=0,last=-1,old=0;
   while(measured<M){
     double ds=finaltime-time;
     int hit=-1;
     for(int j=0;j<(int)obs.size();j++)if(j!=last){
        double t=known(x,v,obs[j]);if(t<ds){ds=t;hit=j;}
     }
     bool repeat=hit>=0;
     double s=0;
     while(true){
       s+=-log(U())/rate;
       if(s>=ds)break;
       V b=sphere();
       add(b,v,-dot(b,v));
       double radius2=exp(2*log(U())/(D-1));
       V center=x;
       add(center,v,s+sqrt(1-radius2));
       add(center,b,sqrt(radius2/dot(b,b)));
       if(!fresh(center))continue;
       ds=s;hit=obs.size();obs.push_back(center);repeat=false;break;
     }
     assert(ds>0 && history.size()<1000000);
     while(measured<M && (hit<0 || lags[measured]/sqrt(D)<=time+ds)){
       V r=x;add(r,v,lags[measured]/sqrt(D)-time);
       double y=D*dot(r,r),g=D*r[0],c=g*g;
       assert(y<=lags[measured]*lags[measured]+1.e-8);
       auto& a=stats[measured++];
       a[0]+=y;a[1]+=y*y;a[2]+=y*y*y;a[3]+=pow(y,4);
       a[4]+=c;a[5]+=c*c;a[6]+=c*c*c;
       a[7]+=history.size();a[8]+=old;a[9]+=history.empty();
     }
     if(hit<0)break;
     history.push_back({x,v,ds});
     add(x,v,ds);time+=ds;
     V normal=x;add(normal,obs[hit],-1.);
     assert(abs(dot(normal,normal)-1)<2.e-9);
     add(v,normal,-2*dot(v,normal)/dot(normal,normal));
     double a=1/sqrt(dot(v,v));for(double& t:v)t*=a;
     last=hit;old+=repeat;
   }
   assert(measured==M);
 }
 void run(int first,int past,int n){
   for(int b=first;b<past;b++){
     eng.seed(4147000000ULL+D*10000ULL+b);gaussian.reset();
     Stats stats{};
     for(int j=0;j<n;j++)path(stats);
     for(int i=0;i<M;i++){
        printf("%d %d %d %.1f",D,b,n,lags[i]);
        for(double z:stats[i])printf(" %.14g",z/n);
        printf("\n");
     }
     fflush(stdout);
   }
 }
};
int main(int argc,char** argv){
 if(argc!=5)return 2;
 int d=atoi(argv[1]),b=atoi(argv[2]),c=atoi(argv[3]),n=atoi(argv[4]);
 #define RUN(D) if(d==D){Tracer<D> s;s.run(b,c,n);return 0;}
 RUN(8) RUN(16) RUN(24) RUN(32) RUN(48) RUN(64) RUN(96) RUN(128)
 return 3;
}
