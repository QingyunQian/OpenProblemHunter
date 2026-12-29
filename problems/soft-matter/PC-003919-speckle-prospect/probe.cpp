// SPDX-License-Identifier: Apache-2.0
// Two independent runs with the same random initial states. Only the outcome run unloads.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include <random>
#include <cassert>
using namespace std;
struct V{
 double x=0,y=0;
 V operator-(V b)const{return {x-b.x,y-b.y};}
 V operator+(V b)const{return {x+b.x,y+b.y};}
 V operator*(double s)const{return {x*s,y*s};}
 double dot(V b)const{return x*b.x+y*b.y;}
 double norm2()const{return dot(*this);}
};
struct Pair{int i,j; double r;};
struct Box{
 int n,m;
 double L,g=0;
 vector<double> r;
 vector<V> x,f;
 vector<Pair> list;
 double dist=1;
 Box(int pixels, int seed):n(16*pixels*pixels),m(pixels),
 L(sqrt(n*acos(-1)*.37/.95)),r(n),x(n),f(n){
   mt19937_64 rng(589781+4177*seed+2000003*m);
   auto U=[&](){return double(rng()>>11)*0x1p-53;};
   for(int i=0;i<n;i++){r[i]=(i%2?.5:.7); x[i]={L*U(),L*U()};}
 }
 V rel(V a,V b)const{
   V d=a-b;
   d.y-=nearbyint(d.y/L)*L;
   d.x+=g*d.y;
   d.x-=nearbyint(d.x/L)*L;
   return d;
 }
 void force(){
   if(dist>.17){
      list.clear();dist=0;
      for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double d=r[i]+r[j];
        if(rel(x[i],x[j]).norm2()<(d+.36)*(d+.36))
          list.push_back({i,j,d});
      }
   }
   fill(f.begin(),f.end(),V{});
   for(auto p:list){
     V d=rel(x[p.i],x[p.j]);
     double z=d.norm2();
     if(z>=p.r*p.r)continue;
     V a=d*(p.r/sqrt(z)-1.);
     f[p.i]=f[p.i]+a;f[p.j]=f[p.j]-a;
   }
 }
 int relax(double shear){
    dist=1;g=shear;
    vector<V> v(n);
    double dt=.04,alpha=.1;
    int plus=0;
    for(int t=0;t<50000;t++){
       force();
       double vv=0,ff=0,power=0,peak=0;
       for(int i=0;i<n;i++){
         v[i]=v[i]+f[i]*dt;
         vv+=v[i].norm2();ff+=f[i].norm2();
         peak=max(peak,f[i].norm2());
         power+=f[i].dot(v[i]);
       }
       if(peak<1e-18)return t;
       if(power<=0){plus=0;dt*=.5;alpha=.1;fill(v.begin(),v.end(),V{});}
       else{
         double a=alpha*sqrt(vv/ff);
         for(int i=0;i<n;i++)v[i]=v[i]*(1-alpha)+f[i]*a;
         if(++plus>5){dt=min(.12,dt*1.1);alpha*=.99;}
       }
       double mx=0;
       for(int i=0;i<n;i++){
          V z=v[i]*dt;
          x[i]=x[i]+V{z.x-g*z.y,z.y};
          mx=max(mx,z.norm2());
       }
       dist+=sqrt(mx);
    }
    return -1;
 }
 int cell(V q)const{
   auto k=[&](double u){return (int)floor(m*(u/L-floor(u/L)));};
   return k(q.x)+m*k(q.y);
 }
 void output(int seed,int stage){
    const double w=1.8;
    for(int c=0;c<m*m;c++){
      V ctr{(c%m+.5)*L/m,(c/m+.5)*L/m};
      printf("%d %d %d %d",m,seed,stage,c);
      vector<V> d;
      vector<double> wt;
      for(auto a:x){
         V y=a-ctr;
         y.y-=nearbyint(y.y/L)*L;y.x-=nearbyint(y.x/L)*L;
         if(y.norm2()<64){d.push_back(y);wt.push_back(exp(-y.norm2()/(2*w*w)));}
      }
      for(int l=0;l<48;l++){
         double theta=(l%16+.23*(l/16))*acos(-1)/16;
         V q=V{cos(theta),sin(theta)}*(6.+4.*(l/16));
         double u=0,v=0;
         for(size_t j=0;j<d.size();j++){
             double h=d[j].dot(q);
             u+=wt[j]*cos(h); v+=wt[j]*sin(h);
         }
         printf(" %.11g",u*u+v*v);
      }
      printf("\n");
    }
 }
 double residual(const Box& ref,int &where)const{
   double peak=0;
   for(int i=0;i<n;i++){
      V av{};
      int cnt=0;
      for(int j=0;j<n;j++)if(j!=i&&ref.rel(ref.x[i],ref.x[j]).norm2()<1.65*1.65){
        av=av+(x[j]-ref.x[j]);cnt++;
      }
      assert(cnt>0);
      V u=(x[i]-ref.x[i])-av*(1./cnt);
      if(u.norm2()>peak){peak=u.norm2();where=ref.cell(ref.x[i]);}
   }
   return sqrt(peak);
 }
};
int main(int argc,char**argv){
   if(argc!=4)return 2;
   string mode(argv[1]);assert(mode=="probe"||mode=="events");
   int m=stoi(argv[2]),reps=stoi(argv[3]);
   for(int seed=0;seed<reps;seed++){
     Box a(m,seed);
     int t=a.relax(0);assert(t>=0);
     Box original=a;
     if(mode=="probe"){
       a.output(seed,0);
       t=a.relax(.0005);assert(t>=0);
       a.output(seed,1);
     }else{
       bool triggered=false;
       for(int k=0;k<=60;k++){
          t=a.relax(k==0?.0005:k*.001);assert(t>=0);
          t=a.relax(0);assert(t>=0);
          int loc=-1;
          double d=a.residual(original,loc);
          if(d>=.04){
            printf("%d %d %d %d %.9g\n",m,seed,k,loc,d);
            triggered=true;break;
          }
       }
       if(!triggered)printf("%d %d 61 -1 0\n",m,seed);
     }
     fflush(stdout);
   }
}
