"""One CPU thread. Python driver, ISO C++17 kernel, no external data."""
import pathlib,subprocess,tempfile
source = r"""
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <random>
#include <stdexcept>
using namespace std;
constexpr int N=64;
const double V=acos(-1.)*(N/2)*(1.+1.4*1.4)/4/.94,L=sqrt(V);
using Vec=array<double,N>;
struct Box {Vec x,y; double g=0;};
struct Result {Vec x{},y{},dx{},dy{}; double e=0,s=0;};
Result measure(const Box& b){
 Result f;
 for(int i=0;i<N;i++) for(int j=0;j<i;j++){
    const double d=1.+.2*((i%2)+(j%2));
    double y=b.y[i]-b.y[j], h=nearbyint(y/L);
    y-=h*L;
    if(abs(y)>=d) continue;
    double x=b.x[i]-b.x[j]-b.g*h*L;
    x-=L*nearbyint(x/L);
    const double z=x*x+y*y;
    if(z>=d*d) continue;
    double r=sqrt(z),c=d/r-1.;
    f.e+=.5*(d-r)*(d-r);
    f.s-=c*x*y/V;
    f.x[i]+=x*c;f.x[j]-=x*c;
    f.y[i]+=y*c;f.y[j]-=y*c;
    double dx=(d*x*x/z/r-c)*y/V,dy=(d*y*y/z/r-c)*x/V;
    f.dx[i]+=dx; f.dx[j]-=dx;
    f.dy[i]+=dy; f.dy[j]-=dy;
 }
 return f;
}
void step(Box& b,const Result& f,double dt,double rate){
 b.g+=rate*dt;b.g-=nearbyint(b.g);
 for(int i=0;i<N;i++){
    b.x[i]+=dt*(f.x[i]+rate*b.y[i]);
    b.y[i]+=dt*f.y[i];
    double k=nearbyint(b.y[i]/L);
    b.y[i]-=k*L;b.x[i]-=k*L*b.g;
    b.x[i]-=L*nearbyint(b.x[i]/L);
 }
}
constexpr int T=200;
using Trace=array<double,T+1>;
Trace relax(Box b,int m,bool mid,bool show){
 Trace s{};
 double prev=1e20,dt=1./m;
 for(int it=0;it<=T*m;it++){
    auto f=measure(b);
    if(!(f.e<=prev+1e-12)) throw runtime_error("energy");
    prev=f.e;
    if(it%m==0){
       int t=it/m;s[t]=f.s;
       if(show && (t==0 || t==1 || t==2 || t==5 || t==10 || t==20 || t==30 || t==50 || t==75 || t==100 || t==150 || t==200)){
          double u=0,l=0;
          for(int i=0;i<N;i++){
              double a=f.x[i]*f.dx[i]+f.y[i]*f.dy[i];
              if(a>=0) u+=a; else l+=a;
          }
          cout<<t<<" "<<f.s<<" "<<f.e<<" "<<u<<" "<<l<<" "<<u+l<<"\n";
       }
    }
    if(mid){Box a=b;step(a,f,dt*.5,0);step(b,measure(a),dt,0);}
    else step(b,f,dt,0);
 }
 return s;
}
struct Test{int lo=0,hi=0; double d=0;};
Test evaluate(const Trace& s){
 Test a;int m=0;
 for(int t=1;t<=T;t++){
    if(s[t]<s[m])m=t;
    if(s[m]>0 && s[0]-s[m]>.0002 && s[t]-s[m]>a.d)
       a={m,t,s[t]-s[m]};
 }
 return a;
}
void sample(unsigned seed){
 cout<<fixed<<setprecision(8);
 mt19937 gen(seed);Box b;
 cout<<"seed "<<seed<<"\n"; double w1=0,w2=0;
 for(int i=0;i<N;i++){
    b.x[i]=L*(double(gen())/4294967296.-.5);
    b.y[i]=L*(double(gen())/4294967296.-.5);
 }
 for(int i=0;i<2000;i++)step(b,measure(b),.05,0);
 Box selected;Test best;Trace avg{};int ix=0,count=0;
 for(int a=1;a<=80;a++){
    for(int t=0;t<500;t++)step(b,measure(b),.05,.01);
    if(a>20 && a<=40)w1+=measure(b).s/20;
    if(a>40)w2+=measure(b).s/40;
    if(a<=40)continue;
    auto s=relax(b,20,false,false);
    for(int t=0;t<=T;t++)avg[t]+=s[t]/40;
    auto v=evaluate(s);
    if(v.d>0.0002)count++;
    if(v.d>best.d){best=v;selected=b;ix=a;}
 }
 auto va=evaluate(avg);
 cout<<"late_drive_stress "<<w1<<" "<<w2<<"\n";
 cout<<"events "<<count<<" of 40, mean s0 "<<avg[0]<<" mean s200 "<<avg[T]<<" mean_up "<<va.d<<"\n";
 if(seed!=49813)return;
 if(!ix)throw runtime_error("no recovery");
 cout<<"selected strain "<<ix*.25<<" tmin "<<best.lo<<" tpeak "<<best.hi<<"\n";
 for(int m: {10,20,40,80}){
   auto s=relax(selected,m,true,m==80);
   cout<<"mid "<<m<<" "<<s[0]<<" "<<s[best.lo]<<" "<<s[best.hi]<<" "<<s[best.hi]-s[best.lo]<<"\n";
   if(!(s[0]>s[best.lo] && s[best.lo]>0 && s[best.hi]-s[best.lo]>0.0002))
      throw runtime_error("refinement");
 }
}
int main(){for(unsigned seed: {49813,49814,49815,49816})sample(seed);}
"""
with tempfile.TemporaryDirectory() as tmp:
    exe = str(pathlib.Path(tmp)/"glass")
    subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off","-x","c++","-","-o",exe],
                   input=source,text=True,check=True)
    subprocess.run([exe],check=True)
