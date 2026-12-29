"""Nonlinear helical Vlasov-Darwin characteristics. Python standard library + g++."""
from pathlib import Path
import subprocess,math,tempfile
src=r"""#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
using namespace std;
const double r=1/sqrt(1836.15267343),pi=acos(-1);
double a0,K,D,dt;
int nt,np,steps,cycles;
struct Pack {
 int size;
 vector<double> th,u,p,w;
 double ratio;
 void init(double scale,double shift) {
  ratio=scale;
  int nu=ceil(6.5*cycles*scale/pi);
  nu=max(52,nu);
  double sum=0;
  for(int l=0;l<np;l++){
   double z=cos(pi*(l+.75)/(np+.5)),v=0;
   for(int k=0;k<12;k++){
    double a=1,b=z;
    for(int n=2;n<=np;n++){double c=((2*n-1)*z*b-(n-1)*a)/n;a=b;b=c;}
    v=np*(a-z*b)/(1-z*z);z-=b/v;
   }
   double wp=9/(1-z*z)/(v*v),rho=4.5*(1+z);
   for(int j=0;j<nt;j++) {
    double angle=pi*(j+.5)/nt;
    double weight=wp*rho*exp(-.5*(rho*rho+shift*shift-2*rho*shift*cos(angle)));
    for(int i=0;i<nu;i++) {
     double s=(i+.5)/nu-.5,vel=3*sinh(3*s),q=weight*cosh(3*s)*exp(-.5*vel*vel);
     p.push_back(rho);th.push_back(angle);u.push_back(vel);w.push_back(q);sum+=q;
    }
   }
  }
  for(auto &q:w) q/=sum;
  size=w.size();
 }
 double mom() const {
  double d=0;for(int j=0;j<size;j++) d+=w[j]*p[j]*cos(th[j]);return d*ratio;
 }
 double energy(double a) const{
  double d=0;for(int j=0;j<size;j++) d+=w[j]*(u[j]*u[j]+p[j]*p[j]-2*p[j]*ratio*a*cos(th[j])+ratio*ratio*a*a);return d/2;
 }
 double advance(double a){
  double d=0,step=ratio*dt;
  for(int j=0;j<size;j++) {
   u[j]-=step*p[j]*ratio*a*sin(th[j]);
   th[j]+=step*u[j];
   d+=w[j]*p[j]*cos(th[j]);
  }
  return d*ratio;
 }
 void impulse(double a){
  double t=-.5*ratio*ratio*dt*a;
  for(int j=0;j<size;j++) u[j]-=t*p[j]*sin(th[j]);
 }
};
int main(int argc,char**argv){
 K=atof(argv[1]);a0=atof(argv[2]);dt=atof(argv[3]);steps=lround(atof(argv[4])/dt);
 nt=atoi(argv[5]);np=atoi(argv[6]);cycles=atoi(argv[7]);D=1+K*K+r*r;
 Pack e,i;e.init(1,a0*(1+K*K));i.init(r,r*a0);
 double a=(e.mom()+i.mom())/D;
 double init=e.energy(a)+i.energy(a)+K*K*a*a/2;
 double am0=a/a0, mx=0,min1=10,minT=0,avg=0,avg2=0,n=0,n2=0,e1=0;
 i.impulse(a);e.impulse(a);
 for(int t=1;t<=steps;t++){
  a=(i.advance(a)+e.advance(a))/D;
  if(t*dt<=5 && fabs(a/a0)<min1){min1=fabs(a/a0);minT=t*dt;}
  if(t*dt>=200){avg+=pow(a/a0,2);n++;}
  if(t*dt>=500){avg2+=pow(a/a0,2);n2++;}
  if(fabs(t*dt-1)<1e-8)e1=a/a0;
  if(t*dt<=4 || t%50==0 || t==steps){
   i.impulse(-a);e.impulse(-a);
   double newE=e.energy(a)+i.energy(a)+K*K*a*a/2;
   mx=max(mx,abs(newE-init)/(K*K*a0*a0/2)); i.impulse(a);e.impulse(a);
  }
 }
 cout<<setprecision(9)<<K<<' '<<a0<<' '<<dt<<' '<<nt<<' '<<np<<' '<<cycles<<' '<<am0<<' '<<e1<<' '<<minT<<' '<<min1<<' '<<sqrt(avg/n)<<' '<<sqrt(avg2/n2)<<' '<<mx<<endl;
}"""

def units():
    me,mp=9.1093837e-31,1.67262192e-27
    q,kb,mu,c=1.602176634e-19,1.380649e-23,1.25663706212e-6,299792458.
    n,T=2.e-3,1.e4  # per cubic metre, kelvin
    ve=math.sqrt(kb*T/me)
    de=math.sqrt(me/(mu*n*q*q))
    di=math.sqrt(mp/(mu*n*q*q))
    rate=2.91e-6*(n/1e6)*30*(kb*T/q)**-1.5
    print("thermal speed m/s, de,di [m], nu [s^-1], mfp [m]",ve,de,di,rate,ve/rate)
    for K in (1.6,2.0):
        k=K/de
        B=.35*me*ve*k/q
        VA=B/math.sqrt(mu*n*(mp+me))
        t0=1/(k*ve)
        print("K, B[T], LB[m], LB/di, vA[m/s], t0[s], t_A/t0, available/t_A, k lambda_D, phase mixing collision estimate")
        print(K,B,1/k,1/k/di,VA,t0,ve/VA,800*VA/ve,K*ve/c,rate*t0*800**3)
        assert ve/VA<80 and ve/rate>1.e8/k
        print("Initial curvature, stationary T_parallel and T_perp")
        print(-K*K/(1+K*K+me/mp),3*T/(3+2*K*K),3*T*(1+K*K)/(3+2*K*K))
units()
with tempfile.TemporaryDirectory() as tmp:
    cpp=Path(tmp)/'helical.cpp'
    exe=Path(tmp)/'step'
    cpp.write_text(src)
    subprocess.run(['g++','-std=c++17','-O3','-ffast-math','-march=native',str(cpp),'-o',str(exe)],check=True)
    print('K a0 dt angular radial axial_parameter A_init A(1) first_min_t min_A rms_200_800 rms_500_800 sampled_energy_error')
    for K,sets in [(1.6,[(.2,10,16,200),(.1,10,16,200),(.1,14,20,390),(.1,12,18,920)]),(2.,[(.2,10,16,200),(.1,12,18,320),(.1,12,18,920)])]:
        vals=[]
        for dt,ang,rad,ax in sets:
            v=subprocess.check_output([str(exe),str(K),'.35',str(dt),'800',str(ang),str(rad),str(ax)],text=True)
            print(v.strip(),flush=True)
            vals.append(list(map(float,v.split())))
        assert all(abs(q[6]-1)<2.e-5 and q[-1]<.04 for q in vals)
        assert max(q[-3] for q in vals)-min(q[-3] for q in vals)<.02
        assert max(abs(q[-3]-q[-2]) for q in vals)<.04
        assert all(q[-3]>.25 and q[-3]<.95 for q in vals)
print('PASS')
