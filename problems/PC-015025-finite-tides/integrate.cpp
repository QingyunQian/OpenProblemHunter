#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <iomanip>
using namespace std;
// y = Re,Im of positive and negative frequency coefficients,
//     delta t, delta Psi, fractional excess GW angular momentum.
using S=array<double,7>;
const double pi=acos(-1.), m=1.4*4.925490947e-6, eta=.25;
double flux(double f){return (32./5)*eta*eta*pow(2*m*pi*f,10./3)/(pi*f);}
double chirp(double f){return (96./5)*eta*pow(2*m,5./3)*pow(pi*f,11./3)/pi;}
S add(S y,double h,S k){for(int i=0;i<7;i++)y[i]+=h*k[i];return y;}
int main(int argc,char**argv){
 assert(argc==7);
 double r=atof(argv[1]), RQ=atof(argv[2])/299792.458,lo=atof(argv[3]),
   df=atof(argv[4]),angle=atof(argv[5]),factor=atof(argv[6]);
 double w=2*pi*r,b=sqrt(.3*pi)*RQ*pow(pi*r,2)/2, s=sqrt(chirp(r));
 double I=2*m*w*pow(b/(2*w*s),2), D=4*I/flux(r);
 double minrate=10, maxrate=0, err=0;
 // first post-adiabatic initial conditions
 S y={};for(int a:{1,-1}){
   double d=2*pi*lo-a*w;
   double v=-a*s*pow(lo/r,2)/d;
   int i=a==1?0:2;
   y[i]=v;y[i+1]=-v*(2/lo-2*pi/d)*chirp(lo)/d;
 }
 auto J=[](S u){return u[0]*u[0]+u[1]*u[1]-u[2]*u[2]-u[3]*u[3];};
 const double j0=J(y);
 auto rhs=[&](double f,S u){
   double A=s*pow(f/r,2), p=2*pi*f-w, q=2*pi*f+w;
   double F=flux(f),g=chirp(f);
   double ratio=4*I*2*A*(u[1]+u[3])/F;
   assert(abs(ratio)<.9);
   minrate=min(minrate,1+ratio);maxrate=max(maxrate,1+ratio);
   double dt=1/((1+ratio)*g);
   return S{-p*u[1]*dt,(p*u[0]+A)*dt,-q*u[3]*dt,(q*u[2]-A)*dt,
            -ratio*dt,2*pi*u[4],-ratio*dt*F/(4*I)};
 };
 cout<<setprecision(16)<<"# "<<D<<" "<<s<<" "<<I<<"\n";
 double f=lo;
 for(int i=0;i<=lround((1300-lo)/df);i++){
   double end=lo+df*i;
   while(f<end){
     double h=min({end-f,angle*chirp(f)/(2*pi*f+w),factor*s/90});
     S k1=rhs(f,y),k2=rhs(f+h/2,add(y,h/2,k1)),k3=rhs(f+h/2,add(y,h/2,k2)),k4=rhs(f+h,add(y,h,k3));
     for(int j=0;j<7;j++)y[j]+=h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
     f+=h;
   }
   err=max(err,abs(y[6]+J(y)-j0));
   double E=J(y)+2*(y[2]*y[2]+y[3]*y[3]);
   cout<<f<<" "<<E<<" "<<J(y)<<" "<<y[4]<<" "<<y[5]<<"\n";
 }
 cout<<"# "<<minrate<<" "<<maxrate<<" "<<err<<"\n";
}
