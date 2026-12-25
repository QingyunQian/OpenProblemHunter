// SPDX-License-Identifier: Apache-2.0
// Direct three-body integration. Jacobi units G=M=a=1.
#include <array>
#include <cmath>
#include <algorithm>
#include <limits>
using State=std::array<double,13>;
using Vec=std::array<double,3>;
double dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec operator+(Vec a,Vec b){for(int i=0;i<3;i++)a[i]+=b[i];return a;}
Vec operator-(Vec a,Vec b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
Vec operator*(double s,Vec a){for(double &v:a)v*=s;return a;}
Vec at(const State &x,int i){return {x[i],x[i+1],x[i+2]};}
void put(State &x,int i,Vec v){std::copy(v.begin(),v.end(),x.begin()+i);}
double norm(Vec a){return std::sqrt(dot(a,a));}
Vec pull(Vec a){double z=dot(a,a);return (1./(z*std::sqrt(z)))*a;}

struct Dynamics {
 double u,m,s=0.;
 void rhs(const State&x,State&k)const{
    Vec r=at(x,0),v=at(x,3),R=at(x,6),V=at(x,9);
    // R here means relative to the selected star at s*r.
    Vec a=pull(R+(s-.5)*r),b=pull(R+(s+.5)*r);
    put(k,0,v);
    put(k,3,m*(a-b)-pull(r));
    put(k,6,V);
    put(k,9,(-.5*(1+m))*(a+b)-s*at(k,3));
    k[12]=.5*u*dot(v,a-b);
 }
 double total(const State&x)const{
    Vec r=at(x,0),v=at(x,3),R=at(x,6),V=at(x,9);
    R=R+s*r;V=V+s*v;
    return .25*(.5*dot(v,v)-1/norm(r))+
      .5*m*(dot(V,V)/(1+m)-1/norm(R-.5*r)-1/norm(R+.5*r));
 }
 // incoming z = -L on the focused outer monopole orbit
 void run(const double*z,double L,double tol,double*out){
    State x{};
    Vec a{z[0],z[1],z[2]},b{z[3],z[4],z[5]},B{z[6],z[7],0.};
    double sc=1.;
    for(int i=0;i<7;i++)
      sc=1.-(1.+m)*sc*sc/(u*u*(std::sqrt(L*L+sc*sc*dot(B,B))+L));
    Vec R=sc*B;R[2]=-L;
    double r0=norm(R);
    Vec V=(-(1+m)*sc*sc/(u*r0*(r0+L)))*B;
    V[2]=u+(1+m)*sc/(u*r0);
    put(x,0,std::cos(L/u)*a-std::sin(L/u)*b);
    put(x,3,std::sin(L/u)*a+std::cos(L/u)*b);
    put(x,6,R);put(x,9,V);
    double E0=total(x),h=.03,clock=0,minr=1.e12;
    int steps=0;
    // Dormand--Prince 5(4) tableau, adaptive infinity norm.
    static const double A[7][7]={
      {},
      {1./5},
      {3./40,9./40},
      {44./45,-56./15,32./9},
      {19372./6561,-25360./2187,64448./6561,-212./729},
      {9017./3168,-355./33,46732./5247,49./176,-5103./18656},
      {35./384,0.,500./1113,125./192,-2187./6784,11./84}
    };
    static const double w[7]={5179./57600,0.,7571./16695,393./640,-92097./339200,187./2100,1./40};
    std::array<State,7> k;
    State y;
    rhs(x,k[0]);
    while(++steps<300000 && clock<10*L/u){
      Vec r=at(x,0),v=at(x,3);
      R=at(x,6)+s*r;V=at(x,9)+s*v;
      if(norm(R)>=L && dot(R,V)>0)break;
      double ss=dot(R,r)>0.?.5:-.5;
      if(s==0. || (ss!=s && norm(R-ss*r)<.8*norm(at(x,6)))){
        s=ss;
        put(x,6,R-s*r);put(x,9,V-s*v);rhs(x,k[0]);
      }
      double d=norm(at(x,6));
      minr=std::min(minr,d);
      h=std::min({h,.17*d/(norm(V)+.5*norm(v)+std::sqrt((1+m)/d)),
                      .15*norm(r)/(norm(v)+std::sqrt(1/norm(r)))});
      if(!(h>1e-18))break;
      for(int j=1;j<=6;j++){
        for(int i=0;i<13;i++){
           double v=0.;
           for(int q=0;q<j;q++)v+=A[j][q]*k[q][i];
           y[i]=x[i]+h*v;
        }
        rhs(y,k[j]);
      }
      double err=0;
      for(int i=0;i<13;i++){
         double v=0.;
         for(int q=0;q<7;q++)v+=(A[6][q]-w[q])*k[q][i];
         err=std::max(err,std::abs(h*v)/(tol*((i>=6 && i<9? .25*d : .05)+std::max(std::abs(x[i]),std::abs(y[i])))));
      }
      if(err<=1.){x=y;clock+=h;k[0]=k[6];}
      h*=std::clamp(.92*std::pow(std::max(err,1.e-12),-.2),.15,4.);
    }
    Vec r=at(x,0),v=at(x,3);
    R=at(x,6)+s*r;V=at(x,9)+s*v;
    double delta=.5*dot(v,v)-1./norm(r)+.5;
    out[0]=x[12];out[1]=delta/(2*m/u);
    out[2]=dot(V,V)-2*(1+m)/norm(R);
    out[3]=(total(x)-E0)/(.5*m*u*u/(1+m));
    out[4]=minr;out[5]=steps;
    out[6]=(norm(R)>=L && dot(R,V)>0 && std::isfinite(x[12]))?1.:0.;
 }
};
extern "C" void integrate(int n,double u,double m,double L,double tol,const double*z,double*y){
 for(int i=0;i<n;i++)Dynamics{u,m}.run(z+8*i,L,tol,y+7*i);
}
