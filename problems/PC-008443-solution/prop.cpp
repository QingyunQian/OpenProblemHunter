// SPDX-License-Identifier: Apache-2.0
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
using z=std::complex<double>;
const z I(0.,1.);
struct Chain{
 int ny,ncol; bool wrap;
 double k,mu,so,gap,hz;
 z* u;
 // Layout y, electron/hole, spin z, occupied columns
 inline z* row(int y,int t,int s){return u+((y*2+t)*2+s)*ncol;}
 void xgate(double A,double dt){
   for(int t=0;t<2;t++){
     const double r=1-2*t, Q=k+r*A;
     const double p=-r*so*sin(Q), a=hypot(p,hz);
     const z phase=exp(-I*dt*r*(4-2*cos(Q)-mu));
     const z c=phase*cos(dt*a), s=phase*(sin(dt*a)/a);
     const z aa=c-I*hz*s,dd=c+I*hz*s,b=-p*s;
     for(int j=0;j<ny;j++){
       z* __restrict v=row(j,t,0); z* __restrict w=row(j,t,1);
       for(int l=0;l<ncol;l++){
         z x=v[l],y=w[l]; v[l]=aa*x+b*y; w[l]=-b*x+dd*y;
       }
     }
   }
 }
 void pairgate(double dt){
    const double c=cos(gap*dt);const z s=-I*sin(gap*dt);
    for(int j=0;j<ny;j++)for(int a=0;a<2;a++){
       z* __restrict v=row(j,0,a);z* __restrict w=row(j,1,a);
       for(int l=0;l<ncol;l++){
         z x=v[l],y=w[l];v[l]=c*x+s*y;w[l]=s*x+c*y;
       }
    }
 }
 void ygate(int parity,double A,double dt){
    const double w=hypot(1.,so/2),c=cos(w*dt),s=sin(w*dt)/w;
    for(int t=0;t<2;t++){
      const double r=1-2*t;
      const z p=r*s*exp(I*(r*A)), q=I*p, b=-(so/2)*p;
      for(int j=parity;j<ny-1+wrap;j+=2){
        z* __restrict v0=row(j,t,0);z* __restrict v1=row(j,t,1);
        z* __restrict w0=row((j+1)%ny,t,0);z* __restrict w1=row((j+1)%ny,t,1);
        for(int l=0;l<ncol;l++){
          z v=v0[l],u=v1[l],w=w0[l],a=w1[l];
          v0[l]=c*v+q*w+b*a;
          v1[l]=c*u+q*a+b*w;
          w0[l]=c*w-std::conj(q)*v-std::conj(b)*u;
          w1[l]=c*a-std::conj(q)*u-std::conj(b)*v;
        }
      }
    }
 }
 void second(double ax,double ay,double dt){
    pairgate(dt/2);xgate(ax,dt/2);ygate(0,ay,dt/2);ygate(1,ay,dt);
    ygate(0,ay,dt/2);xgate(ax,dt/2);pairgate(dt/2);
 }
 // Report total, near-edge (bonds split in half), and subgap contributions.
 void read(double ax,double ay,int strip,int sub,z* out){
    out[0]=out[1]=out[2]=0.;
    for(int t=0;t<2;t++){
      const double r=1-2*t,Q=k+r*ax,diag=2*sin(Q),py=-so*cos(Q);
      const z off=-I*exp(I*(r*ay)), flip=off*I*(so/2);
      for(int j=0;j<ny;j++){
        int jp=(j+1)%ny;
        bool bond=(j<ny-1)||wrap;
        double here=(j<strip || j>=ny-strip), next=(jp<strip||jp>=ny-strip);
        z* __restrict a=row(j,t,0);z* __restrict b=row(j,t,1);
        z* __restrict c=row(jp,t,0);z* __restrict d=row(jp,t,1);
        auto block=[&](int start,int end){
          double vx=0.,vy=0.;
          for(int l=start;l<end;l++){
            z x=a[l],y=b[l];
            vx+=diag*(std::norm(x)+std::norm(y))+2*py*imag(conj(x)*y);
            if(bond)vy+=2*real(conj(x)*(off*c[l]+flip*d[l])+conj(y)*(off*d[l]+flip*c[l]));
          }
          // electron charge and Nambu redundancy
          return -.5*z(vx,vy);
        };
        z first=block(0,sub),tot=first+block(sub,ncol);
        out[0]+=tot;out[1]+=z(here*real(tot),.5*(here+next)*imag(tot));out[2]+=first;
      }
    }
 }
};
extern "C" double calc(int ny,int wrap,double k,double mu,double so,double gap,double hz,z* u,
                      int steps,double dt,int strip,int sub,double* pulse,z* out){
  Chain C{ny,ny*2,bool(wrap),k,mu,so,gap,hz,u};
  const double r=1./(2-std::cbrt(2.)),p[3]={r,1-2*r,r};
  for(int i=0;i<steps;i++){
    C.read(pulse[0],pulse[1],strip,sub,out+3*i);
    for(int j=0;j<3;j++) C.second(pulse[2+2*j],pulse[3+2*j],dt*p[j]);
    pulse+=8;
  }
  double err=0.;
  for(int i=0;i<ny*2;i++){
    double d=0.;
    for(int j=0;j<ny*4;j++)d+=norm(u[j*ny*2+i]);
    err=std::max(err,std::abs(d-1));
  }
  return err;
}
