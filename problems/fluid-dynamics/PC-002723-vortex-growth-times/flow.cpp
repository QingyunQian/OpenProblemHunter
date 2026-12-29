// Projected TTSH, single-precision Fourier transforms and cubic dealiasing.
// SPDX-License-Identifier: Apache-2.0
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstdio>
#include <random>
#include <vector>
#include <algorithm>
using C=std::complex<float>;
using V=std::vector<C>;
using U=std::vector<float>;
extern "C" {
void *fftwf_plan_dft_r2c_2d(int,int,float*,C*,unsigned);
void *fftwf_plan_dft_c2r_2d(int,int,C*,float*,unsigned);
void fftwf_execute_dft_r2c(void*,float*,C*);
void fftwf_execute_dft_c2r(void*,C*,float*);
}
int main(int argc,char** argv){
 if(argc!=8)return 2;
 int n=atoi(argv[1]), seed=atoi(argv[5]);
 double box=atof(argv[2]),a=atof(argv[3]),dt=atof(argv[4]),last=atof(argv[6]);
 float lambda=atof(argv[7]);
 int h=n/2+1,m=n*h,N=n*n;
 float invN=1.f/N;
 U x(N),y(N),z(N),kx(m),ky(m),inv(m),g(m),c1(m),c2(m),c3(m);
 V u(m),v(m),w(m),p(m),q(m),p1(m),q1(m),p2(m),q2(m);
 std::vector<int> live;
 for(int i=0;i<m;i++){
    int j=i/h; if(j>n/2)j-=n;
    int k=i%h;
    if(k*k+j*j>=n*n/16)continue;
    kx[i]=k/box;ky[i]=j/box;
    double r=kx[i]*kx[i]+ky[i]*ky[i];
    inv[i]=r?1/r:0;
    g[i]=std::exp(dt*(a-(1-r)*(1-r)));
    c1[i]=g[i]*(23*dt/12)*invN;c2[i]=-g[i]*g[i]*(16*dt/12)*invN;
    c3[i]=g[i]*g[i]*g[i]*(5*dt/12)*invN;
    live.push_back(i);
 }
 void* forward=fftwf_plan_dft_r2c_2d(n,n,x.data(),p.data(),66);
 void* backward=fftwf_plan_dft_c2r_2d(n,n,p.data(),x.data(),66);
 std::mt19937 rng(seed);
 std::normal_distribution<float> normal;
 for(auto i:live){
   float r=kx[i]*kx[i]+ky[i]*ky[i];
   if(i==0||r>2.25||kx[i]==0&&ky[i]<0) continue;
   C val(normal(rng),normal(rng));
   u[i]=-ky[i]*val;v[i]=kx[i]*val;
   if(kx[i]==0)u[m-i]=std::conj(u[i]);
 }
 double power=0;
 for(auto i:live)power+=(i%h?2.:1.)*(std::norm(u[i])+std::norm(v[i]));
 for(auto i:live){float f=.01/std::sqrt(power);u[i]*=f;v[i]*=f;}
 int save=std::lround(.25/dt);
 for(int t=0;t<=std::lround(last/dt);t++){
    for(auto i:live)w[i]=C(0,1)*(kx[i]*v[i]-ky[i]*u[i]);
    if(t%save==0){
       double sum=0,vel=0,ord=0,angx=0,angy=0;
       std::vector<double> e;
       for(auto i:live){
          double d=std::norm(w[i])*(i%h?2.:1.);
          sum+=d;vel+=(std::norm(u[i])+std::norm(v[i]))*(i%h?2.:1.);
          if((i%h ||ky[i]>0)&&inv[i]>0){
             double ph=6*std::atan2(ky[i],kx[i]);
             angx+=2*std::norm(w[i])*std::cos(ph);
             angy+=2*std::norm(w[i])*std::sin(ph);
             e.push_back(2*std::norm(w[i]));
          }
       }
       if(!std::isfinite(sum))return 3;
       std::partial_sort(e.begin(),e.begin()+3,e.end(),std::greater<double>());
       ord=(e[0]+e[1]+e[2])/sum;
       std::printf("%.3f %.7g %.7g %.6g %.6g %.6g ",t*dt,sum,vel,ord,e[2]/sum,std::hypot(angx,angy)/sum);
    }
    p=u;q=v;
    fftwf_execute_dft_c2r(backward,p.data(),x.data());
    fftwf_execute_dft_c2r(backward,q.data(),y.data());
    fftwf_execute_dft_c2r(backward,w.data(),z.data());
    std::fill(w.begin(),w.end(),C(0,0));
    if(t%save==0){
        double b=0,d=0;for(float h:z){b+=h*h*h;d+=h*h;}
        std::printf("%.6g",b*std::sqrt(N)/(d*std::sqrt(d)));
        for(int i=0;i<N;i++){
           float val=z[i];
           if(val*val<4*d/N)continue;
           int ix=i%n,iy=i/n;
           bool peak=true;
           for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++){
              if((k||j)&&val*(z[(iy+j+n)%n*n+(ix+k+n)%n]-val)>=0)peak=false;
           }
           if(peak){
              double m=z[i],s0=z[i-ix+(ix+n-1)%n],s1=z[i-ix+(ix+1)%n],s2=z[(i+N-n)%N],s3=z[(i+n)%N];
              double X=ix+.5*(s0-s1)/(s0+s1-2*m);
              double Y=iy+.5*(s2-s3)/(s2+s3-2*m);
              std::printf(" %+.4f %.5f %.5f",val,X/n,Y/n);
           }
        }
        std::puts("");
    }
    for(int i=0;i<N;i++){
        float r=-.01f*(x[i]*x[i]+y[i]*y[i]),xx=x[i];
        x[i]=r*xx+lambda*z[i]*y[i];
        y[i]=r*y[i]-lambda*z[i]*xx;
    }
    fftwf_execute_dft_r2c(forward,x.data(),p.data());
    fftwf_execute_dft_r2c(forward,y.data(),q.data());
    for(auto i:live){
       auto f=(kx[i]*p[i]+ky[i]*q[i])*inv[i];
       p[i]-=kx[i]*f;q[i]-=ky[i]*f;
       if(!t){p1[i]=p2[i]=p[i];q1[i]=q2[i]=q[i];}
       u[i]=g[i]*u[i]+c1[i]*p[i]+c2[i]*p1[i]+c3[i]*p2[i];
       v[i]=g[i]*v[i]+c1[i]*q[i]+c2[i]*q1[i]+c3[i]*q2[i];
       f=(kx[i]*u[i]+ky[i]*v[i])*inv[i];
       u[i]-=kx[i]*f;v[i]-=ky[i]*f;
    }
    for(int j=1;j<n/4;j++){u[m-j*h]=std::conj(u[j*h]); v[m-j*h]=std::conj(v[j*h]);}
    p2.swap(p1);p1.swap(p);q2.swap(q1);q1.swap(q);
 }
}
