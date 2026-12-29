// SPDX-License-Identifier: Apache-2.0
// Dealiased polar Stokes flow. K, mobility, viscosity and bulk constants are unity.
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include <random>
#include <algorithm>
using C=std::complex<float>;
using R=std::vector<float>;
using F=std::vector<C>;
extern "C" {
void *fftwf_plan_dft_r2c_2d(int,int,float*,C*,unsigned);
void *fftwf_plan_dft_c2r_2d(int,int,C*,float*,unsigned);
void fftwf_execute_dft_r2c(void*,float*,C*);
void fftwf_execute_dft_c2r(void*,C*,float*);
}
int main(int argc,char**argv){
 if(argc!=8)return 2;
 int n=atoi(argv[1]),seed=atoi(argv[2]);
 float L=atof(argv[3]),z=atof(argv[4]),dt=atof(argv[5]),end=atof(argv[6]),step=atof(argv[7]);
 const float align=.4f;
 int N=n*n,h=n/2+1,M=h*n;
 int stride=std::lround(step/dt),finish=std::lround(end/dt);
 R x(N),y(N),xx(N),xy(N),yx(N),yy(N),hx(N),hy(N),u(N),v(N),A(N),B(N),O(N);
 F a(M),b(M),p(M),q(M),r(M),w(M),t(M),g(M),j(M);
 R k(M),l(M),k2(M),D(M),E(M);
 std::vector<int> live;
 for(int i=0;i<M;i++){
    int ix=i%h,iy=i/h; if(iy>n/2)iy-=n;
    if(ix*ix+iy*iy>=n*n/16)continue;
    live.push_back(i);
    k[i]=ix*2*M_PI/L;l[i]=iy*2*M_PI/L;
    k2[i]=k[i]*k[i]+l[i]*l[i];
    D[i]=k2[i]?1/k2[i]:0;
    E[i]=std::exp(-dt*k2[i]);
 }
 void* forward=fftwf_plan_dft_r2c_2d(n,n,x.data(),p.data(),66);
 void* backward=fftwf_plan_dft_c2r_2d(n,n,p.data(),x.data(),66);
 auto fft=[&](R& f,F& o){
     fftwf_execute_dft_r2c(forward,f.data(),o.data());
     for(int i:live)o[i]*=1.f/N;
 };
 auto inv=[&](R& f,auto fun){
    std::fill(t.begin(),t.end(),C());
    for(int i:live)t[i]=fun(i);
    fftwf_execute_dft_c2r(backward,t.data(),f.data());
 };
 std::mt19937 rng(seed);std::normal_distribution<float> norm;
 for(int i=0;i<N;i++){x[i]=.8f+.25f*norm(rng);y[i]=.25f*norm(rng);}
 fft(x,a);fft(y,b);
 C I(0,1);
 for(int it=0;it<=finish;it++){
   inv(x,[&](int i){return a[i];});inv(y,[&](int i){return b[i];});
   if(it%stride==0){
      double en=0;int pos=0,neg=0;
      auto cross=[&](int i,int j){return ((y[i]>0)!=(y[j]>0)) && (x[i]*y[j]-x[j]*y[i])*(y[j]-y[i])>0 ? (y[j]>0?1:-1) : 0;};
      for(int i=0;i<N;i++){
          int u=i-i%n+(i+1)%n,v=(i+n)%N,w=(u+n)%N;
          int m=cross(i,u)+cross(u,w)+cross(w,v)+cross(v,i);
          pos+=(m==1);neg+=(m==-1);en+=x[i]*x[i]+y[i]*y[i];
      }
      if(!std::isfinite(en)||pos!=neg)return 3;
      fprintf(stderr,"%.6f %.7g %d\n",it*dt,en/N,pos);
      for(auto f:{&a,&b})for(int i:live)fwrite(&(*f)[i],sizeof(C),1,stdout);
   }
   if(it==finish)break;
   inv(xx,[&](int i){return I*k[i]*a[i];});inv(xy,[&](int i){return I*l[i]*a[i];});
   inv(yx,[&](int i){return I*k[i]*b[i];});inv(yy,[&](int i){return I*l[i]*b[i];});
   for(int i=0;i<N;i++){
      float m=1-x[i]*x[i]-y[i]*y[i];hx[i]=x[i]*m;hy[i]=y[i]*m;
   }
   fft(hx,p);fft(hy,q);
   inv(hx,[&](int i){return p[i]-k2[i]*a[i];});inv(hy,[&](int i){return q[i]-k2[i]*b[i];});
   for(int i=0;i<N;i++){
      A[i]=-.5f*(xx[i]*xx[i]+yx[i]*yx[i]-xy[i]*xy[i]-yy[i]*yy[i]+align*(x[i]*hx[i]-y[i]*hy[i])+z*(x[i]*x[i]-y[i]*y[i]));
      B[i]=-xx[i]*xy[i]-yx[i]*yy[i]-.5f*align*(x[i]*hy[i]+y[i]*hx[i])-z*x[i]*y[i];
      O[i]=.5f*(x[i]*hy[i]-y[i]*hx[i]);
   }
   fft(A,p);fft(B,q);fft(O,r);
   for(int i:live)w[i]=((k[i]*k[i]-l[i]*l[i])*q[i]-2*k[i]*l[i]*p[i]-k2[i]*r[i])*D[i];
   inv(u,[&](int i){return -I*l[i]*D[i]*w[i];});inv(v,[&](int i){return I*k[i]*D[i]*w[i];});
   inv(A,[&](int i){return k[i]*l[i]*D[i]*w[i];});
   inv(B,[&](int i){return .5f*(l[i]*l[i]-k[i]*k[i])*D[i]*w[i];});
   inv(O,[&](int i){return .5f*w[i];});
   for(int i=0;i<N;i++){
      float m=1-x[i]*x[i]-y[i]*y[i];
      hx[i]=(m+align*A[i])*x[i]+(O[i]+align*B[i])*y[i]-u[i]*xx[i]-v[i]*xy[i];
      hy[i]=(m-align*A[i])*y[i]+(-O[i]+align*B[i])*x[i]-u[i]*yx[i]-v[i]*yy[i];
   }
   fft(hx,p);fft(hy,q);
   if(!it){g=p;j=q;}
   for(int i:live){
       a[i]=E[i]*(a[i]+dt*(1.5f*p[i]-.5f*E[i]*g[i]));
       b[i]=E[i]*(b[i]+dt*(1.5f*q[i]-.5f*E[i]*j[i]));
   }
   for(int i=h;i<M/4;i+=h){a[M-i]=std::conj(a[i]);b[M-i]=std::conj(b[i]);}
   p.swap(g);q.swap(j);
 }
}
