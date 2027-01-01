// Reproduce with g++ -O2 -std=c++17 transient.cpp -o transient && ./transient
// Check the order-epsilon^2 transverse system, not a nonlinear simulation.
// Integrate b,E,j directly, with F0 scaled to 1 and A=k/g.
#include <array>
#include <cmath>
#include <cstdio>
#include <algorithm>
using V=std::array<double,12>;
V shift(V v,double h,const V& k){for(int i=0;i<12;i++) v[i]+=h*k[i]; return v;}
int main(){
  std::puts("g step peak/(52 A^2/e^2) max_abs_exit_ratio_error");
  for(double g:{.10,.05,.025,.0125}) for(double dt:{.04,.02}){
    const double k=g*g, A=k/g, w=std::sqrt(1+3*k*k-g*g/4);
    auto rhs=[&](double t,const V& v){
      double F=std::exp(-(k*k/g+g/2)*t)*(std::cos(w*t)+g/(2*w)*std::sin(w*t));
      double kap=k*.5*std::exp(-g*k*k*t);
      V z{};
      int j=0;
      for(int d:{1,-1,5,-5}){
        double p=d*k;
        z[j]=-p*v[j+1];
        z[j+1]=(p-kap)*v[j]-v[j+2]-F;
        z[j+2]=v[j+1]-g*v[j+2];
        j+=3;
      }
      return z;
    };
    V x{};
    double peak=0;
    int N=std::ceil(-40*std::log(g)/(dt*g));
    for(int i=0;i<N;i++){
      double t=i*dt;
      V a=rhs(t,x), b=rhs(t+dt/2,shift(x,dt/2,a));
      V c=rhs(t+dt/2,shift(x,dt/2,b)), e=rhs(t+dt,shift(x,dt,c));
      for(int j=0;j<12;j++) x[j]+=dt/6*(a[j]+2*b[j]+2*c[j]+e[j]);
      double power=0;
      for(int j=0;j<12;j+=3) power+=x[j]*x[j];
      peak=std::max(peak,power);
    }
    double u=g*k*k*N*dt, err=0;
    int j=0;
    for(int d:{1,-1,5,-5}){
      double G=std::exp(-d*d*u+d*.5*(1-std::exp(-u)));
      err=std::max(err,std::abs(x[j]/(d*g*g*g*A*G)-1));
      j+=3;
    }
    std::printf("%.4f %.3f %.9g %.9g\n",g,dt,peak*std::exp(2)/(52*A*A),err);
  }
}
