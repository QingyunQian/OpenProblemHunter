// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <cassert>
#include <complex>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
using Z=std::complex<double>;
const Z I(0.,1.);
std::mt19937_64 rng(172021);
double U(){return std::generate_canonical<double,53>(rng);}
int m;
Z a[10];
Z Poly(Z z){
  Z p=a[m];
  for(int i=m-1;i>=0;i--) p=p*z+a[i];
  return p;
}
Z velocity(Z z,double* shortest=nullptr){
  Z p=a[m],g=0.;
  for(int i=m-1;i>=0;i--){g=g*z+p;p=p*z+a[i];}
  Z s=g/p;
  if(shortest)*shortest=1./(1.+norm(s));
  return I*(conj(s)-z);
}
Z initial(){
  for(;;){
    int j=int(U()*(m+1));
    double x=0.;
    for(int k=0;k<=j;k++)x-=std::log(U());
    Z z=std::polar(std::sqrt(x),2*std::acos(-1.)*U());
    if(real(z)<=0.)continue;
    double env=0.;
    for(int k=m;k>=0;k--)env=env*x+norm(a[k]);
    // Equal amplitudes across all modes in this experiment.
    if(U()*(m+1)*env<norm(Poly(z)))return z;
  }
}
int main(){
  int N,K; double dt;
  while(std::cin>>m>>N>>K>>dt){
    for(int j=0;j<=m;j++){
      double x,y;std::cin>>x>>y;a[j]={x,y};
    }
    std::vector<Z> start;
    for(int j=0;j<N;j++)start.push_back(initial());
    for(double accuracy:{.04,.02}){
      std::vector<int> count(K);
      double drift=0.;
      for(Z z:start){
        double u0=std::log(norm(Poly(z)))-norm(z);
        for(int k=0;k<K;k++){
          double remain=dt;
          while(remain>1.e-13){
            double scale;
            Z f=velocity(z,&scale);
            double h=std::min(remain,accuracy*scale);
            Z b=velocity(z+(.5*h)*f),c=velocity(z+(.5*h)*b),d=velocity(z+h*c);
            z+=(h/6.)*(f+2.*(b+c)+d);
            remain-=h;
          }
          double cur=std::log(norm(Poly(z)))-norm(z);
          assert(std::isfinite(cur));
          drift=std::max(drift,std::abs(cur-u0));
          if(real(z*std::polar(1.,dt*(k+1)))<0)count[k]++;
        }
      }
      std::cout<<drift;
      for(auto n:count)std::cout<<" "<<n;
      std::cout<<"\n"<<std::flush;
    }
  }
}
