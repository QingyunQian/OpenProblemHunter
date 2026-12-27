#include <vector>
#include <cmath>
#include <iostream>
#include <random>
#include <algorithm>
#include <iomanip>
using namespace std;
using V=vector<double>;
int main() {
  mt19937_64 rng(584201);
  normal_distribution<double> gauss;
  uniform_real_distribution<double> uniform;
  cout<<setprecision(12);
  const int L=10;
  for(int n:{14,24})for(int d=0;d<18;d++){
    V J;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++)
      J.push_back(gauss(rng)*sqrt((i==k?1.0:i==j||j==k?3.0:6.0)/2)/n);
    auto E=[&](const V& x){
      double e=0;int pos=0;
      for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        double h=0;
        for(int k=j;k<n;k++)h+=J[pos++]*x[k];
        e+=x[i]*x[j]*h;
      }
      return e;
    };
    for(int run=0;run<2;run++){
      vector<V> X(L,V(n));
      V bet(L),eng(L),Y(n);
      auto norm=[&](V& y){
        double q=0;for(auto t:y)q+=t*t;
        for(auto& t:y)t*=sqrt(n/q);
      };
      for(int l=0;l<L;l++){
        bet[l]=2.5*pow(.18,l/9.);
        for(double& z:X[l])z=gauss(rng);
        norm(X[l]);eng[l]=E(X[l]);
      }
      for(int it=0;it<2400;it++){
        for(int l=0;l<L;l++){
          for(int mv=0;mv<8;mv++){
            double step=.72/sqrt(n*bet[l]);
            for(int k=0;k<n;k++)Y[k]=X[l][k]+step*gauss(rng);
            norm(Y);
            double f=E(Y);
            if(log(uniform(rng))<bet[l]*(eng[l]-f)){
              Y.swap(X[l]);eng[l]=f;
            }
          }
        }
        for(int l=it%2;l<L-1;l+=2){
          if(log(uniform(rng))<(bet[l]-bet[l+1])*(eng[l]-eng[l+1])){
            X[l].swap(X[l+1]);swap(eng[l],eng[l+1]);
          }
        }
        if(it>=800 && it%4==0){
          cout<<n<<" "<<d<<" "<<run<<" "<<eng[0]/n;
          for(double z:X[0])cout<<" "<<z;
          cout<<"\n";
        }
      }
    }
  }
}
