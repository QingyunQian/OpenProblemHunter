// SPDX-License-Identifier: Apache-2.0
// g++ -std=c++17 -O3 -march=native -fno-math-errno ensemble.cpp -o ensemble -l:libfftw3f.so.3
#include <complex>
#include <array>
#include <vector>
#include <string>
#include <fstream>
#include <iostream>
#include <random>
#include <cmath>
using namespace std;
using C=complex<float>;
extern "C" {
typedef struct fftwf_plan_s *fftwf_plan;
fftwf_plan fftwf_plan_dft_r2c_3d(int,int,int,float*,C*,unsigned);
fftwf_plan fftwf_plan_dft_c2r_3d(int,int,int,C*,float*,unsigned);
void fftwf_execute_dft_r2c(fftwf_plan,float*,C*);
void fftwf_execute_dft_c2r(fftwf_plan,C*,float*);
}
constexpr int n=48,N=n*n*n,P=n*n*(n/2+1),K=(n-1)/3;
using V=array<C,3>;
using Field=vector<V>;
struct Mode{array<float,3> k; int j;float m,w;};
vector<Mode> modes;
vector<int> forced;
using R=vector<float>;
using F=vector<C>;
R u[3],w[3]; F tmp;
fftwf_plan fr,rf;
constexpr float nu=.0105f,eps=.10f;
float dt=.027f;
void setup(){
 for(int i=0;i<3;++i){u[i].resize(N);w[i].resize(N);}
 tmp.resize(P);
 fr=fftwf_plan_dft_c2r_3d(n,n,n,tmp.data(),u[0].data(),64);
 rf=fftwf_plan_dft_r2c_3d(n,n,n,u[0].data(),tmp.data(),64);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<=n/2;k++){
   int x=i<=n/2?i:i-n,y=j<=n/2?j:j-n;
   int m=x*x+y*y+k*k;if(m==0||m>K*K)continue;
   if(m<=4)forced.push_back(modes.size());
   modes.push_back({{float(x),float(y),float(k)},(i*n+j)*(n/2+1)+k,float(m),k?2.f:1.f});
 }
}
void project(V &v, Mode a){
 C d=(a.k[0]*v[0]+a.k[1]*v[1]+a.k[2]*v[2])/a.m;
 for(int i=0;i<3;i++)v[i]-=a.k[i]*d;
}
double amp2(const V &v){return norm(v[0])+norm(v[1])+norm(v[2]);}
double energy(const Field& v){
 double s=0;for(int j=0;j<(int)v.size();++j)s+=amp2(v[j])*modes[j].w;return s/2;
}
void randomize(Field&v,int seed,double E,bool high){
 mt19937 rng(seed);normal_distribution<float> G;
 for(int i=0;i<3;i++){
   for(auto &x:u[i])x=G(rng);
   fftwf_execute_dft_r2c(rf,u[i].data(),tmp.data());
   for(int j=0;j<(int)v.size();j++)v[j][i]=tmp[modes[j].j];
 }
 for(int j=0;j<(int)v.size();j++){
    auto a=modes[j];project(v[j],a);
    for(C &z:v[j]) z*=(high?float(a.m>=.64f*K*K):expf(-a.m/9.f));
 }
 float scale=sqrt(E/energy(v));for(auto &a:v)for(auto &z:a)z*=scale;
}
void physical(const Field&v,bool curl=true){
 for(int i=0;i<3;i++){
   fill(tmp.begin(),tmp.end(),C(0));
   for(int j=0;j<(int)v.size();j++)tmp[modes[j].j]=v[j][i];
   fftwf_execute_dft_c2r(fr,tmp.data(),u[i].data());
   if(!curl)continue;
   fill(tmp.begin(),tmp.end(),C(0));int b=(i+1)%3,c=(i+2)%3;
   for(int j=0;j<(int)v.size();j++){
     auto a=modes[j];tmp[a.j]=C(0,1)*(a.k[b]*v[j][c]-a.k[c]*v[j][b]);
   }
   fftwf_execute_dft_c2r(fr,tmp.data(),w[i].data());
 }
}
void rhs(const Field&v,Field&d,Field&forcing,bool ref){
 physical(v);
 for(int i=0;i<3;i++){
   int b=(i+1)%3,c=(i+2)%3;
   // Reuse separate output buffer to keep velocity and vorticity intact.
   static R cross(N);
   for(int p=0;p<N;p++)cross[p]=u[b][p]*w[c][p]-u[c][p]*w[b][p];
   fftwf_execute_dft_r2c(rf,cross.data(),tmp.data());
   for(int j=0;j<(int)v.size();j++)d[j][i]=tmp[modes[j].j]*(1.f/N);
 }
 for(int j=0;j<(int)v.size();j++){
   project(d[j],modes[j]);for(int i=0;i<3;i++)d[j][i]-=nu*modes[j].m*v[j][i];
 }
 if(ref){
    double e=0;for(int j:forced)e+=modes[j].w*amp2(v[j]);
    for(int l=0;l<(int)forced.size();l++)
      for(int i=0;i<3;i++)forcing[l][i]=float(eps/e)*v[forced[l]][i];
 }
 for(int l=0;l<(int)forced.size();l++)
    for(int i=0;i<3;i++)d[forced[l]][i]+=forcing[l][i];
}
void advance(Field&v, Field *forcing,bool ref){
 static Field t(v.size()),d(v.size()); t=v;
 for(int s=0;s<3;s++){
   rhs(t,d,forcing[s],ref);
   const float a=s==0?1.f:s==1?.25f:2.f/3;
   for(int j=0;j<(int)v.size();j++){
     for(int i=0;i<3;i++)t[j][i]=v[j][i]+a*((t[j][i]-v[j][i])+dt*d[j][i]);
     project(t[j],modes[j]);
   }
 }
 v.swap(t);
}
int main(int argc,char**argv){
 // ensemble size, number of output intervals, time refinement factor, burn-in intervals
 int L=argc>1?stoi(argv[1]):32,B=argc>2?stoi(argv[2]):12,
     factor=argc>3?stoi(argv[3]):1,A=argc>4?stoi(argv[4]):14;
 setup();dt/=factor;
 int steps=60*factor; Field base(modes.size()),v(modes.size());
 randomize(base,2458289,.46,false);
 vector<Field> force(3*B*steps,Field(forced.size()));
 for(int t=-A*steps;t<0;t++){
   advance(base,force.data(),true);
   if((t+1)%steps==0)cerr<<"spinup "<<(t+1)/steps<<" "<<energy(base)<<endl;
 }
 ofstream info("diagnostics.txt");
 for(int member=0;member<=L;member++){
   if(!member)v=base;
   else{
     randomize(v,13918+member,energy(base)*.035*.035,true);
     for(int j=0;j<(int)v.size();j++)for(int i=0;i<3;i++)v[j][i]+=base[j][i];
   }
   for(int t=0;t<=B*steps;t++){
     if(t%steps==0){
       double e=energy(v);if(!isfinite(e)||e>10) return 2;
       physical(v,false);
       ofstream f("snap_"+to_string(t/steps)+"_"+to_string(member)+".bin",ios::binary);
       for(int i=0;i<3;i++)f.write((char*)u[i].data(),N*sizeof(float));
       if(!f)return 3;
       double dis=0;for(int j=0;j<(int)v.size();j++)dis+=nu*modes[j].w*modes[j].m*amp2(v[j]);
       info<<member<<" "<<t/steps<<" "<<e<<" "<<dis<<endl;
     }
     if(t<B*steps)advance(v,force.data()+t*3,member==0);
   }
   cerr<<"done "<<member<<" energy "<<energy(v)<<endl;
 }
}
