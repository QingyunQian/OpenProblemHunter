// SPDX-License-Identifier: Apache-2.0
#include <cstdlib>
#include <random>
#include <vector>
#include <cmath>
#include <cstdio>
#include <algorithm>
struct Z{
 float x,y;
 Z operator+(Z b) const {return {x+b.x,y+b.y};}
 Z operator-(Z b) const {return {x-b.x,y-b.y};}
 Z operator*(Z b) const {return {x*b.x-y*b.y,x*b.y+y*b.x};}
 Z operator*(float b) const {return {x*b,y*b};}
 Z C() const {return {x,-y};}
 float sq() const {return x*x+y*y;}
};
using V=std::vector<Z>;
void halo(V& p,int N) {
 int M=N+2;
 for(int i=1;i<=N;i++){
  p[M*i]=p[M*i+N];p[M*i+N+1]=p[M*i+1];
  p[i]=p[M*N+i];p[M*(N+1)+i]=p[M+i];
 }
}
void loop(int N,int seed,float coupling,float noise,float vel,float dt,float dx,int total,float self){
 int M=N+2,n=M*M;
 V p(n),q(n),h(n),pp(n),hh(n);
 std::mt19937 gen(seed);
 std::uniform_real_distribution<float> dis(-3.14159265f,3.14159265f);
 std::normal_distribution<float> kick;
 for(int y=1;y<=N;y++)for(int x=1;x<=N;x++){
    float a=dis(gen); int i=y*M+x;
    p[i]={std::cos(a),std::sin(a)};a=dis(gen);h[i]={std::cos(a),std::sin(a)};
 }
 int sub=std::lround(1/dt);
 for(int t=1;t<=total*sub;t++){
  halo(p,N);halo(h,N);
  for(int i=0;i<n;i++)q[i]=p[i]*p[i];
  for(int y=1;y<=N;y++){
   for(int x=1;x<=N;x++){
    int i=y*M+x;
    auto lap=[&](const V& a){return (a[i-1]+a[i+1]+a[i-M]+a[i+M]-a[i]*4)*(1/(dx*dx));};
    auto adv=[&](const V& a){return ((a[i+1]-a[i-1])*p[i].x+(a[i+M]-a[i-M])*p[i].y)*(vel/(2*dx));};
    Z v=p[i],u=h[i],d=q[i]*q[i]-u;
    pp[i]=v+(v*(1-v.sq())+lap(p)*.30f+v.C()*lap(q)-adv(p)-(q[i]*v).C()*d*coupling)*dt;
    hh[i]=u+(lap(h)*.60f+d*.75f+u*(self*(1-u.sq()))-adv(h)*.5f)*dt;
   }
  }
  p.swap(pp);h.swap(hh);
  if(t%sub==0 && noise>0)for(int y=1;y<=N;y++)for(int x=1;x<=N;x++){
    int i=y*M+x;
    p[i]=p[i]+Z{noise*kick(gen),noise*kick(gen)};
  }
  if(t%sub==0 && (t/sub==40||t/sub==80||t/sub==160||t/sub==240||t/sub==320||t/sub==400||t/sub==480||t/sub==640)){
    for(auto *a:{&p,&h}) for(int y=1;y<=N;y++)std::fwrite(a->data()+y*M+1,sizeof(Z),N,stdout);
    std::fflush(stdout);
  }
 }
}
int main(int n,char **v){
 loop(atoi(v[1]),atoi(v[2]),atof(v[3]),atof(v[4]),atof(v[5]),atof(v[6]),atof(v[7]),atoi(v[8]),atof(v[9]));
}
