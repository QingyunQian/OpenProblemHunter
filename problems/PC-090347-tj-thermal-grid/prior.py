#!/usr/bin/env python3
"""PC-90347. Quick mode checks the archived trace sums and interpolation
certificate in Python, assuming the spectral residual tests of the run.
With --recompute, rebuild every input sum and run the spectral checks too
(macOS 15+ with clang++ and Accelerate). --json prints a checker input.
No downloads. Example: python3 -IS -W error verify_all.py
"""

import functools
import json
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def check(condition, message):
    if not condition:
        raise ValueError(message)


# Source of the single-threaded spectral replay.
ENGINE = r"""
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstdio>
#include <map>
#include <set>
#include <vector>
#include <string>
#include <numeric>
#include <stdexcept>
using namespace std;
using V=vector<double>;
using P=pair<int,int>;
using C=complex<double>;
void ck(bool v){if(!v) throw runtime_error("failed numerical or structural check");}
int N;
int pc(int x){return __builtin_popcount(x);}
using Perm=vector<int>;
int applybits(const Perm& a,int x){
 int y=0; for(;x;x&=x-1)y|=1<<a[__builtin_ctz(x)]; return y;
}
vector<P> site;
map<P,int> ix;
vector<Perm> tr,hop;
vector<P> bond;
vector<int> nn;
Perm inv,reflection;
P add(P x,P y){return {(x.first+y.first+N)%N,(x.second+y.second+N)%N};}
P neg(P x){return add({-x.first,-x.second},{0,0});}
void init(int n){
 N=n;int a=0,b=0;
 switch(n){case 8:a=2;b=2;break;case 10:a=3;b=1;break;case 16:a=4;break;case 18:a=3;b=3;break;default:ck(false);}
 P ex={a,b},ey={(N-b)%N,a};
 auto insertSite=[](P x){if(!ix.count(x)){ix[x]=site.size();site.push_back(x);}};
 insertSite({0,0}); for(int i=0;i<(int)site.size();i++){insertSite(add(site[i],ex));insertSite(add(site[i],ey));}
 ck((int)site.size()==N);
 for(P s:site){
   Perm u;for(P t:site)u.push_back(ix.at(add(s,t)));tr.push_back(u);inv.push_back(ix.at(neg(s)));
 }
 for(P d:{ex,ey,neg(ex),neg(ey)}){
   int j=ix.at(d);nn.push_back(j);Perm p(N);
   for(int i=1;i<N;i++)p[i]=tr[inv[j]][i==j?0:i];
   hop.push_back(p);
   if(nn.size()<=2)for(int i=0;i<N;i++)bond.push_back({i,tr[j][i]});
 }
 ck(set<int>(nn.begin(),nn.end()).size()==4 && bond.size()==2u*N);
}
void mirror(int m){ // 0: identity, 1: y -> -y, 2: x <-> y
 reflection.assign(N,-1);reflection[0]=0;
 for(int i=0;i<N;i++)for(int d=0;d<4;d++){
   int j=tr[nn[d]][i],t=tr[nn[m==1?(4-d)%4:m==2?d^1:d]][reflection[i]];
   ck(reflection[j]<0||reflection[j]==t);reflection[j]=t;
 }
}
C phase(int k){
 k=(k%N+N)%N; if(2*k%N==0)return {k?-1.:1.,0};
 if(4*k%N==0)return {0,k<N/2?1.:-1.};
 if(6*k%N==0)return {3*k%N==0?-.5:.5,(k<N/2?1:-1)*sqrt(.75)};
 return polar(1.,(2*acos(-1.)/N)*k);
}
struct Mat{
 int r=0,c=0;
 V a;
 Mat(){}
 Mat(int r,int c):r(r),c(c),a(size_t(r)*c){}
 double& operator()(int i,int j){return a[size_t(i)*c+j];}
};
void gem(Mat& a,Mat& b,Mat& d,bool transpose=false){
 int m=transpose?a.c:a.r, k=transpose?a.r:a.c;
 ck(m==d.r&&k==b.r&&b.c==d.c);
 if(k&&m&&b.c)cblas_dgemm(CblasRowMajor,transpose?CblasTrans:CblasNoTrans,CblasNoTrans,m,b.c,k,1.,a.a.data(),a.c,b.a.data(),b.c,0.,d.a.data(),d.c);
}
double sq(double x){return x*x;}
V diag(Mat& H,bool test){
 int n=H.r;ck(n==H.c&&n>0&&n<=6600);
 V d(n); int e,l=2*n*n+10*n+100,li=6*n+50;
 Mat U;if(test)U=H;
 {V w(l);vector<int> iw(li);
 dsyevd_(test?"V":"N","U",&n,(test?U:H).a.data(),&n,d.data(),w.data(),&l,iw.data(),&li,&e);ck(!e);}
 if(test){
   Mat R(n,n);double a=0,b=0,h=0;
   gem(U,H,R);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     a+=sq(R(i,j)-d[i]*U(i,j));h+=sq(H(i,j));
   }
   gem(U,U,R,true);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)b+=sq(R(i,j)-(i==j));
   ck(a<1e-20&&b<1e-20&&h<169*n);
 }
 return d;
}
struct Q{
 struct Row{int x,num;};
 vector<Row> rows; vector<int> pos;
 Q(int f,int l,int invsign):pos(1<<N){
   for(int x=0;x<(1<<N);x+=2)if(pc(x)==f){
     int y=applybits(inv,x), z=applybits(reflection,x),w=applybits(reflection,y);
     if(x>min(y,min(z,w))||(x==y&&invsign==-1)||(x==z&&l==-1)||(x==w&&l!=invsign))continue;
     int i=1+rows.size();
     rows.push_back({x,4/(1+(x==y)+(x==z)+(x==w))});
     pos[x]=i;pos[y]=invsign*i;pos[z]=l*i;pos[w]=invsign*l*i;
   }
 }
 int size()const{return rows.size();}
};
// Each local spin multiplet has a character under mirror and inversion.
struct Local{
 int b,l,s;
 double u[16]={};
};
struct Orbit{
 Perm ids;
 vector<Local> states;
 int mask(int x)const{int u=0;for(int i=0;i<(int)ids.size();i++)u|=((x>>ids[i])&1)<<i;return u;}
 void put(int b,vector<int> top){
   int n=ids.size(),D=1<<n;
   Local t{b,0,0};
   for(int i=0;i<D;i++)if(top[i]){
     int x=0;for(int j=0;j<n;j++)if((i>>j)&1)x|=1<<ids[j];
     t.l=top[mask(applybits(reflection,x))]/top[i];
     t.s=top[mask(applybits(inv,x))]/top[i];break;
   }
   ck(abs(t.l)==1&&abs(t.s)==1);
   for(int j=0;j<=b;j++){
     int norm=0;for(int v:top)norm+=v*v;ck(norm>0);
     vector<int> next(D);
     for(int i=0;i<D;i++)if(top[i]){
       ck(pc(i)==(n-b)/2+j);
       t.u[i]=top[i]/sqrt(double(norm));
       for(int k=0;k<n;k++)if(!((i>>k)&1))next[i|(1<<k)]+=top[i];
     }
     top.swap(next);
   }
   states.push_back(t);
 }
 Orbit(Perm p):ids(p){
   int n=p.size();vector<int> u(1<<n);u[0]=1;put(n,u);
   if(n==2)put(0,{0,1,-1,0});
   if(n==4){
     for(int j=1;j<=3;j++){
       vector<int> w(16);
       for(int i=0;i<4;i++)w[1<<i]=1-2*(pc(i&j)%2);
       put(2,w);
     }
     vector<int> u(16),v(16);
     u[3]=u[12]=2;u[5]=u[10]=u[6]=u[9]=-1;
     v[5]=v[10]=1;v[6]=v[9]=-1;
     put(0,u);put(0,v);
   }
 }
};
using Int=__int128;
long long fac[19];
long long bin(int n,int k){return k<0||k>n?0:fac[n]/fac[k]/fac[n-k];}
double cg[18][5][5][18][5];
void initcg(){
 fac[0]=1;for(int i=1;i<=17;i++)fac[i]=fac[i-1]*i;
 for(int a=0;a<=17;a++)for(int b=0;b<=min(17-a,4);b++)
 for(int t=0;t<=min(a,b);t++)for(int r=0;r<=a+b-2*t;r++){
   Int z[5]={},norm=0;
   for(int q=0;q<=b;q++){
     int p=r+t-q;if(p<0||p>a)continue;
     long long v=0;
     for(int i=0;i<=t;i++)v+=(1-2*(i%2))*bin(t,i)*bin(a-t,p-i)*bin(b-t,q-t+i);
     Int m=Int(v)*v*fac[p]*fac[a-p]*fac[q]*fac[b-q];norm+=m;
     z[q]=v<0?-m:m;
   }
   ck(norm>0);
   for(int q=0;q<=b;q++)if(z[q]){
     int p=r+t-q; double d=double(z[q])/double(norm);
     cg[a][b][t][p][q]=copysign(sqrt(abs(d)),d);
   }
 }
}
struct Tree{
 vector<Orbit> o;
 struct Step{int a,k,t;};
 vector<Step> path;
 vector<vector<Step>> paths[2];
 int S,L;
 void rec(int j,int a,int l,int s,int n){
   if(abs(S-a)>n)return;
   if(j==(int)o.size()){
     if(l==L)paths[s<0].push_back(path);
     return;
   }
   for(int i=0;i<(int)o[j].states.size();i++){
     auto& w=o[j].states[i];
     for(int t=0;t<=min(a,w.b);t++){
       path.push_back({a,i,t});rec(j+1,a+w.b-2*t,l*w.l,s*w.s,n-o[j].ids.size());path.pop_back();
     }
   }
 }
 Tree(int f,int l):S(N-1-2*f),L(l){
   set<int> seen;
   for(int i=1;i<N;i++)if(!seen.count(i)){
     set<int> p{i,inv[i],reflection[i],inv[reflection[i]]};
     seen.insert(p.begin(),p.end());o.emplace_back(Perm(p.begin(),p.end()));
   }
   rec(0,0,1,1,N-1);
 }
 Mat matrix(Q& basis,int sign){
   int n=basis.size(),k=paths[sign].size(),h=o.size();
   Mat U(n,k);
   struct Entry{int mask,p;};
   vector<Entry> xs(n*h);
   for(int i=0;i<n;i++){
     int x=basis.rows[i].x,d=0;
     for(int j=0;j<h;j++){int y=o[j].mask(x);xs[i*h+j]={y,d};d+=pc(y);}
   }
   vector<array<double,18*16>> weights(h);
   for(int col=0;col<k;col++){
     int prior=0;
     for(int j=0;j<h;j++){
       auto [a,id,t]=paths[sign][col][j];auto& w=o[j].states[id];
       int m=o[j].ids.size();
       for(int y=0;y<(1<<m);y++){
         int q=pc(y)-(m-w.b)/2;
         for(int d=0;d<=prior;d++){
           int p=d-(prior-a)/2;
           weights[j][y*18+d]=(w.u[y]!=0&&0<=p&&p<=a)?w.u[y]*cg[a][w.b][t][p][q]:0;
         }
       }
       prior+=m;
     }
     double sum=0;
     for(int i=0;i<n;i++){
       double v=sqrt(double(basis.rows[i].num));
       for(int j=0;j<h&&v!=0;j++){auto t=xs[i*h+j];v*=weights[j][t.mask*18+t.p];}
       U(i,col)=v;sum+=v*v;
     }
     ck(abs(sum-1)<1e-10);
   }
   return U;
 }
};
struct Mom{int x,y,mult;};
struct Block{
 Q q[2];
 Mat u[2];
 int d[2];
 bool spin,mod;
 Block(int f,int l,bool su,bool modified):q{Q(f,l,1),Q(f,l,-1)},spin(su),mod(modified){
   if(spin){
     Tree tree(f,l);
     for(int i=0;i<2;i++){u[i]=tree.matrix(q[i],i);d[i]=u[i].c;}
   }else for(int i=0;i<2;i++)d[i]=q[i].size();
 }
 // Shift exchange by (N-2)/2.  Project the lower triangle.
 Mat build(bool ex,Mom k){
   Mat m(d[0]+d[1],d[0]+d[1]);
   for(int a=0;a<2;a++)for(int b=0;b<=a;b++){
     if(!d[a]||!d[b]||(ex&&a!=b))continue;
     Mat result;
     Mat B(q[a].size(),d[b]);
     for(int i=0;i<q[a].size();i++){
       int x=q[a].rows[i].x;
       auto addEntry=[&](int y,double v){
         int col=q[b].pos[y]; if(!col||v==0)return;
         int j=abs(col)-1;
         v*=copysign(sqrt(double(q[a].rows[i].num)/q[b].rows[j].num),double(col));
         if(spin){
           double* out=&B(i,0);const double* in=&u[b](j,0);
           for(int l=0;l<d[b];l++)out[l]+=v*in[l];
         }else B(i,j)+=v;
       };
       if(ex){
         int e=N-2;
         for(auto [r,t]:bond)if(r&&t&&(((x>>r)^(x>>t))&1)){
           e--;addEntry(x^(1<<r)^(1<<t),.5);
         }
         addEntry(x,.5*e);
       }else{
         int t[4]={k.x,k.y,-k.x,-k.y};
         for(int r=0;r<4;r++){
           C z=phase(t[r]);double v=(a==b?-z.real():z.imag());
           if(mod&&(x&(1<<nn[r])))v=-v;
           addEntry(applybits(hop[r],x),v);
         }
       }
     }
     if(spin){result=Mat(d[a],d[b]);gem(u[a],B,result,true);}else result=std::move(B);
     int r=a*d[0],s=b*d[0];
     for(int i=0;i<d[a];i++)for(int j=0;j<d[b]&&(a!=b||j<=i);j++){
       if(a==b)ck(abs(result(i,j)-result(j,i))<1e-10);
       m(r+i,s+j)=m(s+j,r+i)=result(i,j);
     }
   }
   return m;
 }
};
double part(const V& d,double factor=1.){
 double z=0;for(double e:d)z+=exp(-5*factor*e);
 ck(z>0&&isfinite(z));return z;
}
void hole(int f,int mir,vector<Mom> ks,bool spin,bool mod,const V& js,bool test){
 mirror(mir);
 int dim=0;
 for(int l:{1,-1}){
   if(!mir&&l==-1)continue;
   Block B(f,l,spin,mod);
   int n=B.d[0]+B.d[1];dim+=n;
   if(!n)continue;
   if(spin&&N==18)ck(n<=3600&&B.q[0].size()<=6600&&B.q[1].size()<=6600);
   Mat E=B.build(true,{0,0,0});
   Mat T;
   for(int v=0;v<(int)ks.size();v++){
     auto k=ks[v];
     if(!v||!spin||N!=18)T=B.build(false,k);
     else ck(v==1&&(k.x-ks[0].x)==N/2&&(k.y-ks[0].y)==N/2);
     for(double j:js){
       Mat H(n,n);
       for(int i=0;i<n*n;i++)H.a[i]=j*E.a[i]+(v&&spin&&N==18?-1:1)*T.a[i];
       V vals;
       if((2*k.x)%N==0&&(2*k.y)%N==0){
         for(int a=0;a<2;a++)if(B.d[a]){
           Mat sub(B.d[a],B.d[a]);int off=a*B.d[0];
           for(int r=0;r<sub.r;r++)for(int c=0;c<sub.r;c++)sub(r,c)=H(off+r,off+c);
           auto more=diag(sub,test);vals.insert(vals.end(),more.begin(),more.end());
         }
       }else vals=diag(H,test);
       printf("H %d %d %d %d %d %d %d %d %d %d %.9f %.16e\n",N,int(mod),f,mir,l,k.x,k.y,k.mult,n,int(spin),j,part(vals));fflush(stdout);
     }
   }
 }
 ck(dim==bin(N-1,f)-(spin?bin(N-1,f-1):0));
}
vector<pair<int,vector<Mom>>> classes(){
 if(N==18)return {{1,{{6,0,4},{15,9,4}}},{2,{{3,3,4},{12,12,4}}},{1,{{0,0,1},{9,9,1}}}};
 if(N==16)return {{1,{{4,0,4},{4,8,4},{8,0,2},{0,0,1},{8,8,1}}},{2,{{4,4,4}}}};
 if(N==8)return {{1,{{0,0,1},{4,4,1},{4,0,2}}},{2,{{2,2,4}}}};
 if(N==10)return {{0,{{0,0,1},{5,5,1},{3,9,4},{8,4,4}}}};
 throw runtime_error("size");
}
void run(int f,bool mod,const V& js,bool test,bool spin){
 int v=0;
 for(auto& kv:classes()){
   for(auto k:kv.second)v+=k.mult;
   hole(f,kv.first,kv.second,spin,mod,js,test);
 }
 ck(v==N);
}
void parent(int f,const V& js);
int main(int argc,char**argv){
 ck(BLASSetThreading(BLAS_THREADING_SINGLE_THREADED)==0);
 ck(argc>=6);
 init(atoi(argv[1]));initcg();
 int model=atoi(argv[2]),stop=atoi(argv[3]),lo=atoi(argv[4]);
 V js;for(int i=5;i<argc;i++)js.push_back(atof(argv[i]));
 for(int f=stop;f>=lo;--f){
   if(model==2)parent(f,js);
   else run(f,model==1,js,model==0&&N==18,model==0);
 }
}
using Z=vector<C>;
V hermitian(Z& h,int n,bool test){
 ck(n>0&&n<1500);
 V d(n);Z u=h;
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
   ck(abs(h[i*n+j]-conj(h[j*n+i]))<1.e-10);
   if(i==j)h[i*n+i]=h[i*n+i].real();
   h[j*n+i]=conj(h[i*n+j]);
 }
 int e,l=n*n+10*n+100,lr=2*n*n+10*n+100,li=6*n+50;
 {
   Z w(l);V rw(lr);vector<int> iw(li);
   zheevd_(test?"V":"N","U",&n,u.data(),&n,d.data(),w.data(),&l,rw.data(),&lr,iw.data(),&li,&e);
   ck(!e);
 }
 if(test){
   Z R(n*n);
   C one=1.,zero=0.;
   double a=0,b=0,m=0;
   cblas_zgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,n,n,n,&one,u.data(),n,h.data(),n,&zero,R.data(),n);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     a+=norm(R[i*n+j]-d[i]*u[i*n+j]);m+=norm(h[i*n+j]);
   }
   cblas_zgemm(CblasRowMajor,CblasConjTrans,CblasNoTrans,n,n,n,&one,u.data(),n,u.data(),n,&zero,R.data(),n);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)b+=norm(R[i*n+j]-double(i==j));
   ck(a<1.e-20&&b<1.e-20&&m<100*n);
 }
 return d;
}
void parent(int f,const V& js){
 int dim=0;
 for(auto& kv:classes()){
   mirror(kv.first);
   for(auto k:kv.second)for(int l:{1,-1}){
     if(!kv.first&&l<0)continue;
     vector<int> K(N,-1);K[0]=0;
     for(int i=0;i<N;i++)for(int j=0;j<2;j++){
       int a=tr[nn[j]][i],b=(K[i]+(j?k.y:k.x))%N;
       ck(K[a]<0||K[a]==b);K[a]=b;
     }
     vector<int> rep,pos(1<<N,-2),num;
     Z v(1<<N);
     for(int x=0;x<(1<<N);x++)if(pc(x)==f&&pos[x]==-2){
       int y=applybits(reflection,x);
       vector<int> orb;
       bool ok=true;
       for(int j=0;j<2;j++)for(int i=0;i<N;i++){
         int z=applybits(tr[i],j?y:x);C c=phase(K[i])*(j?l:1.);
         if(pos[z]==-2){pos[z]=-1;orb.push_back(z);v[z]=c;}
         else if(abs(v[z]-c)>.1)ok=false;
       }
       if(ok){
         for(int z:orb)pos[z]=rep.size();
         num.push_back(orb.size());rep.push_back(x);
       }
     }
     int n=rep.size();if(!n)continue;
     dim+=n*k.mult;
     Z H(n*n);
     for(int i=0;i<n;i++){
       int x=rep[i],e=N;
       for(auto [a,b]:bond)if(((x>>a)^(x>>b))&1){
         --e;int y=x^(1<<a)^(1<<b);int j=pos[y];
         if(j>=0)H[i*n+j]+=.5*v[y]*sqrt(double(num[i])/num[j]);
       }
       H[i*n+i]+=.5*e;
     }
     auto vals=hermitian(H,n,N==18);
     for(double j:js)printf("P %d 2 %d %d %d %d %d %d %d 0 %.9f %.16e\n",N,f,kv.first,l,k.x,k.y,k.mult,n,j,part(vals,j));
     fflush(stdout);
   }
 }
 long long m=1;for(int i=1;i<=f;i++)m=m*(N-i+1)/i;ck(dim==m);
}
"""

# Each row gives N, model (0 physical, 1 reversed, 2 parent), 20*J (possibly rational),
# then partition sums over momenta at f=0,1,... . They include momentum
# multiplicities but exclude spin/reflection-of-M degeneracy. See proof.
ARCHIVE = """
8 0 8 1202604.2990372898651072268280633251 55159662.85735544771889256 453836111.12573399125 678387801.00660790182
8 0 10 268337.2898393807020269936330443554 38937561.491272689995479956 916059579.458185262115 3798094135.2171163523
8 1 8 1202604.2990372898651072268280633251 1195368754.10714401905279702 137290023674.9534991164218 1649376022678.4752874893
8 1 10 268337.2898393807020269936330443554 1479915815.839503582509163952 571193135159.82017926468238 13353794611642.9272003816
8 2 8 0.00033546262790251185 1.11022929596030758585 454.091376931408835 24979.6314375849151552 188229.8062068871407612
8 2 10 0.000045399929762484854 1.040473081924275286854 1886.9166162898234686 281194.1000695470051057 3551551.190973580884889
10 0 8 162754.9905763187097749482274940203 24662906.027470876799012 884730917.381125756 9589389047.51666594 28437687734.94817968
10 0 10 22026.492747818323717451532848401748 13531917.0332742590593769 1534606073.550245879 43864477326.73425392 277116017632.1540222
10 1 8 162754.9905763187097749482274940203 224766161.3096466728358 60445344548.527600051 2964183303636.4793045 23235482058410.163042
10 1 10 22026.492747818323717451532848401748 175298602.73936924305715 197797621228.062076403 26763435043568.8261751 368232180737296.08932
10 2 8 0.000045399929762484854 0.165979999024935117814 121.42056879587477373 17450.91234643278536 496348.8639900954876 2703489.6557961965388
10 2 10 0.0000037266531720786709 0.0904443871224447209109 340.96831034896655375 170433.02637916091958 11212173.756225444016 95626715.48322741988
16 0 8 403.502061037612688377077935450013 380097.600414718225118774 106282951.99492103657 11971040237.300557607 613593867851.443841 13546415637300.32759 119223926210714.17536 345105603213182.5669
16 0 10 12.184706448848573698326641479618688 57339.8598275061571620579 69111169.43180558041 28571329883.337508929 4558217436216.122852 252484557238691.3598 4523876908490263.887 22600981910288718.353
16 1 8 403.502061037612688377077935450013 1068466.55565375266408615 894278371.11865176263 283517238243.63835897 33361845283906.856079 1358117516857277.97948 17925474608205804.6448 70349164765018025.3847
16 1 10 12.184706448848573698326641479618688 184740.605290934376374117 812424782.345026889585 1142530177874.28713305 471929074982488.698571 51253555100880956.9638 1356142573282205925.121 7857891157789940912.07
16 2 8 1.1253517471925912E-7 0.00055736627112355405544 0.8734360823962562614 521.77586973526756316 118877.59703566349517 9652835.894129208267 273445287.97370997682 2668390282.3645680466 8504431294.4429769956
16 2 10 2.0611536224385579E-9 0.0000622444574936626901739 0.554847074402630230708 1638.78317588355745454 1503708.24400468484075 376777896.909916597726 25029196487.3273798373 435819435793.009828679 1997418228184.17884998
18 0 0 485253894.9527393069549454298545579 4104743573.174180650384 16833616644.37834957 44446389363.45366386 84603979107.1756564 122939596741.9067147 139759770039.8665354 122168527756.2404133 71110746001.9008705
18 0 1 65671973.31509847465445018708609246 888995522.5893896042628 5506652743.498099994 20851849320.53085534 54388770792.5600243 103980365956.4203082 149339946918.8749513 157113307901.4271257 103271452277.9357511
18 0 2 8887735.109306122245592877954310977 201324287.19124633189963 1975890981.609570768 11273384398.79407901 42378595732.89945764 112189125046.6160862 213746293889.0283363 281695385091.7832844 214486287563.8248233
18 0 3 1202824.1483499310116825087005433251 47775882.647076083289407 780423351.2001839754 7057486891.88800031 40274332258.96941335 155550224791.7963325 412570581322.199309 707617647472.983491 639781774933.401843
18 0 4 162784.5468007753522816390780100203 11878360.3326905875142 338608109.0199654273 5090127791.083824832 46273850256.80225626 273314135369.0768138 1051979273244.76566 2426180323875.220525 2671776986736.526002
18 0 5 22030.492747826568331941287080001748 3087311.2182431563979064 160448465.3668367651 4183306425.261438574 63163910153.3284516 592822076820.141971 3415998203190.66747 10856501770484.28965 14936795830512.99308
18 0 6617/1250 12246.345031455436664404470755352422 2095172.8195755964299903 130890919.32465351718 4040885305.880312435 71305871347.0837276 771244078785.588798 5024303083514.608636 17599144998609.72011 25958281093523.25361
18 0 132357/25000 12229.701322500097974407022563569134 2093300.8929096250767594 130830246.44583455814 4040607852.413220084 71326962719.4043515 771727816471.454702 5028892098475.434416 17619208388718.20572 25992110463964.43513
18 0 6 2981.502975869250277757679790934176 835892.34827259231443931 82420743.44808935743 3868784535.215750445 100474404653.1852289 1542394346266.853693 13569063606181.82086 60246063090260.17038 105646568217398.2039
18 0 7 403.502549710068986348068666650013 234799.485774957095065108 45554654.59424008682 3978781152.18210366 182951605675.6354803 4688239745702.300595 63538958047115.03116 395093890181582.5956 891137115929091.1353
18 0 8 54.60813185170748116706529896475696 68148.482663264655798021 26896408.73506820787 4500710875.558898401 375000846256.9414023 16251132155230.11356 339685960935440.0417 2940933973528682.947 8515588699197252.638
18 0 9 7.390406991173125848318979601680296 20360.5737722325729385394 16845674.078579961521 5539690794.423061862 850762903005.0941328 62777766237772.91297 2017148593679638.665 24083755071833539.99 88708250426133154.83
18 0 10 1.0001828233842580313461239462835889 6240.47259324125308598035 11114928.9200912973468 7337889963.19566353 2099888690030.3159776 264412115600772.9532 12999571066804520.924 212003817464410501.28 981383979728867008.7
18 0 11 0.13536002569110328670517693593335599 1956.124405230945542500214 7672919.1033831017182 10344429648.132654696 5546734821172.098454 1190822111142919.368 89203508928924379.36 1972269894659021164 11336340257265103620
18 0 12 0.018318987415820682391079459583337966 625.312175052711509155296 5504883.0387893653594 15355467441.708702195 15453793183641.084889 5643238244753769.981 642097059113460399.7 19150914304984571120 135248608332905996396
18 0 13 0.002479205350528031405244153857393812 203.3211672083774251197023 4078958.84891588262171 23771889248.981025065 44881307682439.942862 27794296359365213.041 4793752277845918638 192325343086724247300 1654758392800684442590
18 0 14 0.0003355239583154376799088595947249352 67.08200317864275348625818 3103915.15000650305135 38065534437.917973647 134645789964521.71442 140989900950881744 36812820275247493696 1984098106176955029400 20663800122900306890200
18 0 15 0.00004540822993128910840163894683199178 22.40842054779912793730592 2413732.081279431262289 62621561125.454261632 414475459516601.15316 731838853007437788.66 289043535170647450230 20920738885763363059000 262495453644823360199000
18 0 16 0.000006145335659024234266211070752637047 7.563794628649414034178212 1910170.925509543316253 105263772190.777665176 1302725010890392.24758 3869544320917969846.7 2310433030583424672580 224613249719032792452000 3383997595003871014290000
18 0 17 8.316807419981021401914570680648071E-7 2.5753377838438369336204522 1533043.481564610650297 180024477119.052064793 4165771278089638.78348 20774398246070700143 18742937071252684474200 2448487125493427898600000 44193102025074374306600000
18 0 18 1.1255574878074936380433145883654688E-7 0.88315826868502006592456818 1244252.1353971708173349 312188021793.140207979 13516605985889557.0817 112987655500137475432 153961287725375845989000 27040754283864258665400000 583832256801284787150000000
18 0 19 1.5232764141151738630860545197254599E-8 0.3046445781555657484892453 1018931.0559297618860372 547496639406.33110778 44410408107223974.9111 621512603088950335382 1278459636685483755410000 302043076729005961277000000 7793705197121624732800000000
18 0 20 2.06153044951928781770535207781652E-9 0.105591474663609638636405496 840374.79659748422492197 968989254613.286925509 147519573171969182.047 3453438501306752738900 10718037398629244524020000 3407826626028164123170000000 105031921930748496625280000000
18 2 0 1 18 153 816 3060 8568 18564 31824 43758 48620
18 2 1 0.10539922456186433 3.22683236315871462 44.08679485922217667 356.4664978793423647 1907.907815333488278 7166.07454596251174 19545.42589418245949 39532.974484168125 60053.2366314911934 68984.0439451451226
18 2 2 0.011108996538242306 0.614772638939458062 14.42112453111255005 189.2147436291370959 1545.258047505684161 8284.43890509751772 30020.97539605063107 74734.3997279250771 128879.4317443899299 154508.1687624494651
18 2 3 0.0011708796207911744 0.1240062497559377082 5.311834569467931822 120.6268846498425992 1604.130298405925452 13073.88806239232799 66729.0188726446194 214977.7639773875718 436500.1494811685155 554087.921612323056
18 2 4 0.00012340980408667956 0.02634431027394925208 2.178574285383670377 90.7809445151699554 2086.164420091296181 27399.73994867549751 208431.7410500276731 917317.052693471188 2302325.232235594064 3181602.774091590909
18 2 5 0.00001300729765406762 0.005860850494736348996 0.9838110934592265579 79.32972085652246315 3324.669777484453136 74074.27257987268568 881287.314563256897 5549761.249720121847 18101979.15771193412 28542047.95362752218
18 2 6617/1250 0.0000067188066570142749 0.0037998840068182687309 0.792192461060559429 78.27766296009644846 3950.889405062633693 103690.4103517903093 1417104.421021537746 9974645.328435926032 35378063.56687862846 58554469.91858542246
18 2 132357/25000 0.0000067085347428471704 0.0037960873185610978864 0.7918017579245957961 78.2762766261969802 3952.53988254120149 103773.511540305134 1418700.238329410103 9988474.960141585359 35434071.38583525866 58654025.28566094905
18 2 6 0.0000013709590863840845 0.0013578792405339945177 0.484202391791303916 79.32408995648393733 6364.708817455268812 251144.6743536039407 4840656.884702383514 44811447.82851762024 195518083.37649877633 368674164.1748345928
18 2 7 1.4449802461092448E-7 0.000325972269780533912 0.25720275269050769237 89.37935994804009615 14302.58500373466178 1032184.3439174762206 32909907.3456103884 451310418.4953514815 2637113275.6938698136 6071319171.482356394
18 2 8 1.5229979744712629E-8 0.000080707076764350962269 0.145973619560833106398 111.44175945599391598 36638.449225915012754 4930636.501359478375 262366464.28382823137 5316373975.332809273 41063827656.25511128 114805013882.655773433
18 2 9 1.6052280551856116E-9 0.0000205216467076791383956 0.087586808285513954269 150.67267302437669503 103601.80136184770879 26219701.024613963187 2332111045.1296749534 69498390714.516271425 699919756367.87793934 2336311837626.62123396
18 2 10 1.6918979226151304E-10 0.00000533802271926703677824 0.0549803053826063038713 216.57170472826465016 314045.96222725363146 149721285.442928479897 22225914108.8936252522 970610771178.80157851 12627514339170.6846787 49434347775218.9901859
18 2 11 1.7832472908146389E-11 0.000001415306100879448283829 0.0357569900553161938107 325.365069853048289922 997411.33320599972583 894559262.97917045404 221139704777.991457853 14121657058453.6051377 236161458364954.872114 1068694564466949.933005
18 2 12 1.8795288165390832E-12 3.812449548382903455512E-7 0.02389260301900724096714 504.193915634868837224 3265683.93559813866948 5497806681.06606960747 2258659417485.1990449 210673599417232.573429 4519248076858813.141742 23394772044135305.81717
18 2 13 1.9810087980489796E-13 1.0403660674585687390636E-7 0.01629128487213381480652 798.16542216324987931 10904146.79092584930104 34384084889.6419628648 23439037104424.51172478 3191482733247763.413598 87767641371277264.67194 516152887783939934.5455
18 2 14 2.0879679116459336E-14 2.8688778789273641779736E-8 0.011275347530083714703121 1282.097803652091821724 36870361.52588327095074 217384817956.7508526507 245602908629710.5830596 48804739121040376.75017 1720937846141819521.8894 11447506216319812952.988
18 2 15 2.2007019879753665E-15 7.9774938595942779399185E-9 0.007889381513087461954267 2080.024631465522865116 125683286.1658711298396 1383661887857.5355277956 2588819004964315.791566 750678798252166772.1655 33956818090944885913.008 254842603806672090352.33
18 2 16 2.3195228302435696E-16 2.23302055385520811645296E-9 0.0055641853381634006441479 3397.55520406110858184 430669501.4350534577938 8844325583394.59081456 27387681108540007.95877 11588107116253177080.249 672824336528904423074.57 5689459544630174753990.5
18 2 17 2.444759076612131E-17 6.2831269362913407360931E-10 0.0039469319539300962172021 5575.549994359366079828 1480739262.880968355002 56683162361279.858942286 290395805922696891.72349 179286941412389414757.66 13368883342774233777711.2 127308185113582022417686
18 2 18 2.576757109154981E-18 1.77510044240730072688821E-10 0.00281144542828055080226626 9179.1437382299636771992 5102322729.5015044211016 363893214242980.47245841 3083442418498162884.33406 2777783190277428350278.9 266145316255889516544723 2854011782345296593575030
18 2 19 2.7158820118920623E-19 5.030871462168309166835023E-11 0.002008695064436514598071011 15145.391280686384774193 17606822426.1912017379778 2338611583198687.05172568 32768943984031218257.4724 43075933429951179687176 5305371806202116876452256 64083187232562623980244600
18 2 20 2.8625185805493937E-20 1.4293197646700875419801537E-11 0.001438311490619086961916525 25028.1398271987765107476 60813924005.213959596082 15039672973575848.4012644 348439783529288054787.067 668368050061892519482776 105855650726352705588358670 1440871717312552075953807000
"""
BASELINES = {
    8: ("0.8075113980767833", "0.4836121197056911", "0.18337512295821173", "0.19241946860390607"),
    10: ("0.4771499172865305", "0.32040933048114134", "0.18562133186837637", "0.1874780805969598"),
    16: ("0.28918426954299736", "0.22474680575180422", "0.21066027278615407", "0.20708903015722707"),
}
EPS = {0: F(22, 10**8), 2: F(11, 10**8)}
GRID = range(21)
GRID_BOUND = F(3, 10**7)
EXTRA_BOUND = F(13, 10**7)
END_BOUND = F(4, 10**7)
LOWER = F("0.16630")
UPPER = F("0.232701")
BRACKET_X = (20 * F("0.264680"), 20 * F("0.264714"))


def read_data():
    data = {}
    for line in ARCHIVE.strip().splitlines():
        n, m, j, *values = line.split()
        key = int(n), int(m), F(j)
        check(key not in data, "duplicate trace")
        data[key] = tuple(map(F, values))
    return data


def jobs():
    for n in (8, 10, 16, 18):
        for m in (0, 2) if n == 18 else (0, 1, 2):
            yield n, m, n // 2 - (m != 2), ((*GRID, *BRACKET_X) if n == 18 else (8, 10))


def recompute():
    env = dict(os.environ)
    for k in [
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "RAYON_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
    ]:
        env[k] = "1"
    with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as temp:
        src, exe = Path(temp) / "sector.cpp", Path(temp) / "sector"
        src.write_text(ENGINE)
        subprocess.run(
            ["clang++", "-std=c++17", "-O3", str(src), "-framework", "Accelerate", "-o", str(exe)],
            env=env,
            check=True,
        )
        data = {}
        for n, m, top, js in jobs():
            print("Rebuilding", n, m, file=sys.stderr, flush=True)
            args = [str(exe), str(n), str(m), str(top), "0"] + [str(float(j / 20)) for j in js]
            out = subprocess.check_output(args, env=env, text=True)
            data.update(collect(out, n, m, top, js))
        return data


def collect(out, n, m, top, js):
    data = {(n, m, j): [F(0)] * (top + 1) for j in js}
    dims = {(n, m, j): [0] * (top + 1) for j in js}
    for line in out.splitlines():
        h, *fields, arg, z = line.split()
        size, model, f, _mirror, _parity, _a, _b, mult, dim, su = map(int, fields)
        check(
            (size, model) == (n, m) and su == (m == 0) and (h == "P") == (m == 2) and F(z) > 0,
            "wrong spectral block",
        )
        key = n, m, F(arg) * 20
        data[key][f] += mult * F(z)
        dims[key][f] += mult * dim
    for row in dims.values():
        for f, d in enumerate(row):
            want = (
                math.comb(n, f)
                if m == 2
                else n * (math.comb(n - 1, f) - (math.comb(n - 1, f - 1) if m == 0 and f else 0))
            )
            check(d == want, "wrong state count in spectral replay")
    return data


def sectors(data, n, m, j):
    for f, z in enumerate(data[n, m, j]):
        s = F(n - (m != 2), 2) - f
        if m == 0:
            yield s * (s + 1) / 3, (2 * s + 1) * z
        else:
            yield s * s, (1 if s == 0 else 2) * z


def mean(data, n, m, j):
    t = list(sectors(data, n, m, j))
    z = sum(b for _, b in t)
    c = sum(a * b for a, b in t) / z
    eps = EPS[m] if n == 18 else 0
    radius = eps * sum(b * abs(a - c) for a, b in t) / ((1 - eps) * z)
    return c, radius


def baseline(data):
    ans = {}
    for n, table in BASELINES.items():
        d = ans[str(n)] = {"Delta": {}, "Delta_mod": {}}
        for i, ref in enumerate(table):
            m, j = i // 2, 8 + 2 * (i % 2)
            v = mean(data, n, m, j)[0] - mean(data, n, 2, j)[0]
            check(abs(v - F(ref)) < F(1, 10**9), "baseline mismatch")
            d["Delta_mod" if m else "Delta"][str(j / 20)] = float(v)
    return ans


def dimensions():
    # Site (x mod 3, y mod 6) with (x+3,y+3) identified with (x,y).
    pts = [(x, y) for x in range(3) for y in range(6)]

    def perm(r, i, swap, h=0, k=0):
        out = {}
        for x, y in pts:
            p, q = ((y, x) if swap else (x, -y)) if r else (x, y)
            p, q = h + i * p, k + i * q
            out[x, y] = (p % 3, (q - 3 * (p // 3)) % 6)
        return out

    def fixed(t, hole):
        left = set(pts[hole:])
        a = [1] + [0] * 9
        while left:
            x = left.pop()
            y, size = t[x], 1
            while y != x:
                left.remove(y)
                size += 1
                y = t[y]
            for j in range(9, size - 1, -1):
                a[j] += a[j - size]
        return a

    def traces(group, hole):
        return [sum(v) // len(group) for v in zip(*(fixed(g, hole) for g in group))]

    for swap in (False, True):
        R = perm(1, 1, swap)
        inv = perm(0, -1, swap)
        both = perm(1, -1, swap)
        p = traces([perm(r, 1, swap, *t) for r in (0, 1) for t in pts], 0)
        check(max(p) == 1404, "parent dimension")
        q = traces([perm(0, 1, swap), R, inv, both], 1)
        check(max(q[:9]) == 6240, "orbit dimension")
        a = fixed(R, 1)
        sizes = []
        for f in range(9):
            d = math.comb(17, f) - (math.comb(17, f - 1) if f else 0)
            r = a[f] - (a[f - 1] if f else 0)
            sizes.append((d + abs(r)) // 2)
        check(max(sizes) == 3564, "one-hole spin dimension")

    def trace2(f):
        def binom(n, k):
            return math.comb(n, k) if 0 <= k <= n else 0

        t = 64 * binom(15, f - 1)
        a = 13 * 6 + 4 * 3
        t2 = t + 2 * (a * (binom(14, f - 1) + binom(14, f - 2)) + (496 - a) * 4 * binom(13, f - 2))
        return F(256 * binom(17, f) - 31 * t + t2, 4)

    check(max(trace2(f) - trace2(f - 1) for f in range(9)) == 46202, "exchange bound")


TIGHT_J = (F("0.2646960"), F("0.2646985"))
TIGHT_ERR = F(81, 10**8)


def audit_errors():
    u = F(1, 2**53)
    root2 = F(1415, 1000)

    def gamma(k):
        return k * u / (1 - k * u)

    du = 60 * 100 * u
    db = 112 * 56 * 200 * u
    projection = (
        root2 * ((1 + du) * db + du * 455 + gamma(6241) * (60 + du) * (455 + db)) + gamma(5) * 500
    )
    check(projection < F(28, 10**9), "one-hole construction budget")
    parent = root2 * 38 * 117 * gamma(110)
    check(parent < F(1, 10**10), "parent construction budget")

    for m, n, prod, h, root, assembly in (
        (0, 3564, gamma(3601), 456, 60, projection),
        (2, 1404, gamma(8 * 1404 + 16), 376, 38, parent),
    ):
        tiny = F(11, 10**11)
        g = (tiny + prod * n) / (1 - root * prod)
        check(g < F(1, 10**8), "Gram budget")
        # ||V||_F <= root. The subtractions and D*V use gamma(8).
        check(n + root * g < root**2, "norm bootstrap")
        r = (tiny + prod * root * h + gamma(8) * (2 + prod) * root * h) / (1 - gamma(8))
        eigen = assembly + r / (1 - g)
        check(eigen < (F(41, 10**9) if not m else F(2, 10**8)), "spectral budget")
        # exp(x) <= 1/(1-x) for 0<=x<1. Include summation and serialization.
        rho = F(1, 10**10)
        check((1 + rho) / (1 - 5 * eigen) - 1 < EPS[m], "trace budget")


def gauss(m, k):
    # Only for finding useful nodes. No claim depends on this linear solve.
    a = [m[i : i + k] + [-m[i + k]] for i in range(k)]
    for i in range(k):
        u = a[i][i]
        if u <= 1e-10 * m[0]:
            return []
        a[i] = [x / u for x in a[i]]
        for j in range(k):
            if i != j:
                a[j] = [x - y * a[j][i] for x, y in zip(a[j], a[i])]
    coef = [r[-1] for r in a] + [1]

    def p(x):
        return sum(z * x**i for i, z in enumerate(coef))

    roots = [
        (2 * i - 1) / 64 for i in range(1, 100) if p(i / 32) == 0 or p(i / 32) * p((i - 1) / 32) < 0
    ]
    return roots if len(roots) == k else []


def candidates(m):
    for start in range(len(m) - 2):
        yield start, [1.0, 1.0]
        yield start, [1 / 256, 1.0, 1.0]
        for fixed in ([], [1 / 256]):
            mm = m[start:]
            if fixed:
                mm = [b - a / 256 for a, b in zip(mm, mm[1:])]
            for k in range(1, min(7, len(mm) // 2) + 1):
                r = gauss(mm, k)
                if r:
                    yield start, fixed + [z for x in r for z in (x, x)]


def rough(xs, s):
    # Newton interpolation, again only to choose nodes.
    y = [x**s for x in xs]
    k = len(y)
    a = [0.0] * k
    p = [1.0]
    for i in range(k):
        for j in range(i + 1):
            a[j] += p[j] * y[0]
        p = [b - xs[i] * c for b, c in zip([0.0] + p, p + [0.0])]
        y = [
            (y[j + 1] - y[j]) / (xs[j + i + 1] - xs[j])
            if xs[j + i + 1] != xs[j]
            else s * xs[j] ** (s - 1)
            for j in range(k - i - 1)
        ]
    return a


@functools.lru_cache(None)
def power(x, s):
    # Outward rounding for a positive rational to a dyadic power.
    d = s.denominator
    check(x > 0 and d & (d - 1) == 0, "power domain")
    r = (s % 1).numerator
    z = x
    scale = 1 << 128
    a = z.numerator * scale // z.denominator
    b = a + 1
    low = high = scale
    while d > 1:
        a = math.isqrt(a * scale)
        b = math.isqrt(b * scale) + 1
        d //= 2
        if r & d:
            low = low * a // scale
            high = high * b // scale + 1
    k = x ** math.floor(s) / scale
    return low * k, high * k


def mul(interval, c):
    a, b = interval
    return (a * c, b * c) if c >= 0 else (b * c, a * c)


def certified_bound(m, eps, s, start, nodes):
    # Exact rational interval Newton interpolation.
    t = s - start
    xs = list(map(F, nodes))
    check(0 <= start <= len(m) - len(xs) and xs == sorted(xs), "node range")
    check(
        all(x >= F(1, 256) and (xs.count(x) == 2 or (x == F(1, 256) and xs.count(x) == 1)) for x in xs),
        "node multiplicity",
    )
    k = len(xs)
    y = [power(x, t) for x in xs]
    lo = [F(0)] * k
    hi = lo[:]
    p = [F(1)]
    for i in range(k):
        for j, c in enumerate(p):
            a, b = mul(y[0], c)
            lo[j] += a
            hi[j] += b
        p = [b - xs[i] * c for b, c in zip([0] + p, p + [0])]
        row = []
        for j in range(k - i - 1):
            u = xs[j + i + 1] - xs[j]
            if u:
                row.append(((y[j + 1][0] - y[j][1]) / u, (y[j + 1][1] - y[j][0]) / u))
            else:
                check(i == 0, "unexpected repeated node")
                row.append(mul(y[j], t / xs[j]))
        y = row
    lower = math.prod(t - j for j in range(k)) > 0
    a = lo if lower else hi
    value = sum((c + (-eps if lower else eps) * abs(c)) * v for c, v in zip(a, m[start:]))
    return lower, value


class Moments:
    def __init__(self, data, model, weighted, level):
        self.m = []
        self.eps = EPS[model]
        for j in GRID:
            terms = sectors(data, 18, model, j)
            sub = level if model == 0 else 0
            scale = 8 if model == 0 else 16
            self.m.append(sum((a - sub if weighted else 1) * b for a, b in terms) / scale**j)
        self.floats = list(map(float, self.m))
        self.opts = list(candidates(self.floats))

    def at(self, s):
        check(0 <= s <= 20, "moment out of range")
        if s == int(s):
            v = self.m[int(s)]
            return v * (1 - self.eps), v * (1 + self.eps)
        best = {}
        for start, xs in self.opts:
            t = float(s) - start
            a = rough(xs, t)
            terms = [c * v for c, v in zip(a, self.floats[start:])]
            y = sum(terms)
            err = float(self.eps) * sum(map(abs, terms))
            lower = math.prod(t - j for j in range(len(xs))) > 0
            score = (y if lower else -y) - err
            if lower not in best or score > best[lower][0]:
                best[lower] = score, start, xs
        b = {}
        for _, start, xs in best.values():
            flag, v = certified_bound(self.m, self.eps, s, start, xs)
            b[flag] = v
        check(0 < b[True] <= b[False], "inconsistent moment bounds")
        return b[True], b[False]


def continuum(data, level=F(1, 4), side=0, start=0):
    check(0 < level <= F(1, 4), "bad level")
    u, z, v, w = [Moments(data, m, t, level) for m in (0, 2) for t in (True, False)]

    @functools.lru_cache(None)
    def bounds(x):
        a, b, c, d = [q.at(x) for q in (u, z, v, w)]
        return (
            (a[0] * d[0], a[1] * d[1]),
            (b[0] * c[0], b[1] * c[1]),
            (a[0] / b[1] - c[1] / d[0], a[1] / b[0] - c[0] / d[1]),
        )

    counts = [0] * 3

    def cover(l, r, depth):
        h = r - l
        left, right = bounds(l), bounds(r)
        before = bounds(l - h) if l >= h else None
        after = bounds(r + h) if r + h <= 20 else None
        for i in (0, 1):
            if side and (1 - 2 * i) != side:
                continue
            if left[i][0] > left[1 - i][1] and right[i][0] > right[1 - i][1]:
                if (before and left[i][0] ** 2 > before[i][1] * right[1 - i][1]) or (
                    after and right[i][0] ** 2 > after[i][1] * left[1 - i][1]
                ):
                    counts[i] += 1
                    return
        if before and after and after[0][1] * before[1][1] < right[0][0] * left[1][0]:
            if (
                not side
                or (side < 0 and left[0][1] < left[1][0])
                or (side > 0 and right[0][0] > right[1][1])
            ):
                counts[2] += 1
                return
        check(depth < 10, f"could not cover {l}, {r}")
        cover(l, (l + r) / 2, depth + 1)
        cover((l + r) / 2, r, depth + 1)

    for i in range(start, 20):
        cover(F(i), F(i + 1), 0)
    return bounds, counts


def small_exact(data):
    # Independent integer Taylor traces in position space, without Bloch
    # phases, spin coupling, numerical diagonalization or archived spectra.
    from collections import Counter, defaultdict

    degree = 212
    tail = F(2 * 60 ** (degree + 1), math.factorial(degree + 1))
    check(tail < F(1, 10**23), "Taylor tail")
    scale = 4**degree * math.factorial(degree)
    for n in (8, 10):
        r = n // 2
        edges = [(i, j + r) for i in range(r) for j in range(r) if n == 8 or i != j]
        # Verify the graph after naming the unmatched pairs (arbitrarily
        # matching on K4,4). Build the torus independently by walking it.
        a, b = (2, 2) if n == 8 else (3, 1)
        steps = [(a, -b), (b, a), (-a, b), (-b, -a)]
        graph = {}
        todo = [(0, 0)]
        color = {(0, 0): 0}
        while todo:
            x, y = todo.pop()
            adj = {((x + dx) % n, (y + dy) % n) for dx, dy in steps}
            graph[x, y] = adj
            for z in adj:
                if z not in color:
                    todo.append(z)
                    color[z] = 1 - color[x, y]
                check(color[z] != color[x, y], "bipartition")
        check(len(graph) == n and all(len(s) == 4 for s in graph.values()), "small torus")
        for hole in (False, True):
            ref = {}
            for f in range((n - hole) // 2 + 1):
                states = [
                    (h, x)
                    for h in (range(n) if hole else [n])
                    for x in range(1 << n)
                    if x.bit_count() == f and x & (1 << h) == 0
                ]

                def label(state, n=n, r=r):
                    h, x = state
                    bits = [2 if i == h else (x >> i) & 1 for i in range(n)]
                    return tuple(zip(bits[:r], bits[r:]))

                labels = {s: label(s) for s in states}
                groups = Counter(tuple(sorted(v)) for v in labels.values())
                sums = Counter()
                for start, mult in groups.items():
                    # Stabilizer of the initial state within simultaneous
                    # permutations of matched pairs. Its start orbit is a singleton.
                    cells = [tuple(i for i, t in enumerate(start) if t == v) for v in sorted(set(start))]
                    ids = {}
                    reps = []
                    pos = {}
                    for s, pairs in labels.items():
                        key = tuple(tuple(sorted(pairs[i] for i in cell)) for cell in cells)
                        if key not in ids:
                            ids[key] = len(reps)
                            reps.append(s)
                        pos[s] = ids[key]
                        if pairs == start:
                            origin = pos[s]
                    sizes_by_id = Counter(pos.values())
                    sizes = [sizes_by_id[i] for i in range(len(reps))]
                    rows = []
                    for h, x in reps:
                        row = defaultdict(lambda: [0, 0, 0])
                        for i, j in edges:
                            if h in (i, j):
                                p = i + j - h
                                down = (x >> p) & 1
                                y = x ^ ((1 << p) | (1 << h)) if down else x
                                row[pos[p, y]][down] += 20
                            elif ((x >> i) ^ (x >> j)) & 1:
                                row[pos[h, x]][2] += 1
                                row[pos[h, x ^ (1 << i) ^ (1 << j)]][2] -= 1
                        rows.append(row)
                    for m in (0, 1) if hole else (2,):
                        for j in (8, 10):
                            q = [
                                [
                                    (p, a + (-b if m == 1 else b) + c * (j // 2))
                                    for p, (a, b, c) in row.items()
                                ]
                                for row in rows
                            ]
                            v = [0] * len(q)
                            v[origin] = 1
                            total = 1
                            for k in range(1, degree + 1, 2):
                                out = []
                                odd = even = 0
                                for i, row in enumerate(q):
                                    y = 0
                                    for p, w in row:
                                        y += w * v[p]
                                    out.append(y)
                                    a = y * sizes[i]
                                    odd += a * v[i]
                                    even += a * y
                                v = out
                                total = 4 * (k + 1) * (4 * k * total + odd) + even
                            sums[m, j] += mult * total
                for (m, j), total in sums.items():
                    # Compare trace ratios within the same (N,h,J) to
                    # eliminate the scalar shift of the spectral engine.
                    if f == 0:
                        ref[m, j] = F(total, scale)
                    val = F(total, scale)
                    err = len(states) * tail
                    check(val > 0 and err < val * F(1, 10**18), "Taylor relative error")
                    spectral = data[n, m, j]
                    if m == 0:
                        # The fixed M slice contains one copy from each S >= M.
                        z = sum(spectral[: f + 1])
                    else:
                        z = spectral[f]
                    ratio = (val / ref[m, j]) / (z / spectral[0])
                    check(abs(ratio - 1) < F(1, 10**10), "real-space Taylor check")


def corners(data):
    # Independent walk calculation for the physical 18-site trace ratio
    # for f=1 versus f=0, where f counts down spins, with no scalar shift.
    from collections import Counter

    n = 18
    pts = [(x, y) for x in range(3) for y in range(6)]

    def index(x, y):
        return 6 * (x % 3) + (y - 3 * (x // 3)) % 6

    def star(t):
        x, y = t
        return min(index(i * a, j * b) for a, b in ((x, y), (y, x)) for i in (-1, 1) for j in (-1, 1))

    adj = [[index(x + i, y + j) for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1))] for x, y in pts]
    counts = Counter(star(t) for t in pts[1:])
    check(sum(counts.values()) == 17 and len(counts) == 5, "18-site point orbits")
    degree = 160
    check(F(2 * 40 ** (degree + 1), math.factorial(degree + 1)) < F(1, 10**26), "corner tail")
    for f in (0, 1):
        pairs = [(h, s) for h in range(n) for s in (range(n) if f else [n]) if s != h]
        ids = {p: i for i, p in enumerate(pairs)}
        graph = []
        for h, s in pairs:
            hops = [ids[p, h if s == p else s] for p in adj[h]]
            swaps = [ids[h, p] for p in adj[s] if p != h] if f else []
            graph.append((hops, swaps))
        sums = {}
        for j in GRID:
            z = 0
            for s, mult in counts.items() if f else [(n, 1)]:
                start = ids[0, s]
                v = [0] * len(pairs)
                v[start] = 1
                total = 1
                for k in range(1, degree + 1):
                    out = []
                    for i, ((a, b, c, d), swaps) in enumerate(graph):
                        x = 40 * (v[a] + v[b] + v[c] + v[d])
                        if swaps:
                            y = len(swaps) * v[i]
                            for other in swaps:
                                y -= v[other]
                            x += j * y
                        out.append(x)
                    v = out
                    total = 8 * k * total + v[start]
                z += mult * total
            sums[j] = z
        if not f:
            polar = sums
        else:
            for j in GRID:
                v, w = data[18, 0, j][:2]
                check(abs(F(sums[j], polar[j]) * v / (v + w) - 1) < F(1, 10**10), "18-site corner trace")


def local_value(data, x):
    # x = 20J. For a positive exponential mixture f, any exponent
    # lambda satisfies lambda^2*exp(-d*abs(lambda)) <= 0.55/d^2.
    a, b = BRACKET_X
    check(5 < a <= x <= b < 6, "interpolation range")

    def quotient(m):
        vals = []
        e = EPS[m]
        for (w, p), (_, q), (_, left), (_, right) in zip(
            *(sectors(data, 18, m, t) for t in (a, b, 5, 6))
        ):
            chord = ((b - x) * p + (x - a) * q) / (b - a)
            curvature = F(55, 100) * (1 + e) * (left / (a - 5) ** 2 + right / (6 - b) ** 2)
            low = (1 - e) * chord - (x - a) * (b - x) * curvature / 2
            high = (1 + e) * chord
            check(low > 0, "nonpositive interpolant")
            vals.append((w, (low + high) / 2, (high - low) / 2))
        z = sum(v for _, v, _ in vals)
        center = sum(w * v for w, v, _ in vals) / z
        err = sum(abs(w - center) * d for w, _, d in vals) / (z - sum(d for _, _, d in vals))
        return center, err

    p, ep = quotient(0)
    q, eq = quotient(2)
    return p - q - F(1, 4), ep + eq


def validate(data):
    want = {(n, m, j): top + 1 for n, m, top, js in jobs() for j in js}
    check(set(data) == set(want), "incomplete data set")
    for key, row in data.items():
        check(len(row) == want[key] and min(row) > 0, "bad sector sum")
    return baseline(data)


def dec(x, places):
    v = round(x * 10**places)
    return (
        ("-" if v < 0 else "") + str(abs(v) // 10**places) + "." + str(abs(v) % 10**places).zfill(places)
    )


def solve(data):
    base = validate(data)
    for key in [(16, 1, 10), (8, 0, 8)]:
        bad = dict(data)
        row = list(data[key])
        row[-1] *= 2
        bad[key] = row
        try:
            validate(bad)
        except ValueError as exc:
            check(str(exc) == "baseline mismatch", "unexpected negative control failure")
        else:
            raise ValueError("doubled sector survived negative control")

    rows = []
    signs = []
    for j in GRID:
        a, da = mean(data, 18, 0, j)
        b, db = mean(data, 18, 2, j)
        value = dec(a - b, 10)
        err = da + db + abs(F(value) - (a - b))
        bound = GRID_BOUND if j >= 6 else EXTRA_BOUND
        check(err < bound and GRID_BOUND <= F(1, 10**6), "grid tolerance")
        check(abs(F(value) - F(1, 4)) > bound, "unresolved grid sign")
        signs.append(F(value) > F(1, 4))
        rows.append((dec(F(j, 20), 2), value))
    flips = [i for i in range(20) if signs[i] != signs[i + 1]]
    check(len(flips) == 1 and signs[0] and not any(signs[6:]), "grid crossing")
    bounds, counts = continuum(data)
    for h in (10841, 10843):
        lo, hi = bounds(F(h, 2048))[2]
        check(lo > 0 if h == 10841 else hi < 0, "independent bracket from grid")
    _, low_counts = continuum(data, LOWER, 1, 6)
    _, high_counts = continuum(data, UPPER, -1, 6)
    l, r = BRACKET_X
    check(flips[0] <= l < r <= flips[0] + 1 and (r - l) / 20 <= F(1, 10000), "bracket")
    ends = []
    for x, sign in [(l, 1), (r, -1)]:
        a, da = mean(data, 18, 0, x)
        b, db = mean(data, 18, 2, x)
        v = a - b - F(1, 4)
        mid = dec(v, 10)
        check(da + db + abs(F(mid) - v) < END_BOUND, "endpoint tolerance")
        check(sign * F(mid) > END_BOUND, "endpoint sign")
        ends.append((dec(x / 20, 6), mid))
    inner = []
    for j, sign in zip(TIGHT_J, [1, -1]):
        v, e = local_value(data, j * 20)
        value = dec(v, 10)
        check(e + abs(F(value) - v) < TIGHT_ERR, "tight bound")
        check(sign * F(value) > TIGHT_ERR, "tight sign")
        inner.append((dec(j, 7), value))
    if "--json" in sys.argv:
        result = {
            "Delta": {j: [float(v), float(GRID_BOUND)] for j, v in rows[6:]},
            "sign_changes_on_grid": 0,
            "method": "All spin and spatial blocks with eigensystem residual checks. "
            "Positive moment interpolation excludes off-grid crossings.",
        }
        print(json.dumps({"baseline": base, "clusters": {"18": result}}, indent=2))
        return
    print("Scope: physical N=18, beta=5. Grid, bracket and uniqueness.")
    print(
        "Default replay checks archived sector sums conditionally. Use --recompute for spectral checks."
    )
    print("Dimensions and binary64 error budgets passed.")
    print("Independent Taylor checks passed for N=8,10 and N=18 at zero or one down spin.")
    print("Baselines     Delta(.4)      Delta(.5)      reversed(.4)   reversed(.5)")
    for n, d in base.items():
        print(n, " " * (11 - len(n)), " ".join(f"{v:.12f}" for t in d.values() for v in t.values()))
    print("All 12 baselines passed at 1e-9. Both doubled-sector controls rejected.")
    print("J      Delta_18       absolute error <=", float(GRID_BOUND))
    for j, value in rows[6:]:
        print(j, " ", value)
    print("Requested grid sign changes: 0. No bracket in [0.3, 1.0].")
    print("Continuum range on [0.3, 1.0]:", float(LOWER), "< Delta_18 <", float(UPPER))
    print("Lower and upper bound interval counts:", sum(low_counts), sum(high_counts))
    print("Supplemental J < 0.30, absolute error <=", float(EXTRA_BOUND))
    for j, value in rows[:6]:
        print(j, " ", value)
    print("J                  Delta_18-1/4    absolute error <=", float(END_BOUND))
    for j, mid in ends:
        print(j.ljust(18), mid)
    print("Interpolated J     Delta_18-1/4    absolute error <=", float(TIGHT_ERR))
    for j, mid in inner:
        print(j.ljust(18), mid)
    print("Refined bracket width:", dec(TIGHT_J[1] - TIGHT_J[0], 9).rstrip("0"))
    print("Certified intervals (positive, negative, decreasing log ratio):", *counts)
    print("Unique crossing on [0, 1] under the stated trace intervals.")


def main():
    check(set(sys.argv[1:]) <= {"--recompute", "--json"}, "unknown argument")
    dimensions()
    audit_errors()
    data = read_data()
    if "--recompute" in sys.argv:
        fresh = recompute()
        validate(fresh)
        for k, row in data.items():
            for a, b in zip(row, fresh[k]):
                check(abs(a - b) <= a * F(1, 10**10), "spectral replay discrepancy")
        data = fresh
    small_exact(data)
    corners(data)
    solve(data)


if __name__ == "__main__":
    main()

