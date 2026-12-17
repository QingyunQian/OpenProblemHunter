// PC-90173. All interval endpoints are signed multiples of 2^-46.
// Build with -std=c++17 -O3 -ftrapv or the sanitizer flags in README.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
using Z=int64_t;
using W=__int128_t;
using std::min;using std::max;
constexpr int bits=46;
constexpr Z one=Z(1)<<bits;
void require(bool f){if(!f){std::puts("verification failed");std::abort();}}
Z narrow(W a){require(a>-(W(1)<<61)&&a<(W(1)<<61));return Z(a);}
Z down(W a){return narrow(a>>bits);}
Z up(W a){return -down(-a);}
Z ceildiv(Z a,Z b){return a/b+(a%b>0);}
Z root(Z x){
 require(x>=0);
 Z v=Z(std::sqrt(double(x)*one));
 while(W(v)*v>W(x)*one)--v;
 while(W(v+1)*(v+1)<=W(x)*one)++v;
 require(v>=0&&W(v)*v<=W(x)*one&&W(v+1)*(v+1)>W(x)*one);
 return v;
}
struct I{
 Z l,h;
 I():l(0),h(0){}
 explicit I(Z t):l(t),h(t){}
 I(Z a,Z b):l(a),h(b){require(a<=b);}
 Z mid()const{return l+(h-l)/2;}
 Z mag()const{return max(h,-l);}
};
I operator+(I x,I y){return {x.l+y.l,x.h+y.h};}
I operator-(I x,I y){return {x.l-y.h,x.h-y.l};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
 W a=W(x.l)*y.l,b=W(x.l)*y.h,c=W(x.h)*y.l,d=W(x.h)*y.h;
 return {down(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
I operator*(int a,I x){require(a>=0);return {x.l*a,x.h*a};}
I operator/(I x,int a){require(a>0);return {-ceildiv(-x.l,a),ceildiv(x.h,a)};}
I pm(Z a){return {-a,a};}
I ratio(int a,int b){return I(a*one)/b;}
I mil(int a){return ratio(a,1000);}
Z sqhi(I x){return up(W(x.mag())*x.mag());}
I pi=ratio(3141,1000); // replaced at startup
struct SC{I s,c;};
SC trig(I x){
 require(x.mag()<=16*one);
 I t(one),s,c(one);
 x=x/16;
 for(int j=1;j<=17;++j){
  t=t*x/j;
  I z=j&2?-t:t;
  if(j%2)s=s+z;else c=c+z;
 }
 s=s+pm(1);c=c+pm(1);
 for(int j=0;j<4;++j){I a=2*(s*c); c=c*c-s*s;s=a;}
 return {s,c};
}
struct State{I x,y,p,q;};
constexpr Z h=one/8;
constexpr int N=13;
struct Step{
 I x[N+1],y[N+1];
 void init(State z){
  x[0]=z.x;y[0]=z.y;x[1]=z.p/8;y[1]=z.q/8;
  SC f[3][N];
  I w[3][N];
  for(int k=0;k<=N-2;++k){
   I a[]={2*x[k],y[k]-x[k],y[k]+x[k]};
   for(int j=0;j<3;++j){
    if(!k){f[j][0]=trig(a[j]);continue;}
    w[j][k]=k*a[j];
    I ss,cc;
    for(int i=1;i<=k;++i){
     ss=ss+w[j][i]*f[j][k-i].c;
     cc=cc-w[j][i]*f[j][k-i].s;
    }
    f[j][k]={ss/k,cc/k};
   }
   int d=128*(k+1)*(k+2);
   x[k+2]=(f[1][k].s-f[2][k].s-2*f[0][k].s)/d;
   y[k+2]=-(3*(f[1][k].s+f[2][k].s))/d;
  }
 }
 State eval(Z dt)const{
  require(dt>=0&&dt<=h);
  I a,b,p,q,t(8*dt);
  for(int k=N;k>0;--k){
   a=a*t+x[k];b=b*t+y[k];
   p=p*t+k*x[k];q=q*t+k*y[k];
  }
  return {a*t+x[0]+pm(8000),b*t+y[0]+pm(8000),
          8*p+pm(800000),8*q+pm(800000)};
 }
};
struct Rect{int l,r,b,t;};
Rect regions[]={{-130,40,-40,157},{-200,40,-444,-330},{-76,40,-612,-388}};
struct Edge{int i,j,branch,l,r;};
Edge graph[]={{0,0,0,-60,40},{0,1,1,-130,-10},{1,0,0,-74,40},
              {1,2,1,-200,-35},{2,0,0,-76,40}};
struct Bounds{I u,s;};
I q0=mil(514);
I vel2(I y,I q){return ratio(7,2)+2*trig(y).c-q*q/3;}
bool start(Bounds b,State &z,Z &rad){
 I u(b.u.mid()),s(b.s.mid());
 I y=pi+u+s,q=7*(u-s)/5-q0;
 I v=vel2(y,q);
 if(v.l<=0)return false;
 I p(root(v.l),root(v.h)+1);
 z={I(0),y,p,q};
 I dy=(b.u-u)+(b.s-s),dq=7*((b.u-u)-(b.s-s))/5;
 // Bound the speed change using the cosine Lipschitz inequality.
 Z dv=2*dy.mag()+((2*q+dq)*dq/3).mag();
 if(v.l-dv<=0)return false;
 Z dp=narrow(W(dv)*one/(p.l+root(v.l-dv)))+1;
 rad=root(sqhi(dy)+sqhi(I(dp))+ceildiv(sqhi(dq),3))+1;
 return true;
}
Z poserr(Z e){return ceildiv(7*e,6);}
constexpr int steps=26;
struct Path{
 Step poly[steps];Z r[steps+1];
 State at(Z t)const{
  int i=min(int(t/h),steps-1);
  return poly[i].eval(t-i*h);
 }
 I diff(Z t)const{
  State z=at(t);
  return z.y-z.x+pm(poserr(r[ceildiv(t,h)]));
 }
 int flight(Bounds b){
  State z;
  if(!start(b,z,r[0]))return 0;
  Z lastX=0,lastY=(2*pi-z.y).l-poserr(r[0]);
  int clean=0;
  for(int i=1;i<=steps;++i){
   poly[i-1].init(z);z=poly[i-1].eval(h);
   r[i]=ceildiv(5*r[i-1],4);
   Z e=poserr(r[i]);
   Z X=2*z.x.l-e,Y=(2*pi-z.y-z.x).l-e;
   if(i>8&&min(X,lastX)<=one/128)return 0;
   if(min(Y,lastY)<=one/128)return 0;
   lastX=X;lastY=Y;
   I f=z.y-z.x+pm(e);
   if(f.h<0)return (i-clean<=8)?i:0;
   if(f.l>0)clean=i;
   if(i-clean>=8)return 0;
  }
  return 0;
 }
 Bounds out(int n,int b)const{
  Z l=0,a=n*h,d=0,t=a;
  for(int i=0;i<27;++i){
   Z m=(l+a)/2;
   if(diff(m).l>0)l=m;else a=m;
   m=(d+t)/2;
   if(diff(m).h<0)t=m;else d=m;
  }
  require(l<t);
  Z mid=(l+t)/2,dt=t-mid;
  State z=at(mid);Z e=r[ceildiv(mid,h)];
  I Y=z.x+z.y+pm(poserr(e)+ceildiv(47*dt,10));
  I Q=(3*z.p+z.q)/2+pm(ceildiv(7*e,4)+3*dt);
  if(!b){Y=2*pi-Y;Q=-Q;}
  I f=5*(Q+q0)/7;
  return {(Y-pi+f)/2,(Y-pi-f)/2};
 }
};
int leaves,depth,latest;
bool inspect(Bounds b,const Edge &edge,int side){
 Path p;
 int n=p.flight(b);
 if(!n)return false;
 latest=max(latest,n);
 if(side<0)return true;
 Bounds o=p.out(n,edge.branch);
 Rect g=regions[edge.j];
 if(o.s.l<=mil(g.b).h||o.s.h>=mil(g.t).l)return false;
 if(side==0||side==1){
  if(side==edge.branch)return o.u.l>mil(g.r).h;
  return o.u.h<mil(g.l).l;
 }
 return true;
}
void prove(Bounds b,const Edge &e,int side,int k){
 if(inspect(b,e,side)){++leaves;depth=max(depth,k);return;}
 if(k>=36){
  printf("unproved side %d u %.9f s %.9f\n",side,double(b.u.mid())/one,double(b.s.mid())/one);
  fflush(stdout);std::exit(1);
 }
 Bounds c=b;
 if(b.u.h-b.u.l>=b.s.h-b.s.l){c.u.h=b.u.l=b.u.mid();}
 else {c.s.h=b.s.l=b.s.mid();}
 prove(c,e,side,k+1);prove(b,e,side,k+1);
}
int main(int argc,char **argv){
 require((-W(1)>>bits)==-1);
 pi=I(221069929750888LL,221069929750890LL); // enclosing dyadics, checked separately
 for(auto edge:graph){
  if(argc==2 && std::atoi(argv[1])!=10*edge.i+edge.j)continue;
  Rect f=regions[edge.i];
  require(edge.l>=f.l && edge.r<=f.r && edge.l<edge.r);
  for(int side=-1;side<4;++side){
   I u(mil(edge.l).l,mil(edge.r).h),s(mil(f.b).l,mil(f.t).h);
   if(side==0)u=mil(edge.l);
   if(side==1)u=mil(edge.r);
   if(side==2)s=mil(f.b);
   if(side==3)s=mil(f.t);
   leaves=depth=latest=0;
   prove({u,s},edge,side,0);
   printf("%d->%d side %2d cells %d depth %d last %d/8\n",edge.i,edge.j,side,leaves,depth,latest);
   fflush(stdout);
  }
 }
 return 0;
}
