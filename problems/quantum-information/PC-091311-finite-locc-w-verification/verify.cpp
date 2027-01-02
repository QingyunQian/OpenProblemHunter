// PC-91311. Numerical certificate for the construction in solution.md.
// C++20, IEEE binary64, nearest/even, gradual underflow. See README.md.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>
#include <cstdlib>
#include <utility>
using std::vector;
using std::min;
using std::max;
#ifdef __FAST_MATH__
#error do not enable fast math
#endif
#ifdef NDEBUG
#error leave assertions enabled
#endif
using Real=double;
static_assert(std::numeric_limits<Real>::is_iec559 && sizeof(Real)==8);
using U64=std::uint64_t;
constexpr double tiny=std::numeric_limits<Real>::denorm_min();
inline Real up(Real x){
  assert(std::isfinite(x));
#ifdef NEXT_CHECK
  return std::nextafter(x,std::numeric_limits<double>::infinity());
#else
  if(x==0) return tiny;
  auto b=std::bit_cast<U64>(x);
  return std::bit_cast<Real>(x>0 ? b+1:b-1);
#endif
}
inline Real dn(Real x){return -up(-x);}
struct I {
 Real l,h;
 I(int a=0):l(a),h(a){}
 I(Real a,Real b):l(a),h(b){}
 bool zero()const{return l==0&&h==0;}
 Real mid()const{return (l+h)*.5;}
};
I operator+(I x,I y){
 if(x.zero())return y;
 if(y.zero())return x;
 return {dn(x.l+y.l),up(x.h+y.h)};
}
I operator-(I x,I y){
 if(y.zero())return x;
 return {dn(x.l-y.h),up(x.h-y.l)};
}
I operator*(I x,I y){
 if(x.zero()||y.zero())return 0;
 Real a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return {dn(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
I recip(I x){assert(x.l>0);return {dn(1/x.h),up(1/x.l)};}
I operator/(I x,I y){return x*recip(y);}
I root(I x){assert(x.l>0);return {dn(std::sqrt(x.l)),up(std::sqrt(x.h))};}
I powi(I x,int k){I r(1);for(int i=0;i<k;i++)r=r*x;return r;}

constexpr int L=4,F=L+1,W=(L+1)*(L+2)/2;
constexpr int ix(int k,int r){return k*(k+1)/2+r;}
constexpr int A=0,Q=ix(2,2),D=ix(1,0),T3=ix(3,0);
// Component ix(k,r) is [t^(2r) u^(k-r)]. W is the entry bound.
struct P {
 I c[W+1]={};
 P operator+(const P& b)const{P p;for(int i=0;i<=W;i++)p.c[i]=c[i]+b.c[i];return p;}
 P operator*(I x)const{P p;for(int i=0;i<=W;i++)p.c[i]=c[i]*x;return p;}
 P scale(I x)const{
   P z=*this;I t(1);
   for(int k=1;k<=L;k++){
    t=t*x;for(int r=0;r<=k;r++)z.c[ix(k,r)]=c[ix(k,r)]*t;
   } return z;
 }
 P times(const P& b)const{
   P z;
   for(int k=0;k<=L;k++)for(int i=0;i<=k;i++) {
    I a=c[ix(k,i)]; if(a.zero())continue;
    for(int j=0;j<=L-k;j++)for(int r=0;r<=j;r++)
     z.c[ix(k+j,i+r)]=z.c[ix(k+j,i+r)]+a*b.c[ix(j,r)];
   }
   return z;
 }
};
P burn(I d){P p;p.c[D]=d;return p;}
struct Block{
 I c[2*L+1][L+1]={};
 Block(){c[0][0]=1;}
 void add(I y){
  I y2=y*y;
  for(int i=2*L;i>=0;i--)for(int j=(2*L-i)/2;j>=0;j--){
   if(i)c[i][j]=c[i][j]+y*c[i-1][j];
   if(j)c[i][j]=c[i][j]+y2*c[i][j-1];
  }
 }
 P even()const{
   P p;for(int k=0;k<=L;k++)for(int r=0;r<=k;r++)p.c[ix(k,r)]=c[2*r][k-r];
   return p;
 }
};
struct Scheme {
 int H,J,cut;
 I a;
 Real cost;
 // Table lo for empty reserve, hi for a full reserve.
 vector<vector<P>> lo,hi;
 Scheme(int m,int j,int penalty):H(m),J(j),cut(2*j),a(I(1)/m),cost(penalty*.001),
 lo(H+1,vector<P>(cut+1)),hi(lo){}
 I K(int i){return 1+I(i)/J;}
 P rest(int m,int i,I y){
   if(!m)return burn(y);
   I maxy=K(i)-(m-1)*a;
   return (lo[m][i]*(maxy-y)+hi[m][i]*y)*recip(maxy);
 }
 // Launch x. Follow all successes, merging one failed block at a time.
 P run(I x,int m,int i){
  I k=K(i),y=k-m*a;
  if(!i&&m==H)y=0;
  assert(y.l>=0);
  Block b;b.add(root(x));I pr=1;
  P z;
  for(int j=1;j<=m;j++){
   I s=b.c[1][0], t=s*s;
   Block f=b; f.add(0-s);
   I next=k-f.c[2][0];
   int h=max(i+1,int(std::ceil((next.h-1)*J)));
   while(h<=cut && K(h).l<next.h)++h;
   int r=m-j;
   P fail;
   if(h>cut||!r)fail=burn(y+r*a);
   else{
     assert(h>i&&K(h).l>=next.h);
     I scale=next/K(h);
     assert(scale.l>0);
     fail=rest(r,h,y).scale(scale)+burn((1-scale)*(y+r*a));
   }
   z=z+f.even().times(fail)*(pr*a/(t+a));
   b.add(a/s);pr=pr*t/(t+a);
  }
  I s=b.c[1][0], t=s*s;
  b.add(y/s);
  return z+b.even()*(pr*t/(t+y));
 }
 void prepare(){
  for(int i=cut;i>=0;i--)for(int m=1;m<=H;m++){
   lo[m][i]=rest(m-1,i,a);
   hi[m][i]=run(a,m-1,i);
  }
 }
 Real score(const P& p){return p.c[A].mid()-cost*p.c[T3].mid();}
 void improve(P& p,const P& q){if(score(q)>score(p))p=q;}
 // Picks a feasible policy only. No optimality needed.
 vector<P> solve(){
  prepare();
  const int N=2*H;
  vector<vector<P>> tab(N+1,vector<P>(N+1));
  vector<P> out;
  for(int m=0;m<=2*H+16;m++){
   if(m)for(auto& row:tab){
    P old=row[0];
    for(int j=1;j<=N;j++)
      improve(row[0],(old*(j-1)+row[j])*recip(j));
   }
   for(int i=0;i<=N;i++)tab[0][i]=tab[i][0];
   if(m<=H){
    int j=H-m;
    I es[F+1]={1};
    for(int q=0;q<m;q++)for(int b=F;b>=1;b--)es[b]=es[b]+a*es[b-1];
    for(int i=0;i<=N;i++){
     P z=i?run(i*a,m,0):rest(m,0,j*a);
     z.c[W]=es[F]+(i+j)*a*es[F-1]+i*j*a*a*es[F-2];
     improve(tab[i][j],z);tab[j][i]=tab[i][j];
    }
   }
   for(int w=0;w<2;w++){
    for(auto& row:tab){
     vector<int> hull;
     for(int j=0;j<=N;j++){
      if(j)improve(row[j],row[j-1]);
      while(hull.size()>=2){
       int b=hull.back(),l=hull[hull.size()-2];
       if((j-l)*(score(row[b])-score(row[l]))>=(b-l)*(score(row[j])-score(row[l])))break;
       hull.pop_back();
      } hull.push_back(j);
     }
     for(int b=1;b<(int)hull.size();b++){
      int l=hull[b-1],r=hull[b];
      for(int j=l+1;j<r;j++)row[j]=(row[l]*(r-j)+row[r]*(j-l))*recip(r-l);
     }
    }
    for(int i=0;i<=N;i++)for(int j=0;j<i;j++){
     improve(tab[i][j],tab[j][i]);tab[j][i]=tab[i][j];
    }
   }
   out.push_back(tab[0][0]);
  }
  return out;
 }
};

int bin(int n,int k){if(k<0||k>n)return 0;int p=1;for(int j=1;j<=k;j++)p=p*(n+1-j)/j;return p;}
I prod(I z,int offset,int m){
 I p=1;for(int i=0;i<m;i++)p=p*(1-(offset+i)*z)/(i+1);return p;
}
I ratio(I z,int k){return powi(root((1-z)/2),k)/prod(z,0,k);}
I eig(P p,I z,int k,int j){
 I total;
 for(int r=0;r<=k;r++){
   I s;
   for(int d=0;d<=min(j,r);d++)if(r-d<=k-j)
    s=s+((d%2?-1:1)*bin(j,d)*bin(k-j,r-d))*powi(z,d)*prod(z,k+j,r-d);
   total=total+p.c[ix(k,r)]*bin(2*r,r)*s/(bin(k,r)*prod(z,k,r));
 }
 return ratio(z,k)*total;
}
struct Cert{
 int H;
 vector<P> x,y;
 Cert(int h,int j1,int j2,int c):H(h){
   x=Scheme(h,j1,c).solve();
   y=Scheme(h,j2,c).solve();
 }
 // Weights proportional to the binomial law, center term 1.
 // n=0 denotes an interval in inverse size, entirely beyond table length.
 Real least[5]={1,1,1,1,1};
 int boxes=0;
 void evaluate(I z,int n){
  assert(z.l>=0 && z.h<1./41);
  if(!n)assert(z.h<1./(x.size()+2));
  I d=root(1-z), w=H*root(2),b=d-w*z;
  assert(b.l>0); // verifies eligibility of the thinning probability
  int top=(int)x.size()-1;
  int center=(7*H)/5;
  if(n)center=min(center,n);
  vector<I> weights(top+1);
  weights[center]=1;
  auto adj=[&](int i){
   if(n)return w*(1-i*z)/((i+1)*b);
   return w/(i+1)*(1+z*(w-i+recip(1+d))/b);
  };
  for(int i=center-1;i>=0;i--)
    weights[i]=weights[i+1]/adj(i);
  for(int i=center;i<top &&(!n||i<n);i++)
    weights[i+1]=weights[i]*adj(i);
  I mass;P neg,pos;
  for(int i=0;i<=top;i++){
   neg=neg+x[i]*weights[i];pos=pos+y[i]*weights[i];mass=mass+weights[i];
  }
  if(!n||n>top){
   I r=adj(top);
   assert(r.h<1);mass=mass+I(0,(weights[top]*r/(1-r)).h);
  }
  I beta=d/(d+root(2));
  I u=pos.c[Q],v=0-neg.c[Q];
  assert(v.l>0 && u.l>0);
  P mix=(neg*u+pos*v)*recip(u+v);
  I vac=mix.c[A];
  Real margin[5]={dn(min(u.l,v.l)/mass.h),((vac-beta*mass)/mass).l,1,1,((vac-ratio(z,F)*mix.c[W])/mass).l};
  for(int k=3;k<=L;k++)for(int j=0;j<=k;j++){
    I gap=(vac-eig(mix,z,k,j))/mass;
    assert(gap.l>0.0001);margin[k-1]=min(margin[k-1],gap.l);
  }
  for(int i=0;i<5;i++){
    if(!(margin[i]>0)){printf("FAIL n=%d z=%.10g i=%d margin=%.9g\n",n,z.h,i,margin[i]);fflush(stdout);}
    assert(margin[i]>0.0001);
    least[i]=min(least[i],margin[i]);
  }
  ++boxes;
 }
 void report(){
   printf("H %d boxes %d   ",H,boxes);
   for(auto t:least)printf("  %.9g",t);
   puts("");fflush(stdout);
 }
};
int main(int argc,char** argv){
 assert(std::bit_cast<U64>(1.0)==0x3ff0000000000000ULL);
 assert(up(0.0)>0 && dn(0.0)<0 && up(-tiny)==0.0);
 assert(up(1)==std::nextafter(1.,2.) && dn(-1)==std::nextafter(-1.,-2.));
 assert(argc==1 || argc==2);
 if(argc==2){
  // Negative controls intentionally terminate on a certificate assertion.
  if(argv[1][0]=='s'){Cert bad(30,400,400,520);bad.evaluate(recip(43),43);}
  else if(argv[1][0]=='p'){Cert bad(30,400,39,520);bad.evaluate(recip(42),42);}
  else return 3;
  return 0;
 }
 assert(std::fegetround()==FE_TONEAREST);
 struct Job{int H,M,P,c,l,h;};
 int cursor=43;
 for(auto job:{Job{30,400,39,520,43,61},Job{43,400,67,517,62,85},
               Job{60,450,90,512,86,124},Job{88,500,143,510,125,500}}){
   auto [h,j1,j2,c,lo,hi]=job;
   assert(lo==cursor && hi>=lo);cursor=hi+1;
   Cert test(h,j1,j2,c);
   for(int n=lo;n<=hi;n++)test.evaluate(recip(n),n);
   test.report();
   if(h==88){
    int boxes=2048;
    for(int i=0;i<boxes;i++)
      test.evaluate(I(i?(I(i)/(hi*boxes)).l:0,(I(i+1)/(hi*boxes)).h),0);
    test.report();assert(test.boxes==hi-lo+1+boxes);
   }
 }
 assert(cursor==501);
 puts("PASS   n >= 43   (458 singletons + 2048 reciprocal-size intervals)");
}
