#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
// Input packed as all x then all y, active first. env rows per point E(x0), gradient, Hessian due to omitted exterior
extern "C" void exterior(int m,int p,int n, const double*x, double*env){
 const double*y=x+n;
 for(int i=0;i<m;i++){
  double gx=0,gy=0,xx=0,xy=0,yy=0;
  #pragma omp simd reduction(+:gx,gy,xx,xy,yy)
  for(int j=p;j<n;j++){
   double u=x[i]-x[j],v=y[i]-y[j],s=1/(u*u+v*v),r=s*sqrt(s),w=3*r*s;
   gx-=r*u;gy-=r*v;xx+=w*u*u-r;xy+=w*u*v;yy+=w*v*v-r;
  }
  env[5*i]=gx;env[5*i+1]=gy;env[5*i+2]=xx;env[5*i+3]=xy;env[5*i+4]=yy;
 }
}
extern "C" double fg(int m,int p,int n, const double*ref,const double*env, const double*X,double*grad){
 const double *Y=X+p,*y=ref+n;
 double total=0.;
 for(int i=0;i<m;i++){
  double x0=X[i],y0=Y[i],gx=0,gy=0,e=0;
  #pragma omp simd reduction(+:gx,gy,e)
  for(int j=0;j<m;j++){
   double u=x0-X[j],v=y0-Y[j];
   double r=1./sqrt(u*u+v*v+(i==j?1.0:0.0)),w=r*r*r;
   e+=r;gx-=w*u;gy-=w*v;
  }
  e*=.5;
  #pragma omp simd reduction(+:gx,gy,e)
  for(int j=m;j<p;j++){
   double u=x0-X[j],v=y0-Y[j];
   double r=1./sqrt(u*u+v*v),w=r*r*r;
   e+=r;gx-=w*u;gy-=w*v;
  }
  auto t=env+5*i;
  double dx=x0-ref[i],dy=y0-y[i];
  double hx=t[2]*dx+t[3]*dy,hy=t[3]*dx+t[4]*dy;
  total+=e+dx*(t[0]+.5*hx)+dy*(t[1]+.5*hy);
  grad[i]=gx+t[0]+hx;grad[i+m]=gy+t[1]+hy;
 }
 return total;
}
