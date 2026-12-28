// C++17. Run ./refine N where h=1/N. Columns as in header.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <vector>
using namespace std;
void trial(int N,int R,double g,double v,int extra) {
  const int n=(R+13+extra)*N,m=2*n+3,mid=n+1,Z=(n+2)*m;
  const double h=1./N,dt=h*.35,gam=1/sqrt(1-v*v),start=-(R+6.)/v,end=-start+(R==4?17:5);
  vector<double> mat(Z),damp(Z),u(Z),prev(Z),ref(m),lo(n+1),hi(n+1);
  for(int i=1;i<=n;i++){
    double r=(i-.5)*h;
    lo[i]=(1-h/(2*r))*N*N;hi[i]=(1+h/(2*r))*N*N;
    for(int j=1;j<m-1;j++){
      double z=(j-mid)*h;
      int k=i*m+j;
      if(hypot(r,z)<R+h)
        for(double a:{-.375,-.125,.125,.375})for(double b:{-.375,-.125,.125,.375})
          if(hypot(r+h*a,z+h*b)<R)mat[k]+=g*(1+a*h/r)/16.;
      damp[k]=.8*dt*pow(clamp((max(r,abs(z))-(n*h-5))/5,0.,1.),2);
      if(hypot(r,z)<R) u[k]=-.6;
    }
  }
  // relax static deficit u=a-1 with red-black SOR until stationary.
  int sub=(R+14)*N;
  for(int it=0;it<30000;it++){
    double err=0.;
    for(int t=0;t<2;t++)for(int i=1;i<=sub;i++){
      for(int j=mid-sub+((i+t)&1);j<=mid+sub;j+=2){
        int k=i*m+j;
        double x=1+u[k];
        double d=(lo[i]*u[k-m]+hi[i]*u[k+m]+N*N*(u[k-1]+u[k+1]-4*u[k])+x*(2-2*x*x-mat[k]))/(4*N*N+mat[k]+6*x*x-2);
        u[k]+=(2.-3./N)*d;
        err=max(err,abs(d));
      }
    }
    if(err<1.e-13)break;
    if(it==29999)abort();
  }
  for(int j=1;j<m-1;j++){
      double z=(j-mid)*h, aa=tanh((z-v*start)*gam),bb=tanh((z-v*(start-dt))*gam);
      for(int i=1;i<=n;i++){
        int k=i*m+j;
        prev[k]=u[k]*bb;u[k]*=aa;
      }
  }
  double last[4]={},first[4]={},c=0.,dose=0.;int counts[4]={};
  for(int s=0;start+s*dt<end;s++){
    double t=start+s*dt;
    for(int j=1;j<m-1;j++)ref[j]=tanh(((j-mid)*h-v*t)*gam);
    double a[4]={u[m+mid-R*N]+ref[mid-R*N],u[m+mid]+ref[mid],u[m+mid+R*N]+ref[mid+R*N],
                 .5*(u[m*R*N+mid]+u[m*(R*N+1)+mid])+ref[mid]};
    if(s==0)c=a[2];
    dose+=dt*(c*c-a[2]*a[2]);
    for(int j=0;j<4;j++){
      if(!isfinite(a[j]))abort();
      if(s&&(last[j]<0)!=(a[j]<0)){
        if(!counts[j])first[j]=t-dt*a[j]/(a[j]-last[j]);
        counts[j]++;
      }
      last[j]=a[j];
    }
    for(int i=1;i<=n;i++){
      #pragma omp simd
      for(int j=1;j<m-1;j++){
        int k=i*m+j;
        double y=u[k],z=ref[j],x=y+z;
        double dd=lo[i]*u[k-m]+hi[i]*u[k+m]+N*N*(u[k-1]+u[k+1]-4*y)
                      +2*y*(1-x*x-x*z-z*z)-mat[k]*x;
        prev[k]=(2*y-(1-damp[k])*prev[k]+dt*dt*dd)/(1+damp[k]);
      }
    }
    u.swap(prev);
  }
  cout<<N<<" "<<R<<" "<<g<<" "<<v;
  for(double y:first)cout<<" "<<y;
  cout<<" "<<dose<<" "<<c;
  for(int j:counts)cout<<" "<<j;
  cout<<endl;
}
int main(int argc,char**argv){
  int N=argc>1?atoi(argv[1]):5;
  if(N<4||N>64)return 2;
  cout<<setprecision(8)<<"N R g v upstream center downstream equator deficit start_down changes_U_C_D_E\n";
  for(double g:{.4,4.,12.})trial(N,2,g,.25,30);
  trial(N,2,4,.55,16);trial(N,1,4,.25,26);trial(N,4,4,.25,43);
  trial(N,2,0,.25,3);
}
