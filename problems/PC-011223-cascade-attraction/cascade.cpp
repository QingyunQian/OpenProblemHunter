#include <random>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <cassert>
using namespace std;
int main(int argc,char**argv){
    assert(argc==9);
    int n=atoi(argv[1]);
    double eps=atof(argv[2]),D=atof(argv[3])*pow(2.,-1./3),step=atof(argv[4]);
    double burn=atof(argv[5]),run=atof(argv[6]);
    int seed=atoi(argv[7]),stride=atoi(argv[8]);
    assert(n<=30);
    double k[32],u[32],du[32];
    double dt=step*pow(2.,-2.*n/3),c=pow(2.,-1./3);
    long long warm=llround(burn/dt),steps=llround(run/dt);
    mt19937_64 eng(seed);
    normal_distribution<double> normal;
    double hist[32][8][8]={},weight[32]={},cdf[32][9]={},sgn[32]={},mean[32]={};
    double maximum=0.,defect=0.;
    for(int i=1;i<=n;i++){
        k[i]=ldexp(1.,i);
        u[i]=pow(k[i],-1./3);
    }
    long long count=0;
    for(long long t=-warm;t<steps;t++){
        if(t>=0 && t%stride==0){
            count++;
            int bit[32];
            for(int i=2;i<=n;i++)bit[i]=(u[i]/u[i-1]>=c);
            int past=4*bit[4]+2*bit[5]+bit[6];
            for(int j=6;j<=n-3;j++){
                double w=abs(u[j]);
                weight[j]+=w;
                mean[j]+=u[j];
                sgn[j]+=w*(u[j]<0);
                int future=4*bit[j+1]+2*bit[j+2]+bit[j+3];
                hist[j][past][future]+=w;
                double z=(u[j+1]/u[j]/c-1)/eps;
                for(int a=0;a<9;a++)cdf[j][a]+=w*(z<.5*(a-4));
            }
        }
        du[1]=dt;
        for(int j=1;j<n;j++){
            const double a=u[j],b=u[j+1],v=abs(a),kt=k[j]*dt,z=eps*eps*kt;
            const double dF=kt*a+eps*sqrt(kt*v)*normal(eng);
            du[j]+=-b*dF+z*(.25*copysign(1.,a)*(a!=0.)*b*b-.5*v*a);
            du[j+1]=a*dF-.75*z*v*b;
        }
        du[n]-=dt*D*k[n]*abs(u[n])*u[n];
        for(int i=1;i<=n;i++){
            u[i]+=du[i];
            assert(isfinite(u[i]));
            maximum=max(maximum,k[i]*dt*abs(u[i]));
        }
        if(t>=0 && t%stride==0)defect+=u[1]-D*k[n]*pow(abs(u[n]),3);
    }
    cout<<setprecision(15);
    for(int j=6;j<=n-3;j++){
        cout<<j<<' '<<count<<' '<<dt<<' '<<maximum<<' '<<defect/count<<' '<<weight[j]/count<<' '<<sgn[j]/weight[j];
        for(auto v:cdf[j])cout<<' '<<v/weight[j];
        for(auto &row:hist[j])for(double v:row)cout<<' '<<v/weight[j];
        cout<<"\n";
    }
}
