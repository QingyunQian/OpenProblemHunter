// Single-thread NVT crossover test. SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using Vec=std::array<double,3>;
constexpr int N=320;
struct Pair{int i,j,m;};
Vec X[N],V[N],F[N],ref[N],anchor[N],box,inv;
int type[N];
double sig[3]={1.,.8,.88},eps[3]={1.,1.5,.5},skin=.36;
std::vector<Pair> list;
struct Data{double U=0,W=0,U12=0,U6=0,newshift=0;int bonds[3]={0,0,0};};
double delta(int i,int j,Vec& a){
    double r=0;
    for(int k=0;k<3;k++){
        double x=X[i][k]-X[j][k];
        a[k]=x-box[k]*std::nearbyint(x*inv[k]);
        r+=a[k]*a[k];
    }
    return r;
}
Data force(bool update=false){
    Data data;
    for(int i=0;i<N;i++){
        double r=0;
        for(int k=0;k<3;k++){
            F[i][k]=0;
            double x=X[i][k]-ref[i][k];r+=x*x;
        }
        if(r>=.25*skin*skin)update=true;
    }
    if(update){
        list.clear();
        for(int i=0;i<N;i++){
            ref[i]=X[i];
            for(int j=0;j<i;j++){
                int m=type[i]+type[j];
                double R=2.5*sig[m]+skin;
                Vec d;
                if(delta(i,j,d)<R*R)list.push_back({i,j,m});
            }
        }
    }
    for(auto p:list){
        int i=p.i,j=p.j,m=p.m;
        Vec d;
        double r=delta(i,j,d),s=sig[m]*sig[m];
        if(r>=6.25*s)continue;
        double h=s/r,b=h*h*h,c=4*eps[m]*b,u=c*b;
        double w=4*u-2*c;
        data.W+=w;
        data.U12+=u;
        data.U6-=c;
        data.newshift+=4*eps[m]*(.004096-.004096*.004096);
        if(r<1.69*s)data.bonds[m]++;
        double f=3*w/r;
        for(int k=0;k<3;k++){
            F[i][k]+=f*d[k];F[j][k]-=f*d[k];
        }
    }
    data.U=data.U12+data.U6+data.newshift;
    return data;
}
int main(int argc,char** argv){
    if(argc!=5&&argc!=6)return 2;
    int duration=argc==6?std::atoi(argv[5]):1;
    if(duration<1)return 2;
    double rho=std::atof(argv[1]),T=std::atof(argv[2]);
    int seed=std::atoi(argv[3]),refine=std::atoi(argv[4]);
    std::mt19937 gen(seed);
    std::normal_distribution<double> normal;
    for(int i=0;i<N;i++)type[i]=i<N/5;
    std::shuffle(type,type+N,gen);
    double a=std::cbrt(4/rho);
    box={4*a,4*a,5*a};
    for(int k=0;k<3;k++)inv[k]=1/box[k];
    int t=0;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)for(int k=0;k<10;k++)if((i+j+k)%2==0){
        X[t]={i*a/2,j*a/2,k*a/2};
        for(double& x:V[t])x=normal(gen)*std::sqrt(3*T);
        t++;
    }
    force(true);
    double dt=.002*std::sqrt(.68/T)*std::cbrt(1.2/rho)/refine;
    double c=std::exp(-.002/refine);
    for(int it=-(8000+20000*duration)*refine;it<=40000*duration*refine;it++){
        double temp=it<-20000*duration*refine?3*T:T;
        double noise=std::sqrt((1-c*c)*temp);
        for(int i=0;i<N;i++)for(int k=0;k<3;k++){
            double v=V[i][k]+.5*dt*F[i][k];
            V[i][k]=c*v+noise*normal(gen);
            X[i][k]+=.5*dt*(v+V[i][k]);
        }
        Data d=force();
        for(int i=0;i<N;i++)for(int k=0;k<3;k++)V[i][k]+=.5*dt*F[i][k];
        if(it==0)std::copy(X,X+N,anchor);
        if(it<=0||it%(10*duration*refine))continue;
        Vec cm={0.,0.,0.};
        double K=0,msd=0;
        for(int i=0;i<N;i++)for(int k=0;k<3;k++){
            double dx=X[i][k]-anchor[i][k];
            K+=V[i][k]*V[i][k];
            msd+=dx*dx/N;
            cm[k]+=dx/N;
        }
        for(double m:cm)msd-=m*m;
        std::printf("%.3f %.3f %d %d %d %.10f %.10f %.10f %.10f %.10f %.7f %.7f %d %d %d\n",rho,T,seed,refine,it/(duration*refine),
            d.U,d.W,d.U12,d.U6,d.newshift,K/(3*N*T),msd,d.bonds[0],d.bonds[1],d.bonds[2]);
    }
}
