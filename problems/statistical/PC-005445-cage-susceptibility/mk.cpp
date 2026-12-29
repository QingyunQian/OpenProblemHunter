#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
#include <cmath>
#include <cassert>
using namespace std;
// Relative positions including quenched shifts, initialized directly under planting.
template<int D> void sample(int n, double phi, unsigned seed,int last){
    mt19937_64 gen(seed);
    auto U=[&](){return generate_canonical<double,53>(gen);};
    double L=pow((n-1+phi*D)*pow(acos(-1.),D/2.)/tgamma(1.+D/2.)/(phi*D),1./D);
    assert(L>2.);
    vector<double> rel(n*n*D), dis(n*D),sq(n*n), y(n);
    auto wrap=[&](double a){return a-L*nearbyint(a/L);};
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double a;
        do{
            a=0;
            for(int h=0;h<D;h++){
                double x=L*(U()-.5);
                rel[(i*n+j)*D+h]=x; rel[(j*n+i)*D+h]=-x;
                a+=x*x;
            }
        }while(a<1.);
        sq[i*n+j]=sq[j*n+i]=a;
    }
    int acc=0;
    for(int t=1;t<=last;t++){
        for(int step=0;step<n;step++){
            int i=int(n*U()),h=int(D*U());double inc=(U()-.5)*1.4/D;
            bool legal=true;
            for(int j=0;j<n;j++) if(i!=j){
                double a=rel[(i*n+j)*D+h],v=wrap(a+inc);
                if(sq[i*n+j]+(v-a)*(v+a)<1.){legal=false;break;}
            }
            if(!legal)continue;
            dis[i*D+h]+=inc;acc++;
            for(int j=0;j<n;j++)if(i!=j){
                double a=rel[(i*n+j)*D+h],v=wrap(a+inc);
                sq[j*n+i]=sq[i*n+j]+=(v-a)*(v+a);
                rel[(i*n+j)*D+h]=v; rel[(j*n+i)*D+h]=-v;
            }
        }
        if(t==160 || t==320 || t==640 || t==1280 || t==2560 || t==5120){
            for(int i=0;i<n;i++)for(int j=0;j<i;j++){
                double r=0;
                for(int h=0;h<D;h++) r+=pow(rel[(i*n+j)*D+h],2);
                assert(r>=1-1e-10 && abs(r-sq[i*n+j])<1e-10);
            }
            fill(y.begin(),y.end(),0.);
            for(int h=0;h<D;h++){
                double avg=0;
                for(int i=0;i<n;i++)avg+=dis[i*D+h]/n;
                for(int i=0;i<n;i++)y[i]+=D*pow(dis[i*D+h]-avg,2);
            }
            cout<<setprecision(11)<<double(acc)/(t*n);
            for(double a:y)cout<<" "<<a;
            cout<<"\n";
        }
    }
}
int main(int argc,char** argv){
    int d=atoi(argv[1]),n=atoi(argv[2]),B=atoi(argv[3]); double p=atof(argv[4]);
    for(int b=0;b<B;b++){
        unsigned seed=2870062+d*100000+n*100+b;
        if(d==3)sample<3>(n,p,seed,5120);
        else if(d==4)sample<4>(n,p,seed,5120);
        else if(d==5)sample<5>(n,p,seed,5120);
        else return 1;
    }
}
