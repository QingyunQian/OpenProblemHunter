#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
#include <cmath>
#include <cassert>
using namespace std;

// Relative positions including quenched shifts, initialized directly under planting.
// Uses an exact symmetric per-particle Verlet candidate list when L/2 exceeds 1 + max_inc + 0.35,
// and independently verifies all N(N-1)/2 pair distances at every checkpoint.
template<int D>
struct Nbr {
    int j;
    double r0[D];
};

template<int D> void sample(int n, double phi, unsigned seed, int last){
    mt19937_64 gen(seed);
    auto U=[&](){return generate_canonical<double,53>(gen);};
    double L=pow((n-1+phi*D)*pow(acos(-1.),D/2.)/tgamma(1.+D/2.)/(phi*D),1./D);
    assert(L>2.);
    double halfL=0.5*L;
    auto wrap=[&](double a){return a-L*nearbyint(a/L);};
    auto fwrap=[&](double a){
        if(a>halfL) a-=L;
        else if(a<-halfL) a+=L;
        if(__builtin_expect(a>halfL || a<-halfL, 0)) return a-L*nearbyint(a/L);
        return a;
    };
    vector<double> rel0((size_t)n*n*D), dis(n*D, 0.0), y(n);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double a;
        do{
            a=0;
            for(int h=0;h<D;h++){
                double x=L*(U()-.5);
                rel0[((size_t)i*n+j)*D+h]=x; rel0[((size_t)j*n+i)*D+h]=-x;
                a+=x*x;
            }
        }while(a<1.);
    }
    double max_inc=0.7/D;
    double avail=halfL-(1.0+max_inc);
    double r_skin=(avail>0.35) ? min(0.25, 0.30*avail) : 0.0;
    double r_list=1.0+max_inc+3.0*r_skin;
    double r_list2=r_list*r_list;
    double skin2=r_skin*r_skin;

    vector<double> dis_ref(n*D, 0.0);
    vector<vector<Nbr<D>>> nbr(n);
    for(int i=0;i<n;i++){
        for(int j=0;j<i;j++){
            double r2=0.0;
            Nbr<D> eij, eji;
            eij.j=j; eji.j=i;
            for(int h=0;h<D;h++){
                double d0=rel0[((size_t)i*n+j)*D+h];
                eij.r0[h]=d0; eji.r0[h]=-d0;
                r2+=d0*d0;
            }
            if(r_skin==0.0 || r2<r_list2){
                nbr[i].push_back(eij);
                nbr[j].push_back(eji);
            }
        }
    }
    auto rebuild_one=[&](int i){
        for(const auto& e : nbr[i]){
            auto& nbj=nbr[e.j];
            for(size_t k=0;k<nbj.size();++k){
                if(nbj[k].j==i){
                    nbj[k]=nbj.back();
                    nbj.pop_back();
                    break;
                }
            }
        }
        nbr[i].clear();
        double di[D];
        for(int h=0;h<D;h++){ di[h]=dis[i*D+h]; dis_ref[i*D+h]=di[h]; }
        const double* r0_row=&rel0[(size_t)i*n*D];
        for(int j=0;j<n;j++){
            if(j==i) continue;
            const double* r0=r0_row+(size_t)j*D;
            double r2=0.0;
            for(int h=0;h<D;h++){
                double d0=fwrap(r0[h]+di[h]-dis[j*D+h]);
                r2+=d0*d0;
            }
            if(r2<r_list2){
                Nbr<D> eij, eji;
                eij.j=j; eji.j=i;
                for(int h=0;h<D;h++){ eij.r0[h]=r0[h]; eji.r0[h]=-r0[h]; }
                nbr[i].push_back(eij);
                nbr[j].push_back(eji);
            }
        }
    };

    long long acc=0;
    for(int t=1;t<=last;t++){
        for(int step=0;step<n;step++){
            int i=int(n*U()), h=int(D*U());
            double inc=(U()-.5)*1.4/D;
            bool legal=true;
            const auto& nb=nbr[i];
            const Nbr<D>* p=nb.data();
            int m=(int)nb.size();
            double di[D];
            for(int k=0;k<D;k++) di[k]=dis[i*D+k];
            di[h]+=inc;
            const double* dbase=dis.data();
            for(int idx=0;idx<m;idx++){
                int j=p[idx].j;
                const double* r0=p[idx].r0;
                const double* dj=dbase+j*D;
                double r2=0.0;
                for(int k=0;k<D;k++){
                    double d0=fwrap(r0[k]+(di[k]-dj[k]));
                    r2+=d0*d0;
                }
                if(r2<1.0){ legal=false; break; }
            }
            if(!legal) continue;
            dis[i*D+h]=di[h];
            acc++;
            if(r_skin>0.0){
                double dr2=0.0;
                for(int k=0;k<D;k++){
                    double dd=di[k]-dis_ref[i*D+k];
                    dr2+=dd*dd;
                }
                if(dr2>=skin2) rebuild_one(i);
            }
        }
        if(t==160 || t==320 || t==640 || t==1280 || t==2560 || t==5120){
            for(int i=0;i<n;i++)for(int j=0;j<i;j++){
                double r=0.0;
                for(int h=0;h<D;h++){
                    double d0=wrap(rel0[((size_t)i*n+j)*D+h]+dis[i*D+h]-dis[j*D+h]);
                    r+=d0*d0;
                }
                assert(r>=1.0-1e-10);
            }
            fill(y.begin(),y.end(),0.);
            for(int h=0;h<D;h++){
                double avg=0.0;
                for(int i=0;i<n;i++) avg+=dis[i*D+h]/n;
                for(int i=0;i<n;i++) y[i]+=D*pow(dis[i*D+h]-avg,2);
            }
            cout<<setprecision(11)<<double(acc)/(double(t)*n);
            for(double a:y) cout<<" "<<a;
            cout<<"\n";
        }
    }
}
int main(int argc,char** argv){
    int d=atoi(argv[1]),n=atoi(argv[2]),B=atoi(argv[3]); double p=atof(argv[4]);
    int b0=(argc>5)?atoi(argv[5]):0;
    for(int b=b0;b<b0+B;b++){
        unsigned seed=2870062+d*100000+n*100+b;
        if(d==3) sample<3>(n,p,seed,5120);
        else if(d==4) sample<4>(n,p,seed,5120);
        else if(d==5) sample<5>(n,p,seed,5120);
        else return 1;
    }
}
