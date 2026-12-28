#include <iostream>
#include <algorithm>
#include <random>
#include <vector>
#include <cmath>
#include <numeric>
#include <iomanip>
#include <cassert>
using namespace std;
using V=vector<double>;
struct Site {
    double s=0,h=1,x=0;
    int age=0;
};
int main(){
    int L,M,perm,seed;
    double T,rate;
    while(cin>>L>>M>>perm>>seed>>T>>rate){
        int N=L*L, tag=N;
        V G(N);for(auto&g:G)cin>>g;assert(abs(G[0]+1)<1e-10);
        double row=accumulate(G.begin(),G.end(),0.);
        mt19937_64 gen(seed);
        auto U=[&](){return generate_canonical<double,53>(gen);};
        double dt=1./M, frac=1-exp(-dt);
        int burn=ceil(12/(dt*rate)),steps=ceil(64/(dt*rate));
        vector<V> rec(tag,V(steps)),lag(M,V(N));
        vector<Site> s(N);
        auto reset=[&](Site& z){z.h=.8+.4*U();};
        for(auto& z:s)reset(z);
        auto start=[&](Site& z){
            if(z.age)return false;
            double x=z.h-abs(z.s);
            if(x<=0 || (T>0 && U() < -expm1(-dt*exp(-x*sqrt(x)/T)))){
                z.age=M;z.x=z.s*frac;return true;
            }return false;
        };
        auto finish=[&](Site& z,double noise){
            z.s+=rate*dt+noise;
            if(z.age){
                z.s-=z.x;z.x*=1-frac;
                if(!--z.age)reset(z);
            }
            assert(abs(z.s)<10);
        };
        V p(N),delta(N),values(G.begin()+1,G.end());double sum=0,overlap=0,events=0,last=0;
        for(int t=0;t<steps+burn;t++){
            auto &hist=lag[t%M];
            for(int j=0;j<N;j++){
                p[j]=p[j]*(1-frac)-hist[j]*exp(-1.);hist[j]=0;
            }
            int active=0;
            for(int i=0;i<N;i++){
                if(start(s[i])){
                    double a=s[i].x;
                    if(perm){
                        shuffle(values.begin(),values.end(),gen);
                        for(int j=0;j<N;j++)if(j!=i) hist[j]+=a*values[j-(j>i)];
                    }else{
                        for(int j=0;j<N;j++)if(j!=i)
                            hist[j]+=a*G[((j/L-i/L+L)%L)*L+(j%L-i%L+L)%L];
                    }
                    if(t>=burn)events++;
                }
                active+=s[i].age>0;
            }
            double rel=0,now=0;
            for(int j=0;j<N;j++){
                p[j]+=hist[j];rel+=s[j].age?s[j].x:0;
                finish(s[j],p[j]);now+=s[j].s;
                if(t>=burn && j<tag)rec[j][t-burn]=p[j];
            }
            assert(abs(now-last-rate*dt*N-rel*row)<1e-8);
            last=now;
            if(t>=burn){sum+=now/N;overlap+=active>1;}
        }
        cout<<setprecision(11)<<sum/steps<<" "<<overlap/steps<<" "<<events/(rate*steps*dt*N);
        double mu=0,r2=0,r4=0,corr=0;
        for(auto& seq:rec)mu+=accumulate(seq.begin(),seq.end(),0.)/(steps*tag);
        for(auto& seq:rec)for(int t=0;t<steps;t++){
            double v=seq[t]-mu;r2+=v*v;r4+=v*v*v*v;
            if(t>=M)corr+=v*(seq[t-M]-mu);
        }
        cout<<" "<<mu/dt<<" "<<r4*tag*steps/(r2*r2)<<" "<<corr*steps/(r2*(steps-M));
        for(int l:{1,2,4,8}){
            double ss=0;
            for(auto& seq:rec){
                double y=0;
                for(int t=0;t<steps;t++){
                    y+=seq[t]-mu;
                    if(t>=l*M)y-=seq[t-l*M]-mu;
                    if(t>=l*M-1)ss+=y*y;
                }
            }
            cout<<" "<<ss/((steps-l*M+1)*tag);
        }
        for(int opt=0;opt<2;opt++){
            double zsum=0;
            for(auto& seq:rec){
                if(opt)shuffle(seq.begin(),seq.end(),gen);
                Site z;reset(z);
                for(int t=0;t<steps;t++){
                    start(z);finish(z,seq[t]);
                    if(t>=steps/4)zsum+=z.s;
                }
            }
            cout<<" "<<zsum/(tag*(steps-steps/4));
        }
        cout<<"\n";
    }
}
