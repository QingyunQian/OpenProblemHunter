// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
using D = vector<double>;
using I = vector<int>;
int L,N;
vector<D> K;
mt19937_64 rng;
double U(){return (double(rng()>>11)+.5)*0x1p-53;}
void kernel(){
    const double pi=acos(-1);
    D k(N);
    for(int i=0;i<N;i++){
        double x=pow(sin(pi*(i/L)/L),2),y=pow(sin(pi*(i%L)/L),2);
        double g=i? -8*x*y/((x+y)*(x+y)) : -2;
        for(int j=0;j<N;j++)
            k[j]+=g*cos(2*pi*((i/L)*(j/L)+(i%L)*(j%L))/L)/N;
    }
    assert(abs(accumulate(k.begin(),k.end(),0.)+2)<1e-9);
    assert(k[0]<0&&k[0]>-2);
    K.assign(N,D(N));
    for(int i=0;i<N;i++) for(int j=0;j<N;j++)
        K[i][j]=k[(j/L+L-i/L)%L*L+(j%L+L-i%L)%L];
}
struct Branch {double plus,minus,slip;};
constexpr int depth=96;
vector<Branch> table;
void landscape(){
    table.resize((2*depth+1)*N);
    for(auto &b:table){
        b.plus=.1*sqrt(-log(U())); b.minus=.1*sqrt(-log(U())); b.slip=U();
    }
    for(int j=0;j<2*depth*N;j++) table[j].slip*=.5*(table[j].plus+table[j+N].minus);
}
struct State{
    I a=I(N,depth*N);
    D b=D(N),up=D(N),dn=D(N);
    double eps=0;
    bool preparing=true;
    State(){for(int i=0;i<N;i++) thresholds(i);}
    void thresholds(int i){
        assert(a[i]>0&&a[i]<2*depth*N);
        const auto &q=table[a[i]+i];
        up[i]=q.plus; dn[i]=q.minus;
    }
    void slip(int i,int d,I* hits){
        double z;
        if(preparing){
            double p=.1*sqrt(-log(U())),m=.1*sqrt(-log(U()));
            z=d*.5*U()*(d>0?up[i]+m:dn[i]+p);
            up[i]=p; dn[i]=m;
        }else {
            z=d*table[a[i]+i+(d<0?-N:0)].slip;
            a[i]+=d*N; thresholds(i);
        }
        if(hits)(*hits)[i]=1;
        const double* w=K[i].data();
        for(int j=0;j<N;j++)b[j]+=z*w[j];
    }
    // Stress b_i+2 eps. Fixed-strain avalanche, most unstable first.
    void relax(I* hits){
        for(int it=0;;it++){
            assert(it<20000);
            int j=-1,d=0;
            double r=1e-13;
            for(int i=0;i<N;i++){
                double f=b[i]+2*eps;
                if(f-up[i]>r) r=f-up[i],j=i,d=1;
                if(-f-dn[i]>r) r=-f-dn[i],j=i,d=-1;
            }
            if(j<0)break;
            slip(j,d,hits);
        }
    }
    void go(double t,I* hits=nullptr){
        int d=(t>eps)?1:-1;
        for(int it=0;;it++){
            assert(it<20000);
            int j=-1;
            double endpoint=d*2*t;
            for(int i=0;i<N;i++){
                double u=d>0?up[i]-b[i]:dn[i]+b[i];
                if(u<endpoint)endpoint=u,j=i;
            }
            if(j<0){eps=t;return;}
            assert(.5*endpoint>d*eps-1e-10);
            eps=d*.5*endpoint;
            slip(j,d,hits); relax(hits);
        }
    }
    void cycle(double t,I* hits=nullptr){
        go(t,hits);go(-t,hits);go(0,hits);
    }
    // Reflected simple walk from 0 to +M, then -M, then first return to 0.
    void walk(double t,int m,I& hits){
        int x=0;
        for(int end:{m,-m,0})while(x!=end){
            x+= x==m?-1:x==-m?1:((rng()&1)?1:-1);
            go(t*x/m,&hits);
        }
    }
};

// High-temperature random slips followed by extremal aging.
void prepare(State &s){
    for(int it=0;it<6*N;it++){
        int i=int(U()*N),d=U()<.5?1:-1;
        s.slip(i,d,nullptr);
        s.relax(nullptr);
    }
    for(int it=0;it<int(.8*N+.5);it++){
        double r=1e6;
        int j=-1,d=0;
        for(int i=0;i<N;i++){
            if(s.up[i]-s.b[i]<r)r=s.up[i]-s.b[i],j=i,d=1;
            if(s.dn[i]+s.b[i]<r)r=s.dn[i]+s.b[i],j=i,d=-1;
        }
        s.slip(j,d,nullptr); s.relax(nullptr);
    }
}

int count1(const I &x){return accumulate(x.begin(),x.end(),0);}
I diff(const State& a,const State &b){
    I c(N);
    for(int i=0;i<N;i++)c[i]=(a.a[i]!=b.a[i]);
    return c;
}
void dump(const I& x){for(int v:x)cout<<v; cout<<" ";}
void inspect(const State& t,double e,double h){
    State a=t,b=t,c=t;
    a.cycle(e-h); b.cycle(e); c.cycle(e+h);
    I inner=diff(a,t),center=diff(b,t),outer=diff(c,t);
    // Three replicas. A fixed endpoint gate, a shuffled gate, and no gate.
    I edges(N),saved[2];
    for(int trial=0;trial<3;trial++){
        State s=t;
        for(int d:{1,-1}){
            s.go(d*e);
            I protect(N);
            for(int i=0;i<N;i++){
                double gap=(d>0?s.up[i]-s.b[i]:s.dn[i]+s.b[i])-2*e;
                if(gap<=2*h)protect[i]=1;
                if(trial==0)edges[i]|=protect[i];
            }
            if(trial==0)saved[d>0]=protect;
            if(trial==1){protect=saved[d>0];shuffle(protect.begin(),protect.end(),rng);}
            if(trial==2)fill(protect.begin(),protect.end(),0);
            for(int i=0;i<N;i++)if(protect[i])s.up[i]=s.dn[i]=1e6;
            s.go(d*(e+h)); s.go(d*e);
            for(int i=0;i<N;i++)if(protect[i])s.thresholds(i);
            s.relax(nullptr);
        }
        s.go(0);
        if(!trial)assert(b.a==s.a);
        if(trial==1)cout<<count1(diff(t,s))<<" ";
        if(trial==2)assert(c.a==s.a);
    }
    dump(edges);dump(inner);dump(center);dump(outer);
}
int main(int argc,char **argv){
    const int reps=argc>1?atoi(argv[1]):72;
    for(L=16;L<=24;L+=8){
        N=L*L;kernel();
        for(int m:{8,10,12})for(int id=0;id<reps;id++){
            rng.seed(823512773+L*133911+m*7919+id);
            landscape();
            State initial;
            prepare(initial);
            initial.preparing=false;
            for(int i=0;i<N;i++){
                int j=depth*N+i;
                table[j].plus=initial.up[i];
                table[j].minus=initial.dn[i];
                table[j].slip=.5*U()*(table[j].plus+table[j+N].minus);
                table[j-N].slip=.5*U()*(table[j-N].plus+table[j].minus);
            }
            double e=.004*m;
            cout<<L<<" "<<m<<" "<<id<<" ";
            for(int t=0;t<3;t++){
                State s=initial;
                I common(N,1);
                for(int j=0;j<20;j++){
                    I hits(N);
                    if(t==0)s.cycle(e,&hits);else s.walk(e,m,hits);
                    if(j>=16) for(int i=0;i<N;i++)common[i]&=hits[i];
                }
                dump(common);
                inspect(s,e,.002);
                if(!t)inspect(s,e,.001);
            }
            cout<<"\n";
        }
    }
}
