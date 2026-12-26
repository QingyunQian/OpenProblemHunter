// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <cassert>
using namespace std;
const int N=196;
const double pi=acos(-1.),L=sqrt(pi*N*(1+1.4*1.4)/(.94*8));
struct R{
    double x=0,y=0;
    R operator+(R a)const{return {x+a.x,y+a.y};}
    R operator-(R a)const{return {x-a.x,y-a.y};}
    R operator*(double s)const{return {x*s,y*s};}
};
double dot(R a,R b){return a.x*b.x+a.y*b.y;}
double sq(R a){return dot(a,a);}
R wrap(R r){return r-R{nearbyint(r.x/L),nearbyint(r.y/L)}*L;}
using P=array<R,N>;
using D=array<double,N>;
double rad(int i){return i%2?.7:.5;}
struct contacts{
    vector<pair<int,int>> pairs;
    P last;
    double operator()(const P &x,P &F){
        bool update=pairs.empty();
        for(int i=0;i<N&&!update;i++)update=sq(x[i]-last[i])>.10*.10;
        if(update){
            pairs.clear();last=x;
            for(int i=0;i<N;++i)for(int j=0;j<i;++j){
                double d=rad(i)+rad(j)+.201;
                if(sq(wrap(x[i]-x[j]))<d*d)pairs.emplace_back(i,j);
            }
        }
        F={};double u=0;
        for(auto [i,j]:pairs){
            R r=wrap(x[i]-x[j]);
            double a=rad(i)+rad(j),d2=sq(r);
            if(d2<a*a){
                double d=sqrt(d2);
                R p=r*((a-d)/d);
                F[i]=F[i]+p;F[j]=F[j]-p;u+=.5*(a-d)*(a-d);
            }
        }
        return u;
    }
};
double fire(P &x){
    P v={},f;
    double dt=.04,alpha=.1;
    contacts C;
    int k=0;
    for(int iter=0;iter<50000;iter++){
        double u=C(x,f),ff=0,vv=0,p=0;
        for(int i=0;i<N;i++){
            v[i]=v[i]+f[i]*dt;
            ff+=sq(f[i]);vv+=sq(v[i]);p+=dot(v[i],f[i]);
        }
        if(ff<1.e-16)return u;
        if(p>0){
            double a=alpha*sqrt(vv/ff);
            for(int i=0;i<N;i++)v[i]=v[i]*(1-alpha)+f[i]*a;
            if(++k>5){dt=min(.20,dt*1.1);alpha*=.99;}
        }else{v={};dt*=.5;alpha=.1;k=0;}
        for(int i=0;i<N;i++)x[i]=x[i]+v[i]*dt;
    }
    throw runtime_error("quench");
}
P field(const P &x,int band,mt19937 &g){
    normal_distribution<double> G;
    P f={};
    for(int m=band;m<band+2;m++){
        double a=G(g),b=G(g),c=G(g),d=G(g);
        for(int i=0;i<N;i++){
            double X=x[i].x*m*2*pi/L,Y=x[i].y*m*2*pi/L;
            f[i]=f[i]+R{a*cos(Y)+b*sin(Y),c*cos(X)+d*sin(X)};
        }
    }
    R mean=accumulate(f.begin(),f.end(),R{})*(1./N);
    double s=0;
    for(R &r:f){r=r-mean;s+=sq(r);}
    for(R &r:f)r=r*sqrt(N/s);
    return f;
}
struct Patch{
    const P &x;
    array<vector<int>,N> near;
    Patch(const P &x):x(x){
        for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j&&sq(wrap(x[j]-x[i]))<1.95*1.95)near[i].push_back(j);
    }
    D measure(const P &u,bool affine){
        D val;
        for(int i=0;i<N;i++){
            R X={},Y={},a={},b={};
            for(int j:near[i]){
                R r=wrap(x[j]-x[i]),p=u[j]-u[i];
                X=X+r*r.x;Y=Y+r*r.y;
                a=a+r*p.x;b=b+r*p.y;
            }
            double d=X.x*Y.y-X.y*Y.x;
            assert(d>1.e-6);
            auto row=[&](R z){return R{z.x*Y.y-z.y*Y.x,z.y*X.x-z.x*X.y}*(1/d);};
            a=row(a);b=row(b);
            if(affine)val[i]=sq({a.x-b.y,a.y+b.x});
            else{
                double s=0;
                for(int j:near[i]){
                    R r=wrap(x[j]-x[i]);
                    s+=sq(u[j]-u[i]-R{dot(a,r),dot(b,r)});
                }
                val[i]=s/near[i].size();
            }
        }
        return val;
    }
    D top(const P &u){
        D d=measure(u,true),t=d;
        nth_element(t.begin(),t.begin()+N*3/4,t.end());
        for(double &v:d)v=v>=t[N*3/4];
        assert(accumulate(d.begin(),d.end(),0.)==N/4);
        return d;
    }
};
int main(int argc,char**argv){
    int samples=atoi(argv[1]),sub=atoi(argv[2]),seed=atoi(argv[3]);
    double load=atof(argv[4]),dt=1./sub;
    uniform_real_distribution<double> U;
    for(int run=0;run<samples;run++){
        mt19937 g(seed+run);
        P x;
        for(R &r:x)r={L*U(g),L*U(g)};
        double E0=fire(x);
        Patch M(x);
        for(int band:{1,3}){
            P first=field(x,band,g);
            D prediction=M.top(first),control=M.top(field(x,band,g));
            for(int tau:{0,64,16,4,1}){
                mt19937 h(seed+run+100000*band+3000000*tau);
                contacts C;
                P y=x,drive=first,average={},F;
                array<P,24> snapshot;
                for(int step=0;step<24;step++){
                    if(step&&tau&&U(h)<1.-exp(-1./tau))drive=field(x,band,h);
                    for(int i=0;i<N;i++)average[i]=average[i]+drive[i];
                    for(int j=0;j<sub;j++){
                        C(y,F);
                        for(int i=0;i<N;i++)y[i]=y[i]+(F[i]+drive[i]*load)*dt;
                    }
                    if(tau==0)snapshot[step]=y;
                }
                D total=M.top(average);
                double E1=fire(y);
                for(int i=0;i<N;i++)y[i]=y[i]-x[i];
                D residual=M.measure(y,false);
                D times={};
                if(!tau){
                    for(int t=0;t<24;t++){
                        P z;
                        for(int i=0;i<N;i++)z[i]=snapshot[t][i]-x[i];
                        D q=M.measure(z,false);
                        for(int i=0;i<N;i++)if(!times[i]&&q[i]>.01)times[i]=t+1;
                    }
                }
                for(double cut:{.025,.04}){
                    int count=0,a=0,b=0,c=0;
                    vector<int> onset;
                    for(int i=0;i<N;i++)if(residual[i]>cut){
                        bool cluster=false;
                        for(int j:M.near[i])if(residual[j]>cut)cluster=true;
                        if(cluster){if(times[i])onset.push_back(times[i]);count++;a+=prediction[i];b+=control[i];c+=total[i];}
                    }
                    sort(onset.begin(),onset.end());
                    int span=onset.size()<5?-1:onset[onset.size()*9/10]-onset[onset.size()/10];
                    cout<<run<<" "<<band<<" "<<tau<<" "<<cut<<" "<<count<<" "<<a<<" "<<b<<" "<<c<<" "<<E0<<" "<<E1<<" "<<span<<" "<<onset.size()<<'\n';
                }
            }
        }
    }
}
