// Two-dimensional soft disks. No adjustable-size moves during heating.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
using namespace std;
const double pi=acos(-1.0);
struct Disk{ double x,y,s; }; // s = squared diameter
using State=vector<Disk>;
struct Experiment {
    int n;
    double L,phi;
    mt19937_64 gen;
    double uniform(){return (gen()>>11)*0x1p-53;}
    double r(double x)const{return x-L*nearbyint(x/L);}
    double d2(Disk a,Disk b)const{
        double x=r(a.x-b.x),y=r(a.y-b.y);return x*x+y*y;
    }
    double U(Disk a,Disk b)const{
        double t=d2(a,b);
        if(t>=2.26)return 0.;
        double h=.5*(sqrt(a.s)+sqrt(b.s));
        if(t>=h*h)return 0.;
        double g=h*h/t,v=g*g*g-1;
        return v*v;
    }
    // Compact metric of positional order: mean short-range bond energy.
    double energy(State const& v)const{
        double z=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)z+=U(v[i],v[j]);
        return z;
    }
    // Label-free packing fluctuations, first four independent reciprocal modes.
    double low(State const& v)const{
        double sum=0.;
        for(auto k:array<array<int,2>,4>{{{1,0},{0,1},{1,1},{1,-1}}}){
            double c=0.,s=0.;
            for(auto p:v){
                double t=2*pi*(k[0]*p.x+k[1]*p.y)/L;
                c+=p.s*cos(t);s+=p.s*sin(t);
            }
            sum+=c*c+s*s;
        }
        return sum/(4*n*1.48*1.48);
    }
    // Bond lengths and local sixfold order on size-adjusted contact shells.
    array<double,5> order(State const& v)const{
        double mag=0,cg=0,sg=0,sd=0,sz=0;
        for(int i=0;i<n;i++){
            double c=0,s=0,t=0;
            sd+=sqrt(v[i].s);sz+=v[i].s;
            for(int j=0;j<n;j++)if(i!=j){
                double x=r(v[j].x-v[i].x),y=r(v[j].y-v[i].y);
                double rad=.64*(sqrt(v[i].s)+sqrt(v[j].s));
                if(x*x+y*y<rad*rad){
                    c+=cos(6*atan2(y,x));s+=sin(6*atan2(y,x));t++;
                }
            }
            if(t){c/=t;s/=t;}
            mag+=hypot(c,s);cg+=c;sg+=s;
        }
        sd/=n;sz/=n;
        assert(abs(sz-1.48)<1e-9);
        return {mag/n,hypot(cg,sg)/n,sd,sqrt(sz-sd*sd)/sd,sz};
    }
    Disk shift(Disk p,double step){
        p.x+=(uniform()-.5)*2*step;p.y+=(uniform()-.5)*2*step;return p;
    }
    void sweep(State &v,double st,double T){
        for(int a=0;a<n;a++){
            int i=uniform()*n;Disk b=shift(v[i],st);
            double du=0;
            for(int j=0;j<n;j++)if(i!=j)du+=U(b,v[j])-U(v[i],v[j]);
            double coin=uniform();
            if(du<=0 || (T>0 && coin<exp(-du/T)))v[i]=b;
        }
    }
    State make(int m,int seed,double f){
        n=m*m;phi=f;gen.seed(seed);
        L=sqrt(n*pi*1.48/(4*phi));
        State v;
        for(int i=0;i<n;i++)v.push_back({L*(i%m)/m,L*(i/m)/m,1.48+1.2*(double(i)/(n-1)-.5)});
        for(int j=n-1;j>0;j--)swap(v[j].s,v[int((j+1)*uniform())].s);
        for(int t=0;t<400;t++)sweep(v,.13,1.5);
        for(int t=0;t<100;t++)sweep(v,.035,0.);
        return v;
    }
    void prepare(State &v,int freeSize,int target,int seed,int sweeps){
        gen.seed(seed+812321);
        int accepted=0;
        for(int t=0;t<sweeps;t++){
            sweep(v,t<sweeps*3/4?.03:.009,0.);
            // Each proposal computes both objectives and two local energy differences.
            for(int a=0;a<n/4;a++){
                int i=uniform()*n,j=uniform()*(n-1);if(j>=i)j++;
                Disk x=v[i],y=v[j],p=x,q=y;
                double delta=.18*(uniform()-.5);
                double s=clamp(x.s+delta,max(.81,x.s+y.s-2.25),min(2.25,x.s+y.s-.81));
                if(freeSize){p.s=s;q.s=x.s+y.s-s;}
                else{p.s=y.s;q.s=x.s;}
                double before=low(v),du=U(p,q)-U(x,y);
                for(int l=0;l<n;l++)if(l!=i&&l!=j){
                    du+=U(p,v[l])+U(q,v[l])-U(x,v[l])-U(y,v[l]);
                }
                v[i]=p;v[j]=q;
                double diff=low(v)-before+du*.0002;
                if((target==0?du:diff)<-1e-12)accepted++;
                else{v[i]=x;v[j]=y;}
            }
        }
        for(int t=0;t<120;t++)sweep(v,t<60?.015:.004,0.);
        cout<<accepted<<' ';
    }
    double overlap(State const& v,State const& base,double cut){
        double x=0.,y=0.;
        for(int i=0;i<n;i++){x+=v[i].x-base[i].x;y+=v[i].y-base[i].y;}
        int count=0;
        for(int i=0;i<n;i++){
            double u=v[i].x-base[i].x-x/n,w=v[i].y-base[i].y-y/n;
            count+=u*u+w*w<cut*cut;
        }
        return double(count)/n;
    }
    void distribution(State const& v){
        array<int,6> h{};
        for(auto x:v){
            assert(x.s>.809999 && x.s<2.250001);
            h[clamp(int((sqrt(x.s)-.9)*10),0,5)]++;
        }
        for(int k:h)cout<<k<<' ';
    }
    void melt(State v,int seed,double T,int maxs){
        State base=v;gen.seed(seed+61623);
        int first=maxs+1,last=maxs+1,small=maxs+1;
        double total=0;
        State ref;int liquid=maxs/2+1;
        for(int t=1;t<=maxs;t++){
            sweep(v,.135,T);
            if(t%10)continue;
            double q=overlap(v,base,.30);
            if(q<=.5 && first>maxs)first=t;
            if(q<=.25 && last>maxs)last=t;
            if(overlap(v,base,.22)<=.5 && small>maxs)small=t;
            total+=10*q;
            if(t==maxs/2)ref=v;
            if(t>maxs/2){
                double q2=overlap(v,ref,.30);
                if(liquid>maxs/2 && q2<=.5)liquid=t-maxs/2;
            }
        }
        cout<<first<<' '<<last<<' '<<small<<' '<<total<<' '<<overlap(v,base,.30)<<' '<<energy(v)/n<<' '<<order(v)[1]<<' '<<liquid<<endl;
    }
};
int main(int argc,char **argv){
    if(argc!=8)return 1;
    int m=atoi(argv[1]),trials=atoi(argv[2]),maxs=atoi(argv[3]),prep=atoi(argv[4]),start=atoi(argv[5]);
    double phi=atof(argv[6]),T=atof(argv[7]);
    Experiment e;cout<<setprecision(10);
    for(int seed=start;seed<trials+start;seed++){
        State init=e.make(m,seed,phi);
        for(int opt=0;opt<2;opt++)for(int full=0;full<2;full++){
            State v=init;
            cout<<seed<<' '<<opt<<' '<<full<<' ';
            e.prepare(v,full,opt,seed,prep);
            cout<<e.energy(v)/e.n<<' '<<e.low(v)<<' ';
            for(double x:e.order(v))cout<<x<<' ';
            e.distribution(v);
            e.melt(v,seed,T,maxs);
        }
    }
}
