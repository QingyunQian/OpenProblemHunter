// First noncontractible cycle in the Poisson union of balls on a 3-torus.
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
#include <stdexcept>
using Vec=std::array<int,3>;
struct Node {
    double x[3],r;
    int parent,size,next;
    Vec lift;
};
struct Box {
    int L;
    std::vector<int> head;
    std::vector<Node> v;
    explicit Box(int side):L(side),head(L*L*L,-1){v.reserve(10*L*L*L);}
    int idx(int a,int b,int c)const{
        return (((a+L)%L)*L+(b+L)%L)*L+(c+L)%L;
    }
    int root(int a){
        int p=v[a].parent;
        if(a==p)return a;
        int t=root(p);
        for(int j=0;j<3;j++)v[a].lift[j]+=v[p].lift[j];
        return v[a].parent=t;
    }
    bool link(int a,int b,Vec o){
        // image index of b minus image index of a equals o.
        int i=root(a),j=root(b);
        for(int d=0;d<3;d++)o[d]+=v[a].lift[d]-v[b].lift[d];
        if(i==j)return o!=Vec{0,0,0};
        if(v[i].size<v[j].size){
            std::swap(i,j);for(int &k:o)k=-k;
        }
        v[j].parent=i;v[j].lift=o;v[i].size+=v[j].size;
        return false;
    }
    bool put(Node a){
        int n=int(v.size());
        a.parent=n;a.size=1;
        v.push_back(a);
        Vec lo{},hi{};
        for(int d=0;d<3;d++){
            lo[d]=int(std::floor(a.x[d]-a.r-1));
            hi[d]=int(std::floor(a.x[d]+a.r+1));
        }
        for(int i=lo[0];i<=hi[0];i++)for(int j=lo[1];j<=hi[1];j++)for(int k=lo[2];k<=hi[2];k++){
            Vec z{i,j,k},o{};
            double x[3];
            for(int d=0;d<3;d++){
                o[d]=(z[d]>=L)-(z[d]<0);
                x[d]=a.x[d]-L*o[d];
            }
            for(int m=head[idx(i,j,k)];m>=0;m=v[m].next){
                const auto& b=v[m];
                double dx=x[0]-b.x[0],dy=x[1]-b.x[1],dz=x[2]-b.x[2];
                if(dx*dx+dy*dy+dz*dz<=(a.r+b.r)*(a.r+b.r)&&link(n,m,o))return true;
            }
        }
        int cell=idx(int(a.x[0]),int(a.x[1]),int(a.x[2]));
        v[n].next=head[cell];head[cell]=n;return false;
    }
};
int main(int argc, char **argv){
    Box test(6);
    for(int i=0;i<6;i++){
        Node a{};a.r=.51;a.x[0]=i+.25;
        if(test.put(a)!=(i==5))throw std::runtime_error("cycle");
    }
    Box across(6);
    for(double x:{.1,5.9,.3}){Node a{};a.r=.3;a.x[0]=x;if(across.put(a))throw std::runtime_error("seam");}
    std::cout<<std::setprecision(15);
    if(argc!=2)throw std::runtime_error("supply side 20, 28 or 40");
    int L=std::stoi(argv[1]);
    if(L!=20&&L!=28&&L!=40)throw std::runtime_error("bad side");
    {
        std::mt19937_64 gen(48135423+L);
        auto unif=[&](){return ((gen()>>12)+.5)*0x1p-52;};
        for(int rep=0;rep<(L==40 ? 256 : 512);rep++){
            Box b(L);double clock=0;
            for(;;){
                clock-=std::log(unif());Node a{};
                for(auto &x:a.x)x=unif()*L;
                a.r=1-std::pow(unif(),.2);
                if(b.put(a))break;
            }
            std::cout<<L<<" "<<rep<<" "<<b.v.size()<<" "<<clock/(L*L*L)<<"\n";
        }
        std::cout.flush();
    }
}
