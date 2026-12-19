// Compile after creating fast.hpp from the code before main in larger.cpp.
// Direct all-pairs intersections and BFS winding check. No bins or union-find.
#include "fast.hpp"
#include <utility>
using Edge=std::pair<int,Vec>;
using Points=std::vector<Node>;

bool bfs_wrap(const Points& points,int L){
    int n=int(points.size());
    std::vector<std::vector<Edge>> adj(n);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double dist=0;
        Vec shift{},inverse{};
        for(int d=0;d<3;d++){
            double delta=points[j].x[d]-points[i].x[d];
            shift[d]=-int(std::round(delta/L));
            inverse[d]=-shift[d];
            delta+=L*shift[d];
            dist+=delta*delta;
        }
        if(dist<=std::pow(points[i].r+points[j].r,2)){
            adj[i].push_back({j,shift});
            adj[j].push_back({i,inverse});
        }
    }
    std::vector<bool> seen(n);
    std::vector<Vec> heights(n);
    for(int k=0;k<n;k++)if(!seen[k]){
        std::vector<int> queue{k};
        seen[k]=true;
        for(size_t p=0;p<queue.size();p++){
            int x=queue[p];
            for(auto e:adj[x]){
                int y=e.first;
                Vec h=heights[x];
                for(int d=0;d<3;d++)h[d]+=e.second[d];
                if(seen[y]){
                    if(h!=heights[y])return true;
                }else{
                    seen[y]=true;
                    heights[y]=h;
                    queue.push_back(y);
                }
            }
        }
    }
    return false;
}
int main(){
    std::mt19937_64 gen(119303);
    auto u=[&](){return ((gen()>>12)+.5)*0x1p-52;};
    for(int side:{5,6,8}){
        for(int trial=0;trial<24;trial++){
            Box fast(side);
            Points p;
            for(;;){
                Node a{};
                for(double &x:a.x)x=u()*side;
                a.r=1-std::pow(u(),.2);
                p.push_back(a);
                if(fast.put(a))break;
            }
            if(!bfs_wrap(p,side))throw std::runtime_error("premature stop");
            p.pop_back();
            if(bfs_wrap(p,side))throw std::runtime_error("missed earlier stop");
        }
        std::cout<<"L "<<side<<" all 24 before/after comparisons passed\n";
    }
}
