// Optional upper-bound control. Reuse the exact matching implementation but
// allow one weight-5 source in an h=6 branch, outside the 33 search budget.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main unused_nine_entry
#include "nine.cpp"
#undef main
#pragma GCC diagnostic pop
#include <sstream>

int main(int argc, char **argv) {
    require(argc==3);
    std::ifstream in(argv[1]);
    require(bool(in>>m>>logical_bits) && m==14 && logical_bits==2);
    perms.resize(m);
    for(auto& p:perms) for(int& x:p) require(bool(in>>x));
    std::vector<Edge> edges(36*m);
    for(auto& e:edges) require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
    audit(edges);
    for(auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
    std::ifstream support(argv[2]);
    std::string line;
    std::array<bool,504> seen{};
    std::array<int,L> degree{},s1{},s2{};
    int tag=0,weight=0;
    while(std::getline(support,line)) {
        if(line.empty() || line.front()=='#')continue;
        std::istringstream row(line);
        int i;
        while(row>>i) {
            require(i>=0 && i<504 && !seen[i]);seen[i]=true;
            auto e=edges[i];
            ++degree[e.u];++weight;
            s1[e.u]^=e.a;s2[e.v]^=e.b;tag^=e.tag;
        }
    }
    require(weight==34 && tag);
    Mask h=0,f=0;
    for(int i=0;i<L;i++) {
        require(!s1[i] && !s2[i]);
        if(degree[i]>=4) h|=bit(i);
        if(degree[i]>=5) f|=bit(i);
    }
    require(pop(h)==6 && pop(f)==1);
    for(int i=0;i<L && pop(f)<3;i++) if(h&bit(i)) f|=bit(i);
    int q[3]{};
    for(int i=0,k=0;i<L;i++)if((h&~f)&bit(i))
        q[k++]=i-pop(f&(bit(i)-1));
    bound=33;
    Data d(edges,f);
    d.work({{q[0],q[1],q[2],3}});
    require(d.queries==180*180*180 && d.st.logical==0 && d.st.boundary>0);
    std::cout<<"X R control: weight "<<weight<<" free_mask "<<f
             <<" queries "<<d.queries<<" active_matches "<<d.st.fits
             <<" at_or_below_33 "<<d.st.logical<<" weight_34 "<<d.st.boundary<<std::endl;
}
