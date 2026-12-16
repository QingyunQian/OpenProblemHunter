// PC-90086. Check the packed syndromes and recover a known upper witness.
// Use the same matching program as in the eight-vertex exclusion.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main unused_eight_entry
#include "eight.cpp"
#undef main
#pragma GCC diagnostic pop
#include <sstream>

int main(int argc,char** argv) {
    require(argc==3);
    for(unsigned k=0;k<15;++k)for(unsigned t=0;t<512;++t) {
        U val=U(t)<<(9*k);
        for(unsigned j=0;j<135;++j){
            unsigned expected=(j/9==k ? ((t>>(j%9))&1) : 0);
            require(((val>>j)&1)==expected);
        }
    }
    std::ifstream in(argv[1]);
    require(bool(in>>m>>logical_bits) && m==15 && logical_bits==4);
    perms.resize(m);
    for(auto& p:perms) for(int& x:p) require(bool(in>>x));
    std::vector<Edge> edges(36*m);
    for(auto& e:edges)require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
    audit(edges);
    for(auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
    std::ifstream witness(argv[2]);
    std::array<bool,540> seen{};
    std::array<int,L> degree{},s1{},s2{};
    unsigned tag=0,weight=0;
    int i;
    while(witness>>i) {
        require(i>=0 && i<540 && !seen[i]);seen[i]=true;
        auto e=edges[i];++degree[e.u];++weight;
        s1[e.u]^=e.a;s2[e.v]^=e.b;tag^=e.tag;
    }
    require(witness.eof() && weight==34 && tag);
    Mask occupied=0,free=0;
    for(i=0;i<L;i++) {
        require(!s1[i] && !s2[i]);
        if(degree[i])occupied|=bit(i);
        if(degree[i]>=5)free|=bit(i);
    }
    require(pop(occupied)==8 && pop(free)==3);
    for(i=0;i<L && pop(free)<4;i++)if(degree[i]==4)free|=bit(i);
    require(pop(free)==4);
    bound=33;
    Data d(edges,free);
    d.eight();
    require(d.st.logical==0 && d.st.boundary>0);
    std::cout<<"Packed syndrome checks 1036800. X R control weight "<<weight
        <<" tag "<<tag<<" free_mask "<<free<<" queries "<<d.queries
        <<" active_matches "<<d.st.fits<<" at_or_below_33 "<<d.st.logical
        <<" weight_34 "<<d.st.boundary<<std::endl;
}
