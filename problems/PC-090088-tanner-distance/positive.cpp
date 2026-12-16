// PC-90088. Based on PC-90086 positive.cpp, now exercises every
// orientation of the 40-edge support with an arbitrary free four-set.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main unused_eight_entry
#include "eight.cpp"
#undef main
#pragma GCC diagnostic pop

int main(int argc,char** argv) {
    require(argc==3);
    for(unsigned k=0;k<17;++k)for(unsigned t=0;t<512;++t) {
        U val=U(t)<<(9*k);
        for(unsigned j=0;j<153;++j) {
            unsigned expected=(j/9==k ? ((t>>(j%9))&1) : 0);
            require(((val>>j)&1)==expected);
        }
    }
    std::cout<<"Packed bit tests "<<17*512*153<<std::endl;
    std::ifstream in(argv[1]);
    require(bool(in>>m>>logical_bits) && m==17 && logical_bits==2);
    perms.resize(m);
    for(auto& p:perms) for(int& x:p) require(bool(in>>x));
    std::vector<Edge> edges(36*m);
    for(int sector=0;sector<2;++sector)
        for(auto& e:edges)require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
    audit(edges);
    std::ifstream witness(argv[2]);
    std::array<bool,612> seen{};
    int index,weight=0;
    while(witness>>index) {
        require(index>=0 && index<612 && !seen[index]);
        seen[index]=true;
        ++weight;
    }
    require(witness.eof() && weight==40);
    for(int flip=0;flip<2;++flip) {
        if(flip)for(auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
        std::array<std::vector<Edge>,L> lists;
        std::array<int,L> source{},target{};
        Mask occupied=0;
        unsigned tag=0;
        for(int i=0;i<612;++i) {
            auto e=edges[i];
            lists[e.u].push_back(e);
            if(!seen[i])continue;
            occupied|=bit(e.u);
            source[e.u]^=e.a;
            target[e.v]^=e.b;
            tag^=e.tag;
        }
        for(int j=0;j<L;++j) require(!source[j]&&!target[j]);
        require(tag && pop(occupied)==9);
        bound=39;
        W controls=0,assignments=0,next=0;
        for(Mask f=occupied;f;f=(f-1)&occupied) if(pop(f)==4) {
            Solver s(153);
            Stats st;
            int slot=0,cost=0;
            for(int i=0;i<L;++i) if(f&bit(i))s.source(lists[i],slot++);
            Row r;
            for(int i=0;i<612;++i) if(seen[i]&&!(f&bit(edges[i].u))) {
                auto e=edges[i];++cost;
                r.syn^=U(e.b)<<(9*e.v);r.tag^=e.tag;
            }
            st.test(s,s.project(r),cost);
            require(st.boundary>=1);
            assignments+=st.assignments;
            next+=st.boundary;
            ++controls;
        }
        require(controls==126);
        std::cout<<"Z "<<(flip?'R':'L')<<" tag "<<tag<<" controls "<<controls
                 <<" assignments "<<assignments<<" weight_40 "<<next<<std::endl;
    }
}
