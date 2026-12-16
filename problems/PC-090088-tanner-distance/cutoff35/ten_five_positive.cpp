// Positive controls for the PC-90088 branch with five degrees of four.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main ten_five_unused_entry
#include "ten_five.cpp"
#undef main
#pragma GCC diagnostic pop

int main(int argc, char** argv) {
    require(argc==2);
    std::ifstream in(argv[1]);
    require(bool(in>>m>>logical_bits) && m==17 && logical_bits==2);
    perms.resize(17);
    for(auto& p:perms) for(auto& x:p) require(bool(in>>x));
    const int support[2][35] = {
        {48,51,64,68,102,104,121,153,170,172,189,206,214,223,245,261,274,291,
         306,308,318,325,349,357,365,374,376,393,410,427,478,495,526,557,573},
        {21,22,25,36,42,56,59,76,116,119,133,136,153,167,170,219,222,236,239,
         256,270,273,311,327,342,411,413,428,429,431,444,448,462,465,482}
    };
    bound=35;
    for(int sector=0;sector<2;sector++){
        std::vector<Edge> edges(612);
        for(auto& e:edges) require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
        audit(edges);
        int source[17]={},target[17]={},degree[17]={},tag=0;
        bool seen[612]={};
        for(int q:support[sector]){
            require(q>=0 && q<612 && !seen[q]);
            seen[q]=true;
            auto e=edges[q];
            source[e.u]^=e.a;
            target[e.v]^=e.b;
            tag^=e.tag;
            degree[e.u]++;
        }
        Mask free=0;
        int low=0;
        for(int u=0;u<17;++u) {
            require(source[u]==0 && target[u]==0);
            if(degree[u]==4) free|=bit(u);
            else if(degree[u]==3) low++;
            else require(degree[u]==0);
        }
        require(tag==0 && pop(free)==5 && representative(free) && low==5);
        // A single bit of one tag changes in this temporary copy.
        int q=support[sector][0];
        edges[q].tag ^= 1;
        Data data(edges,free);
        data.five();
        require(data.st.logical>0);
        std::cout<<(sector?'Z':'X')<<" mask "<<free<<" toggle "<<q
                 <<" profile hits "<<data.st.logical<<std::endl;
    }
}
