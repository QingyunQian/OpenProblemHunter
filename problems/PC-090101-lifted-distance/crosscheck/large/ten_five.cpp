// PC-90101. Adapted from verify.cpp for five high sources and size 10 through weight 36.
#include <string>
#include <sstream>
#include <omp.h>
#include <chrono>
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
namespace {
using U = std::bitset<216>;
using W = std::uint64_t;
using Mask = unsigned;
void require(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}
int pop(Mask s) {return std::popcount(s);}
Mask bit(int i) {return 1u << i;}
constexpr int L=18;
constexpr int b=12;
constexpr int bound=36;
struct Edge {int u,v,a,b,tag;};
struct Row {
    U syn=0;
    W x=0,y=0,z=0,last=0,fifth=0;
    unsigned tag=0;
    Row operator+(Row r) const {
        return {syn^r.syn,x^r.x,y^r.y,z^r.z,last^r.last,fifth^r.fifth,tag^r.tag};
    }
    int weight() const {
        return std::popcount(x)+std::popcount(y)+std::popcount(z)+std::popcount(last)+std::popcount(fifth);
    }
};
// The first stage eliminates one source at a time. Only the target equations
// remain after a vector is accepted by the local (source) elimination.
struct Solver {
    std::array<Row,216> pivot{};
    std::vector<Row> nulls;
    unsigned reachable=0;
    int width;
    explicit Solver(int width_):width(width_) {require(width<=216);}
    void insert(Row r) {
        for (int k=width-1;k>=0;--k) if (r.syn[k]) {
            if (pivot[k].syn.none()) {pivot[k]=r; return;}
            r=r+pivot[k];
        }
        require(r.syn.none());
        reachable|=r.tag;
        nulls.push_back(r);
    }
    void four(const std::vector<Edge>& edges,int slot,const std::vector<W>& words) {
        std::array<W,48> piv{};
        int rank=0;
        for(W m:words){
            for(int j=47;j>=0;--j)if(m>>j&1){
                if(piv[j])m^=piv[j];
                else{piv[j]=m;rank++;break;}
            }
        }
        require(rank==32);
        for(W m:piv)if(m){
            Row r;
            if(slot==0)r.x=m;
            if(slot==1)r.y=m;
            if(slot==2)r.z=m;
            if(slot==3)r.last=m;
            if(slot==4)r.fifth=m;
            for(W w=m;w;w&=w-1){
                auto e=edges[std::countr_zero(w)];
                r.syn ^= U(e.b)<<(12*e.v);
                r.tag ^= e.tag;
            }
            insert(r);
        }
    }
    void source(const std::vector<Edge>& edges,int slot) {
        std::array<int,16> basis{};
        std::array<Row,16> data{};
        require(edges.size()<=48 && slot<5);
        for (unsigned i=0;i<edges.size();++i) {
            auto e=edges[i];

            
            int a=e.a;
            Row r;
            r.syn=U(e.b)<<(b*e.v);
            r.tag=e.tag;
            // The physical masks use one slot per unrestricted source.
            if (slot==0) r.x=W(1)<<i;
            if (slot==1) r.y=W(1)<<i;
            if (slot==2) r.z=W(1)<<i;
            if (slot==3) r.last=W(1)<<i;
            if (slot==4) r.fifth=W(1)<<i;
            bool independent=false;
            for (int k=b-1;k>=0;--k) if ((a>>k)&1) {
                if (!basis[k]) {
                    basis[k]=a; data[k]=r; independent=true; break;
                }
                a^=basis[k]; r=r+data[k];
            }
            if (!independent) {require(a==0); insert(r);}
        }
    }
    Row project(Row r) const {
        for (int k=width-1;k>=0;--k) if (r.syn[k]) r=r+pivot[k];
        return r;
    }
};
struct Stats {
    int best=37,low=-1;
    Row chosen{};
    std::array<W,L> ext{};
    // fits and assignments count only affine families with some nonzero tag.
    W fits=0, assignments=0, logical=0, boundary=0, puts=0, probes=0;
    std::array<Row,49> varying{};
    // Accepted words have all five eliminated weights four or five.
    // A bit not touched by remaining null directions cannot be changed.
    void visit(const Solver& s,Row r,unsigned d) {
        const Row& v=varying[d];
        if(std::popcount(r.x&~v.x)>5 || std::popcount(r.y&~v.y)>5 ||
           std::popcount(r.z&~v.z)>5 || std::popcount(r.last&~v.last)>5 ||
           std::popcount(r.fifth&~v.fifth)>5)return;
        if(d){
            visit(s,r,d-1);
            visit(s,r+s.nulls[d-1],d-1);
            return;
        }
        ++assignments;
        if(r.tag){
            int weight=15+r.weight();
            if(weight<best){best=weight;chosen=r;}
            if(weight<=bound)++logical;
            if(weight==bound+1)++boundary;
        }
    }
    void test(const Solver& s,Row r,int cost){
        require(cost==15);
        if(r.syn.any() || !(r.tag|s.reachable))return;
        ++fits;
        visit(s,r,s.nulls.size());
    }
};
// All local words of weight 3. An entry records the physical
// positions in its source block. Sort once by degree.
struct Local {W mask;int cost;};
using Blocks=std::array<std::vector<Edge>,L>;
using Words=std::array<std::vector<Local>,L>;
void gen(const std::vector<Edge>& v, int start, int syn, W chosen, int cost,
         std::vector<Local>& out) {
    if(cost && !syn) {
        require(cost>=3);
        out.push_back({chosen,cost});
    }
    if(cost==4) return;
    for(int i=start;i<48;i++)
        gen(v,i+1,syn^v[i].a,chosen|(W(1)<<i),cost+1,out);
}
constexpr unsigned N=32, C=N, V=L-5;
using Array=std::array<unsigned,V>;
W fingerprint(U x) {
    W seed=0,h=0;
    for(int i=0;i<216;i++) {
        W y=(seed+=0x9e3779b97f4a7c15ULL);
        y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;
        y=(y^(y>>27))*0x94d049bb133111ebULL;
        if(x[i]) h^=y^(y>>31);
    }
    return h;
}
// Fingerprints only select candidate matches. When the homogeneous space
// has zero tag, equal tags cannot give a logical. The full syndrome and
// the full tag are checked on every surviving completion.
struct Table {
    struct Node {W hash;unsigned group,next,tag;};
    struct Item {unsigned id,next;};
    std::vector<Item> pool;
    std::vector<Node> nodes;
    std::vector<unsigned> heads;
    std::vector<W> filter;
    unsigned mask;
    void init(unsigned n){
        mask=std::bit_ceil(n)-1;
        heads.assign(mask+1,0);filter.assign((mask>>2)+1,0);
        pool.clear();nodes.clear();pool.reserve(n);nodes.reserve(n);
    }
    void put(W h,unsigned id,unsigned tag){
        filter[(unsigned(h)&mask)>>2]|=W(1)<<(h>>58);
        auto& head=heads[unsigned(h)&mask];
        unsigned cur=head;
        while(cur && nodes[cur-1].hash!=h)cur=nodes[cur-1].next;
        if(!cur){nodes.push_back({h,0,head,tag});head=cur=nodes.size();}
        auto& node=nodes[cur-1];
        if(node.tag!=tag)node.tag=256;
        pool.push_back({id,node.group});
        node.group=pool.size();
    }
    template<class Hit>
    void find(W h,unsigned tag,const Hit& hit)const{
        if(!(filter[(unsigned(h)&mask)>>2]>>(h>>58)&1))return;
        for(unsigned p=heads[unsigned(h)&mask];p;p=nodes[p-1].next) {
            auto& node=nodes[p-1];
            if(node.hash==h){
                if(node.tag==tag)return;
                for(unsigned q=node.group;q;q=pool[q-1].next)hit(pool[q-1].id);
                return;
            }
        }
    }
};
std::array<std::vector<W>,18> fours;
struct Search {
    Solver s{216};
    Array orig{};
    // Only the first C words of each block need table entries.
    std::vector<Row> rows=std::vector<Row>(V*C);
    std::vector<W> h=std::vector<W>(V*C);
    std::array<Stats,11> st{};
    Table small;
    unsigned maxdim;
    unsigned first=0;
    const Words* local=nullptr;
    void prepare(const Blocks& e,const Words& words,Mask f,unsigned mode) {
        local=&words; s=Solver(216);
        st={};maxdim=0;
        unsigned count=0,free=0;
        for(int i=0;i<L;i++) {
            if(f&bit(i)) {
               if((mode==0 && free<=2) || (mode==1 && free>=3))s.source(e[i],free);
               else s.four(e[i],free,fours[i]);
               free++;
            }
            else orig[count++]=i;
        }
        require(count==V && free==5 && s.nulls.size()<48);
        maxdim=s.nulls.size();
        for(unsigned d=0;d<s.nulls.size();++d){
            auto& n=s.nulls[d];
            Row& a=st[10].varying[d+1];
            a=st[10].varying[d];
            a.x|=n.x;a.y|=n.y;a.z|=n.z;a.last|=n.last;a.fifth|=n.fifth;
        }
        for(unsigned i=0;i<V;i++) {
            unsigned u=orig[i];
            Row single[48]{};
            for(int j=0;j<48;j++) {
                auto x=e[u][j];
                Row raw;
                raw.syn=U(x.b)<<(12*x.v);
                raw.tag=x.tag;
                single[j]=s.project(raw);
            }
            for(unsigned j=0;j<N;j++) {
                auto a=words[u][j];
                Row r{};
                for(W t=a.mask;t;t&=t-1) {
                    int k=std::countr_zero(t);
                    r=r+single[k];
                }
                rows[C*i+j]=r;h[C*i+j]=fingerprint(r.syn);
            }
        }
    }
    template<class... Id> void consider(int n,Id... indices) {
        unsigned label=(rows[indices].tag ^ ...);
        if(!label && !s.reachable) return;
        Row r=(rows[indices] + ...);
        int before=st[n].best;
        st[n].test(s,r,3*sizeof...(indices));
        if(st[n].best<before) {
            st[n].low=orig[first];
            st[n].ext={};
            for(unsigned idx:{unsigned(indices)...}) {
                auto u=orig[idx/C];
                st[n].ext[u]=(*local)[u][idx%C].mask;
            }
        }
    }
    void ten() {
        {
            small.init(V*(V-1)/2*N*N);
            for(unsigned i=0;i<V;i++)for(unsigned j=i+1;j<V;j++)
                for(unsigned a=i*N;a<(i+1)*N;a++)for(unsigned b=j*N;b<(j+1)*N;b++)
                    small.put(h[a]^h[b],(a<<16)|b,rows[a].tag^rows[b].tag);
            st[10].puts+=small.pool.size();
            for(unsigned i=0;i<V;i++)for(unsigned j=i+1;j<V;j++)for(unsigned k=j+1;k<V;k++){
                if(i<V/2 && k>=V/2)continue;
                st[10].probes+=N*N*N;
                unsigned used=bit(i)|bit(j)|bit(k);
                for(unsigned a=i*N;a<(i+1)*N;a++)for(unsigned b=j*N;b<(j+1)*N;b++){
                    W ab=h[a]^h[b];
                    for(unsigned c=k*N;c<(k+1)*N;++c)
                        small.find(ab^h[c],s.reachable?257u:rows[a].tag^rows[b].tag^rows[c].tag,[&](unsigned p){
                            unsigned x=p>>16,y=p&65535;
                            if(!(used&(bit(x/N)|bit(y/N))))consider(10,x,y,a,b,c);
                        });
                }
            }
        }
    }
};
bool flip;
void run(const std::vector<Edge>& input,char sector,int start,int end) {
    Blocks e;
    Words words;
    for(auto x:input) {
        if(flip) {std::swap(x.u,x.v);std::swap(x.a,x.b);}
        e[x.u].push_back(x);
    }
    for(int i=0;i<L;i++) {
        require(e[i].size()==48);
        std::array<bool,4096> seen{};
        for(auto x:e[i]) {require(!seen[x.a]);seen[x.a]=true;}
        auto& w=words[i];
        gen(e[i],0,0,0,0,w);
        std::sort(w.begin(),w.end(),[](Local a,Local b){return a.cost==b.cost ? a.mask<b.mask : a.cost<b.cost;});
        require(w.size()==N+108 && w.front().cost==3 && w[N-1].cost==3);
        for(int z=N;z<int(w.size());z++)fours[i].push_back(w[z].mask);
        w.resize(N);
        for (auto word:w) {
            unsigned i=std::countr_zero(word.mask)/6;
            require((word.mask>>(6*i))<64);
        }
    }
    std::vector<Mask> masks;
    for(Mask f=0;f<bit(L);f++) if(pop(f)==5) {
      auto rot=[](Mask f){return ((f<<6)&((1u<<18)-1))|(f>>12);};
      if(f<rot(f) && f<rot(rot(f))) for(int k=0;k<2;k++)masks.push_back(f);
    }
    require(masks.size()==5712 && 0<=start && start<end && end<=5712);
    std::vector<std::string> lines(masks.size());
    auto t=std::chrono::steady_clock::now();
    int done=0;
    #pragma omp parallel
    {
        Search a;
        #pragma omp for schedule(dynamic,1)
        for(int i=start;i<end;i++) {
            a.prepare(e,words,masks[i],i%2);
            a.ten();
            std::ostringstream out;
            out<<sector<<(flip?'R':'L')<<" "<<i<<" "<<masks[i]<<" "<<a.maxdim;
            int best=10;
            for(int j=10;j<=10;j++) {
                const auto& z=a.st[j];
                out<<" "<<z.puts<<" "<<z.probes<<" "<<z.fits<<" "<<z.assignments<<" "<<z.logical<<" "<<z.boundary;
                if(z.best<a.st[best].best) best=j;
            }
            const auto& z=a.st[best];
            out<<" "<<z.best;
            if(z.best<=36) {
                auto pos=z.ext;
                std::array<W,5> data{z.chosen.x,z.chosen.y,z.chosen.z,z.chosen.last,z.chosen.fifth};
                int k=0;
                for(int u=0;u<L;u++) if(masks[i]&bit(u)) pos[u]=data[k++];
                std::array<int,L> at{};
                int cnt=0;
                for(unsigned q=0;q<input.size();q++) {
                    int u=flip?input[q].v:input[q].u;
                    if((pos[u]>>at[u]++)&1) {out<<" "<<q;cnt++;}
                }
                require(cnt==z.best);
            }
            lines[i]=out.str();
            #pragma omp critical
            {
                ++done;
                if(z.best<=36) std::cerr<<out.str()<<" support "<<sector<<" "<<i<<" "<<z.best<<std::endl;
                if(done%20==0 || done==end-start)
                    std::cerr<<out.str()<<" "<<done<<" "<<std::chrono::duration<double>(
                        std::chrono::steady_clock::now()-t).count()<<std::endl;
            }
        }
    }
    for(int i=start;i<end;i++) std::cout<<lines[i]<<"\n";
}
} // namespace
int main(int argc,char** argv) {
    require(argc==3 || argc==5);
    require(std::string(argv[2]).size()==2 && (argv[2][0]=='X' || argv[2][0]=='Z') && (argv[2][1]=='L' || argv[2][1]=='R'));
    flip=argv[2][1]=='R';
    std::ifstream in(argv[1]);
    int m,t,g;
    require(bool(in>>m>>t>>g) && m==L && t==8 && g==1);
    for(int i=0;i<m;i++) {int j;require(bool(in>>j) && i==j);}
    for(char sector:{'X','Z'}) {
        std::vector<Edge> edges(48*L);
        for(auto& x:edges) {
            require(bool(in>>x.u>>x.v>>x.a>>x.b>>x.tag));
            require(0<=x.u && x.u<L && 0<=x.v && x.v<L);
            require(0<x.a && x.a<4096 && 0<x.b && x.b<4096 && 0<=x.tag && x.tag<(1<<t));
        }
        if(sector==argv[2][0]) run(edges,sector,argc==5?std::stoi(argv[3]):0,
                                    argc==5?std::stoi(argv[4]):5712);
    }
    in>>std::ws;
    require(in.eof());
}
