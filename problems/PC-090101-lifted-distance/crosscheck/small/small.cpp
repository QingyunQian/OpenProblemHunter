// PC-90101. Case 7, orbit reduction, weight 36, occupied sources through eight.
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
    W x=0,y=0,z=0,last=0;
    unsigned tag=0;
    Row operator+(Row r) const {
        return {syn^r.syn,x^r.x,y^r.y,z^r.z,last^r.last,tag^r.tag};
    }
    int weight() const {
        return std::popcount(x)+std::popcount(y)+std::popcount(z)+std::popcount(last);
    }
};
// The first stage eliminates one source at a time. Only the target equations
// remain after a vector is accepted by the local (source) elimination.
struct Solver {
    std::array<Row,216> pivot{};
    std::vector<Row> nulls;
    std::array<Row,48> busy{};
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
        require(nulls.size()+1<busy.size());
        auto &h=busy[nulls.size()+1],&q=busy[nulls.size()];
        h.x=q.x|r.x;h.y=q.y|r.y;h.z=q.z|r.z;h.last=q.last|r.last;
        nulls.push_back(r);
    }
    void source(const std::vector<Edge>& edges,int slot) {
        std::array<int,16> basis{};
        std::array<Row,16> data{};
        require(edges.size()<=48 && slot<4);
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
    int best=37;
    Row chosen{};
    std::array<W,L> ext{};
    // fits and assignments count only affine families with some nonzero tag.
    W fits=0, assignments=0, logical=0, boundary=0, puts=0, probes=0;
    void visit(const Solver &s,Row r,int cost,int floor,int d){
        ++assignments;
        const auto &m=s.busy[d];
        int lower=std::max(floor,std::popcount(r.x & ~m.x))
                 +std::max(floor,std::popcount(r.y & ~m.y))
                 +std::max(floor,std::popcount(r.z & ~m.z))
                 +std::max(floor,std::popcount(r.last & ~m.last));
        if(cost+lower>bound)return;
        if(!d){
            if(r.tag && cost+r.weight()<=bound){
                ++logical;
                if(cost+r.weight()<best){best=cost+r.weight();chosen=r;}
            }
            return;
        }
        visit(s,r,cost,floor,d-1); visit(s,r+s.nulls[d-1],cost,floor,d-1);
    }
    void test(const Solver& s,Row r,int cost,int floor=0) {
        if(r.syn.any() || !r.tag)return;
        ++fits;
        visit(s,r,cost,floor,int(s.nulls.size()));
    }
};

// All local words of weight 3 through 7. An entry records the physical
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
    if(cost==7) return;
    for(int i=start;i<48;i++)
        gen(v,i+1,syn^v[i].a,chosen|(W(1)<<i),cost+1,out);
}

constexpr unsigned N=32, B=N+108, C=B+672, D=C+3808, E=D+17472,V=L-4;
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
    struct Node {W h;unsigned id,next;};
    std::vector<Node> pool;
    std::vector<unsigned> heads;
    std::vector<W> filter;
    unsigned fm;
    unsigned mask=0;
    void init(unsigned n) {
        mask=std::bit_ceil(n)-1;
        heads.assign(mask+1,0);
        fm=(mask>>1);filter.assign(fm+1,0);
        pool.clear();
        pool.reserve(n);
    }
    void put(W h,unsigned id) {
        filter[(h>>32)&fm]|=W(1)<<(h>>58);
        unsigned k=unsigned(h)&mask;
        pool.push_back({h,id,heads[k]});
        heads[k]=unsigned(pool.size());
    }
    template<class Hit>
    void find(W h,const Hit& hit) const {
        if(!(filter[(h>>32)&fm]>>(h>>58)&1)) return;
        for(unsigned i=heads[unsigned(h)&mask];i;i=pool[i-1].next) {
            auto& u=pool[i-1];
            if(h==u.h) hit(u.id);
        }
    }
};

// A blocked bit filter has no false negatives. Every lookup hit is
// retained and tested by an exact second pass over all possible left pairs.
struct Bucket {
    std::vector<unsigned short> data;
    void init(){data.assign(1<<20,0);}
    void store(W key,unsigned tag) {
        auto &b=data[key&((1u<<20)-1)];
        b|=unsigned((tag&255)|((tag^255)<<8));
    }
    bool hit(W key,unsigned tag)const{
        return (data[key&((1u<<20)-1)]&(unsigned((tag^255)|(tag<<8))))!=0;
    }
};
struct Filter {
    std::vector<W> f;
    unsigned n;
    void init(unsigned k){n=k-1;f.assign(k,0);}
    static W flag(W h){
        return W(1)<<((h>>20)&63) | W(1)<<((h>>26)&63) |
               W(1)<<((h>>32)&63) | W(1)<<((h>>38)&63);
    }
    void put(W h){f[h&n]|=flag(h);}
    bool has(W h)const{auto m=flag(h);return (m&f[h&n])==m;}
};
struct Entry {W h;unsigned pair;};
struct Plan {
  unsigned h3,h4,ask,put;
  std::vector<unsigned> pairs;
};
std::array<Plan,1020> plan;
struct Search {
    Plan p;
    Solver s{216};
    Array orig{};
    // Only the first D words of each block need table entries.
    std::vector<Row> rows=std::vector<Row>(V*D);
    std::vector<W> h=std::vector<W>(V*D);
    std::array<Stats,9> st{};
    Table small,large;
    std::array<unsigned,4> rank{};
    Filter f8;
    Bucket b1,b2,b3;
    std::array<unsigned,D*V> tag{};
    std::vector<Entry> selected;
    const Words* local=nullptr;
    void prepare(const Blocks& e,const Words& words,Mask f) {
        local=&words; s=Solver(216);
        st={};
        unsigned count=0,free=0;
        for(int i=0;i<L;i++) {
            if(f&bit(i)){rank[free]=i%6; s.source(e[i],free++);}
            else orig[count++]=i;
        }
        require(count==V && free==4 && s.nulls.size()<48 && !s.reachable);
        st[4].test(s,{},0);
        std::sort(orig.begin(),orig.end(),[](int i,int j){return (i%6)*3+i/6 < (j%6)*3+j/6;});
        std::sort(rank.begin(),rank.end());
        for(unsigned i=0;i<V;i++) {
            unsigned u=orig[i];
            Row single[48]{};
            W sig[48]{};
            for(int j=0;j<48;j++) {
                auto x=e[u][j];
                Row raw;
                raw.syn=U(x.b)<<(12*x.v);
                raw.tag=x.tag;
                single[j]=s.project(raw);
                sig[j]=fingerprint(single[j].syn);
            }
            for(unsigned j=0;j<E;j++) {
                auto a=words[u][j];
                W key=0;
                for(W t=a.mask;t;t&=t-1) {
                    int k=std::countr_zero(t);
                    key^=sig[k];
                }
                if(j>=D && key)continue;
                Row r{};
                for(W t=a.mask;t;t&=t-1) r=r+single[std::countr_zero(t)];
                if(j<D) { rows[D*i+j]=r; h[D*i+j]=key;tag[D*i+j]=r.tag; }
                int before=st[5].best;
                st[5].test(s,r,a.cost,a.cost);
                if(st[5].best<before) {
                    st[5].ext={};st[5].ext[u]=a.mask;
                }
            }
        }
        st[5].probes=V*E;
    }
    static unsigned degree(unsigned a) {
        return 3+(a%D>=N)+(a%D>=B)+(a%D>=C);
    }
    template<class... Id> void consider(int n,Id... indices) {
        unsigned label=(rows[indices].tag ^ ...);
        if(!label) return;
        Row r=(rows[indices] + ...);
        int before=st[n].best;
        st[n].test(s,r,(degree(indices)+...),std::max({degree(indices)...}));
        if(st[n].best<before) {
            st[n].ext={};
            for(unsigned idx:{unsigned(indices)...}) {
                auto u=orig[idx/D];
                st[n].ext[u]=(*local)[u][idx%D].mask;
            }
        }
    }
    // Match 6 via the full singletons through weight 6. At 7 the
    // exceptional exterior degree six forces both other degrees to three.
    void sixseven() {
        small.init(4*V*D);
        for(unsigned a=0;a<V*D;a++) small.put(h[a],a);
        st[6].puts=st[7].puts=V*D;
        st[6].probes=V*D;
        for(unsigned b=0;b<V*D;b++)
            small.find(h[b],[&](unsigned a){if(a/D<b/D) consider(6,a,b);});
        auto match=[&](unsigned i,unsigned j,unsigned a0,unsigned a1,unsigned b0,unsigned b1){
            st[7].probes+=W(a1-a0)*(b1-b0);
            for(unsigned a=i*D+a0;a<i*D+a1;a++)
            for(unsigned b=j*D+b0;b<j*D+b1;b++)
                small.find(h[a]^h[b],[&](unsigned z){
                    if(z/D!=i && z/D!=j) consider(7,a,b,z);
                });
        };
        for(unsigned i=0;i<V;i++) for(unsigned j=0;j<V;j++) if(i!=j){
            if(i<j)match(i,j,0,B,0,B);
            // At least two exterior fives. At most three free degrees
            // exceed five if the low one is three, two if four, one if five.
            if(p.h3&bit(orig[i]))match(i,j,B,C,0,N);
            if(p.h4&bit(orig[i]))match(i,j,B,C,N,B);
            if(i<j)for(auto pair:p.pairs)if((bit(orig[i])|bit(orig[j]))==pair)match(i,j,B,C,B,C);
        }
    }
    template<class Op>void pairloop(unsigned i,unsigned j,unsigned a0,unsigned a1,unsigned b0,unsigned b1,Op fn) {
        for(unsigned a=i*D+a0;a<i*D+a1;a++){
            W ha=h[a];
            for(unsigned b=j*D+b0;b<j*D+b1;b++)fn(ha^h[b],(a<<16)|b);
        }
    }
    void eight() {
        f8.init(1u<<19);selected.clear();b1.init();b2.init();b3.init();
        auto store=[&](W key,unsigned p){
            f8.put(key);
            unsigned t=tag[p>>16]^tag[p&65535];
            b1.store(key,t);b2.store(key>>21,t);b3.store(key>>43,t);
        };
        auto query=[&](W key,unsigned v){
            unsigned t=tag[v>>16]^tag[v&65535];
            if(f8.has(key)&&b1.hit(key,t)&&b2.hit(key>>21,t)&&b3.hit(key>>43,t))selected.push_back({key,v});
        };
        // Leading pairs in source order for four words through degree 4.
        for(unsigned j=2;j<V;j++) {
            for(unsigned i=0;i<j-1;i++){
                pairloop(i,j-1,0,B,0,B,store);st[8].puts+=B*B;
            }
            for(unsigned k=j+1;k<V;k++){
                pairloop(j,k,0,B,0,B,query);st[8].probes+=B*B;
            }
        }
        for(unsigned i=0;i<V-1;i++){
            pairloop(i,V-1,0,B,0,B,store);st[8].puts+=B*B;
        }
        // Every exterior five has an exterior three as partner. If
        // there are two fives, the cover supplies a put and a query.
        for(unsigned i=0;i<V;i++)if(p.put&bit(orig[i]))for(unsigned j=0;j<V;j++)if(i!=j){
                pairloop(i,j,B,C,0,N,store);st[8].puts+=(C-B)*N;
        }
        for(unsigned i=0;i<V;i++) if(p.ask&bit(orig[i])){
            for(unsigned j=0;j<V;j++)if(i!=j){
                pairloop(i,j,B,C,0,N,query);st[8].probes+=(C-B)*N;
            }
        }
        st[8].boundary=selected.size();
        large.init(std::max(1u,unsigned(selected.size())*4));
        for(auto &z:selected)large.put(z.h,z.pair);
        auto check=[&](W key,unsigned v){
            large.find(key,[&](unsigned w){
                unsigned a=v>>16,b=v&65535,c=w>>16,d=w&65535;
                if((bit(a/D)|bit(b/D))&(bit(c/D)|bit(d/D)))return;
                consider(8,a,b,c,d);
            });
        };
        for(unsigned i=0;i<V;i++) for(unsigned j=0;j<V;j++) if(i!=j) {
            if(i<j)pairloop(i,j,0,B,0,B,check);
            if(p.put&bit(orig[i]))pairloop(i,j,B,C,0,N,check);
        }
    }
};
void run(const std::vector<Edge>& input,char sector,int start,int end) {
    Blocks e;
    Words words;
    for(auto x:input) {
        std::swap(x.u,x.v);std::swap(x.a,x.b);
        e[x.u].push_back(x);
    }
    for(int i=0;i<L;i++) {
        require(e[i].size()==48);
        std::array<bool,4096> seen{};
        for(auto x:e[i]) {require(!seen[x.a]);seen[x.a]=true;}
        auto& w=words[i];
        if(i){
            for(int z=0;z<48;z++)require(e[i][z].a==e[0][z].a);
            w=words[0]; continue;
        }
        gen(e[i],0,0,0,0,w);
        std::sort(w.begin(),w.end(),[](Local a,Local b){return a.cost==b.cost ? a.mask<b.mask : a.cost<b.cost;});
        require(w.size()==E && w.front().cost==3 && w[N-1].cost==3 && w[N].cost==4 &&
                w[B-1].cost==4 && w[B].cost==5 && w[C-1].cost==5 && w[C].cost==6 && w[D-1].cost==6 && w[D].cost==7);
    }
    std::vector<Mask> masks;
    for(Mask f=0;f<bit(L);f++) if(pop(f)==4) {
      auto rot=[](Mask f){return ((f<<6)&((1u<<18)-1))|(f>>12);};
      if(f<rot(f) && f<rot(rot(f))) masks.push_back(f);
    }
    require(masks.size()==1020 && 0<=start && start<end && end<=1020);
    std::ifstream plans("cover.txt");
    for(unsigned i=0;i<masks.size();i++){
        unsigned f,n;
        auto &p=plan[i];
        require(bool(plans>>f>>p.h3>>p.h4>>p.ask>>p.put>>n)&&f==masks[i]&&n<=91);
        p.pairs.resize(n);
        for(auto &v:p.pairs)require(bool(plans>>v));
    }
    std::vector<std::string> lines(masks.size());
    auto t=std::chrono::steady_clock::now();
    int done=0;
    #pragma omp parallel
    {
        Search a;
        #pragma omp for schedule(dynamic,1)
        for(int i=start;i<end;i++) {
            
            a.p=plan[i];a.prepare(e,words,masks[i]);
            a.sixseven();a.eight();            std::ostringstream out;
            out<<sector<<" "<<i<<" "<<masks[i]<<" "<<a.s.nulls.size();
            int best=4;
            for(int j=4;j<=8;j++) {
                const auto& z=a.st[j];
                out<<" "<<z.puts<<" "<<z.probes<<" "<<z.fits<<" "<<z.assignments<<" "<<z.logical<<" "<<z.boundary;
                if(z.best<a.st[best].best) best=j;
            }
            const auto& z=a.st[best];
            out<<" "<<z.best;
            if(z.best<=36) {
                auto pos=z.ext;
                std::array<W,4> data{z.chosen.x,z.chosen.y,z.chosen.z,z.chosen.last};
                int k=0;
                for(int u=0;u<L;u++) if(masks[i]&bit(u)) pos[u]=data[k++];
                std::array<int,L> at{};
                int cnt=0;
                for(unsigned q=0;q<input.size();q++) {
                    int u=input[q].v;
                    if((pos[u]>>at[u]++)&1) {out<<" "<<q;cnt++;}
                }
                require(cnt==z.best);
            }
            lines[i]=out.str();
            #pragma omp critical
            {
                ++done;
                std::cout<<lines[i]<<std::endl;
                if(z.best<=36) std::cerr<<out.str()<<" support "<<sector<<" "<<i<<" "<<z.best<<std::endl;
                if(done%10==0 || done==end-start)
                    std::cerr<<sector<<" "<<done<<" "<<std::chrono::duration<double>(
                        std::chrono::steady_clock::now()-t).count()<<std::endl;
            }

        }
    }

}
} // namespace
int main(int argc,char** argv) {
    require(argc==3 || argc==5);
    require(std::string(argv[2])=="X" || std::string(argv[2])=="Z");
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
                                    argc==5?std::stoi(argv[4]):1020);
    }
    in>>std::ws;
    require(in.eof());
}
