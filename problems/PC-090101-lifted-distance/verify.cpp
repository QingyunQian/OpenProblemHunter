// PC-90101. Case 7, orbit reduction, weight 32 and revised covers.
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
constexpr int bound=32;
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
    int best=33;
    Row chosen{};
    std::array<W,L> ext{};
    // fits and assignments count only affine families with some nonzero tag.
    W fits=0, assignments=0, logical=0, boundary=0, puts=0, probes=0;
    void test(const Solver& s,Row r,int cost) {
        if (r.syn.any()) return;
        if (!(r.tag|s.reachable)) return;
        ++fits;
        require(s.nulls.size()<48);
        W n=W(1)<<s.nulls.size();
        require(assignments<=std::numeric_limits<W>::max()-n);
        assignments+=n;
        for (W i=0;i<n;++i) {
            if (i) r=r+s.nulls[std::countr_zero(i)];
            if (r.tag) {
                int weight=cost+r.weight();
                if(weight<best) {best=weight; chosen=r;}
                if (weight<=bound) ++logical;
                if (weight==bound+1) ++boundary;
            }
        }
    }
};

// All local words of weight 3 through 6. An entry records the physical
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
    if(cost==6) return;
    for(int i=start;i<48;i++)
        gen(v,i+1,syn^v[i].a,chosen|(W(1)<<i),cost+1,out);
}

constexpr unsigned N=32, B=N+108, C=B+672, D=C+3808, V=L-4;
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

struct Search {
    Solver s{216};
    Array orig{};
    // Only the first C words of each block need table entries.
    std::vector<Row> rows=std::vector<Row>(V*C);
    std::vector<W> h=std::vector<W>(V*C);
    std::array<Stats,11> st{};
    Table small,large;
    int first=0;
    const Words* local=nullptr;
    void prepare(const Blocks& e,const Words& words,Mask f) {
        local=&words; s=Solver(216);
        st={};
        unsigned count=0,free=0;
        for(int i=0;i<L;i++) {
            if(f&bit(i)) s.source(e[i],free++);
            else orig[count++]=i;
        }
        require(count==V && free==4 && s.nulls.size()<48 && !s.reachable);
        st[4].test(s,{},0);
        std::sort(orig.begin(),orig.end(),[](int i,int j){return (i%6)*3+i/6 < (j%6)*3+j/6;});
        int lo=0;
        for(;lo<6;lo++) {
            int c=0;
            for(int j=0;j<18;j++) if((f&bit(j)) && j%6<=lo) c++;
            if(c>=2) break;
        }
        first=0;
        while(first<int(V) && int(orig[first]%6)<lo) ++first;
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
            for(unsigned j=0;j<D;j++) {
                auto a=words[u][j];
                Row r{};
                W key=0;
                for(W t=a.mask;t;t&=t-1) {
                    int k=std::countr_zero(t);
                    r=r+single[k];
                    key^=sig[k];
                }
                if(j<C) { rows[C*i+j]=r; h[C*i+j]=key; }
                int before=st[5].best;
                st[5].test(s,r,a.cost);
                if(st[5].best<before) {
                    st[5].ext={};st[5].ext[u]=a.mask;
                }
            }
        }
        st[5].probes=V*D;
    }
    static unsigned degree(unsigned a) {
        return 3+(a%C>=N)+(a%C>=B);
    }
    template<class... Id> void consider(int n,Id... indices) {
        unsigned label=(rows[indices].tag ^ ...);
        if(!label) return;
        Row r=(rows[indices] + ...);
        int before=st[n].best;
        st[n].test(s,r,(degree(indices)+...));
        if(st[n].best<before) {
            st[n].ext={};
            for(unsigned idx:{unsigned(indices)...}) {
                auto u=orig[idx/C];
                st[n].ext[u]=(*local)[u][idx%C].mask;
            }
        }
    }
    // Sizes 6 and 7. Insert every singleton of weight <=5. A pair
    // of weights <=4 suffices for the query at size 7.
    void sixseven() {
        small.init(V*C);
        for(unsigned a=0;a<V*C;a++) small.put(h[a],a);
        st[6].puts=st[7].puts=V*C;
        st[6].probes=V*C;
        for(unsigned b=0;b<V*C;b++)
            small.find(h[b],[&](unsigned a){if(a/C<b/C) consider(6,a,b);});
        for(unsigned i=0;i<V;i++) for(unsigned j=i+1;j<V;j++) {
            st[7].probes+=B*B;
            for(unsigned a=i*C;a<i*C+B;a++) for(unsigned b=j*C;b<j*C+B;b++)
                small.find(h[a]^h[b],[&](unsigned z){
                    if(z/C!=i && z/C!=j) consider(7,a,b,z);
                });
        }
    }
    // Size 8. Split the four words in vertex order, two on each side.
    // Store just the prefix pairs available when the suffix begins.
    void eight() {
        large.init(66*B*B);
        for(unsigned j=2;j+1<V;j++) {
            for(unsigned i=0;i<j-1;i++)
            for(unsigned a=i*C;a<i*C+B;a++)
            for(unsigned b=(j-1)*C;b<(j-1)*C+B;b++)
                large.put(h[a]^h[b],(a<<16)|b);
            for(unsigned k=j+1;k<V;k++) {
                st[8].probes+=B*B;
                for(unsigned a=j*C;a<j*C+B;a++) for(unsigned b=k*C;b<k*C+B;b++)
                    large.find(h[a]^h[b],[&](unsigned p){
                        consider(8,p>>16,p&65535,a,b);
                    });
            }
        }
        st[8].puts=large.pool.size();
        require(st[8].puts==66*B*B && st[8].probes==st[8].puts);
    }
    // Size 9. At least four exterior vertices of degree 3.
    void nine() {
        small.init(91*(2*B-N)*N);
        for(unsigned i=0;i<V;i++) for(unsigned j=i+1;j<V;j++)
        for(unsigned a=i*C;a<i*C+B;a++) for(unsigned b=j*C;b<j*C+(a%C<N?B:N);b++)
            small.put(h[a]^h[b],(a<<16)|b);
        st[9].puts=small.pool.size();
        for(unsigned i=0;i<V;i++) for(unsigned j=i+1;j<V;j++)
        for(unsigned k=j+1;k<V;k++) {
            unsigned cnt[3]={};cnt[i%3]++;cnt[j%3]++;cnt[k%3]++;
            bool use=false;
            for(unsigned x=0;x<3;x++)
                if(cnt[x]==3 || (cnt[x]==2 && cnt[(x+1)%3])) use=true;
            if(!use)continue;
            st[9].probes+=N*N*N;
            unsigned used=bit(i)|bit(j)|bit(k);
            for(unsigned a=i*C;a<i*C+N;a++) for(unsigned b=j*C;b<j*C+N;b++) {
                W ab=h[a]^h[b];
                for(unsigned c=k*C;c<k*C+N;c++)
                    small.find(ab^h[c],[&](unsigned p){
                        unsigned x=p>>16,y=p&65535;
                        if(!(used&(bit(x/C)|bit(y/C)))) consider(9,x,y,a,b,c);
                    });
            }
        }
    }
    // Size 10. Two earliest labels by orbit and all exceptional vertices are free.
    // The six exterior labels have orbit number at least the second free orbit.
    void ten() {
        if(first+6>int(V)) return;
        unsigned t=V-first-3;
        unsigned n=t*(t-1)*(t-2)/6*N*N*N;
        large.init(n);
        for(unsigned j=first+3;j+2<V;j++) {
            for(unsigned i=first;i<j-1;i++) for(unsigned k=i+1;k<j-1;k++)
            for(unsigned a=i*C;a<i*C+N;a++) for(unsigned b=k*C;b<k*C+N;b++) {
                W ab=h[a]^h[b];
                for(unsigned c=(j-1)*C;c<(j-1)*C+N;c++)
                    large.put(ab^h[c],((i*N+a%C)<<20)|((k*N+b%C)<<10)|((j-1)*N+c%C));
            }
            for(unsigned i=j+1;i<V;i++) for(unsigned k=i+1;k<V;k++) {
                st[10].probes+=N*N*N;
                for(unsigned a=j*C;a<j*C+N;a++) for(unsigned b=i*C;b<i*C+N;b++) {
                    W ab=h[a]^h[b];
                    for(unsigned c=k*C;c<k*C+N;c++)
                        large.find(ab^h[c],[&](unsigned p){
                            auto pos=[](unsigned x){return x/N*C+x%N;};
                            consider(10,pos(p>>20),pos((p>>10)&1023),pos(p&1023),a,b,c);
                        });
                }
            }
        }
        st[10].puts=large.pool.size();
        require(st[10].puts==n && st[10].probes==n);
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
        gen(e[i],0,0,0,0,w);
        std::sort(w.begin(),w.end(),[](Local a,Local b){return a.cost==b.cost ? a.mask<b.mask : a.cost<b.cost;});
        require(w.size()==D && w.front().cost==3 && w[N-1].cost==3 && w[N].cost==4 &&
                w[B-1].cost==4 && w[B].cost==5 && w[C-1].cost==5 && w[C].cost==6);
    }
    std::vector<Mask> masks;
    for(Mask f=0;f<bit(L);f++) if(pop(f)==4) {
      auto rot=[](Mask f){return ((f<<6)&((1u<<18)-1))|(f>>12);};
      if(f<rot(f) && f<rot(rot(f))) masks.push_back(f);
    }
    require(masks.size()==1020 && 0<=start && start<end && end<=1020);
    std::vector<std::string> lines(masks.size());
    auto t=std::chrono::steady_clock::now();
    int done=0;
    #pragma omp parallel
    {
        Search a;
        #pragma omp for schedule(dynamic,1)
        for(int i=start;i<end;i++) {
            a.prepare(e,words,masks[i]);
            a.sixseven();a.eight();a.nine();a.ten();
            
            
            
            std::ostringstream out;
            out<<sector<<" "<<i<<" "<<masks[i]<<" "<<a.s.nulls.size();
            int best=4;
            for(int j=4;j<=10;j++) {
                const auto& z=a.st[j];
                out<<" "<<z.puts<<" "<<z.probes<<" "<<z.fits<<" "<<z.assignments<<" "<<z.logical<<" "<<z.boundary;
                if(z.best<a.st[best].best) best=j;
            }
            const auto& z=a.st[best];
            out<<" "<<z.best;
            if(z.best<=32) {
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
                if(z.best<=32) std::cerr<<out.str()<<" support "<<sector<<" "<<i<<" "<<z.best<<std::endl;
                if(done%20==0 || done==end-start)
                    std::cerr<<sector<<" "<<done<<" "<<std::chrono::duration<double>(
                        std::chrono::steady_clock::now()-t).count()<<std::endl;
            }

        }
    }
    for(int i=start;i<end;i++) std::cout<<lines[i]<<"\n";
}
} // namespace
int main(int argc,char** argv) {
    require(argc==3 || argc==5);
    require(std::string(argv[2])=="X" || std::string(argv[2])=="Z");
    std::ifstream in(argv[1]);
    int m,t,g;
    require(bool(in>>m>>t>>g) && m==L && (t==8||t==16) && g==1);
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
