// PC-90088. Adapted from PC-90086 for 17 positions, two logical bits, weight through 35.
// Derived from the PC-90085 schedules; prior notice follows.
// PC-90085: 10 or 11 occupied sources. Modified from Qingyun Qian's
// PC-90083/90084 verify.cpp (Apache-2.0). Reuses the elimination, graph
// audit, local enumeration and completion code with 153-bit syndromes.
// New coverage, scheduling, meet-in-the-middle indexing and test driver.
#include <chrono>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
// Three words cover the 17 blocks of nine check bits.
struct U {
    std::uint64_t x,y,z;
    U(std::uint64_t x=0,std::uint64_t y=0,std::uint64_t z=0):x(x),y(y),z(z){}
    explicit operator bool() const {return (x|y|z)!=0;}
    U operator^(U r) const {return {x^r.x,y^r.y,z^r.z};}
    U& operator^=(U r) {return *this=*this^r;}
    // Only single-edge shifts are used. A span crossing a word boundary
    // contributes its upper bits to the next word as well.
    U operator<<(unsigned i) const {
        if(i>=128)return {0,0,x<<(i-128)};
        if(i>=64)return {0,x<<(i-64),i==64?0:x>>(128-i)};
        return {x<<i,i==0?0:x>>(64-i),0};
    }
    std::uint64_t operator>>(unsigned i) const {
        return i>=128 ? z>>(i-128) : i>=64 ? y>>(i-64) : x>>i;
    }
};
using W = std::uint64_t;
using Mask = unsigned;

void require(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}
int pop(Mask s) {return std::popcount(s);}
Mask bit(int i) {return 1u << i;}
constexpr int L=17;
constexpr int b=9;
int m, logical_bits, bound;
std::vector<std::array<int,L>> perms;
bool representative(Mask s) {
    for (const auto& p:perms) {
        Mask out=0;
        for (int i=0;i<m;++i) if (s&bit(i)) out |= bit(p[i]);
        if (out<s) return false;
    }
    return true;
}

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
// The highest ordering bit in group one must precede the lowest in group two.
struct Word {Row r; int w; Mask sources; Mask ordered;};

// The first stage eliminates one source at a time. Only the target equations
// remain after a vector is accepted by the local (source) elimination.
struct Solver {
    std::array<Row,153> pivot{};
    std::vector<Row> nulls;
    unsigned reachable=0;
    int width;
    explicit Solver(int width_):width(width_) {require(width<=153);}
    void insert(Row r) {
        for (int k=width-1;k>=0;--k) if ((r.syn>>k)&1) {
            if (!pivot[k].syn) {pivot[k]=r; return;}
            r=r+pivot[k];
        }
        require(!r.syn);
        reachable|=r.tag;
        nulls.push_back(r);
    }
    void source(const std::vector<Edge>& edges,int slot) {
        std::array<int,16> basis{};
        std::array<Row,16> data{};
        require(edges.size()<=36 && slot<4);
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
        for (int k=width-1;k>=0;--k) if ((r.syn>>k)&1) r=r+pivot[k];
        return r;
    }
};

struct Stats {
    // fits and assignments count only affine families with some nonzero tag.
    W systems=0, fits=0, assignments=0, logical=0, boundary=0;
    int dim=0;
    void test(const Solver& s,Row r,int cost) {
        if (r.syn) return;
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
                if (weight<=bound) ++logical;
                if (weight==bound+1) ++boundary;
            }
        }
    }
};

void words(const std::vector<Edge>& a,int i,int lim,int w,
           int syn,Word p,std::vector<Word>& out) {
    if (w && !syn) {
        require(w>=3);
        p.w=w;
        out.push_back(p);
    }
    if (w==lim) return;
    for (int j=i;j<int(a.size());++j) {
        auto e=a[j];
        auto q=p;
        q.r.syn^=U(e.b)<<(b*e.v);
        q.r.tag^=e.tag;
        words(a,j+1,lim,w+1,syn^e.a,q,out);
    }
}

constexpr unsigned N=228, F=720, T=48, R=13;
W step(W& seed) {
    W x=(seed+=0x9e3779b97f4a7c15ULL);
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
// A fixed F_2-linear fingerprint. It only discards unequal syndromes.
// All collisions are retained, then tested on 153-bit syndromes.
W hashrow(U syn) {
    W seed=0, h=0;
    for(int k=0;k<153;k++) {
        W c=step(seed);
        if ((syn>>k)&1) h^=c;
    }
    return h;
}
struct Table {
    struct Node {W hash; unsigned val,next;};
    std::vector<Node> pool;
    std::vector<unsigned> heads;
    std::vector<W> bits;
    unsigned mask;
    void init(unsigned count) {
        mask=std::bit_ceil(count)-1;
        pool.clear();pool.reserve(count);
        heads.assign(mask+1,0);bits.assign(mask+1,0);
    }
    void put(W h,unsigned val) {
        unsigned key=unsigned(h)&mask;
        bits[key]|=W(1)<<(h>>58);
        pool.push_back({h,val,heads[key]});
        heads[key]=unsigned(pool.size());
    }
    template<class Callback>
    void query(W h,const Callback& hit) const {
        unsigned key=unsigned(h)&mask;
        if (!((bits[key]>>(h>>58))&1)) return;
        for(unsigned i=heads[key];i;i=pool[i-1].next)
            if (pool[i-1].hash==h) hit(pool[i-1].val);
    }
};
struct Data {
    Solver s{b*L};
    Stats st;
    Table tab;
    static constexpr unsigned base=R*N, count=R*(N+F);
    static_assert(count<65536);
    std::vector<W> hashes=std::vector<W>(count);
    std::vector<Row> rows=std::vector<Row>(count);
    W queries=0, inserts=0;
    std::array<unsigned,N*L> wt{};
    Data(const std::vector<Edge>& edges,Mask free,
         const std::array<std::vector<Word>,L>& locals) {
        std::array<std::vector<Edge>,L> lists;
        for(auto e:edges) lists[e.u].push_back(e);
        int slot=0;
        for(int i=0;i<L;i++) if(free&bit(i)) s.source(lists[i],slot++);
        require(slot==4);
        st.dim=int(s.nulls.size());st.systems=1;
        unsigned site=0;
        for(int i=0;i<L;i++) if(!(free&bit(i))) {
            unsigned t=0,l=T,f=0;
            for(const auto& w:locals[i]) {
                unsigned index;
                if(w.w==3) {require(t<T);index=site*N+t++;}
                else if(w.w==4) {require(l<N);index=site*N+l++;}
                else {require(w.w==5 && f<F);index=base+site*F+f++;}
                rows[index]=s.project(w.r);
                if(index<base) wt[index]=w.w;
                hashes[index]=hashrow(rows[index].syn);
            }
            require(t==T && l==N && f==F);
            ++site;
        }
        require(site==R);
    }
    void eight() {
        // Choose the first and second pair in increasing non-free order.
        // Insert pair (i,j) just before querying pairs whose first position is j+1.
        tab.init(55*N*N);
        const auto& h=hashes;
        for(unsigned j=1;j<=10;++j) {
            for(unsigned i=0;i<j;++i)
            for(unsigned x=N*i;x<N*(i+1);x++)for(unsigned y=N*j;y<N*(j+1);y++)
                tab.put(h[x]^h[y],(x<<16)|y);
            for(unsigned k=j+2;k<13;k++)
            for(unsigned x=N*(j+1);x<N*(j+2);x++)for(unsigned y=N*k;y<N*(k+1);y++) {
                ++queries;
                tab.query(h[x]^h[y],[&](unsigned val){
                    unsigned u=val>>16,v=val&65535;
                    st.test(s,rows[x]+rows[y]+rows[u]+rows[v],wt[x]+wt[y]+wt[u]+wt[v]);
                });
            }
        }
        inserts=tab.pool.size();
        require(queries==55ULL*N*N && inserts==queries);
        // Exceptional exterior (5,3-4,3,3). Match each pair of
        // triples against a quintet and a word of weight three or four.
        tab.init(78*T*T);
        for(unsigned j=1;j<R;++j)
        for(unsigned i=0;i<j;++i)
        for(unsigned x=N*i;x<N*i+T;++x)for(unsigned y=N*j;y<N*j+T;++y)
            tab.put(h[x]^h[y],(x<<16)|y);
        for(unsigned k=0;k<R;k++)for(unsigned j=0;j<R;j++) if(k!=j)
        for(unsigned x=N*j;x<N*(j+1);++x)
        for(unsigned y=base+k*F;y<base+(k+1)*F;++y) {
            ++queries;
            tab.query(h[x]^h[y],[&](unsigned val){
                unsigned u=val>>16,v=val&65535;
                if(u/N==k || v/N==k || u/N==j || v/N==j) return;
                if(wt[x]==3 && v/N>j) return;
                st.test(s,rows[x]+rows[y]+rows[u]+rows[v],11+wt[x]);
            });
        }
        require(tab.pool.size()==78ULL*T*T);
        inserts+=tab.pool.size();
        require(queries==55ULL*N*N+13ULL*12*N*F);
    }
};
void run(const std::vector<Edge>& edges,char sector,bool flip,int size) {
    std::vector<Mask> masks;
    for(Mask h=0;h<bit(L);h++) if(pop(h)==4 && representative(h)) masks.push_back(h);
    require(masks.size()==140);
    std::array<std::vector<Edge>,L> lists;
    std::array<std::vector<Word>,L> locals;
    for(auto e:edges) lists[e.u].push_back(e);
    for(int i=0;i<L;++i)
        words(lists[i],0,5,0,0,Word{{},0,bit(i),0},locals[i]);
    Stats total;
    W inserts=0,queries=0;
    #pragma omp parallel for schedule(dynamic)
    for(unsigned i=0;i<masks.size();i++) {
        Mask f=masks[i];
        Data data(edges,f,locals);
        data.eight();
        const auto& st=data.st;
        #pragma omp critical
        {
            std::cerr<<sector<<(flip?'R':'L')<<" "<<size<<" "<<i<<" "<<st.dim<<" "<<st.fits<<" "<<st.assignments<<" "<<st.logical<<" "<<st.boundary<<std::endl;
            total.systems+=st.systems;total.dim=std::max(total.dim,st.dim);
            total.fits+=st.fits;total.assignments+=st.assignments;
            total.logical+=st.logical;total.boundary+=st.boundary;
            inserts+=data.inserts;queries+=data.queries;
        }
    }
    auto& st=total;
    std::cout<<sector<<" "<<bound<<" "<<size<<" "<<(flip?'R':'L')<<" "
             <<st.systems<<" "<<st.dim<<" "<<st.fits<<" "<<st.assignments<<" "
             <<st.logical<<" "<<st.boundary<<" "<<inserts<<" "<<queries<<std::endl;
    require(st.systems==masks.size() && st.logical==0);
}
void audit(const std::vector<Edge>& edges) {
    for (const Edge& e:edges) {
        require(0<=e.u && e.u<m && 0<=e.v && e.v<m);
        require(0<e.a && e.a<512 && 0<e.b && e.b<512);
        require(0<=e.tag && e.tag<(1<<logical_bits));
    }
    for (int i=0;i<m;++i) {
        std::array<bool,512> a{},c{};
        int na=0,nc=0;
        for (auto e:edges) {
            if (e.u==i) {require(!a[e.a]);a[e.a]=true;++na;}
            if (e.v==i) {require(!c[e.b]);c[e.b]=true;++nc;}
        }
        require(na==36 && nc==36);
    }
    for (const auto& p:perms) {
        for (int i=0;i<36*m;++i) {
            auto e=edges[i], f=edges[i-i%m+p[i%m]];
            require(f.u==p[e.u] && f.v==p[e.v] && e.a==f.a && e.b==f.b);
        }
    }
}
} // namespace

int main(int argc,char** argv) {
    require(argc==2);
    std::ifstream in(argv[1]);
    require(bool(in>>m>>logical_bits));
    require(m==17 && logical_bits==2);
    perms.resize(m);
    for (auto& p:perms) {
        Mask used=0;
        for (int j=0;j<m;++j) {
            require(bool(in>>p[j]) && p[j]>=0 && p[j]<m);
            used |= bit(p[j]);
        }
        require(used==bit(m)-1);
    }
    std::cout<<"sector bound size src systems max_dim active_matches assignments at_or_below next_weight inserts queries\n";
    for (char sector : {'X','Z'}) {
        std::vector<Edge> edges(36*m);
        for (auto& e:edges) require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
        audit(edges);
        bound=35;
        for (bool flip:{false}) {
            if (flip) for (auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
            for (int size:{8}) run(edges,sector,flip,size);
        }
    }
    std::string extra;
    require(!(in>>extra));
}
