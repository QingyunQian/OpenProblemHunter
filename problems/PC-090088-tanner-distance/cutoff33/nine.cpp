// PC-90088. Nine occupied left sources through 33.
// Adapted from PC-90088 high.cpp and PC-90101 verify.cpp. See NOTICE.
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

constexpr unsigned N=48,C=228,V=13;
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
        mask=(1u<<21)-1;
        pool.clear();pool.reserve(count);
        heads.assign(mask+1,0);bits.assign(1u<<19,0);
    }
    void put(W h,unsigned val, unsigned tag) {
        unsigned key=(unsigned(h)&((1u<<19)-1));
        // The bucket ORs one bit per tag and high hash nibble.
        bits[key]|=W(1)<<((h>>60)*4+tag);
        unsigned k=(key<<2)|tag;
        pool.push_back({h,val,heads[k]});
        heads[k]=unsigned(pool.size());
    }
    template<class Callback>
    void query(W h,unsigned forbidden,const Callback& hit) const {
        unsigned key=(unsigned(h)&((1u<<19)-1));
        unsigned allowed=unsigned(bits[key]>>((h>>60)*4))&15&~forbidden;
        for(;allowed;allowed&=allowed-1){
            unsigned k=(key<<2)|std::countr_zero(allowed);
            for(unsigned i=heads[k];i;i=pool[i-1].next)
                if (pool[i-1].hash==h) hit(pool[i-1].val);
        }
    }
};
struct Data {
    Solver s{b*L};
    Stats st;
    Table tab;
    std::array<W,C*V> hashes{};
    std::array<Row,C*V> rows{};
    W queries=0, inserts=0;
    std::array<unsigned,C*V> wt{};
    Data(const std::vector<Edge>& edges,Mask free) {
            std::array<std::vector<Edge>,L> lists;
        for(auto e:edges) lists[e.u].push_back(e);
        int slot=0;
        for(int i=0;i<L;i++) if(free&bit(i)) s.source(lists[i],slot++);
        require(slot==pop(free));
        st.dim=int(s.nulls.size());st.systems=1;
        unsigned index=0;
        for(int i=0;i<L;i++) if(!(free&bit(i))) {
            std::vector<Word> local;
            words(lists[i],0,4,0,0,Word{{},0,0,0},local);
            require(local.size()==C);
            std::stable_sort(local.begin(),local.end(),[](const auto& x,const auto& y){return x.w<y.w;});
            require(local[0].w==3 && local[N-1].w==3 && local[N].w==4 && local[C-1].w==4);
            for(const auto& w:local) {
                rows[index]=s.project(w.r); wt[index]=w.w;
                hashes[index]=hashrow(rows[index].syn);
                ++index;
            }
        }
    }
    // Four highest degrees are free. The remaining five include
    // at least three threes. Six degree-four sources need only a cover.
    void nine(bool extra) {
        const unsigned count=extra?78*C*C:78*(2*C-N)*N;
        tab.init(count);
        const auto& h=hashes;
        for(unsigned i=0;i<V;i++) for(unsigned j=i+1;j<V;j++)
        for(unsigned a=i*C;a<i*C+C;a++) for(unsigned d=j*C;d<j*C+((extra || a%C<N)?C:N);d++)
            tab.put(h[a]^h[d],(a<<16)|d,rows[a].tag^rows[d].tag);
        inserts=tab.pool.size();
        require(inserts==count);
        for(unsigned i=0;i<V;i++) for(unsigned j=i+1;j<V;j++)
        for(unsigned k=j+1;k<V;k++) {
            unsigned cnt[3]={};cnt[i%3]++;cnt[j%3]++;cnt[k%3]++;
            bool use=false;
            for(unsigned x=0;x<3;x++)
                if(cnt[x]==3 || (cnt[x]==2 && cnt[(x+1)%3])) use=true;
            if(!extra && !use)continue;
            queries+=N*N*N;
            unsigned used=bit(i)|bit(j)|bit(k);
            for(unsigned a=i*C;a<i*C+N;a++) for(unsigned d=j*C;d<j*C+N;d++) {
                W ad=h[a]^h[d];
                for(unsigned c=k*C;c<k*C+N;c++)
                    tab.query(ad^h[c],s.reachable?0:bit(rows[a].tag^rows[d].tag^rows[c].tag),[&](unsigned p){
                        unsigned x=p>>16,y=p&65535;
                        if(!(used&(bit(x/C)|bit(y/C))))
                            st.test(s,rows[x]+rows[y]+rows[a]+rows[d]+rows[c],9+wt[x]+wt[y]);
                    });
            }
        }
        require(queries==(extra?286:112)*N*N*N);
    }
};
void run(const std::vector<Edge>& edges,char sector,bool flip,int size) {
    std::vector<Mask> masks;
    for(Mask h=0;h<bit(L);h++) if(pop(h)==4 && representative(h)) masks.push_back(h);
    require(masks.size()==140 && !flip && size==9);
    Stats total;
    W inserts=0,queries=0;
    #pragma omp parallel for schedule(dynamic)
    for(unsigned i=0;i<masks.size();i++) {
        Mask f=masks[i];
        Data data(edges,f);
        constexpr std::array<Mask,25> cover={83,267,581,1059,2085,1049,673,305,773,
            105,209,1073,263,833,1097,281,139,1297,1065,23,2593,401,99,39,75};
        data.nine(std::find(cover.begin(),cover.end(),f)!=cover.end());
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
        bound=33;
        run(edges,sector,false,9);
    }
    std::string extra;
    require(!(in>>extra));
}
