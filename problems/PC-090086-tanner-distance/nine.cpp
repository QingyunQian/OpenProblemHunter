// PC-90086, 15-site specialization with full 135-bit residues and four logical tests.
// Derived from the PC-90085 schedules; prior notice follows.
// PC-90085: 9 occupied sources. Modified from Qingyun Qian's
// PC-90083/90084 verify.cpp (Apache-2.0). Reuses the elimination, graph
// audit, local enumeration and completion code with 135-bit syndromes.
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
// Three words cover the 15 blocks of nine check bits.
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
constexpr int L=15;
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
    std::array<Row,135> pivot{};
    std::vector<Row> nulls;
    unsigned reachable=0;
    int width;
    explicit Solver(int width_):width(width_) {require(width<=135);}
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

constexpr unsigned N=48;
W step(W& seed) {
    W x=(seed+=0x9e3779b97f4a7c15ULL);
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
// A fixed F_2-linear fingerprint. It only discards unequal syndromes.
// All collisions are retained, then tested on 135-bit syndromes.
W hashrow(U syn) {
    W seed=0, h=0;
    for(int k=0;k<135;k++) {
        W c=step(seed);
        if ((syn>>k)&1) h^=c;
    }
    return h;
}
struct Table {
    struct Node {W hash; unsigned next; unsigned by_tag[16];};
    struct Item {unsigned val,next;};
    struct Filter {W group[8];};
    std::vector<Item> pool;
    std::vector<Node> nodes;
    std::vector<unsigned> heads;
    std::vector<Filter> bits;
    unsigned mask;
    void init(unsigned count) {
        mask=std::bit_ceil(count)-1;
        pool.clear();pool.reserve(count*2);
        nodes.clear();nodes.reserve(count*2);
        heads.assign(mask+1,0);bits.assign(1u<<19,{});
    }
    static W filter(W h) {
        return (W(1)<<((h>>56)&63)) | (W(1)<<((h>>50)&63)) |
               (W(1)<<((h>>44)&63)) | (W(1)<<((h>>38)&63));
    }
    void put(W h,unsigned tag,unsigned val) {
        unsigned key=unsigned(h)&mask;
        auto& b=bits[key&((1u<<19)-1)];
        W f=filter(h);
        for(unsigned a=0;a<4;a++)b.group[2*a+((tag>>a)&1)]|=f;
        unsigned i=heads[key];
        while(i && nodes[i-1].hash!=h) i=nodes[i-1].next;
        if(!i) {
            nodes.push_back({h,heads[key],{}});
            heads[key]=i=unsigned(nodes.size());
        }
        auto& head=nodes[i-1].by_tag[tag];
        pool.push_back({val,head});head=unsigned(pool.size());
    }
    template<class Callback>
    void query(W h,unsigned tag,const Callback& hit) const {
        unsigned key=unsigned(h)&mask;
        const auto& b=bits[key&((1u<<19)-1)];
        W f=filter(h);
        W check=0;
        for(unsigned a=0;a<4;a++) check|=b.group[2*a+(((tag>>a)&1)^1)];
        if((check&f)!=f)return;
        for(unsigned i=heads[key];i;i=nodes[i-1].next)
            if (nodes[i-1].hash==h) {
                for(unsigned d=1;d<16;d++)
                for(unsigned j=nodes[i-1].by_tag[tag^d];j;j=pool[j-1].next)hit(pool[j-1].val);
                return;
            }
    }
};
constexpr int M=228;
struct Work {int a,b,c,d;};
using Jobs=std::vector<Work>;
using Schedule=std::array<Jobs,1<<L>;
Mask translate(Mask set,const std::array<int,L>& p) {
    Mask r=0;
    for(int i=0;i<L;i++) if(set&bit(i)) r |= bit(p[i]);
    return r;
}
void assign_group(Schedule& jobs,Mask high,Mask f) {
    // Normalize the unrestricted triple. Coordinates outside it are
    // relabelled 0..11 after this permutation.
    Mask g=0,h=0;
    for(const auto& p:perms) {
        Mask x=translate(f,p);
        if(representative(x)) {g=x;h=translate(high,p);break;}
    }
    require(pop(g)==3 && (g&h)==g);
    std::array<int,3> q{};
    std::array<int,12> t{};
    int nq=0,nt=0;
    for(int i=0,k=0;i<L;i++) if(!(g&bit(i))) {
        if(h&bit(i)) q[nq++]=k;else t[nt++]=k;
        ++k;
    }
    // q are forced 4s. Pad the query to three sources by picking
    // the first 3-nq of the occupied triple sources. Leave three
    // strictly later positions for the table side.
    for(Mask y=0;y<bit(nt-3);y++) if(pop(y)==3-nq) {
        int k=nq;
        for(int i=0;i<nt-3;i++) if(y&bit(i)) q[k++]=t[i];
        jobs[g].push_back({q[0],q[1],q[2],nq});
    }
}
Schedule schedule() {
    Schedule jobs;
    for(Mask h=0;h<bit(L);h++) {
        int n=pop(h);
        if(n<3 || n>6 || !representative(h))continue;
        int u[6]={}; int i=0;
        for(int k=0;k<L;k++) if(h&bit(k))u[i++]=k;
        std::vector<Mask> free_sets;
        if(n==3 || n==6) free_sets.push_back(bit(u[0])|bit(u[1])|bit(u[2]));
        if(n==4) for(int j=0;j<3;j++) free_sets.push_back(h^bit(u[j]));
        if(n==5) {
            free_sets.push_back(bit(u[0])|bit(u[1])|bit(u[2]));
            free_sets.push_back(bit(u[2])|bit(u[3])|bit(u[4]));
        }
        // Check all possible placements of degree >=5 vertices.
        for(Mask a=h;;a=(a-1)&h) {
            if(pop(a)<=6-n) {
                bool ok=false;
                for(Mask f:free_sets) if(!(a&~f))ok=true;
                require(ok);
            }
            if(!a)break;
        }
        for(Mask f:free_sets) assign_group(jobs,h,f);
    }
    return jobs;
}
struct Data {
    Solver s{b*L};
    Stats st;
    Table tab;
    std::array<W,M*L> hashes{};
    std::array<unsigned,M*L> tags{};
    std::array<Row,M*L> rows{};
    W queries=0, inserts=0;
    Data(const std::vector<Edge>& edges,Mask free) {
        std::array<std::vector<Edge>,L> lists;
        for(auto e:edges) lists[e.u].push_back(e);
        int slot=0;
        for(int i=0;i<L;i++) if(free&bit(i)) s.source(lists[i],slot++);
        require(slot==3 && !s.reachable);
        st.dim=int(s.nulls.size());st.systems=1;
        unsigned index=0;
        for(int i=0;i<L;i++) if(!(free&bit(i))) {
            std::vector<Word> local;
            words(lists[i],0,4,0,0,Word{{},0,0,0},local);
            std::sort(local.begin(),local.end(),[](Word x,Word y){return x.w<y.w;});
            require(local.size()==M && local[N-1].w==3 && local[N].w==4);
            for(const auto& w:local) {
                rows[index]=s.project(w.r);
                hashes[index]=hashrow(rows[index].syn);tags[index]=rows[index].tag;
                ++index;
            }
        }
    }
    using Buckets = std::array<std::array<std::vector<int>,16>,12>;
    Buckets triple,quad;
    static unsigned part(W h) {return (h>>24)&15;}
    void work(const Jobs& list) {
        for(int i=0;i<12*M;i++) ((i%M<int(N))?triple:quad)[i/M][part(hashes[i])].push_back(i);
        unsigned count=220*N*N*N;
        for(unsigned p=0;p<16;p++) {
        tab.init(1u<<20);
        auto& h=hashes;
        // Insert triples by decreasing first index a. The table for
        // queries ending at a-1 contains only strictly later triples.
        for(int a=9;a>=0;--a) {
        for(unsigned b1=a+1;b1<12;b1++) for(unsigned c=b1+1;c<12;c++)
        for(unsigned i=0;i<N;i++) for(unsigned j=0;j<N;j++) for(auto ix:triple[c][p^part(h[a*M+i]^h[b1*M+j])]) {
            unsigned k=ix%M;
            tab.put(h[a*M+i]^h[b1*M+j]^h[c*M+k],tags[a*M+i]^tags[b1*M+j]^tags[c*M+k],((a*N+i)<<20)|((b1*N+j)<<10)|(c*N+k));
        }
        for(auto w:list) if((w.d==3 ? -1:w.c)==a-1)probe(w,p);
        }
        inserts+=tab.pool.size();
        }
        require(inserts==count);
    }
    void probe(Work w,unsigned p) {
        const auto& h=hashes;
        int r=w.d;
        int a=w.a*M,b1=w.b*M;
        const auto& groups=(r==3?quad:triple)[w.c];

        unsigned used=bit(w.a)|bit(w.b)|bit(w.c);
        int last=r==3?-1:w.c;
        for(int i=a+(r>=1?N:0);i<a+int(r>=1?M:N);i++)
        for(int j=b1+(r>=2?N:0);j<b1+int(r>=2?M:N);j++) {
            W ij=h[i]^h[j];
            const auto& candidates=groups[p^part(ij)];
            queries+=candidates.size();
            for(auto k:candidates)
                tab.query(ij^h[k],tags[i]^tags[j]^tags[k],[&](unsigned val){
                    unsigned x=val>>20,y=(val>>10)&1023,z=val&1023;
                    if(int(x/N)<=last || ((bit(x/N)|bit(y/N)|bit(z/N))&used))return;
                    Row t=rows[i]+rows[j]+rows[k]+rows[(x/N)*M+x%N]+rows[(y/N)*M+y%N]+rows[(z/N)*M+z%N];
                    st.test(s,t,18+r);
                });
        }
    }
};
void run(const std::vector<Edge>& edges,char sector,bool flip,int size) {
    std::vector<Mask> masks;
    const Schedule jobs=schedule();
    for(Mask h=0;h<bit(L);h++) if(!jobs[h].empty()) masks.push_back(h);
    require(masks.size()==31);
    Stats total;
    W inserts=0,queries=0;
    #pragma omp parallel for schedule(dynamic)
    for(unsigned i=0;i<masks.size();i++) {
        Mask f=masks[i];
        Data data(edges,f);
        data.work(jobs[f]);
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
    require(st.systems==31 && st.logical==0 && queries==9788154048ULL);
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
    require(m==15 && logical_bits==4);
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
        for (bool flip:{false,true}) {
            if (flip) for (auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
            for (int size:{9}) run(edges,sector,flip,size);
        }
    }
    std::string extra;
    require(!(in>>extra));
}
