// PC-90088. Nine occupied left sources through 35.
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
    // With six through eight degrees >= 4 we use cyclic covers.
    // Query degree (3,3,3), plus selected (4,3,3) and (4,4,3) triples.
    void nine(bool extra,Mask marked,const std::vector<Mask>& marked_pairs) {
        require((!marked && marked_pairs.empty()) || extra);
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
        for(unsigned i=0;i<V;i++) if(marked&bit(i))
        for(unsigned j=0;j<V;j++) if(j!=i)
        for(unsigned k=j+1;k<V;k++) if(k!=i) {
            queries+=(C-N)*N*N;
            unsigned used=bit(i)|bit(j)|bit(k);
            for(unsigned a=i*C+N;a<i*C+C;a++) for(unsigned d=j*C;d<j*C+N;d++) {
                W ad=h[a]^h[d];
                for(unsigned c=k*C;c<k*C+N;c++)
                    tab.query(ad^h[c],s.reachable?0:bit(rows[a].tag^rows[d].tag^rows[c].tag),[&](unsigned p){
                        unsigned x=p>>16,y=p&65535;
                        if(!(used&(bit(x/C)|bit(y/C))))
                            st.test(s,rows[x]+rows[y]+rows[a]+rows[d]+rows[c],10+wt[x]+wt[y]);
                    });
            }
        }
        require(queries==(extra?286:112)*N*N*N+pop(marked)*66*(C-N)*N*N);
        W base=queries;
        for(Mask pair:marked_pairs) {
            require(pop(pair)==2 && pair<bit(V));
            unsigned i=std::countr_zero(pair), j=std::countr_zero(pair&(pair-1));
            for(unsigned k=0;k<V;k++) if(!(pair&bit(k))) {
                queries+=(C-N)*(C-N)*N;
                unsigned used=pair|bit(k);
                for(unsigned a=i*C+N;a<i*C+C;a++) for(unsigned d=j*C+N;d<j*C+C;d++) {
                    W ad=h[a]^h[d];
                    for(unsigned c=k*C;c<k*C+N;c++)
                        tab.query(ad^h[c],s.reachable?0:bit(rows[a].tag^rows[d].tag^rows[c].tag),[&](unsigned p){
                            unsigned x=p>>16,y=p&65535;
                            if(!(used&(bit(x/C)|bit(y/C))))
                                st.test(s,rows[x]+rows[y]+rows[a]+rows[d]+rows[c],11+wt[x]+wt[y]);
                        });
                }
            }
        }
        require(queries==base+marked_pairs.size()*11*(C-N)*(C-N)*N);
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
        constexpr std::array<Mask,79> cover={
            139,531,323,149,2083,105,1093,1155,801,113,1313,2309,1035,153,
            1569,2577,29,2337,141,39,1297,705,1073,2593,387,777,329,537,
            165,277,1285,1169,267,1121,657,83,519,197,673,2313,4369,263,
            101,523,1059,1097,417,3105,1345,1161,833,147,1091,593,305,2115,
            1553,89,393,645,525,57,75,2129,2209,547,1061,1545,581,389,
            275,561,23,99,643,1043,85,201,45};
        // Each tuple lists a mask and one or two global degree-four query positions.
        constexpr unsigned queries4[][2]={
            {39,7},{277,11},{267,12},{1155,13},{29,12},{537,14},{1035,14},{1073,2},
            {197,14},{139,11},{523,15},{1059,6},{263,9},{153,5},{2083,16},{531,7},
            {141,10},{277,13},{101,13},{105,12},{197,8},{1297,1},{523,6},{1285,12},
            {531,12},{149,12},{83,7},{39,14},{2083,4},{519,12},{165,13},{29,6},
            {153,8},{323,11},{1169,11},{323,9},{267,4},{267,5},{2309,7},{149,9},
            {519,6},{139,4},{3105,9},{561,13},{1121,8},{1091,3},{2313,15},{643,5},
            {705,10},{1093,11},{1097,14},{105,4},{1161,15},{525,8},{2593,3},{417,1},
            {1313,15},{2577,7},{1035,5},{329,11},{1073,16},{45,4},{1091,14},{801,2},
            {101,12},{1285,7},{85,1},{89,16},{275,14},{833,7},{2129,15},{1059,12},
            {581,12},{305,7},{1545,2},{99,14},{263,6},{673,6},{1155,12},{277,14},
            {547,12},{85,16},{1061,9},{75,12},{561,12},{267,16},{141,13},{99,3},
            {323,15},{113,11},{2083,14},{581,8},{23,3},{147,14},{141,14},{89,11},
            {267,6},{1059,7}};
        constexpr unsigned queries44[][3]={
            {23,5,7},{263,9,12},{139,10,12},{99,11,15},{275,12,15},{1061,8,13},
            {547,7,8},{643,11,13},{1043,5,12},{23,13,16},{75,7,13},{263,3,11},
            {39,12,15},{519,6,14},{267,4,10},{523,5,11},{1043,13,15},{99,10,14},
            {519,13,15},{83,11,13},{23,12,14},{323,10,11},{75,9,12},{263,6,7},
            {23,6,9},{139,4,9},{39,10,16},{1035,5,15},{147,8,14},{139,2,15},
            {267,10,13},{531,5,14},{1091,7,9},{85,8,12},{2083,7,13},{263,13,16},
            {85,11,14},{75,8,9},{23,11,15},{263,10,12},{75,7,15},{267,11,15},
            {29,12,16},{263,11,14},{39,6,9},{139,2,13},{547,7,12},{75,10,15},
            {165,11,14},{23,5,11},{39,7,10},{23,8,9},{519,11,15},{99,11,12},
            {83,12,14},{1061,4,13},{147,8,15}};
        Mask marked=0;
        for(auto [g,j] : queries4) if(g==f) {
            require(j<L && !(f&bit(j)));
            unsigned exterior=j-pop(f&(bit(j)-1));
            require(exterior<V && !(marked&bit(exterior)));
            marked|=bit(exterior);
        }
        std::vector<Mask> pairs;
        for(auto [g,j,k] : queries44) if(g==f) {
            require(j<k && k<L && !(f&(bit(j)|bit(k))));
            unsigned a=j-pop(f&(bit(j)-1)), d=k-pop(f&(bit(k)-1));
            require(a<d && d<V);
            pairs.push_back(bit(a)|bit(d));
        }
        data.nine(std::find(cover.begin(),cover.end(),f)!=cover.end(),marked,pairs);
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
        run(edges,sector,false,9);
    }
    std::string extra;
    require(!(in>>extra));
}
