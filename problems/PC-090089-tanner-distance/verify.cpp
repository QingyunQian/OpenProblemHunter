// PC-90089. Bound each sector separately by exhaustive search.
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
using U = __uint128_t;
using W = std::uint64_t;
using Mask = unsigned;

void require(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}
int pop(Mask s) {return std::popcount(s);}
Mask bit(int i) {return 1u << i;}
constexpr int L=18;
constexpr int b=9;
int m, logical_bits, bound;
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
struct Word {Row r; int w; Mask sources;};

// The first stage eliminates one source at a time. Only the target equations
// remain after a vector is accepted by the local (source) elimination.
struct Solver {
    std::array<Row,96> pivot{};
    std::vector<Row> nulls;
    unsigned reachable=0;
    U pivmask=0;
    int width;
    explicit Solver(int width_):width(width_) {require(width<=96);}
    void insert(Row r) {
        for (int k=width-1;k>=0;--k) if ((r.syn>>k)&1) {
            if (!pivot[k].syn) {pivot[k]=r; pivmask|=U(1)<<k; return;}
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
        while (U a=pivmask&r.syn) {
            W high=W(a>>64);
            int k=high ? 127-std::countl_zero(high) : 63-std::countl_zero(W(a));
            r=r+pivot[k];
        }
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

struct Table {
    // Hashing only indexes the lists. Matching always compares the full residue.
    static constexpr int H=1<<13;
    struct Node {Word val; int prev;};
    std::vector<int> head;
    std::vector<Node> pool;
    std::vector<int> touched;
    std::vector<unsigned> tag;
    Table():head(H,-1),tag(H) {}
    void clear() {for (int k:touched) head[k]=-1; touched.clear();pool.clear();}
    static int hash(U key) {
        W x= W(key) * 0x9e3779b97f4a7c15ULL + W(key>>64) * 0xd1b54a32d192ed03ULL;
        return int(x>>(64-13));
    }
    void put(Word p) {
        int k=hash(p.r.syn);
        if (head[k]<0) {touched.push_back(k);tag[k]=p.r.tag;}
        else if (tag[k]!=p.r.tag) tag[k]=16384;
        require(pool.size()<std::size_t(std::numeric_limits<int>::max()));
        pool.push_back({p,head[k]}); head[k]=int(pool.size()-1);
    }
    void query(Word p,const Solver& s,Stats& st) const {
        int j=hash(p.r.syn);
        if (head[j]<0) return;
        // Skip only if the whole bucket has the query tag and every
        // homogeneous completion has tag zero. Mixed buckets use 16384.
        if (!s.reachable && tag[j]==p.r.tag) return;
        for (int i=head[j];i>=0;i=pool[i].prev) {
            const auto& q=pool[i].val;
            if (q.sources < (p.sources & -p.sources) && q.r.syn==p.r.syn)
                st.test(s,q.r+p.r,p.w+q.w);
        }
    }
};

using Lists = std::array<std::vector<Word>,L>;
template<class Fun>
void groups(const Lists& a,int n,int cap,Fun emit) {
    require(n>=1 && n<=3);
    for (int i=0;i<m;++i) for (const auto& u:a[i]) {
        if (n==1) {if (u.w<=cap) emit(u); continue;}
        for (int j=i+1;j<m;++j) for (const auto& v:a[j]) {
            int w=u.w+v.w;
            if (w>cap) continue;
            Word p{u.r+v.r,w,u.sources|v.sources};
            if (n==2) {emit(p); continue;}
            for (int k=j+1;k<m;++k) for (const auto& t:a[k]) {
                if (w+t.w>cap) continue;
                Word q{p.r+t.r,w+t.w,p.sources|t.sources};
                emit(q);
            }
        }
    }
}

// The four group parameters are (number of sources, weight cap) twice.
struct Plan {
    int size,free,limit,n1,c1,n2,c2;
};

void run(const std::vector<Edge>& edges,char sector,Plan p, bool flip) {
    std::vector<Mask> targets,free_sets;
    for (Mask s=0;s<bit(m);++s) {
        if (pop(s)==p.size) targets.push_back(s);
        if (pop(s)!=p.free) continue;
        if (p.size==9 && int(std::bit_width(s))>m-6) continue;
        free_sets.push_back(s);
    }
    Stats total;
    #pragma omp parallel
    {
        Stats st;
        Table table;
        Lists a1,a2;
        #pragma omp for schedule(dynamic)
        for (int it=0;it<int(targets.size());++it) {
            Mask t=targets[it];
            std::array<std::vector<Edge>,L> allowed;
            for (auto e:edges) if (t&bit(e.v)) {
                e.v=pop(t&(bit(e.v)-1));
                allowed[e.u].push_back(e);
            }
            Lists raw;
            for (int i=0;i<m;++i)
                words(allowed[i],0,p.limit,0,0,Word{{},0,bit(i)},raw[i]);
            for (Mask f:free_sets) {
                ++st.systems;
                Solver s(p.size*b);
                int slot=0;
                for (int i=0;i<m;++i) if (f&bit(i)) s.source(allowed[i],slot++);
                st.dim=std::max(st.dim,int(s.nulls.size()));
                if (!p.n1) {
                    st.test(s,{},0);
                    continue;
                }
                // At size nine the first three occupied labels are free.
                int begin=p.size==9 ? int(std::bit_width(f)) : 0;
                int unused=m-p.size-(begin ? begin-p.free : 0);
                require(unused>=0);
                int pos=0;
                for (int i=0;i<m;++i) {
                    a1[i].clear(); a2[i].clear();
                    if ((f&bit(i)) || i<begin) continue;
                    for (auto x:raw[i]) {
                        bool left=pos<p.n1+unused;
                        bool right=pos>=p.n1;
                        bool u=left && x.w<=p.c1-(p.n1-1)*3;
                        bool v=right && x.w<=p.c2-(p.n2-1)*3;
                        if (!(u||v)) continue;
                        x.r=s.project(x.r);
                        if (u) a1[i].push_back(x);
                        if (v) a2[i].push_back(x);
                    }
                    ++pos;
                }
                table.clear();
                groups(a1,p.n1,p.c1,[&](Word x){table.put(x);});
                if (table.pool.empty()) continue;
                groups(a2,p.n2,p.c2,[&](Word x){table.query(x,s,st);});
            }
        }
        #pragma omp critical
        {
            total.systems+=st.systems;
            total.fits+=st.fits;
            require(total.assignments<=std::numeric_limits<W>::max()-st.assignments);
            total.assignments+=st.assignments;
            total.logical+=st.logical;
            total.boundary+=st.boundary;
            total.dim=std::max(total.dim,st.dim);
        }
    }
    const Stats& st=total;
    require(st.systems==targets.size()*free_sets.size());
    std::cout<<sector<<" "<<bound<<" "<<p.size<<" "<<(flip?'R':'L')<<" "
             <<st.systems<<" "<<st.dim<<" "<<st.fits<<" "<<st.assignments<<" "
             <<st.logical<<" "<<st.boundary<<std::endl;
    require(st.logical==0);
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
}
} // namespace

int main(int argc,char** argv) {
    require(argc==3);
    std::ifstream in(argv[1]);
    require(bool(in>>m>>logical_bits));
    require(m==18 && logical_bits==14);
    require((argv[2][0]=='X' || argv[2][0]=='Z') && !argv[2][1]);
    std::cout<<"sector bound size src systems max_dim active_matches assignments at_or_below next_weight\n";
    for (char sector : {'X','Z'}) {
        std::vector<Edge> edges(36*m);
        for (auto& e:edges) require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
        audit(edges);
        if (sector!=argv[2][0]) continue;
        bound=27;
        for (bool flip:{false,true}) {
            if (flip) for (auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
            for (Plan p: {Plan{4,4,0,0,0,0,0},Plan{5,3,6,1,6,1,6},
                          Plan{6,3,5,1,5,2,9},Plan{7,3,4,2,8,2,8},
                          Plan{8,3,3,2,6,3,9},Plan{9,3,3,3,9,3,9}}) {
                // Only the padded 4-by-4 case can omit the other orientation.
                if (p.size==4 && flip) continue;
                run(edges,sector,p,flip);
            }
        }
    }
    in>>std::ws; require(in.eof());
    std::cout<<"PASS: no nontrivial logical of weight at most 27 in sector "<<argv[2]<<"\n";
}
