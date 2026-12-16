// PC-90083 and PC-90084. Bound each sector separately by exhaustive search.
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
constexpr int L=13;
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
    std::array<Row,96> pivot{};
    std::vector<Row> nulls;
    unsigned reachable=0;
    int width;
    explicit Solver(int width_):width(width_) {require(width<=96);}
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

struct Table {
    // Hashing only indexes the lists. Matching always compares the full residue.
    static constexpr int H=1<<16;
    struct Node {Word val; int prev;};
    std::vector<int> head;
    std::vector<Node> pool;
    std::vector<unsigned> tag;
    Table():head(H,-1),tag(H) {}
    void clear() {std::fill(head.begin(),head.end(),-1);pool.clear();}
    static int hash(U key) {
        W x= W(key) * 0x9e3779b97f4a7c15ULL + W(key>>64) * 0xd1b54a32d192ed03ULL;
        return int(x>>(64-16));
    }
    void put(Word p) {
        int k=hash(p.r.syn);
        if (head[k]<0) tag[k]=p.r.tag;
        else if (tag[k]!=p.r.tag) tag[k]=256;
        require(pool.size()<std::size_t(std::numeric_limits<int>::max()));
        pool.push_back({p,head[k]}); head[k]=int(pool.size()-1);
    }
    void query(Word p,const Solver& s,Stats& st) const {
        int j=hash(p.r.syn);
        if (head[j]<0) return;
        // Skip only if the whole bucket has the query tag and every
        // homogeneous completion has tag zero. Mixed buckets use 256.
        if (!s.reachable && tag[j]==p.r.tag) return;
        for (int i=head[j];i>=0;i=pool[i].prev) {
            const auto& q=pool[i].val;
            if (q.ordered < (p.ordered & -p.ordered) && !(q.sources&p.sources) && q.r.syn==p.r.syn)
                st.test(s,q.r+p.r,p.w+q.w);
        }
    }
};

using Lists = std::array<std::vector<Word>,L>;
template<class Fun>
void groups(const Lists& a,int n,int cap,Fun emit) {
    for (int i=0;i<m;++i) for (const auto& u:a[i]) {
        if (n==1) {if (u.w<=cap) emit(u); continue;}
        for (int j=i+1;j<m;++j) for (const auto& v:a[j]) {
            int w=u.w+v.w;
            if (w>cap) continue;
            Word p{u.r+v.r,w,u.sources|v.sources,u.ordered|v.ordered};
            if (n==2) {emit(p); continue;}
            for (int k=j+1;k<m;++k) for (const auto& t:a[k]) {
                if (w+t.w>cap) continue;
                Word q{p.r+t.r,w+t.w,p.sources|t.sources,p.ordered|t.ordered};
                if (n==3) {emit(q); continue;}
                for (int h=k+1;h<m;++h) for (const auto& r:a[h]) {
                    if (q.w+r.w<=cap) emit(Word{q.r+r.r,q.w+r.w,q.sources|r.sources,q.ordered|r.ordered});
                }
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
        if (pop(s)==p.size && representative(s)) targets.push_back(s);
        if (pop(s)!=p.free) continue;
        if (p.size==10 && int(std::bit_width(s))>m-7) continue;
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
                words(allowed[i],0,p.limit,0,0,Word{{},0,bit(i),bit(i)},raw[i]);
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
                // At size ten the first three occupied labels are free.
                int begin=p.size==10 ? int(std::bit_width(f)) : 0;
                int unused=m-p.size-(begin ? begin-p.free : 0);
                require(unused>=0);
                int pos=0;
                for (int i=0;i<m;++i) {
                    a1[i].clear(); a2[i].clear();
                    if ((f&bit(i)) || i<begin) continue;
                    for (auto x:raw[i]) {
                        bool left=pos<p.n1+unused;
                        bool right=pos>=p.n1;
                        if (p.size==8) {
                            // Outside fours precede triples. A four in
                            // group two forces six fours in the full word.
                            left=true;
                            right=x.w==3 || i<std::countr_zero(f);
                            if (x.w==3) x.ordered=bit(i+m);
                        }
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
    // A size-six positive control occurs in the left-source search.
    // The two sides need not have equally many occupied vertices.
    if (p.size==6 && !flip) require(st.boundary>0);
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
    require((m==12 && logical_bits==8)||(m==13 && logical_bits==4));
    perms.resize(m);
    for (auto& p:perms) {
        Mask used=0;
        for (int j=0;j<m;++j) {
            require(bool(in>>p[j]) && p[j]>=0 && p[j]<m);
            used |= bit(p[j]);
        }
        require(used==bit(m)-1);
    }
    std::cout<<"sector bound size src systems max_dim active_matches assignments at_or_below next_weight\n";
    for (char sector : {'X','Z'}) {
        std::vector<Edge> edges(36*m);
        for (auto& e:edges) require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
        audit(edges);
        bound=(sector==(m==12 ? 'X' : 'Z')) ? 28 : (m==12 ? 29 : 30);
        const bool extended=bound==30;
        for (bool flip:{false,true}) {
            if (flip) for (auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
            for (Plan p: {Plan{4,4,0,0,0,0,0},Plan{5,3,6,1,6,1,6},
                          Plan{6,3,extended?6:5,1,extended?6:5,2,10},
                          Plan{7,3,bound==28?4:5,2,extended?9:8,2,extended?9:8},
                          Plan{8,3,4,2,bound==28?7:8,3,extended?10:9},
                          Plan{9,3,3,3,9,3,9},Plan{10,3,3,3,9,4,12}}) {
                if (p.size>bound/3) continue;
                if (p.size==4 && flip) continue;
                run(edges,sector,p,flip);
            }
        }
    }
    in>>std::ws; require(in.eof());
    std::cout<<"PASS: no nontrivial logical within the stated sector bounds\n";
}
