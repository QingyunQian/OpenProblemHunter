// PC-90101. Case 7, nine occupied vertices. Adapted from ../../verify.cpp.
#include <string>
#include <sstream>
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
    W x=0,y=0,z=0,last=0,fin=0;
    unsigned tag=0;
    Row operator+(Row r) const {
        return {syn^r.syn,x^r.x,y^r.y,z^r.z,last^r.last,fin^r.fin,tag^r.tag};
    }
    int weight() const {
        return std::popcount(x)+std::popcount(y)+std::popcount(z)+std::popcount(last)+std::popcount(fin);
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
            if (slot==4) r.fin=W(1)<<i;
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
    W fits=0, assignments=0, logical=0, puts=0, probes=0;
    struct Free {W x,y,z,w,t;};
    Free fixed[50]{};
    W tested=0;
    void prep(const Solver& s){
        require(s.nulls.size()<48);
        Free m{0,0,0,0,0};
        int k=0;
        for (auto& v:s.nulls){
           m.x|=v.x; m.y|=v.y; m.z|=v.z;m.w|=v.last; m.t|=v.fin;
           fixed[++k]={~m.x,~m.y,~m.z,~m.w,~m.t};
        }
    }
    void dfs(const Solver& s,Row r,int cost,int k) {
        if(k>0) {
          Free m=fixed[k];
          int lb=std::popcount(r.x&m.x)+std::popcount(r.y&m.y)+std::popcount(r.z&m.z)+std::popcount(r.last&m.w)+std::popcount(r.fin&m.t);
          if(cost+lb>bound) return;
        }
        if(k>4){dfs(s,r,cost,k-1);dfs(s,r+s.nulls[k-1],cost,k-1);return;}
        W n=W(1)<<k;
        tested+=n;
        for (W i=0;i<n;++i) {
            if (i) r=r+s.nulls[std::countr_zero(i)];
            if (r.tag) {
                int weight=cost+r.weight();
                if(weight<best) {best=weight; chosen=r;}
                if (weight<=bound) ++logical;
            }
        }
    }
    void test(const Solver& s,Row r,int cost) {
        if (r.syn.any()) return;
        if (!(r.tag|s.reachable)) return;
        ++fits;
        require(s.nulls.size()<48);
        W n=W(1)<<s.nulls.size();
        require(assignments<=std::numeric_limits<W>::max()-n);
        assignments+=n;
        dfs(s,r,cost,s.nulls.size());
    }
};
// All local words of weight 3 through 4. An entry records the physical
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

constexpr unsigned N=32, B=N+108, C=B, V=L-5;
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
    struct Node {W h; unsigned id,next,jump,tag;};
    std::vector<Node> pool;
    std::vector<W> heads;
    unsigned mask;
    void init(unsigned n) {
        mask=std::bit_ceil(1u+n/2)-1;
        heads.assign(mask+1,0);
        pool.clear();pool.reserve(n);
    }
    void put(W h,unsigned id,unsigned tag) {
        W& a=heads[unsigned(h)&mask];
        unsigned next=unsigned(a);
        unsigned jump=next;
        if(next && pool[next-1].tag==tag) jump=pool[next-1].jump;
        pool.push_back({h,id,next,jump,tag});
        W seen=(tag^255)|(tag<<8);
        W mark=W(1)<<((h>>42)&15);
        a=(a&0xffffffff00000000ULL)|(mark<<48)|(seen<<32)|pool.size();
    }
    template<class Hit>
    void find(W h,unsigned tag,const Hit& hit) const {
        W a=heads[unsigned(h)&mask];
        if(!(a>>((h>>42&15)+48)&1))return;
        if(!((a>>32)&tag))return;
        unsigned omit=(tag==65535)?256:(tag&255);
        for(unsigned i=unsigned(a);i;) {
            auto& u=pool[i-1];
            if(u.tag==omit){i=u.jump;continue;}
            i=u.next;
            if(h==u.h) hit(u.id);
        }
    }
};

void run(const std::vector<Edge>& input,char,int start,int end) {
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
        require(w.size()==B && w.front().cost==3 && w[N-1].cost==3 && w[N].cost==4 && w.back().cost==4);
    }
    std::vector<Mask> masks;
    for(Mask f=0;f<bit(L);f++) if(pop(f)==5) {
      auto rot=[](Mask f){return ((f<<6)&((1u<<18)-1))|(f>>12);};
      if(f<rot(f) && f<rot(rot(f))) masks.push_back(f);
    }
    require(masks.size()==2856 && 0<=start && start<end && end<=2856);
    auto rot=[](Mask f){return ((f<<6)&((1u<<18)-1))|(f>>12);};
    std::vector<int> priority(bit(L));
    for(Mask f:masks) {
        Solver s(216); int a=0;
        for(int v=0;v<L;v++) if(f&bit(v)) s.source(e[v],a++);
        int p=((s.reachable?100:36)-int(s.nulls.size()))*int(bit(L))+int(f);
        priority[f]=priority[rot(f)]=priority[rot(rot(f))]=p;
    }
    for(int idx=start;idx<end;idx++) {
        auto t0=std::chrono::steady_clock::now();
        Mask f=masks[idx], valid=0;
        std::array<Mask,L> avail{};
        for (int u=0;u<L;u++) if(f&bit(u)) {
           Mask sub=0;
           for(int v=0;v<L;v++) if(!(f&bit(v)) && priority[(f^bit(u))|bit(v)]>=priority[f]) sub|=bit(v);
           if(pop(sub)>=4) {avail[u]=sub;valid|=sub;}
        }
        if(!valid) {std::cout<<idx<<" "<<f<<" skip"<<std::endl;continue;}
        Solver s(216); int a=0;
        for(int v=0;v<L;v++) if(f&bit(v)) s.source(e[v],a++);
        std::vector<int> ext;
        for(int v=0;v<L;v++)if(valid&bit(v)) ext.push_back(v);
        int n=int(ext.size());
        Row rows[V*B];W hs[V*B];
        for(int i=0;i<n;i++) {
            int u=ext[i];
            Row single[48];
            for(int j=0;j<48;j++) {
                auto x=e[u][j]; Row r;
                r.syn=U(x.b)<<(12*x.v);r.tag=x.tag;
                single[j]=s.project(r);
            }
            for(unsigned j=0;j<B;j++) {
                Row r;for(W m=words[u][j].mask;m;m&=m-1) r=r+single[std::countr_zero(m)];
                rows[i*B+j]=r;hs[i*B+j]=fingerprint(r.syn);
            }
        }
        unsigned links[V*B],rep[V][B],len[V]{};
        constexpr unsigned sentinel=V*B;
        for(int i=0;i<n;i++) {
            for(unsigned j=i*B;j<(i+1)*B;j++){
                unsigned a=0;
                while(a<len[i] && (hs[j]!=hs[rep[i][a]] || rows[j].tag!=rows[rep[i][a]].tag)) ++a;
                links[j]=(a<len[i]?rep[i][a]:sentinel);
                rep[i][a]=j;if(a==len[i])++len[i];
            }
        }
        Stats st;st.prep(s);
        Mask put[V]{},ask[V]{};
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++){
            Mask sub=bit(ext[i])|bit(ext[j])|bit(ext[k])|bit(ext[l]);
            bool ok=false;for(auto v:avail) if((sub&v)==sub) {ok=true;break;}
            if(ok){put[j]|=bit(i);ask[k]|=bit(l);}
        }
        unsigned count=0;for(int j=0;j<n;j++)for(int i=0;i<j;i++)if(put[j]&bit(i))count+=len[i]*len[j];
        Table table;
        table.init(count);
        for(int k=2;k<n-1;k++) {
            int j=k-1;
            for(int i=0;i<j;i++) if(put[j]&bit(i))
              for(unsigned ix=0;ix<len[i];ix++)for(unsigned iy=0;iy<len[j];iy++) {
                unsigned x=rep[i][ix],y=rep[j][iy];
                table.put(hs[x]^hs[y],(x<<16)|y,rows[x].tag^rows[y].tag);
                st.puts++;
              }
            for(int l=k+1;l<n;l++)if(ask[k]&bit(l))
              for(unsigned ia=0;ia<len[k];ia++)for(unsigned ib=0;ib<len[l];ib++) {
                unsigned a0=rep[k][ia],b0=rep[l][ib];
                st.probes++;
                unsigned tag=rows[a0].tag^rows[b0].tag;
                table.find(hs[a0]^hs[b0],s.reachable?65535:(tag|((tag^255)<<8)),[&](unsigned packed){
                  for(unsigned x=packed>>16;x!=sentinel;x=links[x])for(unsigned y=packed&65535;y!=sentinel;y=links[y])
                  for(unsigned a=a0;a!=sentinel;a=links[a])for(unsigned b=b0;b!=sentinel;b=links[b]) {
                  if(!(rows[x].tag^rows[y].tag^rows[a].tag^rows[b].tag) && !s.reachable) continue;
                  Row r=rows[x]+rows[y]+rows[a]+rows[b];
                  int last=st.best;
                  st.test(s,r,12+(x%B>=N)+(y%B>=N)+(a%B>=N)+(b%B>=N));
                  if(last>st.best) {
                    st.ext.fill(0);
                    for(unsigned t:{x,y,a,b})st.ext[ext[t/B]]=words[ext[t/B]][t%B].mask;
                  }
                  }
                });
              }
        }
        require(table.pool.size()==count);
        std::cout<<idx<<" "<<f<<" "<<s.nulls.size()<<" "<<s.reachable<<" "<<st.puts<<" "<<st.probes<<" "<<st.fits<<" "<<st.assignments<<" "<<st.logical<<" "<<st.best<<" "<<st.tested;
        if(st.best<=bound) {
          std::vector<W> r={st.chosen.x,st.chosen.y,st.chosen.z,st.chosen.last,st.chosen.fin};
          int a=0;for(int v=0;v<L;v++)std::cout<<" "<<((f&bit(v))?r[a++]:st.ext[v]);
        }
        std::cout<<std::endl;
        if(idx%40==0)std::cerr<<idx<<" "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<std::endl;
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
                                    argc==5?std::stoi(argv[4]):2856);
    }
    in>>std::ws;
    require(in.eof());
}
