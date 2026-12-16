// PC-90101. Five free blocks and an exact exterior cover through weight 36.
// Adapted from Qingyun Qian's PC-90105/106 and PC-90082. See NOTICE.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using W=uint64_t;
using Syn=bitset<216>;
static_assert(sizeof(unsigned)==4 && sizeof(W)==8);
constexpr int L=18, F=5, V=L-F, N=32, B=140, C=812, D=4620;
constexpr int cutoff=36;
constexpr unsigned bit(int i){return 1u<<i;}
struct Edge {int l,r,a,b,t;};
struct Mask {
    array<W,F> m{};
    unsigned t=0;
    void add(const Mask& y){
        for(int i=0;i<F;i++)m[i]^=y.m[i];
        t^=y.t;
    }
    int weight()const{
        int n=0;
        for(auto v:m)n+=popcount(v);
        return n;
    }
};
struct Row : Mask {
    Syn h{};
    void add(const Row& y){Mask::add(y);h^=y.h;}
};
// A local dependency is a vector on one block solving its twelve checks.
// Eliminate its 216 opposite-end syndrome bits, retaining the lift and tag.
struct Solver {
    array<Row,216> piv{};
    vector<Mask> ker;
    unsigned possible=0;
    void insert(Row x){
        for(int i=215;i>=0;i--)if(x.h[i]){
            if(!piv[i].h[i]){piv[i]=x;return;}
            x.add(piv[i]);
        }
        assert(x.h.none());
        ker.push_back(x);
        possible|=x.t;
    }
    void free_block(const vector<Edge>& e,int j){
        array<Row,12> rows{};
        int lead[12]{};
        for(int k=0;k<48;k++){
            const auto& a=e[k];
            int u=a.b;
            Row x;
            x.h=Syn(a.a)<<(12*a.l);
            x.t=a.t;
            x.m[j]=W(1)<<k;
            for(int i=11;i>=0;i--)if(u&bit(i)){
                if(!lead[i]){lead[i]=u;rows[i]=x;break;}
                u^=lead[i];
                x.add(rows[i]);
            }
            if(!u)insert(x);
        }
        for(int v:lead)assert(v);
    }
    Row project(const Edge& a)const{
        Row x;
        x.h=Syn(a.a)<<(12*a.l);
        x.t=a.t;
        for(int i=215;i>=0;i--)if(x.h[i])x.add(piv[i]);
        return x;
    }
};
W hash_syn(const Syn& h){
    W t=0,s=0;
    for(int i=0;i<216;i++){
        W z=(s+=0x9e3779b97f4a7c15ULL);
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
        z=(z^(z>>27))*0x94d049bb133111ebULL;
        if(h[i])t^=z^(z>>31);
    }
    return t;
}
struct Table {
    struct Entry{W key;unsigned id,next;};
    vector<unsigned> heads;
    vector<Entry> items;
    unsigned mask=0;
    void reset(unsigned n){
        mask=bit_ceil(n)-1;
        heads.assign(mask+1,0);items.clear();items.reserve(n);
    }
    void put(W h,unsigned id){
        unsigned& q=heads[unsigned(h)&mask];
        items.push_back({h,id,q});q=items.size();
    }
    template<class Func> void look(W h,Func f)const{
        for(unsigned j=heads[unsigned(h)&mask];j;j=items[j-1].next)
            if(items[j-1].key==h)f(items[j-1].id);
    }
};
// Bits 0..31 filter the syndrome, bits 32..39 carry the logical tag.
// Separate the low byte into a bucket index. The remaining syndrome
// bits alone index a chain of groups with their full tags attached.
struct Join {
    struct Item{unsigned h,id;};
    static constexpr unsigned shift=8, K=1u<<shift;
    vector<Item> left[K],right[K];
    vector<unsigned> head,next,same;
    bool kernel_tag=false;
    void init(unsigned n,unsigned m){
        for(auto& x:left){x.clear();x.reserve(n/K+n/(4*K)+100);}
        for(auto& x:right){x.clear();x.reserve(m/K+m/(4*K)+100);}
    }
    void put(W h,unsigned id){
        left[h&(K-1)].push_back({unsigned(h>>shift),id});
    }
    void look(W h,unsigned id){
        right[h&(K-1)].push_back({unsigned(h>>shift),id});
    }
    template<class Func>void finish(Func f){
        for(int j=0;j<int(K);j++){
            auto& a=left[j];auto& b=right[j];
            if(a.empty()||b.empty())continue;
            unsigned mask=bit_ceil(unsigned(a.size()*3))-1;
            assert(mask<bit(24));
            head.assign(mask+1,0);
            next.resize(a.size());
            same.resize(a.size());
            for(unsigned i=0;i<a.size();i++){
                unsigned* q=&head[a[i].h&mask];
                while(*q&&a[*q-1].h!=a[i].h)q=&next[*q-1];
                if(*q){
                    same[i]=same[*q-1];
                    same[*q-1]=i+1;
                }else{
                    next[i]=same[i]=0;
                    *q=i+1;
                }
            }
            for(auto x:b){
                for(unsigned k=head[x.h&mask];k;k=next[k-1]){
                    unsigned diff=x.h^a[k-1].h;
                    if((diff&0xffffffu)==0&&(diff||kernel_tag))
                        for(unsigned t=k;t;t=same[t-1])f(a[t-1].id,x.id);
                }
            }
        }
    }
};
struct Problem {
    array<vector<Edge>,L> edges;
    array<vector<int>,L> phys;
    vector<W> words;
    void gen(int start,int s,W m,int w){
        if(w&&!s){assert(w>=3);words.push_back(m);}
        if(w==6)return;
        for(int k=start;k<48;k++)gen(k+1,s^edges[0][k].b,m|(W(1)<<k),w+1);
    }
    void read(istream& in){
        for(int q=0;q<864;q++){
            Edge e;
            assert(in>>e.l>>e.r>>e.a>>e.b>>e.t);
            assert(0<=e.l&&e.l<L&&0<=e.r&&e.r<L&&e.a>0&&e.a<4096&&
                   e.b>0&&e.b<4096&&e.t>=0&&e.t<256);
            edges[e.r].push_back(e);phys[e.r].push_back(q);
        }
        for(int u=0;u<L;u++){
            assert(edges[u].size()==48);
            for(int k=0;k<48;k++)assert(edges[u][k].b==edges[0][k].b);
        }
        gen(0,0,0,0);
        sort(words.begin(),words.end(),[](W a,W b){
            return popcount(a)!=popcount(b)?popcount(a)<popcount(b):a<b;
        });
        assert(words.size()==D);
        for(int j=0;j<D;j++)assert(popcount(words[j])==3+(j>=N)+(j>=B)+(j>=C));
    }
};
// Each basis change is invertible. The order is a speed heuristic only.
struct Search {
    Solver s;
    const Problem& task;
    explicit Search(const Problem& p):task(p){}
    int ext[V]{},freepos[F]{};
    vector<Row> data=vector<Row>(V*C);
    vector<W> key=vector<W>(V*C);
    Table tab;
    vector<array<W,F>> fixed;
    W hits[8]{},entered[8]{},nodes[8]{};
    int stage=0,limit=0,floorwt=0,index=-1;
    array<int,7> choice{};
    void basis(){
        auto& k=s.ker;
        for(int pass=0;pass<2;pass++)
            for(auto& v:k)for(auto& u:k)if(&u!=&v){
                Mask t=v;t.add(u);
                if(t.weight()<v.weight())v=t;
            }
        sort(k.begin(),k.end(),[](const Mask& x,const Mask& y){
            return x.weight()==y.weight()?x.m<y.m:x.weight()>y.weight();
        });
        fixed.resize(k.size()+1);fixed.back().fill(~W(0));
        for(int j=int(k.size())-1;j>=0;j--){
            for(int b=0;b<F;b++)fixed[j][b]=fixed[j+1][b]&~k[j].m[b];
        }
    }
    void found(const Mask& v)const{
        vector<int> supp;
        auto append=[&](int i,W x){for(;x;x&=x-1)supp.push_back(task.phys[i][countr_zero(x)]);};
        for(int i=0;i<F;i++)append(freepos[i],v.m[i]);
        if(stage==1)append(ext[choice[1]],task.words[choice[0]]);
        else for(int i=0;i<stage;i++)append(ext[choice[i]/C],task.words[choice[i]%C]);
        sort(supp.begin(),supp.end());
        #pragma omp critical
        {
            cerr<<"WITNESS "<<index<<" "<<supp.size();
            for(int x:supp)cerr<<" "<<x;
            cerr<<endl;
        }
        abort();
    }
    void traverse(int i,const Mask& v){
        // Each of the five heaviest blocks must be at least floorwt.
        // Bits absent from all remaining directions are already fixed.
        int w=0;
        for(int j=0;j<F;j++)w+=max(floorwt,popcount(v.m[j]&fixed[i][j]));
        if(w>limit)return;
        ++nodes[stage];
        if(i==int(s.ker.size())){
            if(v.t&&v.weight()<=limit)found(v);
            return;
        }
        traverse(i+1,v);
        Mask y=v;y.add(s.ker[i]);traverse(i+1,y);
    }
    void test(const Row& x,int cost,int maxout){
        if(x.h.any()||!(x.t|s.possible))return;
        ++hits[stage];
        limit=cutoff-cost;floorwt=maxout;
        if(limit<F*floorwt)return;
        ++entered[stage];
        traverse(0,x);
    }
    template<typename... Args> void consider(Args... a){
        unsigned t=(data[a].t^...);
        if(!(t|s.possible))return;
        Row x;
        int j=0,cost=0,mx=0;
        for(int id:{int(a)...}){
            choice[j++]=id;x.add(data[id]);
            int w=3+(id%C>=N)+(id%C>=B);
            cost+=w;mx=max(mx,w);
        }
        assert(j==stage);
        test(x,cost,mx);
    }
    void setup(int idx,unsigned mask){
        index=idx;s=Solver{};
        fill_n(hits,8,0);fill_n(nodes,8,0);fill_n(entered,8,0);
        int u=0,v=0;
        for(int i=0;i<L;i++){
            if(mask&bit(i)){freepos[u]=i;s.free_block(task.edges[i],u++);}
            else ext[v++]=i;
        }
        assert(u==F&&v==V);basis();
        stage=0;test({},0,0);
        stage=1;
        for(int i=0;i<V;i++){
            Row e[48];W h[48];
            for(int j=0;j<48;j++){
                e[j]=s.project(task.edges[ext[i]][j]);h[j]=hash_syn(e[j].h);
            }
            for(int j=0;j<D;j++){
                Row x;W y=0;
                for(W t=task.words[j];t;t&=t-1){
                    int k=countr_zero(t);x.add(e[k]);y^=h[k];
                }
                if(j<C){key[i*C+j]=(y&0xffffffffu)|(W(x.t)<<32);data[i*C+j]=x;}
                int w=popcount(task.words[j]);
                choice[0]=j;choice[1]=i;
                test(x,w,w);
            }
        }
    }
    Join batch;
    static unsigned pairid(int a,int b){return (unsigned(a)<<16)|unsigned(b);}
    static unsigned enc(int a){return a/C*N+a%C;}
    static int dec(unsigned a){return int(a)/N*C+int(a)%N;}
    static unsigned triple(int a,int b,int c){
        return (enc(a)<<18)|(enc(b)<<9)|enc(c);
    }
    void upto4(){
        stage=2;
        tab.reset(V*C);
        for(int i=0;i<V*C;i++){
            tab.look(unsigned(key[i]),[&](unsigned j){if(int(j)/C!=i/C)consider(i,j);});
            tab.put(unsigned(key[i]),i);
        }
        stage=3;
        batch.init(V*C,78*B*B);
        for(int a=0;a<V*C;a++)batch.put(key[a],a);
        for(int i=0;i<V;i++)for(int j=i+1;j<V;j++)
        for(int a=i*C;a<i*C+B;a++)for(int b=j*C;b<j*C+B;b++)
            batch.look(key[a]^key[b],pairid(a,b));
        batch.finish([&](unsigned c,unsigned p){
            unsigned a=p>>16,b=p&65535;
            if(c/C!=a/C&&c/C!=b/C)consider(a,b,c);
        });
        stage=4;
        batch.init(55*B*B,55*B*B);
        for(int i=0;i<V-2;i++)for(int j=i+1;j<V-2;j++)
        for(int a=i*C;a<i*C+B;a++)for(int b=j*C;b<j*C+B;b++)
            batch.put(key[a]^key[b],pairid(a,b));
        for(int i=2;i<V;i++)for(int j=i+1;j<V;j++)
        for(int a=i*C;a<i*C+B;a++)for(int b=j*C;b<j*C+B;b++)
            batch.look(key[a]^key[b],pairid(a,b));
        batch.finish([&](unsigned p,unsigned q){
            if((p&65535)/C<(q>>16)/C)consider(p>>16,p&65535,q>>16,q&65535);
        });
    }
    void five(){
        // At most one exterior four, below the least free index.
        // Every four-set of threes contains one of the queried triples.
        stage=5;
        batch.init(78*N*N+freepos[0]*12*(B-N)*N,116*N*N*N);
        for(int i=0;i<V;i++)for(int j=0;j<V;j++)if(i!=j){
            int start=i<j?0:N,stop=i<freepos[0]?B:N;
            for(int a=i*C+start;a<i*C+stop;a++)for(int b=j*C;b<j*C+N;b++)
                batch.put(key[a]^key[b],pairid(a,b));
        }
        for(int i=0;i<V;i++)for(int j=i+1;j<V;j++)for(int k=j+1;k<V;k++){
            int n[3]={};++n[i%3];++n[j%3];++n[k%3];
            bool good=false;
            for(int z=0;z<3;z++)
                if(n[z]==3||(n[z]==2&&n[(z+1)%3]))good=true;
            if(!good)continue;
            for(int a=i*C;a<i*C+N;a++)for(int b=j*C;b<j*C+N;b++){
                W ab=key[a]^key[b];
                for(int c=k*C;c<k*C+N;c++)
                    batch.look(ab^key[c],triple(a,b,c));
            }
        }
        batch.finish([&](unsigned p,unsigned q){
            int a=dec(q>>18),b=dec((q>>9)&511),c=dec(q&511);
            unsigned x=p>>16,y=p&65535;
            if(!((bit(a/C)|bit(b/C)|bit(c/C))&(bit(x/C)|bit(y/C))))consider(x,y,a,b,c);
        });
    }
    // Match the first three vertices with the last 3 or 4 by increasing label.
    template<int R> void tail(){
        static_assert(R==3||R==4);
        stage=3+R;
        int count=R==3?freepos[3]-3:freepos[0];
        if(count<stage)return;
        int t=count-R;
        batch.init(t*(t-1)*(t-2)/6*N*N*N,120*N*N*N);
        for(int i=0;i<t;i++)for(int j=i+1;j<t;j++)for(int k=j+1;k<t;k++)
        for(int a=i*C;a<i*C+N;a++)for(int b=j*C;b<j*C+N;b++){
            W ab=key[a]^key[b];
            for(int c=k*C;c<k*C+N;c++)
                batch.put(ab^key[c],triple(a,b,c));
        }
        if constexpr(R==3){
            for(int i=3;i<count;i++)for(int j=i+1;j<count;j++)for(int k=j+1;k<count;k++)
            for(int a=i*C;a<i*C+N;a++)for(int b=j*C;b<j*C+N;b++){
                W ab=key[a]^key[b];
                for(int c=k*C;c<k*C+N;c++)
                    batch.look(ab^key[c],triple(a,b,c));
            }
            batch.finish([&](unsigned p,unsigned q){
                int c=dec(p&511),d=dec(q>>18);
                if(c/C<d/C)consider(dec(p>>18),dec((p>>9)&511),c,d,dec((q>>9)&511),dec(q&511));
            });
        }else{
            for(int i=3;i<count-3;i++)for(int j=i+1;j<count-2;j++){
                for(auto& v:batch.right)v.clear();
                for(int k=j+1;k<count;k++)for(int z=k+1;z<count;z++)
                for(int a=i*C;a<i*C+N;a++)for(int b=j*C;b<j*C+N;b++){
                    W ab=key[a]^key[b];
                    for(int c=k*C;c<k*C+N;c++){
                        W abc=ab^key[c];
                        for(int d=z*C;d<z*C+N;d++)
                            batch.look(abc^key[d],(enc(a)%N<<23)|(enc(b)%N<<18)|(enc(c)<<9)|enc(d));
                    }
                }
                batch.finish([&](unsigned p,unsigned q){
                    int c=dec(p&511);
                    if(c/C<i)consider(dec(p>>18),dec((p>>9)&511),c,
                        i*C+int(q>>23),j*C+int((q>>18)&31),dec((q>>9)&511),dec(q&511));
                });
            }
        }
    }
    string run(int idx,unsigned mask){
        setup(idx,mask);
        batch.kernel_tag=s.possible!=0;
        upto4();five();tail<3>();tail<4>();
        ostringstream o;
        o<<idx<<" "<<mask<<" "<<s.ker.size()<<" "<<s.possible;
        for(int i=0;i<8;i++)o<<" "<<hits[i]<<" "<<entered[i]<<" "<<nodes[i];
        return o.str();
    }
};
unsigned rot(unsigned m){return ((m<<6)&(bit(18)-1))|(m>>12);}
int main(int argc,char** argv){
    assert(argc==3||argc==5);
    ifstream in(argv[1]);int a,b,c;
    assert(in>>a>>b>>c&&a==18&&b==8&&c==1);
    for(int i=0;i<18;i++)assert(in>>a&&a==i);
    Problem x,z;x.read(in);z.read(in);in>>ws;assert(in.eof());
    string sec=argv[2];assert(sec=="X"||sec=="Z");
    vector<unsigned> sets;
    for(unsigned m=0;m<bit(18);m++)
        if(popcount(m)==F&&m>rot(m)&&m>rot(rot(m)))sets.push_back(m);
    int beg=argc==3?0:stoi(argv[3]),end=argc==3?int(sets.size()):stoi(argv[4]);
    assert(sets.size()==2856&&0<=beg&&beg<end&&end<=int(sets.size()));
    vector<string> lines(sets.size());
    auto t=chrono::steady_clock::now();
    int done=0;
    #pragma omp parallel
    {
        Search w(sec=="X"?x:z);
        #pragma omp for schedule(dynamic,1)
        for(int i=beg;i<end;i++){
            lines[i]=w.run(i,sets[i]);
            #pragma omp critical
            {
                ++done;
                if(done%50==0||done==end-beg)
                    cerr<<sec<<" "<<done<<" "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<endl;
            }
        }
    }
    for(int i=beg;i<end;i++)cout<<lines[i]<<"\n";
}
