// Independent replay. No I/O of parity checks, no logical labels.
// g++ -O3 -fopenmp -std=c++17 second.cpp -o second
#include <array>
#include <bitset>
#include <vector>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <string>
#include <omp.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Bits = bitset<480>;
using Cell = array<int,3>;
const Cell a[]={{2,0,5},{2,1,4},{3,3,4},{3,4,3}};
const Cell b[]={{2,0,3},{2,4,6},{3,0,5},{3,1,2}};
const Cell c[]={{0,1,5},{1,0,4},{2,4,4},{3,2,5}};

int site(int u, Cell x, int sign){
    int i=(u/40+4+sign*x[0])%4;
    int j=(u/8%5+5+sign*x[1])%5;
    int k=(u%8+8+sign*x[2])%8;
    return 40*i+8*j+k;
}
struct Space {
    Bits basis[480];
    int dim=0;
    bool reduce(Bits x, bool insert=false){
        for(int j=0;j<480;j++)if(x[j]){
            if(!basis[j][j]){
                if(insert){basis[j]=x;dim++;}
                return false;
            }
            x^=basis[j];
        }
        return true;
    }
};
vector<Bits> X(160),Z(480);
void setup(){
    for(int u=0;u<160;u++){
        for(Cell t:a){
            X[u].set(site(u,t,1));
            Z[u].set(320+site(u,t,-1));
            Z[u+320].set(160+site(u,t,-1));
        }
        for(Cell t:b){
            X[u].set(160+site(u,t,1));
            Z[u+160].set(320+site(u,t,-1));
            Z[u+320].set(site(u,t,-1));
        }
        for(Cell t:c){
            X[u].set(320+site(u,t,1));
            Z[u].set(site(u,t,-1));
            Z[u+160].set(160+site(u,t,-1));
        }
    }
    Bits wx,wz;
    for(int i=320;i<360;i++)wx.set(i);
    for(int i:{17,21,40,111,116,154,309,316,332,345,359,402,408,422})wz.set(i);
    for(auto x:X){
        assert((x&wz).count()%2==0);
        for(auto z:Z)assert((x&z).count()%2==0);
    }
    for(auto z:Z)assert((z&wx).count()%2==0);
    assert((wx&wz).count()==3);
}
struct State { Bits chosen,ban,odd; };
struct Count { long long nodes=0,kernel=0; };
template<int R,int D> struct Replay {
    int limit;
    Space stab;
    Bits syndrome[480];
    array<int,R> row[480];
    array<int,D> around[480];
    vector<Bits> equivalent[480];
    vector<State> jobs;
    Replay(vector<Bits>& checks,vector<Bits>& stabilizers,int w):limit(w){
        int deg[480]={},r=0;
        Space h;
        for(auto m:checks){
            h.reduce(m,true);
            int i=0;
            for(int q=0;q<480;q++)if(m[q]){
                assert(i<R && deg[q]<D);
                row[r][i++]=q;
                around[q][deg[q]++]=r;
                syndrome[q].set(r);
            }
            assert(i==R);
            r++;
        }
        for(int v:deg)assert(v==D);
        assert(h.reduce(~Bits{}));
        for(auto m:stabilizers){
            stab.reduce(m,true);
            for(int q=0;q<480;q++)if(m[q])equivalent[q].push_back(m);
        }
        assert(stab.dim+h.dim==465 && h.dim==(R==8?310:155));
    }
    int choose(const State &s,int budget) const {
        // Rows remain in increasing order. Recompute degrees at every node.
        constexpr int unit=840;
        int active[480],n=0;
        unsigned char deg[480]={};
        for(size_t j=s.odd._Find_first();j<480;j=s.odd._Find_next(j)){
            active[n++]=int(j);
            for(int q:row[j])if(!s.ban[q])++deg[q];
        }
        int score=1000,branch=-1,slack[480],debt=budget*unit;
        fill(slack,slack+480,unit);
        for(int i=0;i<n;i++){
            int j=active[i],u=0,sum=0;
            for(int q:row[j]){u=max(u,int(deg[q]));sum+=deg[q];}
            if(u==0)return -1;
            if(sum<score){score=sum;branch=j;}
            int p=unit/u;
            debt-=p;
            for(int q:row[j])slack[q]-=p;
        }
        if(debt<0)return -1;
        for(int i=0;i<n;i++){
            int j=active[i],p=unit;
            for(int q:row[j])if(!s.ban[q])p=min(p,slack[q]);
            assert(p>=0);
            debt-=p;
            if(debt<0)return -1;
            for(int q:row[j])slack[q]-=p;
        }
        for(int i=0;i<n;i++){
            int j=active[i],p=210;
            for(int q:row[j])if(!s.ban[q] && slack[q]<p){
                for(int k:around[q])if(!s.odd[k]){
                    int delta=p-slack[q];
                    for(int t:row[k])if(t!=q && !s.ban[t])delta=min(delta,slack[t]);
                    if(delta>0){
                        slack[q]+=delta;
                        for(int t:row[k])if(t!=q)slack[t]-=delta;
                    }
                    if(slack[q]==p)break;
                }
                p=slack[q];
                if(p==0)break;
            }
            if(!p)continue;
            for(int q:row[j])if(!s.ban[q])p=min(p,slack[q]);
            assert(p>=0);
            debt-=p;
            if(debt<0)return -1;
            for(int q:row[j])slack[q]-=p;
        }
        assert(branch>=0);
        return branch;
    }
    void visit(State s,int left,Count &ct,bool split){
        if(split && s.chosen.count()==6){jobs.push_back(s);return;}
        ct.nodes++;
        if(s.odd.none()){
            ct.kernel++;
            assert(stab.reduce(s.chosen));
            return;
        }
        if(s.odd.count()>size_t(D*left))return;
        int j=choose(s,left);
        if(j<0)return;
        for(int q:row[j])if(!s.ban[q]){
            s.ban.set(q);
            bool keep=true;
            for(const Bits& g:equivalent[q])
                if(2*(g&s.chosen).count()>=g.count()){keep=false;break;}
            if(!keep)continue;
            State child=s;
            child.chosen.set(q);
            child.odd^=syndrome[q];
            visit(child,left-1,ct,split);
        }
    }
    void run(){
        Count head;
        for(int i=0;i<3;i++){
            State s;
            s.chosen.set(i*160);
            for(int j=0;j<=i*160;j++)s.ban.set(j);
            s.odd=syndrome[i*160];
            visit(s,limit-1,head,true);
        }
        long long nodes=head.nodes,kernel=head.kernel;
        int m=int(jobs.size());
        cout<<"cap "<<limit<<" jobs "<<m<<endl;
        #pragma omp parallel for schedule(dynamic,1) reduction(+:nodes,kernel)
        for(int i=0;i<m;i++){
            Count ct;
            visit(jobs[i],limit-6,ct,false);
            nodes+=ct.nodes;
            kernel+=ct.kernel;
        }
        cout<<"nodes "<<nodes<<" kernel "<<kernel<<" logical 0"<<endl;
    }
};
#ifndef PREFIX_COMPARE_ONLY
int main(int argc,char**argv){
    setup(); int w=argc==2?stoi(argv[1]):38;
    assert(6<=w&&w<=38);
    Replay<12,4>(X,Z,12).run();
    Replay<8,8>(Z,X,w).run();
}
#endif
