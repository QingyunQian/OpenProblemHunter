#define SKIP_TABLE
#include "table.cpp"
#include <limits>
#include <map>
#include <fstream>
#include <string>
#ifdef NDEBUG
#error assertions required
#endif
static_assert(numeric_limits<L>::digits>=64);
using I=int64_t;
map<string,I> coeff;
I pay(const string &s){return coeff.at(s);}
I maxbill=0;
L minslack=10, maxdiff=0;
int checked=0;
struct Check{
    const Graph &g;
    I bill=0, credit=0;
    int path[8];
    void polygon(int n,bool central){
        int third[5];
        for(int j=0;j<n;j++){
            int mask=g.adj[path[j]]^(1<<path[(j+1)%n])^(1<<path[(j+n-1)%n]);
            assert(__builtin_popcount(mask)==1);
            third[j]=__builtin_ctz(mask);
        }
        string best="~";
        int role=9,pos[5]={},outside[5]={};
        for(int rev:{1,-1})for(int s=0;s<n;s++){
            int ids[30];fill(ids,ids+30,-1);
            for(int j=0;j<n;j++)ids[path[(s+j*rev+n)%n]]=j;
            int next=n;
            string name=to_string(n);
            for(int j=0;j<n;j++){
                int &id=ids[third[(s+j*rev+n)%n]];
                if(id<0)id=next++;
                name+=char('a'+id);
            }
            if(name<best){
                best=name;role=9;
                fill(pos,pos+n,9);fill(outside,outside+n,9);
            }
            if(name==best){
                for(int j=0;j<n;j++){
                    int x=ids[path[j]],y=ids[path[(j+1)%n]];
                    int edge=((x+1)%n==y)?x:y;
                    assert((x+1)%n==y || (y+1)%n==x);
                    pos[j]=min(pos[j],edge);
                    if(ids[third[j]]>=n)outside[j]=min(outside[j],x);
                }
            }
        }
        I cap=pay("T"+best),total=0;
        assert(cap>=0);
        for(int j=0;j<n;j++){
            I a=pay("A"+best+to_string(pos[j]));
            I b=outside[j]==9?0:pay("B"+best+to_string(outside[j]));
            total+=a+b;
            if(j==0){
                if(central){bill+=cap;credit+=a;}
                else{assert(third[j]==1-path[0]);credit+=b;}
            }
        }
        assert(total<=cap);
    }
    void dfs(int n,int forbidden,bool central){
        int y=path[n-1];
        if(n>=3 && (g.adj[y]&(1<<path[0]))){
            if(n==3||n==5)polygon(n,central);
            if(n==4||n==6){
                I d=pay(n==4?"D4":"D6");
                credit+=central?-d:d;
                if(central && n==4)credit-=2*pay("H4");
            }
            if(n==7){
                assert(central);credit+=pay("D7");bill+=7*pay("D7");
            }
        }
        if(n==(central?7:6))return;
        for(int z=g.adj[y]&~forbidden;z;z&=z-1){
            path[n]=__builtin_ctz(z);dfs(n+1,forbidden|(z&-z),central);
        }
    }
    void run(L f,bool tree){
        path[0]=0;path[1]=1;dfs(2,3,true);
        for(int i=0;i<2;i++){
            int z=g.adj[i]&~3;
            assert(__builtin_popcount(z)==2);
            path[0]=i;path[1]=__builtin_ctz(z);
            dfs(2,3|(z&-z),false);
            for(;z;z&=z-1){
                int j=__builtin_ctz(z),k=g.adj[j]^(1<<i);
                assert(__builtin_popcount(k)==2);
                int a=__builtin_ctz(k),b=__builtin_ctz(k&(k-1));
                credit+=pay("H4")*__builtin_popcount(g.adj[a]&g.adj[b]&~((1<<j)|(1<<i)));
            }
        }
        maxbill=max(maxbill,bill);
        assert(bill<=792000000);
        if(tree){
            assert(!bill && !credit && fabsl(f-.7923984287635134L)<1e-14L);
        }else{
            L gap=f+credit/1000000000.L-.792398428764L;
            minslack=min(minslack,gap);
            assert(gap>.000015L);
        }
    }
};
// Independent state evolution on small cones. All omitted final-boundary edges
// are absent also from the simulated Hamiltonian.
L simulate(const Graph &g,const Spins &s){
    int n=g.m,m=1<<n;vector<C>a(m,C{1,0});
    vector<int>cuts(m);
    for(int i=0;i<m;i++)for(int j=0;j<n;j++)if(i&(1<<j))cuts[i]+=__builtin_popcount(g.adj[j]&~i);
    for(int j=0;j<3;j++){
        C phase[48];phase[0]={1,0};
        for(int k=1;k<48;k++)phase[k]=phase[k-1]*C{s.g[j].c,-s.g[j].s};
        for(int i=0;i<m;i++)a[i]=a[i]*phase[cuts[i]];
        L co=sqrtl((1+s.v[j].c)/2),si=sqrtl((1-s.v[j].c)/2);
        for(int t=1;t<m;t*=2)for(int i=0;i<m;i+=2*t)for(int k=i;k<i+t;k++){
            C x=a[k],y=a[k+t];a[k]=x*co-y.I()*si;a[k+t]=y*co-x.I()*si;
        }
    }
    L z=0;for(int i=0;i<m;i++)if((i&3)==1||(i&3)==2)z+=a[i].x*a[i].x+a[i].y*a[i].y;
    return z/m;
}
int main(){
    ifstream input("payments.txt");string key;I val;
    while(input>>key>>val){
        assert(abs(val)<1000000000 && !coeff.count(key));coeff[key]=val;
    }
    for(string key:{"D4","D6","D7","H4"})assert(pay(key)>=0);
    Spins s;vector<C> base[5];for(int i=2;i<=4;i++)base[i]=s.branches(i);
    Skel a;int skeletons=0,ct=0;
    while(a.read()){
        assert(a.id==skeletons++);
        auto c=s.coeff(a,base[a.n]);Calculate f(c,s.g[0]);
        unsigned long long labelled=0;
        int num=0;
        auto visit=[&](int k,Enum &e){
            Graph g(a,e,k);L value=f(k,e);
            bool tree=a.n==4 && a.m==8 && !k;
            assert(tree==(ct==0));
            assert(value>0 && value<1);
            Check{g}.run(value,tree);
            if(g.m<=10 || (g.m<=14 && num%97==0) || (g.m<=16 && ct%17039==0)){
                L err=fabsl(simulate(g,s)-value);
                maxdiff=max(maxdiff,err);checked++;
                assert(err<1e-12L);
            }
            int stab=0;
            for(int j=0;j<e.h;j++){
                int tmp[8];
                for(int i=0;i<k;i++)tmp[i]=e.maps[j][e.s[i]];
                sort(tmp,tmp+k);
                if(equal(tmp,tmp+k,e.s))stab++;
            }
            assert(stab && e.h%stab==0);labelled+=e.h/stab;
            num++;ct++;
        };
        Enum(a).walk(visit);
        printf("%d %d %llu\n",a.id,num,labelled);fflush(stdout);
    }
    assert(ct==930449 && skeletons==123);
    printf("passed %d skeletons %d cones min slack %.15Lf largest uncut charge %.9Lf\n",skeletons,ct,minslack,L(maxbill)/1e9L);
    printf("statevector crosschecks %d maximum error %.4Le\n",checked,maxdiff);
}
