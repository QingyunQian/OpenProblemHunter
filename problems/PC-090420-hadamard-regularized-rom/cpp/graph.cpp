// Exact LC graph cover and signed coefficient table. No floating point.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using U=uint64_t;
using W=__int128_t;
using Rows=array<int,8>;
static int n;
int pc(int x){return __builtin_popcount(x);}
int bit(int i){return 1<<i;}
U encode(Rows g){
    U a=0;
    for(int i=0;i<n;i++) a|=U(g[i])<<(8*i);
    return a;
}
Rows readrows(U x){
    Rows a{};
    for(int i=0;i<n;i++) a[i]=(x>>(8*i))&255;
    return a;
}
// Search permutations by increasing degree. Identical twins are interchangeable.
void order(const Rows& g,int active,int pos,Rows& perm,U& best){
    if(!active){
        Rows h{};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(g[perm[i]]&bit(perm[j]))h[i]|=bit(j);
        best=min(best,encode(h));return;
    }
    int d=100;
    for(int i=0;i<n;i++)if(active&bit(i))d=min(d,pc(g[i]));
    for(int i=0;i<n;i++)if((active&bit(i))&&pc(g[i])==d){
        bool twin=false;
        for(int j=0;j<i;j++)if((active&bit(j))&& !((g[i]^g[j])&~(bit(i)|bit(j))))twin=true;
        if(!twin){perm[pos]=i;order(g,active^bit(i),pos+1,perm,best);}
    }
}
U key(const Rows &g){U k=~U(0);Rows perm{};order(g,bit(n)-1,0,perm,k);return k;}
vector<U> extend(const vector<U>&prev){
    vector<U> reps;
    set<U> seen;
    for(U old:prev)for(int a=0;a<bit(n-1);a++){
        Rows g=readrows(old);g[n-1]=a;
        for(int j=0;j<n-1;j++)if(a&bit(j))g[j]|=bit(n-1);
        U start=key(g);
        if(!seen.insert(start).second)continue;
        reps.push_back(start);
        vector<U> todo{start};
        for(size_t i=0;i<todo.size();i++){
            Rows r=readrows(todo[i]);
            for(int k=0;k<n;k++)if(pc(r[k])>=2){
                Rows v=r;
                for(int j=0;j<n;j++)if(r[k]&bit(j))v[j]^=r[k]^bit(j);
                U t=key(v);if(seen.insert(t).second)todo.push_back(t);
            }
        }
    }
    cerr<<n<<" graphs up to permutation: "<<seen.size()<<" representatives: "<<reps.size()<<endl;
    return reps;
}
struct Term{int x,y,z;W coeff;};
void evaluate(U graph,set<W>& table){
    Rows g=readrows(graph);
    Term t[256]{};
    int N=bit(n);
    for(int a=1;a<N;a++){
        int b=0,e=0;
        for(int j=0;j<n;j++)if(a&bit(j)){b^=g[j];e+=pc(g[j]&a);}
        assert((e%2)==0 && pc(a&b)%2==0);
        int sign=(e/2+pc(a&b)/2)%2?-1:1;
        t[a]={a&~b,a&b,b&~a,sign*(W(1)<<(10*(pc(a|b)-1)))};
    }
    W h[256];
    for(int x=N-1;x>=0;--x){
        int left=(N-1)^x;
        for(int y=left;;y=(y-1)&left){
            int z=left^y;
            h[0]=0;
            for(int a=1;a<N;a++)
                h[a]=((x&t[a].x)|(y&t[a].y)|(z&t[a].z))?0:t[a].coeff;
            for(int len=1;len<N;len*=2)
                for(int i=0;i<N;i+=2*len)for(int j=i;j<i+len;j++){
                    W r=h[j],s=h[j+len];h[j]=r+s;h[j+len]=r-s;
                }
            for(int i=0;i<N;i++)table.insert(h[i]);
            if(!y)break;
        }
    }
}
int main(int argc,char**argv){
    if(argc!=2)return 1;
    int k=stoi(argv[1]);if(k<1||k>8)return 1;
    vector<U> reps{0};
    for(n=1;n<=k;n++)reps=extend(reps);
    n=k;set<W> table;
    for(U r:reps)evaluate(r,table);
    cerr<<"n="<<n<<" distinct tuples "<<table.size()<<endl;
    for(W v:table){
        cout<<1;
        for(int i=0;i<n;i++){
            int b=int(v%1024);
            if(b>512)b-=1024;
            if(b< -512)b+=1024;
            assert(abs(b)<bit(n));
            cout<<" "<<b;v=(v-b)/1024;
        }
        assert(!v);cout<<"\n";
    }
}
