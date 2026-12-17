// PC-90147. Exhaustive cross-check in C++17. All 15 rank-one labels are used.
// Compare physical Pauli words up to the stabilizer, without canonical cosets.
#include <array>
#include <algorithm>
#include <vector>
#include <iostream>
#include <set>
#include <cassert>
using namespace std;
#ifdef NDEBUG
#error Compile with assertions
#endif
using Site=array<int,3>;
vector<Site> sites;
int cnt[16]={1}, where[7], one;
long long tested[2][3]={};
int sym(int a,int b) {
    return __builtin_parity(((a&127)&(b>>7))^((a>>7)&(b&127)));
}
void inspect(){
    int g[16]={};
    for(int i=0;i<7;i++){
        auto c=sites[where[i]];
        for(int j=1;j<16;j++){
            if(__builtin_parity(c[0]&j))g[j]|=1<<(i+7);
            if(__builtin_parity(c[1]&j))g[j]|=1<<i;
        }
    }
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)if(sym(g[1<<i],g[1<<j]))return;
    assert(set<int>(g,g+16).size()==16);
    auto inS=[&](int x){return find(g,g+16,x)!=g+16;};
    vector<int>L;
    // direct weight-1 and weight-2 centralizer enumeration
    for(int i=0;i<7;i++)for(int j=i;j<7;j++)
    for(int a:{1,128,129})for(int b:{0,1,128,129}){
        if((i==j)!=(b==0))continue;
        int u=(a<<i)^(b<<j);
        bool ok=true;
        for(int r=0;r<4;r++)if(sym(u,g[1<<r]))ok=false;
        if(!ok)continue;
        assert(!inS(u));
        for(int p:L)if(inS(u^p))ok=false;
        if(ok)L.push_back(u);
    }
    vector<int>T;
    for(int u:L){
        bool active=false;
        for(int v:L)if(u!=v&&!sym(u,v)){
            active=true;
            if(u<v)T.push_back(u^v);
        }
        assert(active);
    }
    for(int t:T)for(int x:L)if(inS(t^x)){tested[one][0]++;return;}
    for(int t:T)for(int u:T)for(int x:L)if(inS(t^u^x)){tested[one][1]++;return;}
    // Independent cut test, using ALL commuting pairs rather than the 2-step cycle.
    assert(T.size()==14 && L.size()==7);
    int least=100;
    for(int h=1;h<16384;h++){
        if(inS(h))continue;
        bool ok=true;
        for(int r=0;r<4;r++)if(sym(h,g[1<<r])){ok=false;break;}
        if(!ok)continue;
        int n=0;
        for(int t:T)n+=sym(t,h);
        least=min(n,least);
    }
    assert(least>=4);
    tested[one][2]++;
}
void enumerate(int i,int low){
    if(i==7){inspect();return;}
    for(int j=low;j<35;j++){
        auto s=sites[j];
        if(cnt[s[0]]>=2||cnt[s[1]]>=2||cnt[s[2]]>=2)continue;
        for(int x:s)++cnt[x];
        where[i]=j;
        enumerate(i+1,j);
        for(int x:s)--cnt[x];
    }
}
int main(){
    for(int b=2;b<16;b++)for(int a=1;a<b;a++)
        if((a^b)>b)sites.push_back({a,b,a^b});
    assert(sites.size()==35);
    one=0;enumerate(0,0);
    one=1;
    for(int p=1;p<16;p++){
        where[0]=sites.size();
        sites.push_back({0,p,p});
        cnt[0]++;cnt[p]+=2;
        enumerate(1,0);
        cnt[0]--;cnt[p]-=2;
    }
    for(int i=0;i<2;i++)
        cout<<"rank-one sites "<<i<<" / one product "<<tested[i][0]
        <<" / two products "<<tested[i][1]<<" / cut "<<tested[i][2]<<"\n";
    assert(tested[0][2]==2880&&tested[1][0]==15*1344&&tested[1][1]==15*336);
    assert(!tested[0][0]&&!tested[0][1]&&!tested[1][2]);
}