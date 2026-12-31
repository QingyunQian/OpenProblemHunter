// Exact histogram of admissible short encounter trees.
// c++ -std=c++17 -O3 histogram.cpp -o histogram
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <cstdint>
#include <cassert>
using U=uint64_t;
using M=__uint128_t;
struct Word {uint32_t mask; uint8_t l,r,n,z;};
constexpr int W=32;
std::array<std::vector<Word>,W+1> a;
static U hist[65][65][33][40];
int w;
int low(M x){return (U)x ? __builtin_ctzll((U)x) : 64+__builtin_ctzll((U)(x>>64));}
int high(M x){return x>>64 ? 127-__builtin_clzll((U)(x>>64)):63-__builtin_clzll((U)x);}
inline void add(U b, int n, int z){
    M x=b;
    int l=0,r=0,t=0;
    while(x){
        l=std::max(l,t-low(x));
        r=std::max(r,high(x)+1-w);
        x=(x&((x>>1)|(x>>3)))|((~x)&(x<<1)&(x<<3));
        ++t;
    }
    assert(t<=2*w && n<=32 && z<40);
    ++hist[l][r][n][z];
    if((l||r) && w<=W-5)a[w].push_back({(uint32_t)b,(uint8_t)l,(uint8_t)r,(uint8_t)n,(uint8_t)z});
}
void run(U x,int left,int n){
    if(!left){add(x,n,w-n+3);return;}
    for(int d=1;d<=3&&d<=left;++d)run((x<<d)|1,left-d,n+1);
}
int main(){
 for(w=1;w<=W;++w){
    run(1,w-1,1);
    for(int i=2;i<=w-5;++i)for(int j=2;i+j<=w-3;++j){
        const int g=w-i-j;
        if(g>2*std::min(i,j)+1)continue;
        if(i<=j){
            for(auto p:a[i])if(p.r>=g-2)for(auto q:a[j])if(q.l>=g-2)
                add(p.mask|(U(q.mask)<<(i+g)),p.n+q.n,p.z+q.z+std::min(g-3,3));
        }else{
            for(auto q:a[j])if(q.l>=g-2)for(auto p:a[i])if(p.r>=g-2)
                add(p.mask|(U(q.mask)<<(i+g)),p.n+q.n,p.z+q.z+std::min(g-3,3));
        }
    }
    U sum=0;
    for(int l=0;l<2*w;l++)for(int r=0;r<2*w;r++)
    for(int n=1;n<=w;n++)for(int z=0;z<40;z++){
        auto &k=hist[l][r][n][z];
        if(k){
            std::cout<<w<<" "<<l<<" "<<r<<" "<<n<<" "<<z<<" "<<k<<"\n";
            sum+=k;
            k=0;
        }
    }
    std::cout.flush();
    std::cerr<<w<<" "<<sum<<" "<<a[w].size()<<"\n";
 }
}
