// SPDX-License-Identifier: Apache-2.0
// Classical probability comparator. Sample one full orbit per independent draw.
// One stream per choice of packet and parameters. The arithmetic cross-check
// uses an independent stream, so individual chaotic trajectories need not agree.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <array>
#include <algorithm>
using u64=std::uint64_t;
#ifdef EXTENDED
using R=long double;
static_assert(sizeof(R)>sizeof(double));
#else
using R=double;
#endif
const R PI=std::acos(R(-1)), tau=2*PI;
struct Gen {
    // SplitMix64 (Steele, Lea and Flood). Uniform bin centers of a 52-bit grid.
    u64 state;
    R U(){
        u64 x=state+=0x9e3779b97f4a7c15ULL;
        x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
        x=(x^(x>>27))*0x94d049bb133111ebULL;
        x^=x>>31;
        return (R(x>>12)+R(.5))*0x1p-52;
    }
    std::array<R,4> G(){
        std::array<R,4> g;
        for(int i: {0,2}){
            R r=std::sqrt(-2*std::log(U()));
            R angle=tau*U();
            g[i]=r*std::cos(angle);g[i+1]=r*std::sin(angle);
        }
        return g;
    }
};
struct State {R x,y,p,q;};
inline R wrap(R x){return x-std::floor(x+R(.5));}
State init(Gen &gen,int N,int B,int shift){
    if(B==0){
        R d=R(1)/10000;
        return {(2*gen.U()-1)*d,(2*gen.U()-1)*d,(2*gen.U()-1)*d,(2*gen.U()-1)*d};
    }
    R b=R(B)/100, a=std::sqrt(R(10))/b,s=R(.5)/std::sqrt(PI*N);
    auto g=gen.G();
    R u=s*a*g[0],v=s*b*g[1],m=s/a*g[2]-v/20,n=s/b*g[3]-u/20;
    // shift the packet by one of its standard deviations along u, with p fixed
    u+=s*a*shift;
    R c=std::sqrt(R(.5));
    return {wrap(c*(u+v)),wrap(c*(u-v)),wrap(c*(m+n)),wrap(c*(m-n))};
}
inline void step(State &z,R k){
    z.x=wrap(z.x+z.p);z.y=wrap(z.y-z.q);
    R t=std::sin(tau*(z.x+z.y))/10;
    z.p=wrap(z.p+(-k*std::sin(tau*z.x)+t)/tau);
    z.q=wrap(z.q+(-std::sin(tau*z.y)/10+t)/tau);
}
inline std::array<int,3> measure(const State &z){
    R x=std::abs(z.x), y=std::abs(z.y);
    return {x>.25&&y>.25,x>.25||y>.25,x<=.125&&y<=.125};
}
constexpr int ends[]={0,64,256,1024,4096,8192,16384,32768,65536,131072,262144};
struct Row {u64 hits=0,s[3]={},sq[3]={};};
void run(int K,int N,int B,int shift,int L,int M,int stream){
    u64 seed=0x1583700000000000ULL+u64(stream)*1000000000000ULL+u64(K)*100000000ULL+N*10000+B*10+shift;
    Gen g{seed};
    R k=R(K)/1000;
    Row row[11];
    for(int i=0;i<M;i++){
        State z=init(g,N,B,shift);
        auto initv=measure(z);
        for(int j=0;j<3;j++){
            row[0].s[j]+=initv[j];
            row[0].sq[j]+=initv[j];
        }
        bool hit=false;
        for(int l=1;l<=L;l++){
            u64 count[3]={};
            for(int t=ends[l-1]+1;t<=ends[l];t++){
                step(z,k);
                auto b=measure(z);
                for(int j=0;j<3;j++) count[j]+=b[j];
            }
            hit=hit||count[0]!=0;
            row[l].hits+=hit;
            for(int j=0;j<3;j++){
                row[l].s[j]+=count[j];
                row[l].sq[j]+=count[j]*count[j];
            }
        }
    }
    for(int l=0;l<=L;l++){
        Row &a=row[l];
        std::printf("%d %d %d %d %d %d %d %d %llu",N,K,B,shift,stream,M,l==0?-1:ends[l-1],ends[l],(unsigned long long)a.hits);
        for(int j=0;j<3;j++)std::printf(" %llu %llu",(unsigned long long)a.s[j],(unsigned long long)a.sq[j]);
        std::puts("");
    }
    std::fflush(stdout);
}
#ifndef AS_LIBRARY
int main(int argc,char**argv){
    if(argc==2&&std::atoi(argv[1])==0){
        State z{-.053,.049,.019,-.021};
        for(int i=0;i<6;i++){
            step(z,R(29)/100);
            std::printf("%.17g %.17g %.17g %.17g\n",double(z.x),double(z.y),double(z.p),double(z.q));
        }
        return 0;
    }
    assert(argc==3);
    int K=std::atoi(argv[1]), test=std::atoi(argv[2]);
    assert((K==280||K==290)&&test>=0&&test<=4);
    std::puts("N K1000 b100 du stream M begin end hits outer outer2 either either2 core core2");
    if(test==0){
        for(int n:{42,54,70,90,98,126,150,162,198,210,250,294,350,450,490,630})
            run(K,n,90,0,7,16384,1);
    }else if(test==1){
        for(int n:{70,126,250,350})
            run(K,n,90,0,10,8192,2);
    }else if(test==2){
        for(int n:{70,126,250,350})
            for(int b:{60,90,175})run(K,n,b,b==90,7,8192,3);
        run(K,0,0,0,10,4096,4);
    }else if(test==3){
        for(int n:{70,126,250,350,630})run(K,n,90,0,7,4096,5);
    }else {
        run(K,70,90,0,3,1024,6);
    }
}
#endif
