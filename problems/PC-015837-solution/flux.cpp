// SPDX-License-Identifier: Apache-2.0
// Liouville fluxes through two-sided survival sets. Start uniformly on E.
// The inverse orbit stops at first return. There is no injection from a
// numerically fitted quantum signal.
#define AS_LIBRARY
#include "classical.cpp"

void back(State &z,R k){
    R t=std::sin(tau*(z.x+z.y))/10;
    z.p=wrap(z.p-(-k*std::sin(tau*z.x)+t)/tau);
    z.q=wrap(z.q-(-std::sin(tau*z.y)/10+t)/tau);
    z.x=wrap(z.x-z.p);z.y=wrap(z.y+z.q);
}
#ifdef ADJACENT
constexpr int C=129, Bins=1000;
constexpr auto cut=[](){
    std::array<int,C> out{};
    for(int i=0;i<C;i++)out[i]=i;
    return out;
}();
constexpr u64 base=0x8b27130057000000ULL;
#else
constexpr int cut[]={0,2,8,16,32,64,128,256,512,1024,2048,4096,8192};
constexpr int C=sizeof(cut)/sizeof(int), Bins=4096;
constexpr u64 base=0x46758abcde000000ULL;
#endif
u64 freq[C][Bins];
int main(int argc,char**argv){
    assert(argc==3);
    int K=std::atoi(argv[1]);
    assert(K==280||K==290);
    R k=R(K)/1000;
    int M=std::atoi(argv[2]);
    assert(0<M&&M<=500000000);
    Gen gen{base+u64(K)};
    u64 steps=0;
    for(int i=0;i<M;i++){
        State z{wrap(R(.25)+gen.U()/2),wrap(R(.25)+gen.U()/2),gen.U()-R(.5),gen.U()-R(.5)};
        assert(measure(z)[0]);
        if(i<10000){
            State v=z;
            back(v,k);step(v,k);
            for(R t:{v.x-z.x,v.y-z.y,v.p-z.p,v.q-z.q})assert(std::abs(wrap(t))<1.e-14);
        }
        int sample[C],a=0,b=0;
        for(int t=1;t<=2*cut[C-1]+1;t++){
            steps++;
            back(z,k);
            if(measure(z)[0])break;
            if(a<C&&t==cut[a]+1){
                sample[a]=std::min(Bins-1,int(std::abs(z.q)*(2*Bins)));
                a++;
            }
            if(t==2*cut[b]+1){
                assert(b<a);
                freq[b][sample[b]]++;
                b++;
            }
        }
    }
    std::printf("# K1000 M inverse_steps m counts_in_bins_of_2abs_p2\n");
    for(int a=0;a<C;a++){
        std::printf("%d %d %llu %d",K,M,(unsigned long long)steps,cut[a]);
        for(auto f:freq[a])std::printf(" %llu",(unsigned long long)f);
        std::puts("");
    }
}
