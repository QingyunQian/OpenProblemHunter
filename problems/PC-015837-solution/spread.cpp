// SPDX-License-Identifier: Apache-2.0
#define AS_LIBRARY
#include "classical.cpp"
// Spread in the full 4-torus and the p2 component. Every time step.
R sq(R a){return a*a;}
void spread(int K,int N){
    constexpr int M=32768;
    u64 seed=0x6279abdb38f00000ULL+K*10000+N;
    Gen g{seed};
    R k=R(K)/1000;
    R means[8][2]={},squares[8][2]={};
    for(int i=0;i<M;i++){
        State z=init(g,N,90,0);
        for(int j=0;j<8;j++){
            R a=0,b=0;
            int l=j==0?-1:ends[j-1];
            for(int t=l+1;t<=ends[j];t++){
                if(t)step(z,k);
                auto p=sq(std::sin(PI*z.q));
                a+=(sq(std::sin(PI*z.x))+sq(std::sin(PI*z.y))+sq(std::sin(PI*z.p))+p)/4;
                b+=p;
            }
            R val[]={a/(ends[j]-l),b/(ends[j]-l)};
            for(int h=0;h<2;h++){
                means[j][h]+=val[h];
                squares[j][h]+=sq(val[h]);
            }
        }
    }
    for(int j=0;j<8;j++){
        std::printf("%d %d %d %d",K,N,M,ends[j]);
        for(int h=0;h<2;h++)std::printf(" %.17g %.17g",means[j][h],squares[j][h]);
        std::puts("");
    }
    std::fflush(stdout);
}
int main(int argc,char**argv){
    assert(argc==2);
    int k=std::atoi(argv[1]);
    assert(k==280||k==290);
    std::puts("# K1000 N M end sumSpread sumSpread2 sumP2 sumP22");
    for(int n:{98,126,198})spread(k,n);
}
