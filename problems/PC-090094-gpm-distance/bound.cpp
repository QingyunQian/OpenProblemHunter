// PC-90094. Exhaustive exclusion of nonempty kernel words through 14.
// Input: 784 lines in physical order, four zero-based row numbers each.
// Optional --control restricts a cutoff-16 test to a supplied support.
// Compile as C++20. OpenMP and AVX-512 VBMI are optional.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#if defined(__AVX512VBMI__) && !defined(BOUND_SCALAR)
#include <immintrin.h>
#define BOUND_SIMD
#endif

namespace {
using U=std::uint64_t;
using Mask=std::uint32_t;
using Syndrome=std::array<U,4>;
constexpr int N=784, P=49, B=16;
constexpr unsigned full=0xffff;
constexpr int limit=14;
int checks[N][4], column[196][B];
Syndrome syndrome[N];
alignas(64) unsigned char offsets[196][64];
#ifndef BOUND_SIMD
std::uint16_t lookup[196][4][7][128];
#endif
void require(bool ok) {
    if (!ok) throw std::runtime_error("PC-90094 input or search check failed");
}
void load(const char* file) {
    std::ifstream in(file);
    bool seen[196][B]={};
    for (int c=0;c<N;++c) for (int i=0;i<4;++i) {
        int v;
        require(bool(in>>v) && i*P<=v && v<(i+1)*P);
        require(!seen[v][c/P]);seen[v][c/P]=true;
        checks[c][i]=v;
        column[v][c/P]=c;
        syndrome[c][i]=U(1)<<(v%P);
    }
    std::string extra;
    require(!(in>>extra));
    for (int v=0;v<196;++v) for (int k=0;k<B;++k) {
        require(seen[v][k]);
        for (int i=0;i<4;++i) {
            int x=checks[column[v][k]][i]%P;
            offsets[v][B*i+k]=(x+57)%64;
#ifndef BOUND_SIMD
            for (int m=0;m<128;++m) if ((m>>(x%7))&1)
                lookup[v][i][x/7][m]|=1u<<k;
#endif
        }
    }
    // Translation of a column by g adds g in each of the four row groups.
    auto add=[](int a,int b){return ((a/7+b/7)%7)*7+(a%7+b%7)%7;};
    for (int k=0;k<B;++k) for (int g=0;g<P;++g) for (int i=0;i<4;++i)
        require(checks[P*k+g][i]==P*i+add(checks[P*k][i]%P,g));
}

// Four successive 16-bit masks. Bit k of mask i says whether the column
// at row v in block k also meets an odd check in group i.
struct Incidences {
#ifdef BOUND_SIMD
    __m512i repeated;
    explicit Incidences(Syndrome a) {
        repeated=_mm512_set_epi64(a[3],a[3],a[2],a[2],a[1],a[1],a[0],a[0]);
    }
    U operator()(int v) const {
        auto ix=_mm512_load_si512(offsets[v]);
        return _mm512_movepi8_mask(_mm512_multishift_epi64_epi8(ix,repeated));
    }
#else
    Syndrome bits;
    explicit Incidences(Syndrome a):bits(a) {}
    U operator()(int v) const {
        U out=0;
        for (int i=0;i<4;++i) {
            Mask m=0;
            for (int g=0;g<7;++g)
                m|=lookup[v][i][g][(bits[i]>>(7*g))&127];
            out|=U(m)<<(16*i);
        }
        return out;
    }
#endif
};

struct Search {
    Mask allowed[196]={};
    U nodes[17]={},hits[17]={};
    int cutoff=limit;
    void toggle(int c) {
        for (int v:checks[c]) allowed[v]^=1u<<(c/P);
    }
    void dfs(Syndrome a,int depth) {
        ++nodes[depth];
        int remaining=cutoff-depth, odd=0;
        U saturated=0;
        for (int j=0;j<4;++j) {
            int n=std::popcount(a[j]);
            if (n>remaining) return;
            odd+=n;
            if (n==remaining) saturated|=U(full)<<(16*j);
        }
        if (!odd) {++hits[depth];return;}
        Incidences inc(a);
        Mask best=100000, options=0;
        int row=-1,extra=0;
        for (int j=0;j<4;++j) for (U b=a[j];b;b&=b-1) {
            int v=std::countr_zero(b)+j*P;
            U h=inc(v);
            U bad=(~h)&saturated;
            bad|=bad>>32;bad|=bad>>16;
            Mask av=allowed[v]&~Mask(bad);
            if (!av) return;
            Mask q0=Mask(h),q1=Mask(h>>16),q2=Mask(h>>32),q3=Mask(h>>48);
            Mask x=q0&q1,y=q2&q3;
            Mask two=((q0|q1)&(q2|q3))|x|y;
            Mask three=(x&(q2|q3))|(y&(q0|q1));
            Mask four=x&y;
            Mask h2=av&two,h3=av&three;
            if (!h2) extra-=6;
            else if (h3) extra+=2*std::popcount(h3)+std::popcount(av&four);
            // Branch order affects only the amount of work.
            Mask score=std::popcount(av)+16*std::popcount(h2)+256*std::popcount(h3);
            if (score<best) {best=score;options=av;row=v;}
        }
        // extra/6 = (#3-hit columns) + 2*(#4-hit columns) - (#isolated rows).
        if (6*(odd-2*remaining)>extra) return;
        Mask orig=options;
        while (options) {
            int c=column[row][std::countr_zero(options)];
            options&=options-1;
            toggle(c);
            Syndrome z;
            for (int j=0;j<4;++j) z[j]=a[j]^syndrome[c][j];
            dfs(z,depth+1);
        }
        // Each child used its chosen column and excluded the earlier ones.
        while (orig) {
            int c=column[row][std::countr_zero(orig)];
            orig&=orig-1;
            toggle(c);
        }
    }
    void run(int root) {
        for (auto& av:allowed) av=65536u-(1u<<root);
        int c=root*P;
        toggle(c);
        dfs(syndrome[c],1);
    }
    void control(const char* file) {
        cutoff=16;
        std::ifstream in(file);
        bool seen[N]={};
        int first=-1;
        for (int i=0;i<cutoff;++i) {
            int c;
            require(bool(in>>c) && c>=0 && c<N && !seen[c]);
            seen[c]=true;
            if (!i) first=c;else toggle(c);
        }
        std::string extra;
        require(!(in>>extra));
        dfs(syndrome[first],1);
        for (int i=1;i<cutoff;++i) require(!hits[i]);
        require(hits[cutoff]==1);
        std::cout<<"positive restricted support weight 16 hits 1 first "<<first<<"\n";
    }
};
}

int main(int argc,char** argv) {
    if (argc==4 && std::string(argv[1])=="--control") {
        load(argv[2]);
        Search s;
        s.control(argv[3]);
        return 0;
    }
    require(argc==2);
    load(argv[1]);
    std::array<Search,B> runs{};
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int r=0;r<B;++r) runs[r].run(r);
    U total=0;
    std::cout<<"root hits";
    for (int j=1;j<=limit;++j) std::cout<<" depth_"<<j;
    std::cout<<"\n";
    for (int r=0;r<B;++r) {
        U hits=0;
        for (int j=1;j<=limit;++j) hits+=runs[r].hits[j];
        std::cout<<r<<" "<<hits;
        for (int j=1;j<=limit;++j) {
            std::cout<<" "<<runs[r].nodes[j];
            total+=runs[r].nodes[j];
        }
        std::cout<<"\n";
        require(!hits);
    }
    std::cout<<"nodes "<<total<<" nonempty_kernel_through_14 0\n";
}
