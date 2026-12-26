// C++17. All pass/fail comparisons use integers.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using I = std::int64_t;

void check(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}

void ghz() {
    constexpr int m=16;
    using Bits = std::array<I,m>;
    const I c[] = {3907808139,4915849344,-3422897640,6337527936,
                   2605205426,-2241495360,-1597352232,-4709652288,0};
    I f[3*m];
    for (int j=0; j<3*m; ++j) {
        int k=j%m;
        f[j]=(j/m%2 ? -1 : 1)*(k<=8 ? c[k] : -c[m-k]);
    }
    std::vector<Bits> reps;
    std::vector<bool> seen(1<<m);
    for (int z=0; z<(1<<m); ++z) {
        if (seen[z]) continue;
        Bits a;
        for (int i=0;i<m;++i) a[i]=((z>>i)&1) ? 1 : -1;
        reps.push_back(a);
        int w=z;
        for(int j=0;j<2*m;++j) {
            seen[w]=true;
            w=(w>>1) | ((1-(w&1))<<(m-1));
        }
        check(z==w);
    }
    check(reps.size()==2048);
    I answer=0;
    for(const Bits& a:reps) {
        I t[2*m]={};
        for(int j=0;j<2*m;++j)
            for(int i=0;i<m;++i) t[j]+=a[i]*f[i+j];
        for(const Bits& b:reps) {
            I res=0;
            for(int k=0;k<m;++k) {
                I sum=0;
                for(int j=0;j<m;++j) sum+=b[j]*t[k+j];
                res+=std::abs(sum);
            }
            answer=std::max(answer,res);
        }
    }
    std::cout<<"GHZ strategies per party after shifts "<<reps.size()
             <<" and local bound "<<answer<<std::endl;
    check(answer==2000797767168LL);
}

struct Vec { I x,y,z; };
Vec read(std::istream& f) {
    Vec t;
    check(bool(f>>t.x>>t.y>>t.z));
    for (I y:{t.x,t.y,t.z}) check(-1000001<=y && y<=1000001);
    return t;
}
I dot(Vec a,Vec b) { return a.x*b.x + a.y*b.y + a.z*b.z; }

void net(const char* path) {
    std::ifstream in(path);
    int n,k,m,d;
    check(bool(in>>n>>k>>m>>d));
    check(n==80 && k==160 && m==64 && d==61);
    // 31 fixed axes and 30 endpoint pairs. One sign of each suffices.
    Vec a[61],b[61];
    for (int i=0;i<d;i++) { a[i]=read(in); b[i]=read(in); }
    int count=0;
    I least=1000000;
    for(int j=0; j<(n+1)*(n+2)/2; ++j) {
        Vec w=read(in);
        Vec ph[64];
        for (auto& x:ph) x=read(in);
        I A[61],B[61],C[64][61],D[64][61];
        for (int l=0;l<61;l++) {
            A[l]=dot(w,a[l]); B[l]=dot(w,b[l]);
            for (int r=0;r<64;r++) {
                C[r][l]=dot(ph[r],a[l]); D[r][l]=dot(ph[r],b[l]);
            }
        }
        for(int q=14;q<=k;++q) {
            I den=k*k+q*q, cs=k*k-q*q, sn=2*k*q;
            I sum=0;
            for (int r=0;r<64;r++) {
                I top=0;
                for (int l=0;l<61;l++) {
                    I x=cs*A[l]+sn*C[r][l], y=cs*B[l]+sn*D[r][l];
                    top=std::max(top,std::max(std::min(x,y),std::min(-x,-y)));
                }
                // For unit vector inputs the product is at most 1.00001.
                check(top<=den*1000010000000LL);
                sum+=top;
            }
            using Wide=__int128;
            // Round down the mean support minus .0051 sin^2(theta), in ppm.
            Wide num=Wide(sum)*den - Wide(64)*1000000*5100*sn*sn;
            I ppm=I(num/(Wide(64)*1000000*den*den));
            least=std::min(least,ppm);
            check(ppm>=982700);
            count++;
        }
    }
    in>>std::ws;
    check(in.eof());
    std::cout<<"Axis-latitude pairs "<<count<<" and minimum adjusted ppm "<<least<<std::endl;
}
int main(int argc,char** argv) {
    ghz();
    net(argc>1 ? argv[1] : "grid.txt");
}
