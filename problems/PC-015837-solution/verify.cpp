// SPDX-License-Identifier: Apache-2.0
// Exact arithmetic kernel for certify.py. The input is a native-endian binary
// scratch file containing signed 64-bit integer coordinates. No floating point.
#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
using I=std::int64_t;
using W=__int128_t;
constexpr I Q=I(1)<<56;
struct Z {I x,y;};
static_assert(sizeof(Z)==2*sizeof(I));
static void need(bool b){if(!b)std::abort();}
template<class T> void read_into(T *p,int n){need(std::fread(p,sizeof(T),n,stdin)==(unsigned)n);}
static void bound(I a,I b=2*Q){need(a>=-b&&a<=b);}
static inline void add(W &a,W b){need(!__builtin_add_overflow(a,b,&a));}
static inline W sq(I a){return W(a)*a;}
static std::string str(W v){
    if(v<0)return "-"+str(-v);
    std::string s;
    do{s+=char('0'+v%10);v/=10;}while(v);
    std::reverse(s.begin(),s.end());return s;
}
static I rnd(W x){
    // Round to the nearest grid point, ties away from zero.
    W z=x<0?-((-x+Q/2)/Q):(x+Q/2)/Q;
    need(z>=-2*Q&&z<=2*Q);
    return I(z);
}
static Z times(Z a,Z b){
    return {rnd(W(a.x)*b.x-W(a.y)*b.y),rnd(W(a.x)*b.y+W(a.y)*b.x)};
}
static void transform(int n,const Z *J,const Z *in,Z *out,int sign){
    // Apply J or its conjugate along contiguous rows and transpose.
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        W u=0,v=0;
        for(int l=0;l<n;l++){
            Z a=J[j*n+l],b=in[i*n+l];
            u+=W(a.x)*b.x-W(sign*a.y)*b.y;
            v+=W(a.x)*b.y+W(sign*a.y)*b.x;
        }
        out[j*n+i]={rnd(u),rnd(v)};
    }
}
int main(){
    I N;
    read_into(&N,1);
    need(42<=N&&N<=126&&N%4==2);
    int n=N,L=n*n;
    std::vector<Z> J(L),H(L),G(L),a(L),b(L);
    std::vector<I> x(L);
    for(auto p:{J.data(),H.data(),G.data()}){
        read_into(p,L);
        for(int i=0;i<L;i++){bound(p[i].x);bound(p[i].y);}
    }
    for(int r=0;r<L/2+2;r++){
        Z lambda;read_into(&lambda,1);
        bound(lambda.x);bound(lambda.y);
        read_into(x.data(),L);
        W norm=0,ext=0,re=0,im=0,res=0;
        for(int i=0;i<L;i++){
            int j=i/n,k=i%n;
            bound(x[i]);
            need(x[i]==x[((n-j)%n)*n+(n-k)%n]);
            add(norm,sq(x[i]));
            if(std::abs(2*j-n)*2>n&&std::abs(2*k-n)*2>n)add(ext,sq(x[i]));
            add(re,W(x[i])*G[i].x);add(im,W(x[i])*G[i].y);
            a[i]=times({x[i],0},H[i]);
        }
        need(norm>=W(Q)*Q/2&&norm<=W(Q)*Q*2);
        transform(n,J.data(),a.data(),b.data(),-1);
        transform(n,J.data(),b.data(),a.data(),1);
        for(int i=0;i<L;i++){
            Z p=times(a[i],H[i]),q=times({x[i],0},lambda);
            add(res,sq(p.x-q.x)+sq(p.y-q.y));
        }
        std::printf("%s %s %s %s %s\n",str(norm).c_str(),str(ext).c_str(),str(re).c_str(),str(im).c_str(),str(res).c_str());
    }
    need(std::getc(stdin)==EOF&&!std::ferror(stdin));
}
