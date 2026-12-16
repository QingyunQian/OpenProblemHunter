// Independent exact audit of faces.txt. Requires GMP with C++ bindings.
// g++ -O3 -std=c++17 crosscheck.cpp -lgmpxx -lgmp -o crosscheck
// ./crosscheck < faces.txt
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <sstream>
#include <string>
#ifdef NDEBUG
#error This audit requires assertions.
#endif
using namespace std;
using Z=mpz_class;
using Matrix=array<array<Z,16>,16>;
using Box=array<long,3>;
constexpr long N=1L<<16, Q=40*N;
constexpr long long volume=1LL<<48;
int H[8][8]={};
long rows=0, leaves=0, minimum=8, maximum=0, deepest=0;

void addprod(Z &s,const Z &x,const Z &y) {
    mpz_addmul(s.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
// Only applied to powers of one real symmetric matrix.
void times(const Matrix &A,const Matrix &B,Matrix &P) {
    for(int i=0;i<16;i++) for(int j=0;j<=i;j++) {
        for(int k=0;k<16;k++) addprod(P[i][j],A[i][k],B[k][j]);
        P[j][i]=P[i][j];
    }
}
int positive(const Matrix &A) {
    Matrix A2{}, A3{}, A4{};
    times(A,A,A2); times(A,A2,A3); times(A2,A2,A4);
    const Matrix *P[]={nullptr,&A,&A2,&A3,&A4};
    Z moments[9], coeff[9];
    for(int k=1;k<=8;k++) {
        if(k<=4) {
            for(int i=0;i<16;i++) moments[k]+=(*P[k])[i][i];
        } else {
            for(int i=0;i<16;i++) for(int j=0;j<16;j++)
                addprod(moments[k],A4[i][j],(*P[k-4])[j][i]);
        }
        // Each eigenvalue occurs twice in the realification.
        assert(moments[k]%2==0);
        moments[k]/=2;
    }
    // Newton identities for the monic degree-eight characteristic polynomial.
    coeff[0]=1;
    int last=1, flips=0, mirror=1, minus=0, zeros=0;
    for(int k=1;k<=8;k++) {
        Z t=0;
        for(int i=1;i<=k;i++) addprod(t,moments[i],coeff[k-i]);
        assert(t%k==0);
        coeff[k]=-t/k;
        int now=sgn(coeff[k]);
        if(!now) { zeros++; continue; }
        zeros=0;
        flips+=now!=last;
        last=now;
        if(k%2) now=-now;
        minus+=now!=mirror;
        mirror=now;
    }
    // Descartes counts exactly for real-rooted polynomials.
    assert(flips+minus+zeros==8);
    return flips;
}
int test(const array<long,4>& p,long h,const Z &a,const Z &b) {
    // Coordinates are p[j]/Q. h/Q is the radius in the sup norm.
    // Directly expand u=(Q^2-p^2+2iQp)/(Q^2+p^2).
    Z L=1;
    for(long x:p) L=lcm(L,Z(Q)*Q+Z(x)*x);
    Z xx[8][8], yy[8][8];
    for(int j=0;j<4;j++) for(int s:{1,-1}) {
        int row=2*j+(s==-1);
        Z x=p[j], d=L/(Z(Q)*Q+x*x);
        Z u=d*(Z(Q)*Q-x*x), v=d*(2*s*Q*x);
        Z r=a*u-b*v, t=a*v+b*u;
        // Multiply by 1,1,i,-i on the four pairs.
        if(j>=2) {
            Z tmp=r;
            r=(j==2?-1:1)*t;
            t=(j==2?1:-1)*tmp;
        }
        for(int k=0;k<8;k++) {
            int sign=s*H[row+s][k];
            xx[row][k]=sign*r;
            yy[row][k]=sign*t;
        }
    }
    // Shift after clearing all row denominators. This rounding differs
    // from the smaller-scale ceiling used in verify.py.
    Z rad=Z(32)*(a*a+b*b)*L*L*(Q+18*h)*(Q+18*h), den=9*Q;
    assert(rad>0);
    Z shift=sqrt(rad)/den+1;
    assert(shift*shift*den*den>rad && (shift-1)*(shift-1)*den*den<=rad);
    Matrix A{};
    for(int i=0;i<8;i++) for(int j=0;j<8;j++) {
        A[i][j]=xx[i][j]+xx[j][i];
        if(i==j) A[i][j]-=shift;
        A[i+8][j+8]=A[i][j];
        A[i+8][j]=yy[i][j]-yy[j][i];
        A[i][j+8]=-A[i+8][j];
    }
    for(int i=0;i<16;i++) for(int j=0;j<16;j++) assert(A[i][j]==A[j][i]);
    return positive(A);
}
long long visit(int axis,int level,Box lo,Box hi) {
    assert(level<=16);
    Box mid{};
    for(int j=0;j<3;j++) {
        assert(hi[j]-lo[j]==(34*N>>level));
        mid[j]=(lo[j]+hi[j])/2;
    }
    string line;
    assert(getline(cin,line));
    rows++;
    if(line=="*") {
        long long total=0;
        for(int m=0;m<8;m++) {
            Box l=lo,u=hi;
            for(int j=0;j<3;j++) {
                if(m&(4>>j)) l[j]=mid[j];
                else u[j]=mid[j];
            }
            total+=visit(axis,level+1,l,u);
        }
        return total;
    }
    Z a,b;
    istringstream in(line);
    string extra;
    assert((in>>a>>b) && !(in>>extra));
    array<long,4> p{};
    for(int j=0,k=0;j<4;j++) p[j]=(j==axis?17*N:mid[k++]);
    long h=hi[0]-mid[0];
    int r=test(p,h,a,b);
    if(r<5) { cerr<<"Failure at line "<<rows<<", positives "<<r<<"\n"; exit(1); }
    if(!leaves) {
        int wrong=test(p,h,-a,-b);
        assert(wrong<=3);
        cout<<"Negative control on line "<<rows<<", direction reversed, positives "
            <<wrong<<" (rejected)\n";
    }
    leaves++;
    minimum=min(minimum,long(r)); maximum=max(maximum,long(r));
    deepest=max(deepest,long(level));
    return volume>>(3*level);
}
int main() {
    H[0][0]=1;
    for(int n=1;n<8;n*=2) for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        H[n+i][j]=H[i][j+n]=H[i][j];
        H[n+i][n+j]=-H[i][j];
    }
    for(int k=0;k<4;k++) {
        long before=leaves;
        long b=17*N;
        assert(visit(k,0,{-b,-b,-b},{b,b,b})==volume);
        cout<<"Face "<<k<<", leaves "<<leaves-before<<", relative volume 1\n";
    }
    string line;
    assert(!getline(cin,line) && cin.eof());
    cout<<"PASS. Rows "<<rows<<", leaves "<<leaves<<", maximum depth "<<deepest
        <<", positive counts "<<minimum<<" to "<<maximum<<"\n";
}
