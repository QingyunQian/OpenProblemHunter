// First variation in canonical Cartesian Kepler variables. Units M=1.
// g++ -O3 -std=c++17 -shared -fPIC tide.cpp -o tide.so
#include <cmath>
#include <array>
#include <algorithm>
using namespace std;
constexpr double mu=.25,I=1.5,lam[2]={.5/32,300./32},freq[2]={.04,.15},damp[2]={1e-6,1e-5};
constexpr int N=96;
using X=array<double,N>;
// Coefficients in time about the current point, with an extra first
// variation in the tidal scale. Only the requested degree is active.
static int d;
struct J {
    double a[6]{},b[6]{};
    J(double x=0){a[0]=x;b[0]=0;for(int k=1;k<=d;k++)a[k]=b[k]=0;}
};
J operator+(const J& x,const J& y){J z;for(int i=0;i<=d;i++){z.a[i]=x.a[i]+y.a[i];z.b[i]=x.b[i]+y.b[i];}return z;}
J operator-(const J& x,const J& y){J z;for(int i=0;i<=d;i++){z.a[i]=x.a[i]-y.a[i];z.b[i]=x.b[i]-y.b[i];}return z;}
J operator*(const J& x,const J& y){
    J z;
    for(int i=0;i<=d;i++)for(int k=0;k<=i;k++){
        z.a[i]+=x.a[k]*y.a[i-k];
        z.b[i]+=x.a[k]*y.b[i-k]+x.b[k]*y.a[i-k];}
    return z;
}
J operator*(double c,const J& y){
    J z;for(int i=0;i<=d;i++){z.a[i]=c*y.a[i];z.b[i]=c*y.b[i];}return z;
}
J inv(const J& x){
    J z(1/x.a[0]);
    for(int i=1;i<=d;i++)for(int k=1;k<=i;k++)z.a[i]-=z.a[0]*x.a[k]*z.a[i-k];
    for(int i=0;i<=d;i++) {
        for(int k=0;k<=i;k++)z.b[i]-=x.b[k]*z.a[i-k];
        for(int k=1;k<=i;k++)z.b[i]-=x.a[k]*z.b[i-k];
        z.b[i]*=z.a[0];}
    return z;
}
J root(const J& x){
    J z(sqrt(x.a[0]));
    for(int i=1;i<=d;i++){
        double u=x.a[i];for(int k=1;k<i;k++)u-=z.a[k]*z.a[i-k];
        z.a[i]=u/(2*z.a[0]);}
    for(int i=0;i<=d;i++){
        double u=x.b[i]/2;for(int k=1;k<=i;k++)u-=z.a[k]*z.b[i-k];
        z.b[i]=u/z.a[0];}
    return z;
}
J tidal(const J& x){J z;for(int i=0;i<=d;i++)z.b[i]=x.a[i];return z;}
using V=array<J,3>;using M=array<J,9>;
template<size_t n> array<J,n> operator+(array<J,n> x,const array<J,n>& y){for(int i=0;i<n;i++)x[i]=x[i]+y[i];return x;}
template<size_t n> array<J,n> operator-(array<J,n> x,const array<J,n>& y){for(int i=0;i<n;i++)x[i]=x[i]-y[i];return x;}
template<size_t n> array<J,n> operator*(const J& c,array<J,n> x){for(auto& t:x)t=c*t;return x;}
template<size_t n> J dot(const array<J,n>& x,const array<J,n>& y){J z;for(int i=0;i<n;i++)z=z+x[i]*y[i];return z;}
V cross(const V& x,const V& y){return {x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]};}
M rot(const V& w,const M& Q){
    M out;
    for(int j=0;j<3;j++){
        V y=cross(w,V{Q[j],Q[3+j],Q[6+j]});
        for(int i=0;i<3;i++){out[3*i+j]=out[3*i+j]+y[i];out[3*j+i]=out[3*j+i]+y[i];}}
    return out;
}
M stf(const V& r){
    M y;J tr=(1./3)*dot(r,r);
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)y[3*i+j]=r[i]*r[j]-(i==j?tr:J(0));
    return y;
}
V mul(const M& Q,const V& r){V y;for(int i=0;i<3;i++)for(int j=0;j<3;j++)y[i]=y[i]+Q[3*i+j]*r[j];return y;}
struct State{V r,p,S[2];M q[4],h[4];};
void rates(const State& y,State& F,bool rr,const double* drive){
    V r=y.r,p=y.p,L=cross(r,p),S=y.S[0]+y.S[1];
    J ri=inv(root(dot(r,r))),x=2*ri-16*dot(p,p),sx=root(x),G=root(dot(L,L)),gi=inv(G),j=4*G*sx,ji=inv(j);
    J n=x*sx,K=3.5*n*n*ji*ji*ji,kl=K*dot(L,S),ix=inv(x),z=1-.625*x;
    J alpha=1+x*(9*ji-7.375)-12*kl*ix;
    V omega=K*S+(3*n*x*ji*ji*gi-3*kl*gi*gi)*L;
    J ri3=ri*ri*ri,ri5=ri3*ri*ri;
    M E=(1.5*ri5)*stf(r),Q{};
    V angular{},spin[2]{};J heat;
    for(int b=0;b<4;b++){
        int a=b/2,h=b%2;
        const M &U=y.q[b],&W=y.h[b];
        V w=K*L+(0.5/I)*y.S[a];
        F.q[b]=(freq[h]*z)*W+rot(w,U);
        F.h[b]=(-freq[h]*z)*U+rot(w,W)+(lam[h]*freq[h])*E;
        if(rr){
            F.q[b]=F.q[b]-damp[h]*U;F.h[b]=F.h[b]-damp[h]*W;
            for(int k=0;k<9;k++)F.h[b][k].a[0]-=.4*lam[h]*freq[h]*drive[k];}
        Q=Q+U;
        heat=heat+(1/(4*lam[h]))*(dot(U,U)+dot(W,W));
        V ang{};
        for(int k=0;k<3;k++)
            ang=ang+cross(V{U[k],U[3+k],U[6+k]},V{W[k],W[3+k],W[6+k]});
        ang=(1/(lam[h]*freq[h]))*ang;
        angular=angular+ang;
        spin[a]=spin[a]+(0.5/I)*cross(ang,y.S[a]);
        if(rr)spin[a]=spin[a]+(2*damp[h])*ang;
    }
    J kj=K*dot(L,angular);
    V Qr=mul(Q,r);
    V force=(1.5*ri5)*(Qr-(2.5*dot(Qr,r)*ri*ri)*r);
    V ot=K*angular-(3*kj*gi*gi)*L;
    alpha=alpha+tidal(5*heat-12*kj*ix);
    for(int i=0;i<3;i++)omega[i]=omega[i]+tidal(ot[i]);
    F.r=(4*alpha)*p+cross(omega,r);
    F.p=(-mu*alpha*ri3)*r+cross(omega,p);
    for(int i=0;i<3;i++)F.p[i]=F.p[i]+tidal(force[i]);
    for(int a=0;a<2;a++){
        F.S[a]=K*cross(L,y.S[a]);
        for(int i=0;i<3;i++)F.S[a][i]=F.S[a][i]+tidal(spin[a][i]);}
    if(!rr)return;
    // Kepler losses at fixed mean anomaly and orientation.
    V ecc=16*cross(p,L)-ri*r;
    J e2=dot(ecc,ecc),e=root(e2),rad=inv(ri);
    V ex=inv(e)*ecc,ey=gi*cross(L,ex);
    J co=x*dot(r,ex)+e,si=x*ji*dot(r,ey);
    J B=x*x*x*x*ji*ji*ji*ji*ji;
    J dl=3.2*B*ji*ji*(1+(73./24)*e2+(37./96)*e2*e2);
    J de=(-304./60)*e*B*(1+(121./304)*e2);
    J du=de*si*ri*ix;
    F.r=F.r-dl*r+ix*((-1*si*du-de)*ex+(j*co*du-e*ji*de*si)*ey);
    F.p=F.p+(.5*dl+(de*co-e*si*du)*ri*ix)*p+(mu*sx*ri*ix)*((-1*co*du)*ex- (j*si*du+e*ji*de*co)*ey);
    for(int i=0;i<3;i++)for(int k=0;k<3;k++)F.p[i].b[0]-=.4*mu*drive[9+3*i+k]*r[k].a[0];
}
template<class Fn> void walk(State& y,Fn fn){
    int i=0;
    for(auto* v:{&y.r,&y.p,&y.S[0],&y.S[1]})for(J& t:*v)fn(t,i++);
    for(int b=0;b<4;b++)for(auto* q:{&y.q[b],&y.h[b]})for(J& t:*q)fn(t,i++);
}
extern "C" void evaluate(const double* raw,double* out,double* rad){
    d=5;State y,F;J* slots[84];
    walk(y,[&](J& t,int i){slots[i]=&t;t.a[0]=raw[i<12?i:i+12];});
    // No incoming orbital variation here. The point term at the current
    // elements is subtracted in the reaction Hamiltonian.
    for(d=0;d<5;d++){
        rates(y,F,false,nullptr);
        walk(F,[&](J& t,int i){slots[i]->a[d+1]=t.a[d]/(d+1);slots[i]->b[d+1]=t.b[d]/(d+1);});}
    M O=mu*stf(y.r);
    for(int k=0;k<9;k++){
        rad[k]=120*O[k].a[5];rad[k+9]=120*O[k].b[5];
        for(int b=0;b<4;b++)rad[k+9]+=120*y.q[b][k].a[5];}
    d=0;
    for(int i=0;i<12;i++)slots[i]->b[0]=raw[i+12];
    rates(y,F,true,rad);
    walk(F,[&](J& t,int i){out[i<12?i:i+12]=t.a[0];if(i<12)out[i+12]=t.b[0];});
}
