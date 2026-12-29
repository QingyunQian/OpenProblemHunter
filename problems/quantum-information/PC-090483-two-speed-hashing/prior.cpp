// Two-speed local comparison. Compile with g++ -std=c++20 -O2 -ftrapv.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include "shape_table.h"

using namespace std;
using I = int64_t;
using W = __int128_t;
constexpr int digits = 48, V = 800, M = 192, G = 2048;
constexpr I S = I(1) << digits;
static_assert((-W(3)>>1) == -2);
I narrow(W a) {
    assert(-W(INT64_MAX) <= a && a <= W(INT64_MAX));
    return I(a);
}
struct Box {
    I lo, hi;
    Box(I l,I h):lo(l),hi(h) { assert(l<=h); }
    Box(int k=0):Box(narrow(W(k)*S),narrow(W(k)*S)) {}
};
Box exact(I k) { return Box(k,k); }
Box rat(I num,I den) {
    assert(num>=0 && den>0);
    W t=W(num)*S;
    return Box(narrow(t/den),narrow((t+den-1)/den));
}
Box operator+(Box a, Box b){return Box(a.lo+b.lo,a.hi+b.hi);}
Box operator-(Box a, Box b){return Box(a.lo-b.hi,a.hi-b.lo);}
Box operator*(Box a, Box b){
    W x=W(a.lo)*b.lo,y=W(a.lo)*b.hi,z=W(a.hi)*b.lo,t=W(a.hi)*b.hi;
    W l=min(min(x,y),min(z,t)), h=max(max(x,y),max(z,t));
    return Box(narrow(l>>digits),narrow(-((-h)>>digits)));
}
Box operator/(Box a, Box b){
    assert(b.lo>0);
    I l=narrow(W(a.lo)*S/(a.lo>=0?b.hi:b.lo));
    I h=narrow(W(a.hi)*S/(a.hi>=0?b.lo:b.hi));
    return Box(l-1,h+1);
}
Box sq(Box x){return x*x;}

// Floor arithmetic. Logarithm argument is in [1,2].
I rawlog(I y,I d) {
    assert(d<=y && y<=2*d);
    I t=narrow(W(y-d)*S/(y+d)), t2=narrow(W(t)*t>>digits), a=t;
    I sum=0;
    for(int j=1;j<=35;j+=2){
        sum+=a/j;
        a=narrow(W(a)*t2>>digits);
    }
    return 2*sum;
}
Box ln1(I n){
    assert(n>0);
    I d=S;
    int k=0;
    while(n<d) n*=2,--k;
    while(n>2*d) d*=2,++k;
    assert(-48<=k&&k<=8);
    I a=rawlog(n,d);
    static const Box two=Box(rawlog(2*S,S),rawlog(2*S,S)+160);
    return Box(a,a+160)+Box(k)*two;
}
Box ln(Box x){return Box(ln1(x.lo).lo,ln1(x.hi).hi);}
Box f(Box x){return x.hi==0?Box(0):x*ln(x);}
Box d(Box x){return rat(1,2)*(f(1-x)+f(1+x));}

struct Law {
    Box z,F,g,h,c,w;
};
static_assert(sizeof offsets / sizeof offsets[0] == 501);
Law schedule(int i){
    assert(140<=i && i<=640);
    int j=min(24,(i-140)/20), u=i-(j+7)*20;
    assert(rows[j][0]==j+7&&rows[j+1][0]==j+8&&0<=u&&u<=20);
    auto get=[&](int q){
        return rat(I(20-u)*rows[j][q]+I(u)*rows[j+1][q],20000000);
    };
    Box z=rat(i,V),F=get(1),g=get(2),h=get(3),c=z*h,w=get(4)-(rat(500+offsets[i-140],1000000)-rat(500,1000000));
    assert(F.lo>=0&&F.hi<z.lo&&g.lo>0&&g.hi<S);
    assert(h.lo>0&&h.hi<rat(3,100).lo&&w.lo>0&&w.hi<rat(11,100).lo);
    return {z,F,g,h,c,w};
}
void slopes(){
    for(int i=140;i<640;++i){
        Law a=schedule(i),b=schedule(i+1);
        assert((b.F+3*b.c-a.F-3*a.c).lo>=0);
        Box t=V*(b.w-a.w),u=(V*(b.c-a.c)-a.h)/a.z;
        assert(t.lo>=-S/2&&t.hi<=S/2);
        assert(u.lo>=-rat(3,10).lo&&u.hi<=rat(3,10).lo);
    }
}
Box z,b,lambda,r,F,x,g,h,c,omega,cp,cb,cg;
Box T,a,n0;
Box Y(Box t){return f(1+(r-1)*t);}
Box U(Box t){return (4*t-1)*ln(1+(r-1)*t);}
Box jump(Box u,Box v,Box bias,Box cost){
    if(u.hi==0||v.hi==0)return 0;
    return (u+v)*(cost-d(bias*(u-v)/(u+v)));
}
Box combined(Box u,Box v){
    return x*jump(u,v,g,cg)-(1+h)*lambda*jump(u,v,b,cb);
}
I pair_upper[G+1][G+1],single_upper[G+1];
int pv[G+1][G+1],pt[G+1],nv=0,nt=0;
I pair_value(int i,int j){
    if(!i||!j)return 0;
    if(i<j)swap(i,j);
    if(pv[i][j]!=nv){
        pv[i][j]=nv;
        Box p=rat(i,G),q=rat(j,G);
        pair_upper[i][j]=(F*(f(p+q)-f(p)-f(q))+combined(p,q)).hi;
    }
    return pair_upper[i][j];
}
I single_value(int i){
    if(pt[i]!=nt){
        pt[i]=nt;
        Box p=rat(i,G),t=T*p;
        Box q=(F+c)*f(a+t)-(F+3*c)*Y(t)/(r+3)-omega*4*r*U(t)/sq(r+3)+combined(a,t);
        single_upper[i]=(q/T+c*f(1-p)).hi;
    }
    return single_upper[i];
}
I corner(int i,int j,int k){
    assert(i>=0&&j>=0&&k>=0&&i+j+k==G);
    return n0.hi+single_value(i)+single_value(j)+single_value(k)
                  +pair_value(i,j)+pair_value(i,k)+pair_value(j,k);
}
Box gap(int i,int l){
    return i?rat(I(l)*l,8*I(i)*G):rat(3*l,8*G);
}
I nodes=0,certified=0,skipped=0;
I largest=INT64_MIN;
int min_step=G;
bool triangle(int i,int j,int k,int l,int e){
    assert(0<=i&&0<=j&&0<=k&&i+j+k+e*l==G);
    if(j>i||k>j)return true;
    ++nodes;
    if((rat(i,G)*T-a-rat(4,M)).lo>0){++skipped;return true;}
    int u=i+(e==2)*l,v=j+(e==2)*l,t=k+(e==2)*l,dl=(e==1?l:-l);
    I mx=max({corner(u+dl,v,t),corner(u,v+dl,t),corner(u,v,t+dl)});
    I bound=mx+(cp*(gap(i,l)+gap(j,l)+gap(k,l))).hi;
    if(bound<=0){
        largest=max(largest,bound);min_step=min(l,min_step);++certified;return true;
    }
    if(l==1||mx>0){
        printf("failure z lower %lld T lower %lld i %d j %d k %d step %d e %d mx %lld bound %lld\n",
               (long long)z.lo,(long long)T.lo,i,j,k,l,e,(long long)mx,(long long)bound);
        return false;
    }
    l/=2;
    u=i+(e==2)*l;v=j+(e==2)*l;t=k+(e==2)*l;dl=(e==1?l:-l);
    return triangle(u+dl,v,t,l,e)&&triangle(u,v+dl,t,l,e)
        &&triangle(u,v,t+dl,l,e)&&triangle(u,v,t,l,3-e);
}
Box curvature(Box lowT,Box lowA){
    Box D=r-1,v=1/(1+D*lowT),w=1/(1+D*lowA);
    Box q=((D*lowT).hi<=S?v*v:1/(4*D*lowT));
    return 2*F/lowA+(F+3*c)*sq(D)/(r+3)*(v+w)
        +omega*4*r*D/sq(r+3)*(4*(v+w)+(r+3)*(q+w*w));
}
Box level(int j){return j*j*4>=M*M*3?rat(3,4):rat(j*j,M*M);}
void setup(int i){
    Law l=schedule(i);
    z=l.z;F=l.F;g=l.g;h=l.h;c=l.c;omega=l.w;
    x=z-F;lambda=(1+z)/2;b=z/lambda;r=(1+3*z)/(1-z);
    cb=d(b);cg=d(g);
    Box pos=(1+h)*lambda*sq(b),neg=x*sq(g);
    assert(pos.lo>neg.hi);
    assert((pos*(1-sq(g))-neg*(1-sq(b))).lo>0);
    cp=2*F+(F+3*c)*z+omega*4*r/sq(r+3)*(4+rat(1,4)*(r+3));
    ++nv;
}
void prepare(int j,bool interpolate){
    ++nt;T=level(j);a=1-T;
    n0=( (F+3*c)*(Y(1)-Y(a))/(r+3)-2*F*f(a)
        +omega*4*r*(U(1)-U(a))/sq(r+3))/T+2*c*ln(T);
    if(interpolate){
        Box C=curvature(level(j-1),a);
        if(T.hi<rat(3,4).lo) C=exact(max(C.hi,curvature(T,1-level(j+1)).hi));
        n0=n0+C*rat(1,2*M*M)+rat(200,8*V*V);
    }
}
int main(){
    slopes();
    for(int i=140;i<=640;++i){
        setup(i);
        for(int j=1;;++j){
            prepare(j,true);
            assert(triangle(0,0,0,G,1));
            if(T.hi==rat(3,4).hi)break;
        }
    }
    printf("scale %lld nodes z %d joint %d triangles %lld certified %lld outside %lld\n",
           (long long)S,nv,nt,(long long)nodes,(long long)certified,(long long)skipped);
    printf("largest upper %lld minimum dyadic step %d/%d\n",(long long)largest,min_step,G);
    setup(400);omega=omega+rat(5,1000);
    prepare(57,false);
    Box w[4]={a,T*rat(1472,G),T*rat(288,G),T*rat(288,G)};
    Box A,D,Ip=Y(1),Rp=U(1),P;
    for(int i=0;i<4;++i){
        D=D-2*f(w[i]);Ip=Ip-Y(w[i]);Rp=Rp-U(w[i]);
        for(int j=0;j<i;++j){
            A=A+f(w[i]+w[j]);P=P+combined(w[i],w[j]);
        }
    }
    Box v=F*(A+D)+c*A+(F+3*c)*Ip/(r+3)+omega*4*r*Rp/sq(r+3)+P;
    printf("negative control lower %lld\n",(long long)v.lo);
    assert(v.lo>0);
}
