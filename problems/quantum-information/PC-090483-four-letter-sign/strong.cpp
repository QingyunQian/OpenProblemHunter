// Directed fixed-point certificate for the signed four-letter comparison.
// Compile with g++ -std=c++17 -O2 -ftrapv, with assertions enabled.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using I=long long;
using T=__int128;
const I S=1000000000000LL;
I mul(I a,I b){return T(a)*b/S;}
I divs(I a,I b){assert(b>0);return T(a)*S/b;}
I mu(I a,I b){return mul(a,b)+1;}
I md(I a,I b){return mul(a,b)-1;}
I du(I a,I b){return divs(a,b)+1;}
I dd(I a,I b){return divs(a,b)-1;}
double real(I t){return t/double(S);}
I ln(I x){
    assert(x>=S/64 && x<=64*S);
    I k=0;
    while(x<S)x*=2,--k;
    while(x>2*S)x/=2,++k;
    I t=divs(x-S,x+S),p=t,u=mul(t,t),s=0;
    for(int i=1;i<31;i+=2)s+=p/i,p=mul(p,u);
    return 2*s+k*693147180559LL;
}
const I E=100;
I ex(I x){
    I e=I(exp(real(x))*S)-20000;
    assert(ln(e)+E<=x && ln(e+40000)-E>=x);
    return e;
}
I root(I a){
    double y=real(a),u=y+.3;
    for(int j=0;j<6;++j){
        double g=tanh(u);
        u-=(u*g-y)/(g+u*(1-g*g));
    }
    I b=I(tanh(u)*S)-500;
    assert(b>7*S/10 && b+1000<95*S/100);
    auto L=[](I g){return ln(S+g)-ln(S-g);};
    assert(mu(b,L(b)+2*E)<=2*a && md(b+1000,L(b+1000)-2*E)>=2*a);
    return b;
}
I d(I x){
    assert(0<=x && x<=95*S/100);
    return (mul(S+x,ln(S+x))+mul(S-x,ln(S-x)))/2;
}
I coefB=50; // 100 times the current coefficient of X(1-X^2)^2
I f(I x){
    assert(x>=0 && x<=3*S);
    I a=mul(S+x,S+x);
    return divs(mul(4*(S-x),a+4*x*coefB/100),mul(a,a));
}
I fu(I x){return x>=S?0:f(max(0LL,x))+1000;}
I fl(I x){return x>=2*S?-max(3*S/4,(100+coefB)*(S/200)):f(x)-1000;}
I signprod(I a,I b,I c){return mu(c>=0?b:a,c);}
I z(I v){I r=mul(v,v);return divs(r-S,r+3*S);}
I h(I v){I t=I(sqrt(real(v))*S);assert(T(t-2)*(t-2)<=T(v)*S && T(t+2)*(t+2)>=T(v)*S);return divs(mul(v,v)+3*S,t);}
I coshu(I t){I y=ex(t)+40000;return (y+divs(S,y))/2+1;}
I coshd(I t){I y=ex(t);return (y+divs(S,y))/2-1;}
I rho(I v,I delta,int s){
    I a=ln(v),g=root(a+delta+s*E)+(s>0?1000:0);
    return divs(ln(S+g)-ln(S-g)+s*2*E,2*(a-s*E))+s;
}
struct Bin{I m,M,t,T;};
vector<Bin> bins(I v,I V){
    vector<Bin> o;
    I a=ln(v)-E,A=ln(V)+E;
    for(I j=v;j<407*S/100;j+=S/100){
        I k=min(j+S/100,407*S/100);
        I l=rho(k,12*S/1000,-1),r=rho(j,35*S/1000,1);
        I t=ex(2*md(a,l)),T=ex(2*mu(A,r))+40000;
        assert(S<t && t<=T && T<64*S);
        I M=mu(mu(2*r,du(h(k)+100,h(v)-100)),mu(k-j,du(z(k)+2,2*j)));
        if(j>V)M=mu(M,du(coshu(mu(A,l)),coshd(md(ln(j)-E,l))));
        I w=min(k,406*S/100),u=max(j,V),m=0;
        if(w>u){
            m=md(md(2*l,dd(h(u)-100,h(V)+100)),md(w-u,dd(z(u)-2,2*w)));
            m=md(m,dd(coshd(md(a,r)),coshu(mu(ln(w)+E,r))));
        }
        assert(0<=m && m<=M);
        o.push_back({m,M,t,T});
    }
    return o;
}
struct Edge{
    I b,g,c;
    Edge(I v,I delta){
        I r=mul(v,v);
        b=divs(r-S,r+S);
        g=root(ln(v)+delta+E)+1000;
        assert(S/2<b && b<g);
        c=d(g)-dd(d(b),b);
    }
    I val(I q,I delta){
        if(q==0)return 2*delta;
        I x=divs(S-q,S+q);
        return du(S+q, q) * T(c-d(mul(g,x))+du(d(mul(b,x)),b)+2000)/S + 2;
    }
};
const int K=1024;
I Q[K+1],D[2*K];
void init(){
    for(int i=0;i<=K;++i)Q[i]=T(S)*i*(K+7*i)/(8*K*K);
}
I sup(I a,I b){
    b=min(S,b);
    assert(0<=a && a<=b);
    int i=int(upper_bound(Q,Q+K,a)-Q)-1+K;
    int j=int(lower_bound(Q+1,Q+K+1,b)-Q)+K;
    if(i==j)--i;
    I ans=-100000*S;
    while(i<j){
        if(i&1)ans=max(ans,D[i++]);
        if(j&1)ans=max(ans,D[--j]);
        i/=2;j/=2;
    }
    return ans;
}
I area(I x,I X,I y,I Y,I r,I R){
    // Both positive and both negative terms share the omitted letter u.
    I best=-10000*S;
    for(I u=0;u<S;u+=S/8){
        I U=u+S/8;
        I s=fu(dd(md(x,S+y),R+U))+fu(dd(md(x,S+y),S+mu(R,U)));
        I a=mu(S+Y,s)
          +signprod(r+y,R+Y,-fl(du(mu(X,R+Y),S+u)))
          +signprod(S+md(r,y),S+mu(R,Y),-fl(du(mu(X,S+mu(R,Y)),S+u)));
        best=max(best,du(a,(a>0?r:R)+3*S));
    }
    return best;
}
int nodes;
I failx,faily;
bool box(I x,I X,I y,I Y,I r,I R,int depth=0){
    ++nodes;
    I a=area(x,X,y,Y,r,R);
    I e=sup(x,X)+signprod(y,Y,sup(mul(x,y),mul(X,Y)+1)+2*sup(y,Y));
    if(e+2*a<=0)return true;
    if(depth>29){failx=x;faily=y;return false;}
    if((X-x)*T(5*S/100+y)>(Y-y)*T(3*S/100+x)){
        I m=(x+X)/2;
        return box(x,m,y,Y,r,R,depth+1)&&box(m,X,y,Y,r,R,depth+1);
    }
    I m=(y+Y)/2;
    return box(x,X,y,m,r,R,depth+1)&&box(x,X,m,Y,r,R,depth+1);
}
bool check(I v,I V,I delta,I theta){
    auto B=bins(v,V);
    Edge l(v,delta),r(V,delta);
    I c=du(z((v+V)/2)+2,theta);
    assert(20*S<=c && c<500*S);
    I err=du(mu(ln(V)-ln(v)+2*E,ln(V)-ln(v)+2*E)*14,8*S);
    I prev=2*delta;
    for(int i=0;i<K;++i){
        I q=Q[i],p=Q[i+1],next=max(l.val(p,delta),r.val(p,delta));
        I base=mu(c,max(prev,next)+err)+10000;
        for(auto b:B){
            I A=fu(dd(q,b.T));
            I F=fl(mu(p,b.T));
            I term=du(A,b.t+S)+signprod(dd(b.t,b.t+S),du(b.T,b.T+S),-F);
            base+=signprod(b.m,b.M,term);
        }
        D[i+K]=base;
        prev=next;
    }
    for(int i=K-1;i;--i)D[i]=max(D[i*2],D[i*2+1]);
    nodes=0;
    return box(0,S,0,S,mul(v,v),mu(V,V));
}
int knots[][2]={
 {1950,3040},{1960,3100},{2000,3300},{2200,4250},
 {2500,5500},{2800,6300},{3100,7250},{3400,8060},
 {3700,8490},{4000,9000},{4070,9250}
};
I value(I v){
    constexpr int k=1;
    int j=1;
    while(v>S/1000*knots[j][0])++j;
    auto a=knots[j-1],b=knots[j];
    I t=v-S/1000*a[0];
    return S/1000000*a[k]+T(t)*(b[k]-a[k])/((b[0]-a[0])*1000);
}
// Columns are cell start in thousandths, 100 beta, percent of the
// interpolated price, and the initial increment in 1/100000 units.
int choices[][4]={
 {1950,15,105,1768},{1995,15,104,1864},{2050,15,104,1974},{2150,15,103,2163},
 {2200,25,101,2243},{2300,25,102,2433},{2450,35,101,2654},
 {2600,50,102,2841},{2800,60,103,3005},{3000,70,100,3110},
 {3250,70,95,3167},{3500,70,93,3172},{3750,70,93,3146},
 {3960,70,93,3107},{4065,70,93,3083}
};
int main(){
    init();
    int cnt=0;
    for(int i=1950,j=0;i<4070;i+=5){
        if(i>choices[j+1][0])++j;
        I v=i*(S/1000),V=(i+5)*(S/1000),m=(v+V)/2;
        auto preset=[&](int k){
            int l=choices[j][0],u=choices[j+1][0];
            return ((i-l)*choices[j+1][k]+(u-i)*choices[j][k]+(u-l)/2)/(u-l);
        };
        coefB=preset(1);
        assert(15<=coefB && coefB<=70);
        I price=value(m)*preset(2)/100;
        int loss=(i==2525||i==2530||i==2535||i==2545)?30:10;
        I delta=(preset(3)-loss)*(S/100000);
        assert(12*S/1000<=delta && delta<=35*S/1000);
        assert(check(v,V,delta,price));
        cnt+=nodes;
        printf("%d %lld\n",i,delta);
        if(i==2525){
            assert(!check(v,V,delta+20*(S/100000),price));
            fprintf(stderr,"negative control rejected, x >= %lld/S, y >= %lld/S\n",failx,faily);
        }
    }
    fprintf(stderr,"signed cells 424, prior boxes %d\n",cnt);
    return 0;
}
