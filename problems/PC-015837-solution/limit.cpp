// SPDX-License-Identifier: Apache-2.0
// Ingredients for a lower bound on infinite-time classical occupation.
// Two exact permutations of cells plus an unrounded (double) simulation.
#define AS_LIBRARY
#include "classical.cpp"
#include <iostream>
#include <iomanip>
#include <type_traits>

using I=std::int64_t;
constexpr int Nlist[]={42,54,70,90,98,126};
constexpr int Jlist[]={17,19,21,22,24};
constexpr R bb=0.81,aa=10/bb;
inline R exponent(State z){
    R u=z.x+z.y,v=z.x-z.y,m=z.p+z.q+v/20,n=z.p-z.q+u/20;
    return PI*(u*u/aa+v*v/bb+aa*m*m+bb*n*n);
}
inline State packet(Gen& gen,int N){
    R b=R(9)/10,a=std::sqrt(R(10))/b,s=R(.5)/std::sqrt(PI*N);
    auto g=gen.G();
    R u=s*a*g[0],v=s*b*g[1],m=s/a*g[2]-v/20,n=s/b*g[3]-u/20;
    R c=std::sqrt(R(.5));
    return {c*(u+v),c*(u-v),c*(m+n),c*(m-n)};
}

template<int W> struct Cell {
    static constexpr I Q=I(1)<<W;
    static_assert(W>=24&&W<=48);
    I x,y,p,q;
    static I bin(R a){return I(std::floor(Q*a));}
    static I mod(I x){return I(u64(x+Q/2)&u64(Q-1))-Q/2;}
    Cell(State z):x(bin(z.x)),y(bin(z.y)),p(bin(z.p)),q(bin(z.q)){}
    State node()const{return {R(x)/Q,R(y)/Q,R(p)/Q,R(q)/Q};}
    bool out()const{return (x>=Q/4||x< -Q/4)&&(y>=Q/4||y< -Q/4);}
    bool operator==(const Cell& v)const{
        return x==v.x&&y==v.y&&p==v.p&&q==v.q;
    }
    void drift(I s){
        x=mod(x+s*p);y=mod(y-s*q);
    }
    void kick(R k,I s){
        R t=std::sin((tau/Q)*(x+y))/10;
        I u=I(std::round((Q/tau)*(t-k*std::sin((tau/Q)*x))));
        I v=I(std::round((Q/tau)*(t-std::sin((tau/Q)*y)/10)));
        p=mod(p+s*u);q=mod(q+s*v);
    }
    void forward(R k){drift(1);kick(k,1);}
    void backward(R k){kick(k,-1);drift(-1);}
};

template<> struct Cell<0>{
    State z;
    Cell(State s):z(s){}
    State node()const{return z;}
    bool out()const{return measure(z)[0];}
    void forward(R k){step(z,k);}
    void backward(R k){
        R t=std::sin(tau*(z.x+z.y))/10;
        z.p=wrap(z.p-(-k*std::sin(tau*z.x)+t)/tau);
        z.q=wrap(z.q-(-std::sin(tau*z.y)/10+t)/tau);
        z.x=wrap(z.x-z.p);z.y=wrap(z.y+z.q);
    }
};

template<int W> struct Stats{
    int count=0;
    R sum[6]={};
    void add(const Cell<W>& z){
        count+=z.out();
        R d=exponent(z.node());
        if(42*d>55)return;
        for(int i=0;i<6;i++)sum[i]+=std::exp(-Nlist[i]*d);
    }
    void print(int t){
        std::cout<<' '<<count;
        for(auto a:sum)std::cout<<' '<<a/t;
    }
};

template<int W> void reversible(int K,int trials){
    Gen gen{950021717843ULL+W};
    for(int i=0;i<trials;i++){
        State z{gen.U()-.5,gen.U()-.5,gen.U()-.5,gen.U()-.5};
        Cell<W> x(z),y=x;
        for(int j=0;j<=i%15;j++)x.backward(R(K)/1000);
        for(int j=0;j<=i%15;j++)x.forward(R(K)/1000);
        assert(x==y);
        State a=y.node();
        step(a,R(K)/1000);y.forward(R(K)/1000);
        State b=y.node();
        for(R d:{a.x-b.x,a.y-b.y,a.p-b.p,a.q-b.q})assert(std::abs(wrap(d))<=R(1)/Cell<W>::Q);
    }
}

template<int W> void simulate(int K,int M,int jmax,u64 seed){
    R k=R(K)/1000;
    Gen gen{seed};
    for(int i=0;i<M;i++){
        if(jmax==15){
            State z{gen.U()-.5,gen.U()-.5,gen.U()-.5,gen.U()-.5};
            Cell<W> x(z);
            int n=0;
            for(int t=0;t<(1<<15);t++){
                n+=x.out();
                x.forward(k);
            }
            std::cout<<n;
        }else{
            int component=gen.U()<.5?42:126;
            State z=packet(gen,component);
            bool valid=std::max({std::abs(z.x),std::abs(z.y),std::abs(z.p),std::abs(z.q)})<.5;
            R f=gen.U();
            std::cout<<component<<' '<<int(valid)<<' '<<exponent(z)<<' '<<int(f*(1<<jmax));
            if(!valid)z={0,0,0,0};
            Cell<W> x(z),y=x;
            Stats<W> acc;
            if(valid)acc.add(x);
            int first=0,last=0;
            for(int j:Jlist){
                if(j>jmax)break;
                int t=1<<j,nb=int(f*t),nf=t-1-nb;
                if(valid){
                    while(first<nb){x.backward(k);acc.add(x);first++;}
                    while(last<nf){y.forward(k);acc.add(y);last++;}
                }
                acc.print(t);
            }
        }
        std::cout<<'\n';
        if(i%8==7)std::cout.flush();
    }
}

int main(int argc,char**argv){
    assert(argc==6);
    int K=std::atoi(argv[1]),W=std::atoi(argv[2]),M=std::atoi(argv[3]);
    int j=std::atoi(argv[4]);
    u64 seed=std::strtoull(argv[5],0,10);
    assert((K==280||K==290)&&(W==0||W==35||W==48));
    assert(M>0&&(j==15||j==22||j==24));
    if(W==48)reversible<48>(K,10000);
    if(W==35)reversible<35>(K,10000);
    std::cout<<"# "<<K<<' '<<W<<' '<<M<<' '<<j<<' '<<seed<<'\n'<<std::setprecision(17);
    if(W==48)simulate<48>(K,M,j,seed);
    if(W==35)simulate<35>(K,M,j,seed);
    if(W==0)simulate<0>(K,M,j,seed);
}
