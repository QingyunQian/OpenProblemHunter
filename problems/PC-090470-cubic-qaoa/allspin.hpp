#pragma once
#include "cones.hpp"
#include "angle.hpp"
using L=long double;
using C=Z<L>;
struct Spins{
    CS<L> g[3],v[3];
    C root[64],rr[64][64],w[32],msg[64][32],bv[16][64],cross[16][16];
    static int s(int x,int j){return (x&(1<<(2*j)))?-1:1;}
    static int p(int x,int j){return (x>>(2*j+1))&1;}
    C edge(int a,int b,int l){
        C z{1,0};for(int j=0;j<l;j++)z=z*g[j].edge(p(a^b,j),s(a^b,j));
        return z;
    }
    C weight(int a,int l){
        C z{.5L,0};for(int j=0;j<l;j++)z=z*v[j].mixer(p(a,j)^p(a,j+1),s(a,j)*s(a,j+1))*.5L;
        return z;
    }
    static CS<L> cs(int a,int b){
        L r=a,h=b,d=r*r+h*h;
        return {(h*h-r*r)/d,2*h*r/d};
    }
    Spins(){
        g[0]=cs(198727,928130);g[1]=cs(223733,530359);g[2]=cs(387967,766630);
        v[0]=cs(279012,400099);v[1]=cs(460000,929461);v[2]=cs(33224,138357);
        for(int a=0;a<64;a++){
            root[a]=weight(a,2)*(p(a,2)?C{0,v[2].s*s(a,2)}:C{v[2].c*s(a,2),0});
            for(int b=0;b<64;b++)rr[a][b]=edge(a,b,3);
            for(int b=0;b<32;b++){w[b]=weight(b,2);msg[a][b]=edge(a,b,3);}
            for(int b=0;b<16;b++)bv[b][a]=w[b]*msg[a][b]+w[b+16]*msg[a][b+16];
        }
        for(int a=0;a<16;a++)for(int b=0;b<16;b++)cross[a][b]=edge(a,b,2);
    }
    C shared(int u,int a,int b){
        return w[u]*msg[a][u]*msg[b][u]+w[u+16]*msg[a][u+16]*msg[b][u+16];
    }
    // common branches first, then the exclusive left and right ones
    vector<C> branches(int n){
        int h=4-n;
        vector<C> z(1<<(n*4));
        int exclusive=1<<(4*(n-2)),both=1<<(4*h);
        vector<C> r(exclusive*64);
        for(int i=0;i<exclusive;i++)for(int a=0;a<64;a++){
            C t=root[a];for(int j=0;j<n-2;j++)t=t*bv[(i>>(4*j))&15][a];
            r[64*i+a]=t;
        }
        for(int i=0;i<both;i++){
            C e[64][64];
            for(int a=0;a<64;a++)for(int b=0;b<64;b++){
                C t=rr[a][b];for(int j=0;j<h;j++)t=t*shared((i>>(4*j))&15,a,b);
                e[a][b]=t;
            }
            for(int j=0;j<exclusive;j++){
                C t[64]={};
                for(int a=0;a<64;a++)for(int b=0;b<64;b++)t[b]=t[b]+r[64*j+a]*e[a][b];
                for(int k=0;k<exclusive;k++){
                    C s={};for(int b=0;b<64;b++)s=s+t[b]*r[64*k+b];
                    z[i+both*(j+exclusive*k)]=s;
                }
            }
        }
        return z;
    }
    static int pow5(int k){int r=1;while(k--)r*=5;return r;}
    void leaf(C *d,int mask,int index){
        for(int j=0;j<5;j++)d[j]={};
        for(int x=0;x<8;x++){
            C t=weight(x,1);
            for(int i=0;i<4;i++)if(mask&(1<<i))t=t*cross[x][(index>>(4*i))&15];
            if(p(x,0))for(int i=__builtin_popcount(mask);i<3;i++)t=t*g[0].c;
            int j=p(x,0)?1:3;
            d[0]=d[0]+t;d[j]=d[j]+t*L(s(x,0));d[j+1]=d[j+1]+t;
        }
    }
    vector<C> coeff(Skel a,const vector<C> &B){
        vector<C> now=B;
        for(int i=0;i<a.c;i++){
            int k=__builtin_ctz(a.edges[i]),j=__builtin_ctz(a.edges[i]-(1<<k));
            for(int x=0;x<(int)now.size();x++)now[x]=now[x]*cross[(x>>(4*k))&15][(x>>(4*j))&15];
        }
        int seen=0;
        for(int i=0;i<a.n;i++){
            int first=seen;
            while(seen<a.m && __builtin_ctz(a.v[seen])==i)seen++;
            int stride=pow5(first),rows=pow5(seen-first);
            int outer=1<<(4*(a.n-1-i));
            vector<C> next(outer*stride*rows);
            for(int h=0;h<outer;h++){
                C mat[16][25];
                for(int u=0;u<16;u++){
                    C l[2][5];for(int j=first;j<seen;j++)leaf(l[j-first],a.v[j],(16*h+u)<<(4*i));
                    for(int z=0;z<rows;z++){
                        C w{1,0};if(rows>1)w=l[0][z%5];if(rows>5)w=w*l[1][z/5];
                        mat[u][z]=w;
                    }
                }
                for(int j=0;j<stride;j++)for(int z=0;z<rows;z++){
                    C w={};for(int u=0;u<16;u++)w=w+now[(16*h+u)*stride+j]*mat[u][z];
                    next[(h*rows+z)*stride+j]=w;
                }
            }
            swap(now,next);
        }
        assert(seen==a.m);return now;
    }
};
struct Calculate{
    const vector<C> &A;
    int idx[256],g[8];L r,r2;
    Calculate(const vector<C> &a,CS<L> f):A(a){
        r=f.s/f.c;r2=r*r;
        idx[0]=0; for(int i=1;i<256;i++)idx[i]=idx[i&(i-1)]+Spins::pow5(__builtin_ctz(i));
    }
    L run(int n,int plus,int minus,int odd){
        if(!n){
            C z=A[4*idx[plus]+2*idx[minus]-idx[odd]];
            return __builtin_parity(plus&odd)?z.y:z.x;
        }
        int e=g[--n],y=e&255;
        L sum=run(n,plus,minus,odd);
        if(!(plus&y) && __builtin_popcount(y)==2){
            if(e<256)sum+=r2*run(n,plus,minus|y,odd);
            else sum-=r2*run(n,plus,minus|y,odd^y);
        }
        if(e<256){
            for(int u=y;u;u&=u-1){
                int i=u&-u,j=y^i;
                if((minus&i)||(plus&j))continue;
                // i gets plus. The number of opposite-sign selections is the
                // number of plus incidences with multiplicities, not just parity.
                L z=run(n,plus|i,minus|j,odd^y);
                // real(i z)=-imag(z) if the rest phase is real, otherwise -real(z) times sign
                if(!__builtin_parity(plus&odd))sum-=r*z;else sum+=r*z;
            }
        }else if(__builtin_popcount(y)==3){
            for(int u=y;u;u&=u-1){
                int a=y^(u&-u);if(!(plus&a))sum-=r2*run(n,plus,minus|a,odd^a);
            }
        }
        return sum;
    }
    L operator()(int n,Enum &e){
        for(int i=0;i<n;i++)g[i]=e.g[e.s[i]];
        return (1-run(n,0,0,0))*.5L;
    }
};
