#pragma once
#include <cmath>
#include <cassert>
#include <cstdio>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <type_traits>
using namespace std;
template<class T> struct Mat{
    T a,c,b;
    Mat operator+(Mat y)const{return {a+y.a,c+y.c,b+y.b};}
    Mat operator*(T v)const{return {a*v,c*v,b*v};}
};
template<class T> struct Z{
    T x,y;
    Z operator+(Z z)const{return {x+z.x,y+z.y};}
    Z operator-(Z z)const{return {x-z.x,y-z.y};}
    Z operator*(Z z)const{return {x*z.x-y*z.y,x*z.y+y*z.x};}
    Z operator*(T a)const{return {x*a,y*a};}
    Z I()const{return {-y,x};}
};
template<class T> struct CS{
    T c,s;
    Z<T> edge(int a,int z)const{return a?Z<T>{c,z*s}:Z<T>{1,0};}
    Z<T> mixer(int a,int z)const{return a?Z<T>{0,z*s}:Z<T>{1+z*c,0};}
};
inline int signbitk(int a,int k){return (a&k)?-1:1;}
template<class T> struct Outer{
    CS<T> g,h,u;
    Z<T> H[4][4],W[4][4],D[4][4][2];
    Outer(CS<T> f,CS<T> j, CS<T> v):g(f),h(j),u(v){
        for(int p=0;p<4;p++)for(int x=0;x<4;x++){
            int z=signbitk(x,1)*signbitk(x,2);
            W[p][x]=u.mixer((p^(p>>1))&1,z);
            T a=(p&1)?g.c:1;
            Z<T> b=(p&1)?Z<T>{u.c,0}:Z<T>{0,u.s*g.c*g.c};
            H[p][x]=(p&2)?Z<T>{h.c*a,0}-b*(g.s*h.s*z):Z<T>{a,0};
        }
        for(int p=0;p<4;p++)for(int x=0;x<4;x++){
            D[p][x][0]=D[p][x][1]={0,0};
            for(int q=0;q<4;q++)for(int y=0;y<4;y++){
                int z=x^y;
                auto a=g.edge((p^q)&1,signbitk(z,1))*h.edge((p^q)&2,signbitk(z,2));
                auto v=(a*W[q][y]*H[q][y]*H[q][y])*(T(.25)*signbitk(y,2));
                auto &d=D[p][x][q>>1];d=d+v;
            }
        }
    }
    struct Inner{
        CS<T> g,h;
        Z<T> A[4][4],B[4][4],F[4][4],J[4][4];
        Inner(const Outer &o,CS<T> v):g(o.g),h(o.h){
            for(int p=0;p<4;p++)for(int x=0;x<4;x++){
                int z=signbitk(x,2);
                A[p][x]=o.W[p][x]*v.mixer(p&2,z)*T(.25)*o.H[p][x]*o.H[p][x];
                B[p][x]=(o.W[p][x]*v.mixer((~p)&2,z)*T(.25)).I();
                F[p][x]=o.H[p][x];
                J[p][x]=(o.D[p][x][0]*v.c+(o.D[p][x][1]*v.s).I()).I();
            }
        }
        static void walsh(Z<T>* r,const Z<T>* t){
            auto a=t[0]+t[1],b=t[0]-t[1],c=t[2]+t[3],d=t[2]-t[3];
            r[0]=b+d;r[1]=a-c;r[2]=a+c;r[3]=b-d;
        }
        Mat<T> operator()(CS<T> k)const{
            Z<T> X[8][4];
            for(int p=0;p<4;p++){
                walsh(X[p],A[p]);
                Z<T> t[4];
                for(int x=0;x<4;x++){
                    Z<T> s=F[p][x]*k.c+J[p][x]*k.s;
                    t[x]=B[p][x]*s*s;
                }
                walsh(X[p+4],t);
            }
            Mat<T> m={};
            for(int l=1;l<8;l++){
                T r=0,s=0,t=0,u=0;
                if(l&1)r=g.s*((l&2)?h.c:1)*((l&4)?k.c:1);
                if(l&2)s=h.s*((l&1)?g.c:1)*((l&4)?k.c:1);
                if(l&4)t=k.s*((l&1)?g.c:1)*((l&2)?h.c:1);
                if(l==7)u=-g.s*h.s*k.s;
                for(int p=0;p<8;p++){
                    int q=p^l;
                    if(p>=q)continue;
                    T v=(X[p][0]*X[q][0]).y*r+(X[p][1]*X[q][1]).y*s+
                        (X[p][2]*X[q][2]).y*t+(X[p][3]*X[q][3]).y*u;
                    if(l&4)m.c-=v;
                    else if(p&4)m.b-=2*v;
                    else m.a-=2*v;
                }
            }
            return m;
        }
    };
};
template<class T> CS<T> tr(T x){return {cos(x),sin(x)};}
template<class T> Mat<T> tree5(T g,T h,T u,T v,T k){
    Outer<T> o(tr(g),tr(h),tr(u));
    return typename Outer<T>::Inner(o,tr(v))(tr(k));
}

