#pragma once
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <cstdint>
#include <cstdio>
using namespace std;
// group key: vertex mask + 256 for a fresh star
struct Skel{
    int id,n,c,m,h,roots[4],edges[6],v[8];
    int ps[128][8];
    bool read(){
        if(!(cin>>id>>n>>c>>m>>h))return false;
        for(int i=0;i<n;i++)cin>>roots[i];
        for(int i=0;i<c;i++)cin>>edges[i];
        for(int i=0;i<m;i++)cin>>v[i];
        for(int i=0;i<h;i++)for(int j=0;j<m;j++)cin>>ps[i][j];
        return true;
    }
};
struct Enum{
    int h,m,len=0,g[128],maps[128][128],cap[8],s[9];
    explicit Enum(Skel a):h(a.h),m(a.m){
        for(int i=0;i<m;i++)cap[i]=3-__builtin_popcount(a.v[i]);
        for(int i=0;i<512;i++)if(__builtin_popcount(i&255)==2+(i>=256 && __builtin_popcount(i&255)==3) && (i&255)<(1<<m))g[len++]=i;
        for(int i=0;i<h;i++)for(int j=0;j<len;j++){
            int r=g[j]&256;
            for(int k=0;k<m;k++)if(g[j]&(1<<k))r|=1<<a.ps[i][k];
            maps[i][j]=lower_bound(g,g+len,r)-g;
        }
    }
    bool least(int k){
        for(int i=1;i<h;i++){
            int v[9],low=128;
            for(int j=0;j<k;j++)low=min(low,v[j]=maps[i][s[j]]);
            if(low>s[0])continue;
            if(low<s[0])return false;
            for(int j=1;j<k;j++)for(int p=j;p>0 && v[p]<v[p-1];p--)swap(v[p],v[p-1]);
            for(int j=1;j<k;j++)if(v[j]!=s[j]){
                if(v[j]<s[j])return false;else break;
            }
        }
        return true;
    }
    template<class F> void walk(F &f,int k=0,int start=0,unsigned avail=~0u){
        if(!k)for(int i=0;i<m;i++)if(cap[i]==0)avail&=~(1u<<i);
        f(k,*this);
        for(int i=start;i<len;i++){
            int u=g[i]&255;
            if(u&~avail)continue;
            s[k]=i;
            if(!least(k+1))continue;
            unsigned a=avail;
            for(int y=u;y;y&=y-1)if(!--cap[__builtin_ctz(y)])a&=~(y&-y);
            walk(f,k+1,i+(g[i]<256),a);
            for(int y=u;y;y&=y-1)cap[__builtin_ctz(y)]++;
        }
    }
};
