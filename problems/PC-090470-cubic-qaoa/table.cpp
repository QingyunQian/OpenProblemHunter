#include "allspin.hpp"
#include <chrono>
struct Graph{
    int adj[30]={},m=0;
    void link(int a,int b){
        assert(a!=b && !((adj[a]>>b)&1));
        adj[a]|=1<<b;adj[b]|=1<<a;
    }
    Graph(Skel &a,Enum&e,int k){
        link(0,1);
        for(int i=0;i<a.n;i++)for(int j=0;j<2;j++)if(a.roots[i]&(1<<j))link(i+2,j);
        for(int i=0;i<a.c;i++)pair(a.edges[i],2);
        int y=a.n+2;
        for(int i=0;i<a.m;i++)for(int j=0;j<a.n;j++)if(a.v[i]&(1<<j))link(i+y,j+2);
        m=y+a.m;
        for(int i=0;i<k;i++){
            int w=e.g[e.s[i]];
            if(w<256)pair(w,y);
            else{
                for(int j=0;j<a.m;j++)if(w&(1<<j))link(m,j+y);
                m++;
            }
        }
        for(int i=y;i<y+a.m;i++)while(__builtin_popcount(adj[i])<3)link(i,m++);
        assert(m<=30);
    }
    void pair(int mask,int offset){
        link(offset+__builtin_ctz(mask),offset+__builtin_ctz(mask&(mask-1)));
    }
    void cyc(int a,int b,int seen,int d,int maxlen,int *cnt){
        if(d>=3 && (adj[b]&(1<<a)))cnt[d]++;
        if(d>=maxlen)return;
        for(int z=adj[b]&~seen;z;z&=z-1)cyc(a,__builtin_ctz(z),seen|(z&-z),d+1,maxlen,cnt);
    }
    void touch(int a,int b,int maxlen,int *cnt){
        int x=adj[a]&~(1<<b);
        if(__builtin_popcount(x)<2)return;
        cyc(a,__builtin_ctz(x),(1<<a)|(1<<b)|(x&-x),2,maxlen,cnt);
    }
    void stats(int *A,int *B,int *H){
        cyc(0,1,3,2,7,A);
        for(int i=0;i<2;i++){
            touch(i,1-i,6,B);
            for(int z=adj[i]&~3;z;z&=z-1)touch(__builtin_ctz(z),i,4,H);
        }
    }
};
#ifndef SKIP_TABLE
int main(int argc,char**argv){
    Skel a;
    Spins s;vector<C> base[5];
    for(int k=2;k<=4;k++)base[k]=s.branches(k);
    auto t=chrono::steady_clock::now();
    int ct=0;
    while(a.read()){
        if(argc>1 && a.id<atoi(argv[1]))continue;
        if(argc>2 && a.id>=atoi(argv[2]))continue;
        auto c=s.coeff(a,base[a.n]);Calculate f(c,s.g[0]);
        auto visit=[&](int k,Enum&e){
            Graph g(a,e,k);int A[8]={},B[8]={},H[8]={};g.stats(A,B,H);
            L v=f(k,e);
            assert(v>0 && v<1);
            printf("%d %.15Lf %d %d %d %d %d %d %d %d %d %d %d",a.id,v,A[3],A[4],A[5],A[6],A[7],B[3],B[4],B[5],B[6],H[3],H[4]);
            for(int i=0;i<k;i++)printf(" %d",e.g[e.s[i]]);
            printf("\n");ct++;
        };
        Enum(a).walk(visit);
        fprintf(stderr,"%d %d %.3f\n",a.id,ct,chrono::duration<double>(chrono::steady_clock::now()-t).count());
    }
}
#endif
