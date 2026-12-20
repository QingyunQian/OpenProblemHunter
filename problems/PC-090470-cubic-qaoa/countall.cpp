#include "cones.hpp"
int main(){
    Skel a;uint64_t num=0,subs=0,term=0;
    while(a.read()){
        uint64_t x=0,y=0,z=0;
        auto f=[&](int k,Enum &e){
            x++;y+=1<<k;
            int t=1;
            for(int i=0;i<k;i++)if(__builtin_popcount(e.g[e.s[i]])!=3 || e.g[e.s[i]]<256)t*=3;
            z+=t;
        };
        Enum(a).walk(f);
        printf("%d %d %d %d %lu %lu %lu\n",a.id,a.n,a.c,a.m,x,y,z);fflush(stdout);
        num+=x;subs+=y;term+=z;
    }
    printf("totals %lu %lu %lu\n",num,subs,term);
}
