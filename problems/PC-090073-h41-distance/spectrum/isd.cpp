#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;using T=__uint128_t;
constexpr int P=41,N=328,M=123;
W rot(W x,int i){return ((x<<i)|(x>>(P-i)))&((1ull<<P)-1);}
int weight(T x){return __builtin_popcountll(x)+__builtin_popcountll(x>>64);}
int high(T x){return x>>64?127-__builtin_clzll(x>>64):63-__builtin_clzll(x);}
int idx[N+1],perm[N+1],back[M+1];
T c[N+1],vec[N+1],cache[16][256];
int main(int argc,char**argv){
 ifstream in("columns.txt");for(int i=0;i<8;i++)for(int j=0;j<3;j++){W x;in>>x;for(int t=0;t<P;t++)c[i*P+t]^=T(rot(x,t))<<(j*P);}
 iota(idx,idx+N,0);
 int prev=atoi(argv[1]),steps=atoi(argv[2]);mt19937_64 rng(atoi(argv[3]));
 constexpr int b=14,mask=(1<<b)-1;
 uint16_t heads[1<<b],next[30000];
 uint16_t pairindex[30000];
 T syn[20000];
 for(int rep=0;rep<steps;rep++){
   shuffle(idx,idx+N,rng);
   T piv[M]{},tag[M]{};int a=0,z=0;
   for(int i=0;i<N;i++){
     int j=idx[i];
     if(a<M){
       T x=c[j],q=T(1)<<a;
       while(x){
         int k=high(x);if(!piv[k]){piv[k]=x;tag[k]=q;back[a++]=j;break;}
         x^=piv[k];q^=tag[k];
       }
       if(x)continue;
     }
     perm[z++]=j;
   }
   assert(a==M&&z==N-M);
   for(int i=0;i<M;i++){
     T t=piv[i]^(T(1)<<i);
     while(t){int j=high(t);t^=T(1)<<j;tag[i]^=tag[j];}
   }
   for(int i=0;i<z;i++){
     T x=c[perm[i]],y=0;
     while(x){int j=high(x);x^=T(1)<<j;y^=tag[j];}
     vec[i]=y;
   }
   for(int i=0;i<b;i++){vec[z]=T(1)<<i;perm[z++]=back[i];}
int t=0; memset(heads,0,sizeof heads);
   // Insert every pair whose last position is k-1. Query every pair
   // starting at k; every increasing 4-tuple occurs exactly once.
   // The dummy zero at the final position permits triples as well.
   vec[z]=0;perm[z++]=N;
   for(int k=2;k+1<z;k++){
     unsigned a=unsigned(vec[k-1]);
     for(int i=0;i<k-1;i++){
        int key=(a^unsigned(vec[i]))&mask;
        ++t;
        next[t]=heads[key];heads[key]=t;pairindex[t]=(i<<8)+(k-1);
     }
     a=unsigned(vec[k]);
     for(int l=k+1;l<z;l++){
       int key=(a^unsigned(vec[l]))&mask;
       for(unsigned y=heads[key];y;y=next[y]){
         int i=pairindex[y]>>8,j=pairindex[y]&255;
         T x=vec[i]^vec[j]^vec[k]^vec[l];
         int w=weight(x)+4-int(perm[l]==N);
         if(w<=prev){
            vector<int> sol={perm[i],perm[j],perm[k]};
            if(perm[l]!=N)sol.push_back(perm[l]);
            while(x){int h=high(x);x^=T(1)<<h;sol.push_back(back[h]);}
            sort(sol.begin(),sol.end());T r=0;
            for(int i:sol)r^=c[i];assert(!r);
            for(int i=1;i<w;i++)assert(sol[i]>sol[i-1]);
            cout<<rep<<" "<<w<<" ";for(int i:sol)cout<<i<<" ";cout<<endl;
            prev=w;
         }
       }
     }
   }
   if(rep%20000==19999)cerr<<rep+1<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
 }
}
