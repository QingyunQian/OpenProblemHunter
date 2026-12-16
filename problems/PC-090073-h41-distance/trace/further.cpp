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
 constexpr int b=12,mask=(1<<b)-1;
 int heads[1<<b],next[20000];
 uint16_t pairindex[20000];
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
   int m=z/2,t=0;
   memset(heads,0,sizeof heads);
   for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
      T v=vec[i]^vec[j];int key=int(v)&mask;++t;
      next[t]=heads[key];heads[key]=t;syn[t]=v;pairindex[t]=(i<<8)+j;
   }
   for(int k=m;k<z;k++)for(int l=k+1;l<z;l++){
      T u=vec[k]^vec[l];int key=int(u)&mask;
      for(int y=heads[key];y;y=next[y]){
        T x=syn[y]^u;
        int w=weight(x)+4;
        if(w<=prev){
          int i=pairindex[y]>>8,j=pairindex[y]&255;
          vector<int> sol={perm[i],perm[j],perm[k],perm[l]};
          while(x){int h=high(x);x^=T(1)<<h;sol.push_back(back[h]);}
          sort(sol.begin(),sol.end());T r=0;
          for(int i:sol)r^=c[i];assert(!r);for(int i=1;i<w;i++)assert(sol[i]>sol[i-1]);
          cout<<rep<<" "<<w<<" ";for(int i:sol)cout<<i<<" ";cout<<endl;
          if(w<prev)prev=w;
        }
      }
   }
   if(rep%50000==49999)cerr<<rep+1<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
 }
}
