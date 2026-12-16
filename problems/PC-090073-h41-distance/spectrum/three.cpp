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
 constexpr int b=18,mask=(1<<b)-1;
 static int heads[1<<b],next[300000];
 static int triple[300000];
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
int left=z/2, right=z-left;
   vec[z]=0;perm[z]=N;
   int t=0;
   memset(heads,0,sizeof heads);
   for(int i=0;i<left;i++)for(int j=i+1;j<left;j++){
     T v=vec[i]^vec[j];
     for(int k=j+1;k<=left;k++){
       int p=(k==left?z:k);
       int hash=int(v^vec[p])&mask;
       next[++t]=heads[hash];heads[hash]=t;
       triple[t]=(i<<16)|(j<<8)|p;
     }
   }
   for(int h=left;h<z;h++)for(int l=h+1;l<z;l++){
     T u=vec[h]^vec[l];
     for(int r=l+1;r<=z;r++){
       T y=u^vec[r];
       for(int a=heads[int(y)&mask];a;a=next[a]){
         int i=triple[a]>>16,j=triple[a]>>8&255,p=triple[a]&255;
         T x=y^vec[i]^vec[j]^vec[p];
         int w=weight(x)+6-(r==z)-(p==z);
         if(w<=prev){
           vector<int> sol={perm[i],perm[j],perm[h],perm[l]};
           if(p!=z)sol.push_back(perm[p]);
           if(r!=z)sol.push_back(perm[r]);
           while(x){int k=high(x);x^=T(1)<<k;sol.push_back(back[k]);}
           sort(sol.begin(),sol.end());T check=0;
           for(int v:sol)check^=c[v];
           assert(!check&&w==int(sol.size()));
           for(int k=1;k<w;k++)assert(sol[k]>sol[k-1]);
           cout<<rep<<" "<<w;
           for(int v:sol)cout<<" "<<v;
           cout<<endl;prev=w;
         }
       }
     }
   }
   if(rep%500==499)cerr<<rep+1<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
 }
}
