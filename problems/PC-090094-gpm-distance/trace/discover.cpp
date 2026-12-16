// C++20. Randomized search only, output must be checked by independent rank test.
#include<bits/stdc++.h>
using namespace std;
template<int M> struct Bits {
 uint64_t a[M]{};
 inline void set(int v){a[v>>6]|=1ull<<(v&63);}
 inline int hi()const{for(int i=M-1;i>=0;--i) if(a[i]) return 64*i+63-__builtin_clzll(a[i]);return -1;}
 inline int wt()const{int s=0; for(int i=0;i<M;i++)s+=__builtin_popcountll(a[i]);return s;}
 inline Bits operator^(Bits r)const{for(int i=0;i<M;i++) r.a[i]^=a[i];return r;}
};
template<int M> void run(int L,int P,int J,int sector,int target,int reps,long seed){
 using B=Bits<M>;int n=P*L,m=P*J; assert(m<=64*M && n<2000);
 bitset<2000> R[2000]; B C[2000], col[2000]; const int K=16,T=1<<K;

 for(int h=0;h<2;h++)for(int r=0;r<m;r++)for(int j=0;j<L;j++){
   int e;cin>>e; assert(0<=e && e<n);if(sector==h) C[e].set(r);else R[r].set(e);
 }
 mt19937_64 rng(seed);
 bitset<2000> piv[2000];
 for(int i=0;i<m;i++){
    auto x=R[i];while(x.any()){int b=x._Find_first();if(!piv[b].any()){piv[b]=x;break;}x^=piv[b];}
 }
 auto logical=[&](vector<int>& z){bitset<2000> x;for(int a:z)x.set(a);
   while(x.any()){int b=x._Find_first();if(!piv[b].any())return true;x^=piv[b];}return false;};
 int perm[2000],pidx[2000],idx[2000],keys[2000],best=target;
 iota(idx,idx+n,0);
 static uint32_t start[T],pairs[500000],nxt[500000];
 int hits=0;
 for(int rep=0;rep<reps;rep++){
   if(rep%5000==0) cerr<<rep<<" "<<hits<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
   shuffle(idx,idx+n,rng);
   B base[64*M],tag[64*M];int rank=0,ext=0;
   for(int h=0;h<n;h++){
      int j=idx[h];B a=C[j],v{};
      for(;;){int b=a.hi();
       if(b<0){perm[ext]=j;col[ext++]=v;break;}
       if(!base[b].a[b/64]){v.set(rank);base[b]=a;tag[b]=v;pidx[rank++]=j;break;}
       a=a^base[b];v=v^tag[b];}
   }
   if(!rep)cerr<<"n="<<n<<" rank="<<rank<<endl;
   // Choose K consecutive pivot coordinates in a random word and move
   // them into the matching pool.
   int jump=rng()%(rank/64),shift=(rng()%(65-K));
   for(int j=0;j<K;j++){B v;v.set(jump*64+shift+j);perm[ext]=pidx[jump*64+shift+j];col[ext++]=v;}
   for(int i=0;i<ext;i++)keys[i]=(col[i].a[jump]>>shift)&(T-1);
   int half=ext/2,t=0;memset(start,0,sizeof start);
   for(int i=0;i<half;i++)for(int j=i+1;j<half;j++){
     int key=keys[i]^keys[j];pairs[++t]=(i<<16)+j;nxt[t]=start[key];start[key]=t;
   }
   for(int i=half;i<ext;i++)for(int j=i+1;j<ext;j++){
      int key=keys[i]^keys[j];if(!start[key])continue;B a=col[i]^col[j];
      for(int q=start[key];q;q=nxt[q]){
       unsigned r=pairs[q]>>16,s=pairs[q]&65535;
       B v=a^col[r]^col[s];int w=4+v.wt(); if(w>best)continue;
       vector<int> z={perm[r],perm[s],perm[i],perm[j]};
       int k;while((k=v.hi())>=0){z.push_back(pidx[k]);v.a[k/64]^=1ull<<(k%64);}
       sort(z.begin(),z.end());assert(unique(z.begin(),z.end())==z.end()); B test{};for(int h:z)test=test^C[h];assert(test.wt()==0);
       if(!logical(z)) continue;cout<<rep<<" "<<w;for(int h:z)cout<<" "<<h;cout<<endl;
       if(w<best){best=w;hits=0;}++hits;if(hits==10)best--;
      }
   }
 }
}
int main(int argc,char**argv){
 string fmt,s;int p,l,j,j2;
 cin>>fmt>>s>>p>>l>>j>>j2;
 assert(fmt=="GPM" && j==j2);
 int sector=atoi(argv[1]),target=atoi(argv[2]),reps=atoi(argv[3]);long seed=atol(argv[4]);
 if(p*j<=192)run<3>(l,p,j,sector,target,reps,seed);else run<4>(l,p,j,sector,target,reps,seed);
}
