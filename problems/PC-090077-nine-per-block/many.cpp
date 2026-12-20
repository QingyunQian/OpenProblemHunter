#include <bits/stdc++.h>
#include <omp.h>
#include <immintrin.h>
using namespace std;
using U=uint64_t;
int wt(U v){return __builtin_popcountll(v);}
struct Word{U a[5],lab;};
struct Sig{U lo,hi;};
Word lift[279],ker[64];
Sig test[279],supp[3][279];
alignas(64) U sg0[288],sg1[288];
int K,limit;
struct State{
 int g,pos[16]={},hits=0,best=0,bp[16]={},bk=-1;
 U rooted=0,coverage=0,fibers=0;
 void full(){
    for(int r=0;r<3;r++){
       U a=0,b=0;
       for(int i=0;i<K;i++){a^=supp[r][pos[i]].lo;b^=supp[r][pos[i]].hi;}
       if(wt(a)+wt(b)>limit-K)return;
    }
    Word z={};
    for(int i=0;i<K;i++){
       const Word &a=lift[pos[i]];
       for(int j=0;j<5;j++)z.a[j]^=a.a[j];
       z.lab^=a.lab;
    }
    fibers++;
    for(int m=0;m<64;m++){
       if(z.lab==ker[m].lab)continue;
       int n=K;
       for(int j=0;j<5;j++)n+=wt(z.a[j]^ker[m].a[j]);
       if(n<=limit){
          hits++;
          if(n<best){best=n;copy(pos,pos+K,bp);bk=m;}
       }
    }
 }
 void loop(int k,U lo,U hi,int ties){
    int last=pos[k-1];
    int end=279-g*(K-k);
    if(k==K-1){
       if(end<last+g)return;
       rooted+=end-last-g+1;
       // Ties at the penultimate and closing gaps.
       if(end==last+g)coverage+=2520/(ties+2);
       else coverage+=2*(2520/(ties+1))+(end-last-g-1)*(2520/ties);
       const auto a=_mm512_set1_epi64(lo),b=_mm512_set1_epi64(hi),cap=_mm512_set1_epi64(limit-K);
       for(int t=last+g;t<=end;t+=8){
          auto m=_mm512_xor_si512(a,_mm512_loadu_si512(sg0+t));
          auto n=_mm512_xor_si512(b,_mm512_loadu_si512(sg1+t));
          auto w=_mm512_add_epi64(_mm512_popcnt_epi64(m),_mm512_popcnt_epi64(n));
          unsigned pass=_mm512_cmple_epu64_mask(w,cap);
          while(pass){
             int x=t+__builtin_ctz(pass);
             if(x<=end){pos[k]=x;full();}
             pass&=pass-1;
          }
       }
       return;
    }
    for(int t=last+g;t<=end;t++){
       pos[k]=t;loop(k+1,lo^test[t].lo,hi^test[t].hi,ties+(t==last+g));
    }
 }
};
int main(int argc,char**argv){
 K=atoi(argv[1]);limit=atoi(argv[2]);
 assert(K>=3&&K<=10);
 auto read=[](Word &x){for(U &v:x.a)cin>>v;cin>>x.lab;};
 for(auto &x:lift)read(x);
 for(auto &x:ker)read(x);
 assert(cin);
 for(int t=0;t<279;t++){
    auto bit=[&](int j){return lift[t].a[j/64]>>(j%64)&1;};
    for(int j=0;j<124;j++){
       for(int r=0;r<3;r++){
          int p=9*(j%31)+(2*(j/31)*(r+1))%9;
          int q=9*(j%31)+((2*(j/31)+1)*(r+1))%9;
          if(r==2){p=9*(j%31)+(2*(j/31)*5+4)%9;q=9*(j%31)+((2*(j/31)+1)*5+4)%9;}
          (j<64?supp[r][t].lo:supp[r][t].hi)|=(bit(p)^bit(q))<<(j%64);
       }
       int p=9*(j%31)+j/31;
       (j<64?test[t].lo:test[t].hi)|=(bit(p)^bit(p+4))<<(j%64);
    }
 }
 for(int i=0;i<279;i++){sg0[i]=test[i].lo;sg1[i]=test[i].hi;}
 vector<pair<int,int>> jobs;
 for(int g=1;g*K<=279;g++)
   for(int p=2*g;p<=279-g*(K-3);p++)jobs.emplace_back(g,p);
 if(K==3){jobs.clear();for(int g=1;g<=93;g++)jobs.emplace_back(g,0);}
 U rooted=0,coverage=0,fibers=0,hits=0;
 State best;best.best=limit+1;
 #pragma omp parallel for schedule(dynamic)
 for(int t=0;t<(int)jobs.size();t++){
   State a;auto [g,p]=jobs[t];a.g=g;a.pos[1]=g;a.pos[2]=p;a.best=limit+1;
   U x=test[0].lo^test[g].lo,y=test[0].hi^test[g].hi;
   if(K==3)a.loop(2,x,y,1);else a.loop(3,x^test[p].lo,y^test[p].hi,1+(p==2*g));
   #pragma omp critical
   {
    rooted+=a.rooted;coverage+=a.coverage;fibers+=a.fibers;hits+=a.hits;
    if(a.best<best.best)best=a;
   }
 }
 __uint128_t total=1;for(int i=1;i<=K;i++)total=total*(280-i)/i;
 cout<<K<<" limit "<<limit<<" rooted "<<rooted<<" coverage "<<coverage<<" survivors "<<fibers<<" hits "<<hits<<endl;
 assert(total*2520==(__uint128_t)coverage*279);
 if(hits){
    cout<<"minimum "<<best.best<<" u ";for(int i=0;i<K;i++)cout<<best.bp[i]<<" ";cout<<"completion "<<best.bk<<endl;
 }
}
