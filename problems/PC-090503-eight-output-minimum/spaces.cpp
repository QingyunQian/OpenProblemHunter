// Direct search in physical coordinates. An ordered basis keeps pivot labels
// even after intersection with the kernels of additional linear functionals.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <sstream>
using namespace std;
using Word = uint64_t;
int dot(Word a,Word b){return __builtin_parityll(a&b);}
struct Space{
 int n=0;
 Word v[56];
 int label[56];
 void push(Word x,int j){v[n]=x;label[n++]=j;}
 void cut(Word a){
    int r=0;
    while(r<n&&!dot(a,v[r]))++r;
    if(r==n)return;
    Word p=v[r];
    for(++r;r<n;r++){
        v[r-1]=v[r]^(dot(a,v[r])?p:0);
        label[r-1]=label[r];
    }
    --n;
 }
 int after(int last)const{
    int i=n;
    while(i&&label[i-1]>last)i--;
    return n-i;
 }
};
struct Input{int id,o;vector<int> y;};
struct Engine{
 Word h[7]={},chosen[10]={},ones;
 int n=0,k,minrank;
 long long hits=0;
 const Input* src;
 // Rank of the pairings of the chosen rows with themselves and the remaining space.
 int pair_rank(int a,const Space &s)const{
    Word basis[64]={};
    int r=0;
    for(int j=0;j<a;j++){
        Word x=chosen[j];
        bool newrow=false;
        for(int i=0;i<a+s.n;i++){
           Word y=i<a?chosen[i]:s.v[i-a];
           if(dot(x,y)){
              if(basis[i])x^=basis[i];
              else{basis[i]=x;newrow=true;break;}
           }
        }
        if(newrow)r++;
    }
    return r;
 }
 void visit(const Space &s,int last,int a){
    // A new row has a fresh highest pivot and arbitrary lower coefficients.
    int need=k-a;
    if(s.after(last)<need)return;
    if(need==0){
       if(pair_rank(a,Space{})<minrank)return;
       hits++;
       if(n<50&&k==6-(n&1)){
          ostringstream out;
          out<<src->id<<" "<<src->o;
          for(int i=0;i<a;i++)out<<" "<<chosen[i];
          if(n&1)out<<" "<<ones;
          #pragma omp critical
          cout<<out.str()<<'\n';
       }
       return;
    }
    // In a nondegenerate extension every old direction must still pair.
    if(a&&k==minrank&&pair_rank(a,s)<a)return;
    for(int j=0;j+need<=s.n;j++)if(s.label[j]>last){
       Word x=s.v[j];
       for(int bits=0;bits<1<<j;bits++){
          if(bits)x^=s.v[__builtin_ctz(bits)];
          chosen[a]=x;
          if(need==1){visit(Space{},s.label[j],a+1);continue;}
          Space z;
          for(int i=0;i<s.n;i++)if(i!=j)z.push(s.v[i],s.label[i]);
          for(int b=6;b>=0;b--){
             z.cut(h[b]&x);
             if(z.after(s.label[j])<need-1)break;
          }
          visit(z,s.label[j],a+1);
       }
    }
 }
 void run(const Input &t,int mode){
    src=&t;
    for(auto p:t.y)if(p!=t.o){
       int x=p^t.o;
       for(int b=0;b<7;b++)if(x>>b&1)h[b]|=Word(1)<<n;
       n++;
    }
    ones=(Word(1)<<n)-1;
    Space ambient;
    // Reverse the site ordering. Fix one representative per stabilizer coset.
    for(int j=n-1;j>=0;j--)ambient.push(Word(1)<<j,n-1-j);
    Word pivot[56]={};
    for(Word x:h){
       while(x){
          int i=63-__builtin_clzll(x);
          if(!pivot[i]){pivot[i]=x;ambient.cut(Word(1)<<i);break;}
          x^=pivot[i];
       }
    }
    if(n&1)ambient.cut(ones);
    for(int i=0;i<7;i++)for(int j=0;j<=i;j++)ambient.cut(h[i]&h[j]);
    k=mode-(n&1);
    minrank=mode==9?8:mode==7?(n==47?4:6):(n==47?2:4);
    if(mode==8)minrank=k;
    assert(ambient.n<=24);
    if(k==minrank){
       Space radical=ambient;
       for(int i=0;i<ambient.n;i++)radical.cut(ambient.v[i]);
       if(ambient.n-radical.n<k)return;
    }
    visit(ambient,-1,0);
 }
};
int main(int argc,char**argv){
 assert(argc==2);
 int mode=atoi(argv[1]),id,o,m;
 vector<Input> jobs;
 while(cin>>id>>o>>m){
    vector<int> y(m);
    for(auto &x:y)cin>>x;
    if(m==(mode>=8?56:48))jobs.push_back({id,o,y});
 }
 assert(jobs.size()==(mode==8?1u:mode==9?7869u:1772u));
 long long total=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:total)
 for(int i=0;i<(int)jobs.size();i++){
    Engine z;z.run(jobs[i],mode);
    total+=z.hits;
 }
 cerr<<"mode "<<mode<<" jobs "<<jobs.size()<<" accepted spaces "<<total<<endl;
 assert(total==(mode==8?1:mode==6?926277:0));
}
