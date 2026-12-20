// Enumeration of Pauli projections of independent T states.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using ll=long long;
using wide=__int128_t;
constexpr int M=135;
int k,n,D,m,all;
struct Pair{int a,b,w;};
vector<Pair> lab;
using Perm=array<unsigned char,M>;
vector<Perm> maps;
vector<int> via[1<<21]; // indexed below by sorted triple base m (compact combinadic)
int low[1<<21];
int parity(int i){return __builtin_parity(i);}
int wt(int i){return __builtin_popcount(i);}
int tri(int a,int b,int c){return a+b*(b+1)/2+c*(c+1)*(c+2)/6;}
int sorted3(int i,int j,int l){
 if(i>j)swap(i,j);
 if(j>l)swap(j,l);
 if(i>j)swap(i,j);
 return tri(i,j,l);
}
int wedge(int a,int b){
 int out=0;
 for(int i=0;i<k;i++)for(int j=0;j<i;j++)
   out=2*out+((((a>>i)&(b>>j))^((b>>i)&(a>>j)))&1);
 return out;
}
int idx[16][16];
int synd[2][M];
void generate(){
 auto put=[](int a,int b){
    if(a>=D||b>=D||idx[a][b])return;
    int p=lab.size();lab.push_back({a,b,wedge(a,b)});
    idx[a][b]=idx[b][a]=p+1;synd[0][p]=b;synd[1][p]=a;
 };
 put(1,2);put(4,8);
#ifdef ALTERNATE
 put(3,12);put(6,10);
#else
 put(5,10);put(1,4);
#endif
 for(int b=1;b<D;b++)for(int a=1;a<b;a++)put(a,b);
 for(int b=1;b<D;b++){put(0,b);put(b,b);}
 m=lab.size();assert(m<=M);
 int p[16]={};
 function<void(int)> step=[&](int h){
    if(h==D){
        Perm q{};
        for(int j=0;j<m;j++)q[j]=idx[p[lab[j].a]][p[lab[j].b]]-1;
        maps.push_back(q);return;
    }
    for(int i=1;i<D;i++)if(find(p,p+h,i)==p+h){
       for(int j=0;j<h;j++)p[h+j]=p[j]^i;
       step(2*h);
    }
 };
 step(1);
 // For each triple store every map sending it to its orbit minimum.
 // Loop in lexicographic order over potential minima.
 vector<int> inv;
 for(auto&g:maps){
    Perm a{};for(int i=0;i<m;i++)a[g[i]]=i;
    inv.push_back(find(maps.begin(),maps.end(),a)-maps.begin());
 }
 for(int i=0;i<m;i++)for(int j=i;j<m;j++)for(int l=j;l<m;l++){
    int key=tri(i,j,l);
    if(!via[key].empty())continue;
    int ref=(i<<16)+(j<<8)+l;
    for(int h=0;h<(int)maps.size();h++){
       auto &g=maps[h];int y=sorted3(g[i],g[j],g[l]);
       low[y]=ref;via[y].push_back(inv[h]);
    }
 }
}
struct Stats{
 ll seen[10]={},full=0,den=0,pass=0;
 wide count=0;
 void sum(const Stats& z){
    for(int i=0;i<10;i++)seen[i]+=z.seen[i];
    full+=z.full;den+=z.den;pass+=z.pass;count+=z.count;
 }
};
struct Word{
 int x=0,z=0,p=0;
 Word mul(Word b)const{return {x^b.x,z^b.z,(p+b.p+2*parity(z&b.x))&3};}
};
struct Ring{
 int a=0,b=0;
 Ring operator+(Ring y)const{return {a+y.a,b+y.b};}
 Ring operator-(Ring y)const{return {a-y.a,b-y.b};}
 bool operator==(Ring y)const{return a==y.a&&b==y.b;}
 Ring times(int y)const{return {a*y,b*y};}
};
Ring mean(Word w){
 if(w.z&~w.x)return {};
 int p=(w.p-wt(w.z))&3;assert(!(p&1));
 int r=wt(w.x),v=(p?-32:32)>>(r+1)/2;
 return (r&1)?Ring{0,v}:Ring{v,0};
}
void walsh(Ring* a){
 for(int j=1;j<D;j*=2)for(int i=0;i<D;i++)if(!(i&j)){
    auto x=a[i],y=a[i+j];a[i]=x+y;a[i+j]=x-y;
 }
}
struct Node{
 int e[10]={};
 // Any better image has a subset mapping to the initial three
 // columns, or a triple strictly better than those columns.
 int canon(int l)const{
   int ref=(e[0]<<16)+(e[1]<<8)+e[2],aut=0;
   for(int c=l-1;c>=2;c--)for(int b=1;b<c;b++)for(int a=0;a<b;a++){
      if((a&&e[a]==e[a-1])||(b>a+1&&e[b]==e[b-1])||(c>b+1&&e[c]==e[c-1]))continue;
      int j=tri(e[a],e[b],e[c]);
      if(low[j]<ref)return 0;
      if(low[j]>ref)continue;
      for(int id:via[j]){
         const auto &g=maps[id];
         int q[10],u=0;
         for(int x=0;x<l;x++)if(x!=a&&x!=b&&x!=c){
            int h=g[e[x]];
            if(h<e[2])return 0;
            int t=u++;while(t&&q[t-1]>h){q[t]=q[t-1];t--;}q[t]=h;
         }
         int cmp=0;
         for(int i=3;i<l;i++)if(e[i]!=q[i-3]){cmp=q[i-3]-e[i];break;}
         if(cmp<0)return 0;
         if(!cmp)aut++;
      }
   }
   return aut;
 }
 int rankmask(int r,int v) const{
   if(r>>v&1)return r;
   int q=r;while(q){r|=1<<(__builtin_ctz(q)^v);q&=q-1;}return r;
 }
#ifdef ALTERNATE
#include "alternate.h"
#endif
 void test(Stats& s,int aut)const{
    s.full++;
    ll ways=1;
    int same=0;
    Word g[16]={};
    for(int i=0;i<n;i++){
       auto [a,b,w]=lab[e[i]];
       same=(i&&e[i]==e[i-1])?same+1:1;
       ways=ways*(i+1)/same;
       if(a!=b)ways*=2;
       for(int j=1;j<D;j*=2){
          if((a^b)&j)g[j].x|=1<<i;
          if(b&j)g[j].z|=1<<i;
          if(a&b&j)continue;
          if(b&j)g[j].p++;
       }
    }
    assert(aut && maps.size()%aut==0);
    s.count+=wide(ways)*(maps.size()/aut);
#ifdef ALTERNATE
    alternative(s);return;
#endif
    Ring den[16],num[16];
    for(int i=0;i<D;i++){
       if(i&(i-1))g[i]=g[i&(i-1)].mul(g[i&-i]);
       den[i]=mean(g[i]);
    }
    walsh(den);
    int scale=1<<(n-k-2);
    unsigned signs=0;
    for(int i=0;i<D;i++){
       if((den[i].a||den[i].b)&&!(den[i].a%scale)&&!(den[i].b%scale))signs|=1<<i;
    }
    if(!signs)return;
    s.den++;
    auto check=[&](Word q){
        for(int j=0;j<D;j++)num[j]=mean(q.mul(g[j]));
        walsh(num);
        for(unsigned bits=signs;bits;bits&=bits-1){
           int x=__builtin_ctz(bits);
           if(!num[x].a&&!num[x].b)continue;
           auto v=num[x].times(scale),t=den[x];
           if(v.a<0||(!v.a&&v.b<0))v=v.times(-1);
           if(t.a<0||(!t.a&&t.b<0))t=t.times(-1);
           if(!(v==t||v==t.times(scale-1)||v==t.times(scale)))signs^=1<<x;
        }
    };
    // Scan transverse Pauli products. A commuting one supplies a test.
    for(int i=0;i<n&&signs;i++)for(int a=0;a<2&&signs;a++){
      int y=synd[a][e[i]];
      Word w={1<<i,a<<i,a};
      if(!y)check(w);
      for(int j=0;j<i&&signs;j++)for(int b=0;b<2&&signs;b++){
        int z=y^synd[b][e[j]];
        Word u=w.mul({1<<j,b<<j,b});
        if(!z)check(u);
        for(int h=0;h<j&&signs;h++)for(int c=0;c<2&&signs;c++)
           if(z==synd[c][e[h]])check(u.mul({1<<h,c<<h,c}));
      }
    }
    if(!signs)return;
    // For any survivors inspect all commuting words.
    for(int x=0;x<(1<<n)&&signs;x++)for(int z=0;z<(1<<n)&&signs;z++){
       bool ok=true;
       for(int j=1;j<D;j*=2)if(parity((g[j].z&x)^(g[j].x&z))){ok=false;break;}
       if(ok)check({x,z,wt(x&z)});
    }
    if(signs){
      s.pass++;
      #pragma omp critical
      {
        if(s.pass<3){cout<<"candidate";for(int i=0;i<n;i++)cout<<" "<<e[i];cout<<" signs "<<signs<<endl;}
      }
    }
 }
};
vector<int> last[64];vector<Node> jobs;
void visit(Node& u,int l,int wedge,int span,Stats& s,bool setup){
 if(l==4&&setup){jobs.push_back(u);return;}
 if(l+1==n){
    for(auto j:last[wedge]){
       if(j<u.e[l-1])continue;
       auto t=lab[j];
       if(u.rankmask(u.rankmask(span,t.a),t.b)!=all)continue;
       u.e[l]=j;
       int a=u.canon(n);if(a)u.test(s,a);
    }
    return;
 }
 for(int j=l?u.e[l-1]:0;j<m;j++){
    u.e[l]=j;
    if(l>=2&&!u.canon(l+1))continue;
    s.seen[l+1]++;
    auto t=lab[j];
    visit(u,l+1,wedge^t.w,u.rankmask(u.rankmask(span,t.a),t.b),s,setup);
 }
}
string dec(wide x){return x?dec(x/10)+char('0'+x%10):"";}
int main(int argc,char**argv){
 if(argc!=3)return 1;
 n=stoi(argv[1]);k=stoi(argv[2]);assert(1<=k&&k<=4&&k+3<=n&&n<=10&&n>=5);
 D=1<<k;all=(1<<D)-1;generate();
 for(int j=0;j<m;j++)last[lab[j].w].push_back(j);
 Node top;Stats tot;
 visit(top,0,0,1,tot,true);
 cout<<n<<" "<<k<<" GL "<<maps.size()<<" tasks "<<jobs.size()<<endl;
 #pragma omp parallel
 {
  Stats local;
  #pragma omp for schedule(dynamic,1)
  for(int i=0;i<(int)jobs.size();i++){
     Node u=jobs[i];int w=0,r=1;
     for(int h=0;h<4;h++){
       auto t=lab[u.e[h]];w^=t.w;r=u.rankmask(u.rankmask(r,t.a),t.b);
     }
     visit(u,4,w,r,local,false);
  }
  #pragma omp critical
  tot.sum(local);
 }
 for(int l=3;l<n;l++)cout<<"depth "<<l<<" "<<tot.seen[l]<<endl;
 cout<<"full "<<tot.full<<" ordered "<<dec(tot.count)<<" denominator "<<tot.den<<" survivors "<<tot.pass<<endl;
}
