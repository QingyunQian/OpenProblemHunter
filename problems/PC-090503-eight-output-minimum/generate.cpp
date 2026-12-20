#include <bits/stdc++.h>
using namespace std;
using U=unsigned __int128;
using V=unsigned;
using M=array<unsigned char,8>;
mt19937 rng(34598731);
M id={1,2,4,8,16,32,64,128};
M compose(M g,M h){
 M m={};
 for(int i=0;i<8;i++)for(int x=h[i];x;x&=x-1)m[i]^=g[__builtin_ctz(x)];
 return m;
}
M inv(M a){
 M b=id;
 for(int i=0;i<8;i++){
   int j=i;while(j<8&&!(a[j]>>i&1))j++;assert(j<8);swap(a[j],a[i]);swap(b[i],b[j]);
   for(int k=0;k<8;k++)if(k!=i&&(a[k]>>i&1))a[k]^=a[i],b[k]^=b[i];
 }
 assert(a==id);return b;
}
int low(U x){return (uint64_t)x?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll(x>>64);}
U bit(int k){return U(1)<<k;}
U mon(M g,int m){
 U v=1;
 for(;m;m&=m-1){
  int a=g[__builtin_ctz(m)];U w=0;
  for(U y=v;y;y&=y-1){
   int j=low(y);
   for(int x=a;x;x&=x-1)w^=bit(j|((x&-x)&127));
  }
  v=w;
 }
 return v;
}
U act(M g,U p){U v=0;for(;p;p&=p-1)v^=mon(g,low(p));return v;}
struct Part{
 vector<int> ix;
 int size(){return 1<<ix.size();}
 V get(U p){V x=0;for(int i=0;i<(int)ix.size();i++)x|=V((p>>ix[i])&1)<<i;return x;}
 U put(int x){U v=0;for(;x;x&=x-1)v^=bit(ix[__builtin_ctz(x)]);return v;}
} A,B,Q,F;
struct Fast{
 int a[2048],b[1024];
 Fast(Part &p,M g,U top){
  a[0]=p.get(act(g,top));b[0]=0;
  for(int k=0;k<(int)p.ix.size();k++){
    int* t=k<11?a:b;
    int v=p.get(mon(g,p.ix[k])),n=1<<(k%11);
    for(int j=0;j<n;j++)t[n+j]=t[j]^v;
  }
 }
 int operator()(int x){return a[x&2047]^b[x>>11];}
};
struct Orbit{
 Part &p;U top;
 vector<M> gs,from;
 vector<Fast> fs;
 vector<int> rep,reps;
 Orbit(Part &p,U top,vector<M> gs):p(p),top(top),gs(gs),from(p.size()),rep(p.size(),-1){
   for(auto g:gs)fs.emplace_back(p,g,top);
   vector<int> queue;
   for(int v=0;v<p.size();v++)if(rep[v]<0){
     rep[v]=v;reps.push_back(v);from[v]=id;
     queue.clear();queue.push_back(v);
     for(int j=0;j<(int)queue.size();j++){
      int x=queue[j];
      for(int i=0;i<(int)gs.size();i++){
       int y=fs[i](x);
       if(rep[y]>=0)continue;
       rep[y]=v;from[y]=compose(gs[i],from[x]);queue.push_back(y);
      }
     }
   }
 }
 vector<M> stabilizers(int v,int count){
  vector<M> out;int x=v;
  for(int j=0;j<count*37;j++){
    int i=rng()%gs.size(),y=fs[i](x);
    if(j%37==36){
     M h=compose(inv(from[y]),compose(gs[i],from[x]));
     if(h!=id&&find(out.begin(),out.end(),h)==out.end())out.push_back(h);
    }
    x=y;
  }
  if(out.empty())out.push_back(id);
  return out;
 }
};
vector<M> GL(int n){
 M a=id,b=id;rotate(a.begin(),a.begin()+1,a.begin()+n);b[0]^=2;
 return {a,b};
}
int main(){
 for(int i=0;i<128;i++){
  int w=__builtin_popcount(i);if(w>3)continue;
  (w==3?(i<64?A:B):w==2?Q:F).ix.push_back(i);
 }
 Orbit a(A,0,GL(6));
 map<int,unique_ptr<Orbit>> b;
 map<U,vector<M>> st;
 for(int r:a.reps){
  auto gs=a.stabilizers(r,64);
  for(int i=0;i<6;i++){M g=id;g[i]^=64;gs.push_back(g);}
  b[r]=make_unique<Orbit>(B,A.put(r),gs);
  for(int y:b[r]->reps)st[A.put(r)^B.put(y)]=b[r]->stabilizers(y,14);
 }
 cerr<<"six-variable and split representatives "<<a.reps.size()<<" "<<st.size()<<endl;
 auto reduce=[&](U p){
    int r=A.get(p);M g=inv(a.from[r]);int y=B.get(act(g,p));
    auto &s=*b.at(a.rep[r]);
    M h=compose(inv(s.from[y]),g);
    U t=A.put(a.rep[r])^B.put(s.rep[y]);
    assert((A.get(act(h,p))==A.get(t))&&(B.get(act(h,p))==B.get(t)));
    return pair<U,M>(t,h);
 };
 set<U> seen;map<int,long long> cnt;
 for(auto &[p,gens]:st){
  if(seen.count(p))continue;
  vector<U> que={p};map<U,M> mp;mp[p]=id;seen.insert(p);
  vector<M> loops;
  for(int i=0;i<(int)que.size();i++){
    U x=que[i];
    for(int z=1;z<=127;z++){
      M m=id;int k=__builtin_ctz(z);swap(m[k],m[6]);
      for(int j=0;j<7;j++)if(j!=k&&(z>>j&1))m[k]^=m[j];
      auto [y,h]=reduce(act(m,x));M g=compose(h,compose(m,mp.at(x)));
      if(!mp.count(y)){if(seen.count(y))continue;que.push_back(y);seen.insert(y);mp[y]=g;}
      else loops.push_back(compose(inv(mp.at(y)),g));
    }
  }
  shuffle(loops.begin(),loops.end(),rng);
  for(int i=0;i<10;i++)gens.push_back(loops.at(i));
  for(int i=0;i<7;i++){M g=id;g[i]^=128;gens.push_back(g);}
  for(auto g:gens){U t=act(g,p);assert(A.get(t)==A.get(p)&&B.get(t)==B.get(p));}
  Orbit q(Q,p,gens);
  cerr<<"merged "<<que.size()<<" quadratic orbits "<<q.reps.size()<<endl;
  for(int j:q.reps){
    U h=p^Q.put(j);auto H=q.stabilizers(j,25);
    for(auto g:H){U w=act(g,h)^h;assert(!(A.get(w)|B.get(w)|Q.get(w)));}
    Orbit f(F,h,H);
    for(int l:f.reps){
      U t=h^F.put(l);int wt=0;
      for(int x=0;x<128;x++){int y=0;for(U u=t;u;u&=u-1)y^=((low(u)&x)==low(u));wt+=y;}
      cnt[wt]++;
      cout<<wt;for(U u=t;u;u&=u-1)cout<<' '<<low(u);cout<<'\n';
    }
  }
 }
 for(auto [w,c]:cnt)cerr<<w<<"="<<c<<" ";cerr<<endl;
}
