// SPDX-License-Identifier: Apache-2.0
// Complete upper frontier. Adjacent bits form a symplectic X,Z pair.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using Point=pair<I,I>;
using Hull=vector<Point>;
Point add(Point a,Point b){return {a.first+b.first,a.second+b.second};}
Point sub(Point a,Point b){return {a.first-b.first,a.second-b.second};}
I det(Point a,Point b){return a.first*b.second-b.first*a.second;}
Hull hull(Hull &a){
 sort(a.begin(),a.end(),[](Point x,Point y){
   return x.first==y.first?x.second>y.second:x.first<y.first;});
 Hull b;
 for(auto z:a){
   if(!b.empty() && z.first==b.back().first)continue;
   while(b.size()>=2&&det(sub(b.back(),b[b.size()-2]),sub(z,b.back()))>=0)b.pop_back();
   b.push_back(z);
 }
 return b;
}
void sum_into(const Hull&a,const Hull&b,Hull &out){
 size_t i=0,j=0;
 for(;;){
   out.push_back(add(a[i],b[j]));
   if(i+1==a.size()&&j+1==b.size())break;
   if(i+1==a.size())++j;
   else if(j+1==b.size())++i;
   else{
     I d=det(sub(a[i+1],a[i]),sub(b[j+1],b[j]));
     if(d<=0)++i;
     if(d>=0)++j;
   }
 }
}
int sp(int x,int y){return __builtin_parity((((x&0x555)<<1)|((x&0xaaa)>>1))&y);}
struct Move{int test,t;vector<int> idx;};
vector<Move> choices[7];
struct Map{int f[8];};
vector<Map> GL[4];
void init(){
 for(int n=2;n<=6;n++)for(int a=1;a<(1<<(2*n));a++){
   int pivot=__builtin_ctz(a),t=1<<(pivot^1);
   vector<int> v{0};
   for(int j=0;j<2*n;j++)if(j/2!=pivot/2){
     int z=(1<<j)^(sp(1<<j,a)*t);
     int sz=v.size();
     for(int h=0;h<sz;h++)v.push_back(v[h]^z);
   }
   choices[n].push_back({a,t,v});
 }
 for(int k=1;k<=3;k++){
   int b=1<<k;
   for(int m=0;m<(1<<(k*k));m++){
     Map x{};int used=0;
     for(int j=0;j<b;j++){
       for(int i=0;i<k;i++)x.f[j]|=__builtin_parity(j&(m>>(k*i)))<<i;
       used|=1<<x.f[j];
     }
     if(used==(1<<b)-1)GL[k].push_back(x);
   }
 }
 assert(GL[1].size()==1&&GL[2].size()==6&&GL[3].size()==168);
}
struct State{
 int n=6,signs=0;
 vector<int> err,frame;
 array<int,5> measured{};
 I total() const{return accumulate(err.begin(),err.end(),0LL);}
 unsigned long long key() const{
   int k=6-n;
   int cols[12]={};
   for(int j=0;j<12;j++)for(int i=0;i<k;i++)cols[j]|=((measured[i]>>j)&1)<<i;
   unsigned long long best=~0ULL;
   for(const auto &m:GL[k]){
     unsigned long long u=m.f[signs];
     int pat[6];
     for(int j=0;j<6;j++){
       int a=m.f[cols[2*j]],b=m.f[cols[2*j+1]];
       pat[j]=1|(1<<a)|(1<<b)|(1<<(a^b));
     }
     sort(pat,pat+6);
     for(int x:pat)u=256*u+x;
     best=min(best,u);
   }
   return best;
 }
 State next(const Move&m,int b) const{
   State r;r.n=n-1;
   r.err.resize(m.idx.size());
   for(unsigned i=0;i<m.idx.size();i++){
     int v=m.idx[i]^(b*m.t);
     r.err[i]=err[v]+err[v^m.test];
   }
   if(n>=4){
     r.measured=measured;
     r.measured[6-n]=frame[m.test];
     r.signs=signs|(b<<(6-n));
     if(n>=5){
       r.frame.resize(m.idx.size());
       for(unsigned i=0;i<m.idx.size();i++)r.frame[i]=frame[m.idx[i]];
     }
   }
   return r;
 }
};
unordered_map<unsigned long long,Hull> memo[7];
I evaluations[7],actions[7];
bool recording=false;
Hull solve(const State &s){
   int n=s.n;
   if(n==1){
     if(!recording)evaluations[n]++;
     return {{0,0},{s.total(),*max_element(s.err.begin(),s.err.end())}};
   }
   unsigned long long h=0;
   if(n>=3&&n<6){
      h=s.key();
      auto it=memo[n].find(h);
      if(it!=memo[n].end())return it->second;
   }
   if(!recording)evaluations[n]++;
   Hull candidates;
   candidates.reserve(choices[n].size()*6);
   for(auto &m:choices[n]){
      if(!recording)actions[n]++;
      Hull a=solve(s.next(m,0)),b=solve(s.next(m,1));
      sum_into(a,b,candidates);
   }
   auto f=hull(candidates);
   if(n>=3&&n<6)memo[n].emplace(h,f);
   return f;
}
I dx,dy;
I value(Point p){return dx*p.second-dy*p.first;}
bool better(Point a,Point b,bool hi){
  if(value(a)!=value(b))return value(a)>value(b);
  return hi?a.first>b.first:a.first<b.first;
}
Point top(const Hull& a,bool hi){
  Point p{0,0};for(auto x:a)if(better(x,p,hi))p=x;
  return p;
}
Point witness(const State &s,bool hi,string path,ostream &f){
 if(s.n==1){
   Point a=top(solve(s),hi);
   int correction=(a.first?int(max_element(s.err.begin(),s.err.end())-s.err.begin()):-1);
   f<<path<<" end "<<correction<<"\n";
   return a;
 }
 int idx=0;Point best{0,0};
 for(unsigned i=0;i<choices[s.n].size();i++){
   const Move &m=choices[s.n][i];
   Point cur=add(top(solve(s.next(m,0)),hi),top(solve(s.next(m,1)),hi));
   if(better(cur,best,hi))best=cur,idx=i;
 }
 const Move &m=choices[s.n][idx];
 f<<path<<" measure "<<m.test<<"\n";
 Point a=witness(s.next(m,0),hi,path+"0",f);
 Point b=witness(s.next(m,1),hi,path+"1",f);
 assert(add(a,b)==best);return best;
}
int main(){
 init();
 State s;
 for(int i=0;i<4096;i++){
   int mass=1;
   for(int j=0;j<6;j++)if(!((i>>(2*j))&3))mass*=27;
   s.err.push_back(mass);s.frame.push_back(i);
 }
 assert(s.total()==729000000);
 Hull h=solve(s);
 for(int n=6;n>=1;n--)cout<<"pairs "<<n<<" histories solved "<<evaluations[n]<<" measurements "<<actions[n]<<"\n";
 ofstream csv("frontier.csv");csv<<"P,J\n";
 int i=0;
 for(auto p:h){
   csv<<p.first<<","<<p.second<<"\n";
   if(100*p.second>=99*p.first)i++;
 }
 cout<<"vertices "<<h.size()<<endl;
 assert(i>=2&&i<int(h.size()));
 Point a=h[i-1],b=h[i];
 dx=b.first-a.first;dy=b.second-a.second;
 I d=gcd(dx,dy);dx/=d;dy/=d;
 assert(dx>0&&dy>=0&&99*dx>100*dy);
 cout<<"endpoints "<<a.first<<" "<<a.second<<" ; "<<b.first<<" "<<b.second<<"\n";
 cout<<"support "<<dx<<" J - "<<dy<<" P <= "<<value(a)<<" in counts\n";
 recording=true;
 ofstream f("low.txt"),g("high.txt");
 assert(witness(s,false,"r",f)==a);
 assert(witness(s,true,"r",g)==b);
 cout<<"OK"<<endl;
}
