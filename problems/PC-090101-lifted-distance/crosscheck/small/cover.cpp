#include <bits/stdc++.h>
using namespace std;
const int U=(1<<18)-1;
int rot(int f){return ((f<<6)&U)|(f>>12);}
int rep(int f){return min({f,rot(f),rot(rot(f))});}
pair<int,int> orient(int f,int v){
 while(f!=rep(f)){f=rot(f);v=rot(v);}
 return {f,v};
}
#define bits(i,m) for(int tmp##i=(m),i=0;tmp##i&&(i=tmp##i&-tmp##i);tmp##i-=i)
vector<int> F;
struct Plan{
   int h3=0,h4=0,put=0,ask=0;
   vector<int> pairs;
};
Plan plan[1<<18];
void ask(){
 // For each five-set nominate three possible exterior 5s. At most
 // two vertices have higher degree. Use a unique canonical orientation.
 for(int m=1;m<=U;m++)if(popcount(unsigned(m))==5&&m==rep(m)){
   int k=0;
   bits(i,m){
       auto [f,v]=orient(m^i,i);
       plan[f].ask|=v;
       if(++k==3)break;
   }
 }
}
void greedy(int N,int M){
 // A target consists of N heavy vertices with M higher-degree ones
 // marked. A four-set must include every marked vertex.
 map<pair<int,int>,int> ids;
 vector<vector<int>> targets,can;
 auto add=[&](int f,int a){
    auto v=orient(f,a);
    auto [it,okay]=ids.emplace(v,ids.size());
    if(okay)can.emplace_back();
    targets.back().push_back(it->second);
 };
 for(int m=1;m<=U;m++)if(popcount(unsigned(m))==N&&m==rep(m)){
   for(int h=m;;h=(h-1)&m){
    if(popcount(unsigned(h))==M){
      targets.emplace_back();
      int rest=m^h;
      bits(a,rest)bits(b,rest^a){
        int f=m^a^b;
        if(N==7){
           if(a<b){bits(c,rest^a^b)add(f^c,a|b);}
        } else if(M) add(f,a);
        else {
           auto [u,v]=orient(f,b);
           if(plan[u].ask&v)add(f,a);
        }
      }
      auto &v=targets.back();
      sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
      assert(!v.empty());
      for(int c:v)can[c].push_back(int(targets.size())-1);
    }
    if(!h)break;
   }
 }
 vector<int> count;
 priority_queue<pair<int,int>>heap;
 for(int c=0;c<int(can.size());c++){
    count.push_back(can[c].size());heap.emplace(count.back(),c);
 }
 vector<bool> used(targets.size()),take(can.size());
 int rem=targets.size(),ch=0;
 while(rem){
   auto [k,c]=heap.top();heap.pop();
   if(count[c]!=k){heap.emplace(count[c],c);continue;}
   assert(k>0);
   take[c]=true;ch++;
   for(auto t:can[c])if(!used[t]){
     --rem;used[t]=true;for(int v:targets[t])count[v]--;
   }
 }
 for(auto &[key,c]:ids)if(take[c]){
   auto [f,v]=key;
   if(N==7)plan[f].pairs.push_back(v);
   else if(M==0)plan[f].put|=v;
   else if(M==2)plan[f].h4|=v;
   else if(M==3)plan[f].h3|=v;
 }
 cerr<<N<<" "<<M<<" "<<targets.size()<<" "<<can.size()<<" "<<ch<<"\n";
}
int main(){
 for(int m=1;m<=U;m++)if(popcount(unsigned(m))==4&&m==rep(m))F.push_back(m);
 ask();greedy(6,0);greedy(6,2);greedy(6,3);greedy(7,1);
 for(auto m:F){
  auto &p=plan[m];
  cout<<m<<" "<<p.h3<<" "<<p.h4<<" "<<p.ask<<" "<<p.put<<" "<<p.pairs.size();
  for(auto x:p.pairs){cout<<" "<<x;}cout<<"\n";
 }
}
