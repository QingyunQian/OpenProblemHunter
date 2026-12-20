#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int lo(U x){return __builtin_ctzll(x);}
int wt(U x){return __builtin_popcountll(x);}
struct Eq{
 U rows[64]={},piv=0;
 void add(U x){
    while(x){
        int i=lo(x);
        if(!rows[i]){rows[i]=x;piv|=U(1)<<i;break;}
        x^=rows[i];
    }
 }
 U lift(U x){
   for(U b=piv;b;){
      int k=63-__builtin_clzll(b);b^=U(1)<<k;
      if(wt(rows[k]&x)&1)x^=1ULL<<k;
   }
   return x;
 }
};
struct Slot{int p,a;U f;};
struct Case{int id,o;U u[6];};
map<int,vector<int>> Y;
struct Work{
 U g[7]={},u[6]={};
 int n=0;
 vector<Slot> slots;
 int pick[4];
 long long counts[14]={};
 // Determine the cross values of two single-pair differences.
 int cross(Slot A,Slot B){
   int x=0;
   for(int i=0;i<7;i++)x|=(wt(A.f&B.f&g[i])&1)<<i;
   for(int t=0;t<4;t++)
     if((t&1?A.p:0)^(t&2?B.p:0)^x)continue;
     else if((!A.p&&(t&1))||(!B.p&&(t&2)))continue;
     else return t;
   return -1;
 }
 void check(){
   counts[2]++;
   U b[10]={};
   copy(u,u+6,b);
   int z=n;
   for(int i=0;i<4;i++)b[i+6]=slots[pick[i]].f;
   for(int i=0;i<4;i++){
     Slot A=slots[pick[i]];
     U mask=(A.p?3ULL:1ULL)<<z;
     for(int j=0;j<6;j++)if(A.a>>j&1)b[j]|=mask;
     for(int j=0;j<4;j++){
       if(i==j)b[j+6]|=U(1)<<z;
       else if(cross(A,slots[pick[j]])&1)b[j+6]|=mask;
     }
     z+=A.p?2:1;
   }
   assert(z==55);
   Eq e;
   for(U a:b){
     int row=0;for(int j=0;j<10;j++)row|=(wt(a&b[j])&1)<<j;
     e.add(row);
   }
   // Audit the equations on full reconstructed 55-bit rows.
   U h[7];copy(g,g+7,h);
   int pos=n;
   for(int i=0;i<4;i++){
     int p=slots[pick[i]].p;
     for(int j=0;j<7;j++)if(p>>j&1)h[j]|=U(3)<<pos;
     pos+=p?2:1;
   }
   for(U x:h)for(U y:b){
     for(U z:b)assert((wt(x&y&z)&1)==0);
     for(U z:h)assert((wt(x&y&z)&1)==0);
   }
   int r=wt(e.piv);
   // A second Gram rank check by counting null vectors.
   int rows[10]={};
   for(int j=0;j<10;j++)for(int k=0;k<10;k++)
       if(__builtin_parityll(b[j]&b[k]))rows[j]|=1<<k;
   int sum=0,zeros=1;
   for(int j=1;j<1024;j++){sum^=rows[lo(j)];zeros+=sum==0;}
   assert(zeros==(1<<(10-r)));
   counts[3+r]++;
 }
  void clique(int i,int start){
   if(i==4){check();return;}
   for(int j=start;j<(int)slots.size();j++){
     if(!i&&n==48&&slots[j].p)break;
     if(i&&slots[pick[i-1]].p==slots[j].p)continue;
     bool ok=true;
     for(int k=0;k<i;k++)if(cross(slots[pick[k]],slots[j])<0){ok=false;break;}
     if(ok){pick[i]=j;clique(i+1,j+1);}
   }
 }
 void run(const Case &c){
    copy(c.u,c.u+6,u);
    bool seen[128]={};
    for(int y:Y.at(c.id)){
       int x=y^c.o;seen[x]=true;
       if(x==0)continue;
       for(int i=0;i<7;i++)g[i]|=U(x>>i&1)<<n;
       n++;
    }
    assert(n==47||n==48);
    Eq constraints;
    for(auto x:g)constraints.add(x);
    for(auto x:u)constraints.add(x);
    assert(wt(constraints.piv)==13);
    U pivot=constraints.piv,ones=(U(1)<<n)-1;
    // Unknown bits 0..n-1 are singleton values, bits 48..53 are pair values.
    // Bit 60 carries the inhomogeneous term.
    for(int p=0;p<128;p++)if(!seen[p]){
        Eq e;
        for(U x=pivot;x;x&=x-1)e.add(x&-x);
        for(int j=0;j<7;j++){
           for(int k=0;k<=j;k++)
              e.add((g[j]&g[k])|(U((p>>j)&(p>>k)&1)<<60));
           for(int k=0;k<6;k++)e.add((g[j]&u[k])|((p>>j&1)?1ULL<<(k+48):0));
        }
        if(!p)for(int i=0;i<6;i++)e.add(U(1)<<(48+i));
        if(n==47)e.add((U(1)<<53)|(U(1)<<60));
        if(e.piv>>60)continue;
        U avail=(ones|(63ULL<<48))&~e.piv;
        for(U r=avail;;r=(r-1)&avail){
           U a=e.lift(r|(1ULL<<60));
           slots.push_back({p,int(a>>48&63),a&ones});
           if(!r)break;
        }
    }
    counts[0]=slots.size();counts[1]=1;
    clique(0,0);
 }
};
int main(){
 ifstream inp("sets");int id,n;while(inp>>id>>n){Y[id].resize(n);for(auto &y:Y[id])inp>>y;}
 vector<Case> tasks;Case a;
 while(cin>>a.id>>a.o){for(auto &u:a.u)cin>>u;tasks.push_back(a);}
 assert(tasks.size()==926277);
 long long totals[14]={};
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)tasks.size();i++){
   Work w;w.run(tasks[i]);
   #pragma omp critical
   {
    for(int j=0;j<14;j++)totals[j]+=w.counts[j];

   }
 }
 cout<<"Local choices "<<totals[0]<<", spaces "<<totals[1]<<", compatible quadruples "<<totals[2]<<endl;
 for(int i=0;i<=10;i++)cout<<"Gram rank "<<i<<" count "<<totals[3+i]<<endl;
 assert(totals[0]==300573 && totals[2]==746248 && totals[12]==0);
}
