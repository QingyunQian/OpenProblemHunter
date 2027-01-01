#include <bits/stdc++.h>
using namespace std;
using V=vector<int>;
#ifndef PRIME
#define PRIME 23
#endif
const int p=PRIME;
static_assert(p==23 || p==89);
int mod(int i){return (i%11+11)%11;}
int wt(V m){return mod(accumulate(m.begin(),m.begin()+m.size()/2,0)-accumulate(m.begin()+m.size()/2,m.end(),0));}
V shift(V m,int t){
 for(int& i:m)i=mod(i+t);
 sort(m.begin(),m.begin()+m.size()/2);
 sort(m.begin()+m.size()/2,m.end());return m;
}
pair<V,int> repr(V m){
 V r=shift(m,0);int k=0;
 for(int j=1;j<11;j++){V z=shift(m,-j);if(z<r)r=z,k=j;}
 return {r,k};
}
void gen(int d,V m,vector<V> *out){
 int n=m.size();
 if(n==2*d){if(repr(m).first==m)out[wt(m)].push_back(m);return;}
 for(int x=(n%d?m.back():0);x<11;x++){m.push_back(x);gen(d,m,out);m.pop_back();}
}
int main(){
 vector<V> base[11],cols[11]; gen(2,{},base);gen(3,{},cols);
 int powr[12]={1};for(int i=1;i<=11;i++)powr[i]=powr[i-1]*2%p;
 assert(powr[11]==1);
 cout<<"modulus "<<p<<endl;
 int total=0;
 map<V,V> entry;

 for(int a=0;a<11;a++){
  int n=cols[a].size();assert(n==676);
  map<V,int> ids;for(int j=0;j<n;j++)ids[cols[a][j]]=j;
  vector<array<pair<int,int>,11>> terms;
  for(int u=0;u<11;u++)for(int v=0;v<11;v++){
   if((u==0&&v==0)||(u&&v&&mod(2*u+v)))continue;
   for(auto m:base[mod(a-u)]){
    array<pair<int,int>,11> row;
    for(int i=0;i<11;i++){
     V t=m;t.insert(t.begin()+2,mod(i+u));t.push_back(i);
     auto [r,k]=repr(t);row[i]={ids.at(r),100*k+mod(v*i)};
    }
    terms.push_back(row);
   }
  }
  assert(terms.size()==1080);
  for(int b=0;b<11;b++){
   vector<V> piv(n);int rank=0;
   for(auto& row:terms){
    V x(n);
    for(auto [j,e]:row)x[j]+=powr[mod(e%100+b*(e/100))];
    for(int i=0;i<n;i++)if(int z=x[i]%p){
     if(piv[i].empty()){
      int l=1;while(l*z%p!=1)l++;
      for(int j=i;j<n;j++)x[j]=x[j]*l%p;
      piv[i]=move(x);rank++;break;
     }
     const int* y=piv[i].data();
     for(int j=i;j<n;j++)x[j]+=(p-z)*y[j];
    }
    if(rank==n)break;
   }
   int next=total;
   for(int f=0;f<n;f++)if(piv[f].empty()){
    V z(n);z[f]=1;
    for(int i=n-1;i>=0;i--)if(!piv[i].empty()){
      int s=0;for(int j=i+1;j<n;j++)s+=piv[i][j]*z[j];
      z[i]=(p-s%p)%p;
    }
    for(int i=0;i<n;i++)if(z[i])for(int k=0;k<11;k++){
      V m=shift(cols[a][i],k);
      m.insert(m.begin()+3,mod(-a));
      auto &line=entry[m];line.resize(next+1);
      line.back()=z[i]*powr[mod(k*b)]%p;
    }
    ++next;
   }
   assert(next==total+n-rank);
   cout<<n-rank<<(b==10?'\n':' ');total+=n-rank;
  }
 }
 cout<<"degree (3,3) quotient dimension "<<total<<endl;
 // slot 3 is the distinguished extra x variable.
 // Equate coefficient functionals with the same sorted four x indices.
 vector<V> reduced(total);int rr=0;
 for(auto& [m,val]:entry){
  for(int l=0;l<3;l++){
   V t=m;swap(t[l],t[3]);sort(t.begin(),t.begin()+3);
   V x(total);
   for(int j=0;j<int(val.size());j++)x[j]=val[j];
   if(entry.count(t)){
    const V& v=entry.at(t);
    for(int j=0;j<int(v.size());j++)x[j]+=p-v[j];
   }
   for(int i=0;i<total;i++)if(int z=x[i]%p){
    if(reduced[i].empty()){
     int s=1;while(s*z%p!=1)s++;
     for(int j=i;j<total;j++)x[j]=x[j]*s%p;
     reduced[i]=move(x);rr++;break;
    }
    for(int j=i;j<total;j++)x[j]+=(p-z)*reduced[i][j];
   }
  }
 }
 assert(total-rr==9);
 cout<<"weight zero (4,3) dimension "<<total-rr<<" total "<<11*(total-rr)<<endl;
}
