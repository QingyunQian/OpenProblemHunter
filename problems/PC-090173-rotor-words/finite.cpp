#include "flow.hpp"
#include <string>
#include <iostream>

using namespace std;
int level(I v){
 for(int j=-5;j<=4;++j){
  I u=j<0? -(abs(j)*(2*pi)):j*(2*pi);
  if(v.l>u.h&&v.h<(u+2*pi).l)return j;
 }
 return 100;
}
string path(State z,int dir,int n){
 int k[]={dir>0?0:-1,0,-1};
 string w;
 for(int j=0;j<80;++j){
  if(2*z.x.mag()>15*one || z.x.mag()+z.y.mag()>15*one || z.p.mag()>5*one||z.q.mag()>5*one)break;
  Step t;t.init(z);z=t.eval(h);
  int ns[]={level(2*z.x),level(z.y-z.x),level(-z.x-z.y)};
  int changed=0;
  for(int i=0;i<3;i++){
   if(ns[i]==100)return w;
   if(ns[i]!=k[i]){
    if(abs(ns[i]-k[i])!=1||changed)return w;
    k[i]=ns[i];changed=i+1;
   }
  }
  if(changed)w+=char('0'+changed);
  if(int(w.size())>=n)break;
 }
 return w;
}
string orbit(int y,int q,int n){
 I Y=I(narrow(W(y)*one/100000)-1,narrow(W(y)*one/100000)+1),Q=I(narrow(W(q)*one/100000)-1,narrow(W(q)*one/100000)+1);
 I a=vel2(Y,Q);
 if(y<=0||y>=628319||a.l<=0)return "";
 I P(root(a.l),root(a.h)+1);
 string l=path({I(0),Y,-P,-Q},-1,(n-1)/2);
 if(int(l.size())<(n-1)/2)return "";
 string r=path({I(0),Y,P,Q},1,n/2);
 if(int(r.size())<n/2)return "";
 reverse(l.begin(),l.end());
 return l+"1"+r;
}
string key(string w){
 string s;
 for(int i=2;i<(int)w.size();i++)s+=w[i]==w[i-2]?'0':'1';
 string r(s.rbegin(),s.rend());
 return min(s,r);
}

int main(){
 int n,y,q;string w;
 while(cin>>n>>y>>q>>w){
  require((n==8||n==9)&&y>0&&y<628319&&abs(q)<420000);
  require(int(w.size())==n&&orbit(y,q,n)==w);
  cout<<n<<" "<<y<<" "<<q<<" "<<w<<" "<<key(w)<<"\n";
 }
 require(cin.eof());
}
