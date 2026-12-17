#include "finitepart.txt"
#include <random>
#include <set>
string guess(double y,double q,double p,int n){
 double x=0,pi=acos(-1.);
 int a[3]={p>0?0:-1,0,-1};
 string s;
 for(int i=0;i<360;i++){
  x+=p/64;y+=q/64;
  p-=sin(x)*(2*cos(x)+cos(y))/32;q-=3*cos(x)*sin(y)/32;
  x+=p/64;y+=q/64;
  int b[]={int(floor(x/pi)),int(floor((y-x)/(2*pi))),int(floor((-x-y)/(2*pi)))};
  for(int j=0;j<3;j++)if(b[j]!=a[j]){a[j]=b[j];s+='1'+j;}
  if(int(s.size())>=n)break;
 }
 return s;
}
int main(int argc,char **argv){
 pi=I(221069929750888LL,221069929750890LL);
 int n=atoi(argv[1]),goal=atoi(argv[2]);
 mt19937 rng(443);
 set<string> seen;
 for(int i=0;i<400000 && (int)seen.size()<goal;i++){
  int y=rng()%628318+1,q=int(rng()%810001)-405000;
  double Y=y/1.e5,Q=q/1.e5,V=3.5+2*cos(Y)-Q*Q/3;
  if(V<=0)continue;
  string l=guess(Y,-Q,-sqrt(V),(n-1)/2); reverse(l.begin(),l.end());
  string w=l+"1"+guess(Y,Q,sqrt(V),n/2);
  if(int(w.size())!=n)continue;
  string k=key(w);
  if(k.find("111")==string::npos||seen.count(k))continue;
  string a=orbit(y,q,n);
  if(a.size()!=size_t(n)||key(a)!=k)continue;
  seen.insert(k);cout<<n<<" "<<y<<" "<<q<<" "<<a<<endl;
 }
 cerr<<"count "<<seen.size()<<endl;
}
