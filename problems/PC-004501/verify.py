"""Exact comparison using fixed-point integers with a rigorous rounding budget."""
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
cpp=r"""
#include <cstdint>
#include <iostream>
#include <algorithm>
#include <stdexcept>
using namespace std;
using I=int64_t;
using W=__int128;
constexpr int n=1<<16;
constexpr I B=I(1)<<54;
I w[n],x[n],y[n],v[n];
int p[n];
bool seen[n];
int perm(int i,int a,int b,bool t){
 int z=0;
 for(int j=0;j<16;j++)
   if(i&(1<<j)){
     int r=(j/4)^a,c=(j%4)^b;
     z|=1<<(t? 4*c+r : 4*r+c);
   }
 return z;
}
void dual(I* a){
 for(int i=0;i<n;i++)a[i]=w[p[i]];
 for(int r=0;r<4;r++)
   for(int k: {1,3,0,2}){
     int u=1<<(4*r+k),t=1<<(4*r+((k+1)%4));
     for(int i=0;i<n;i++) if(!(i&(u|t)))
       a[i+u]=a[i+t]=(2*(a[i]+a[i+u+t]))/5;
   }
 a[0]=a[n-1]=0;
}
template<int k> inline void bond(I *a,int s){
 constexpr int m=1<<k,h=(1<<((k+1)%4));
 for(int j=0;j<16;j++)if(!(j&(m|h))){
   I *u=a+s*j;
   for(int i=0;i<s;i++){
     I b=u[s*m+i],c=u[s*h+i];
     I t=11*(b+c)/25;
     u[i]+=t;u[(m+h)*s+i]+=t;
     u[s*m+i]=-b/10;u[s*h+i]=-c/10;
   }
 }
}
void halfstep(I* a,I* b){
 for(int s=1;s<n;s*=16)
   for(int i=0;i<n;i+=16*s){
      bond<0>(a+i,s);bond<2>(a+i,s);
      bond<1>(a+i,s);bond<3>(a+i,s);
   }
 for(int i=0;i<n;i++)b[i]=a[p[i]];
 b[0]=b[n-1]=0;
}
int main(){
 for(int i=0;i<n;i++){p[i]=perm(i,0,0,true);w[i]=B;}
 w[0]=w[n-1]=0;
 for(int k=0;k<12;k++){
   dual(v);
   I a=*max_element(v,v+n);
   if(a==0)throw runtime_error("zero");
   I g=B/a;
   for(int i=0;i<n;i++)w[i]=v[i]*g;
 }
 copy(w,w+n,v);
 for(int i=1;i<n-1;i++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){
   int j=perm(i,a,b,false);
   w[i]=min(w[i],min(v[j],v[n-1-j]));
 }
 dual(v);
 for(int i=1;i<n-1;i++){
   if(w[i]<=0 || 100*v[i]<=17*w[i])throw runtime_error("Haar lower bound");
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)
     if(w[perm(i,a,b,false)]!=w[i] || w[n-1-i]!=w[i])
       throw runtime_error("symmetry");
 }
 cout<<"Haar half radius > 17/100; min weight "<<*min_element(w+1,w+n-1)<<endl;
 int reps=0,hist[10]={};
 for(int i=1;i<n-1;i++){
   if(seen[i])continue;
   reps++;
   for(int a=0;a<4;a++)for(int b=0;b<4;b++){
     int j=perm(i,a,b,false);seen[j]=seen[n-1-j]=true;
   }
   fill(x,x+n,0);x[i]=B;
   I *a=x,*b=y;
   I den=1;
   int k=0;
   for(k=1;k<=8;k++){
     halfstep(a,b);swap(a,b);
     W sum=0;
     for(int j=1;j<n-1;j++)sum+=W(w[j])*abs(a[j]);
     den*=6;
     W err=W(k)*16*n*B;
     if(sum+err < (W(B)*w[i])/den)break;
   }
   if(k==9)throw runtime_error("column not certified");
   hist[k]++;
 }
 for(int i=1;i<n-1;i++)if(!seen[i])throw runtime_error("coverage");
 cout<<"column representatives "<<reps<<" of "<<n-2<<endl;
 for(int k=1;k<=8;k++)if(hist[k])cout<<"steps "<<k<<" count "<<hist[k]<<endl;
 cout<<"structured half radius < 1/6"<<endl;
}
"""
with TemporaryDirectory() as d:
    exe=str(Path(d)/"test")
    subprocess.run(["c++","-O3","-std=c++17","-x","c++","-","-o",exe],
                   input=cpp,text=True,check=True)
    subprocess.run([exe],check=True)
