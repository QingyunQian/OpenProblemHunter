#include "flow.hpp"
int cells,maximum;
bool passes(I y,int test){
 I u=(y-pi+5*q0/7)/2,s=(y-pi-5*q0/7)/2;
 Path p;
 int n=p.flight({u,s});
 if(!n)return false;
 Bounds mid=p.out(n,1);
 if(mid.u.mag()>one||mid.s.mag()>one)return false;
 int m=p.flight(mid);
 if(!m)return false;
 if(test==0)return true;
 Bounds b=p.out(m,0);
 printf("endpoint %d %.11f %.11f\n",test,double((b.u+b.s).l)/one,double((b.u+b.s).h)/one);
 return test==-1?(b.u+b.s).l>0:(b.u+b.s).h<0;
}
void bisect(I y,int k){
 if(passes(y,0)){cells++;maximum=max(maximum,k);return;}
 require(k<24);
 bisect(I(y.l,y.mid()),k+1);bisect(I(y.mid(),y.h),k+1);
}
int main(){
 I a=mil(2400),b=mil(2420);
 require(passes(a,-1));require(passes(b,1));
 bisect(I(a.l,b.h),0);
 printf("10 shooting: left positive, right negative. %d cells, max depth %d\n",cells,maximum);
}
