#include "flow.hpp"
// Step the centre and form an upper radius for the whole starting box.
// The two cosine triples bound the growth in the weighted energy norm.
Z advance(State &z,Z r){
 Step t;t.init(z);State a=t.eval(h);
 State m={I(a.x.mid()),I(a.y.mid()),I(a.p.mid()),I(a.q.mid())};
 Z eps=root(3*sqhi(a.x-m.x)+sqhi(a.y-m.y)+sqhi(a.p-m.p)+ceildiv(sqhi(a.q-m.q),3))+1;
 I arg[]={2*z.x,z.y-z.x,z.y+z.x};
 I end[]={2*m.x,m.y-m.x,m.y+m.x};
 auto low=[](I *v){
   I c[3];
   for(int j=0;j<3;j++)c[j]=trig(v[j]).c;
   Z g=root(ceildiv(sqhi(c[0]-c[1])+sqhi(c[0]-c[2])+sqhi(c[1]-c[2]),2))+1;
   return c[0].l+c[1].l+c[2].l-g;
 };
 I energy=z.p*z.p+z.q*z.q/3+I(3*one);
 for(I v:arg)energy=energy-trig(v).c;
 require(energy.h<=mil(5510).l);
 Z L=(low(arg)+low(end))/2-2-3*(mil(51).h+poserr(eps)+ceildiv(3*r,4));
 L=max(-3*one,min(3*one,L));
 Z u=ceildiv(100*(3*one-L),2771);
 Z growth=one+u+ceildiv(3*up(W(u)*u),5);
 z=m;return up(W(r)*growth)+eps;
}
constexpr int limit=60;
int counts[limit+1],maxlev;
bool arc(I Y,I A,int &n){
 I y(Y.mid()),a(A.mid()),w=vel2(y,I(0));I v(root(w.l),root(w.h)+1);
 SC sc=trig(a); State z={I(0),y,v*sc.c,I(0)};
 I rt(root(3*one),root(3*one)+1);
 z.q=rt*v*sc.s;
 I dy=Y-y,da=A-a;
 Z dv=ceildiv(83*dy.mag(),100)+up(W(v.h)*da.mag());
 Z r=root(sqhi(dy)+sqhi(I(dv)))+1;
 // Keep testing 3123 and 31212 separately until each leaves its corridor.
 bool first=true,second=true;
 for(int i=1;i<=limit;++i){
  State prev=z;
  r=advance(z,r);
  if(r>=one)return false;
  Z e=poserr(r),pad=e+one/128;
  if(first && i>14 && min((2*prev.x).l,(2*z.x).l)<=pad && min(prev.y.l,z.y.l)<=pad)return false;
  if(second && min((prev.x+prev.y).l,(z.x+z.y).l)<=pad-2*pi.l)return false;
  Z end=2*pi.h+e;
  if(2*z.x.l>end||(z.y-z.x).l>end||(z.y+z.x).l>end){n=i;return true;}
  if((z.x-z.y).l>end||2*z.x.h< -end||(z.x+z.y).h< -end)first=false;
  if(2*z.x.h< -e || (z.x-z.y).l>4*pi.h+e)second=false;
  if(!first&&!second){n=i;return true;}
 }
 return false;
}
void test(I y,I a,int k){
 int n=0;
 if(arc(y,a,n)){counts[n]++;maxlev=max(k,maxlev);return;}
 if(k>=34){
   printf("failed y %.10f a %.10f\n",double(y.mid())/one,double(a.mid())/one);
   std::exit(1);
 }
 if(y.h-y.l>2*(a.h-a.l)){
   test(I(y.l,y.mid()),a,k+1);test(I(y.mid(),y.h),a,k+1);
 }else{
   test(y,I(a.l,a.mid()),k+1);test(y,I(a.mid(),a.h),k+1);
 }
}

int main(int argc,char **argv){
 require(argc==2 && (-W(1)>>bits)==-1);
 int j=std::atoi(argv[1]);
 require(j>=0&&j<127);
 // Strips 0..22 and 24..63. Split the costly strip 23 into 64 thinner ones.
 int d=32, i=j;
 if(j>=63){d=2048;i=23*64+j-63;}
 else if(j>=23)++i;
 test(I(i*pi.l/d,ceildiv((i+1)*pi.h,d)),I(0,ceildiv(pi.h,2)),0);
 int total=0,last=0;
 for(int k=1;k<=limit;++k)if(counts[k]){total+=counts[k];last=k;}
 require(total>0);
 printf("%d %d %d %d\n",j,total,maxlev,last);
}
