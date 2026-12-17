#include "flow.hpp"
int leaves,depth,latest;
bool inspect(Bounds b,const Edge &edge,int side){
 Path p;
 int n=p.flight(b);
 if(!n)return false;
 latest=max(latest,n);
 if(side<0)return true;
 Bounds o=p.out(n,edge.branch);
 Rect g=regions[edge.j];
 if(o.s.l<=mil(g.b).h||o.s.h>=mil(g.t).l)return false;
 if(side==0||side==1){
  if(side==edge.branch)return o.u.l>mil(g.r).h;
  return o.u.h<mil(g.l).l;
 }
 return true;
}
void prove(Bounds b,const Edge &e,int side,int k){
 if(inspect(b,e,side)){++leaves;depth=max(depth,k);return;}
 if(k>=36){
  printf("unproved side %d u %.9f s %.9f\n",side,double(b.u.mid())/one,double(b.s.mid())/one);
  fflush(stdout);std::exit(1);
 }
 Bounds c=b;
 if(b.u.h-b.u.l>=b.s.h-b.s.l){c.u.h=b.u.l=b.u.mid();}
 else {c.s.h=b.s.l=b.s.mid();}
 prove(c,e,side,k+1);prove(b,e,side,k+1);
}
int main(){
 require((-W(1)>>bits)==-1);
 for(auto edge:graph){
  Rect f=regions[edge.i];
  require(edge.l>=f.l && edge.r<=f.r && edge.l<edge.r);
  for(int side=-1;side<4;++side){
   I u(mil(edge.l).l,mil(edge.r).h),s(mil(f.b).l,mil(f.t).h);
   if(side==0)u=mil(edge.l);
   if(side==1)u=mil(edge.r);
   if(side==2)s=mil(f.b);
   if(side==3)s=mil(f.t);
   leaves=depth=latest=0;
   prove({u,s},edge,side,0);
   printf("%d->%d side %2d cells %d depth %d last %d/8\n",edge.i,edge.j,side,leaves,depth,latest);
   fflush(stdout);
  }
 }
 return 0;
}
