#include <cmath>
#include <iomanip>
#include <cassert>
#include <vector>
#include <random>
#include <iostream>
#include <algorithm>
using namespace std;
int main(){
 const double pi=acos(-1.);
 cout<<setprecision(13);
 for(int rep=0;rep<10;++rep) for(double eta:{0.6,1.0}) for(int L:{4,6,8,12,16,24,32,48}) for(double r:{1.8,2.,2.2}){
    if((eta>0.9&&(r!=2||L!=8))||(r!=2&&L!=24))continue;
    int W=96,n=lround(W*L*r);
    vector<double>x(n),y(n),a(n),b(n),g(n),h(n);
    vector<int> head(W*L),nxt(n);
    mt19937_64 rng(470000+rep*100000+L+n+(int)(eta*100));
    auto rand01=[&](){return (rng()>>11)*0x1.0p-53;};
    for(int i=0;i<n;i++){x[i]=rand01()*W;y[i]=rand01()*L;double d=2*pi*rand01();a[i]=cos(d);b[i]=sin(d);}
    for(int block=-1;block<1;block++){
      long long hits=0,bulk=0,edge=0;
      vector<long long> hist(2*L);
      int its=block<0?1800:7000;
      for(int tt=0;tt<its;tt++){
        fill(head.begin(),head.end(),-1);
        for(int i=0;i<n;i++){
           int j=(int)y[i]*W+(int)x[i];nxt[i]=head[j];head[j]=i;
           hist[min(2*L-1,int(4*min(y[i],L-y[i])))]++;
           edge+=(y[i]<.5||y[i]>L-.5);bulk+=(y[i]>L*.25 &&y[i]<L*.75);
        }
        for(int i=0;i<n;i++){
           int u=x[i],v=y[i];double p=0,q=0;
           if(eta<.9)for(int j=max(v-1,0);j<=min(L-1,v+1);j++)for(int l=u-1;l<=u+1;l++){
             double shift=l<0?W:(l>=W?-W:0);
             for(int k=head[j*W+(l+W)%W];k>=0;k=nxt[k]){
               double dx=x[i]-x[k]+shift,dy=y[i]-y[k];
               if(dx*dx+dy*dy<=1){p+=a[k];q+=b[k];}
             }
           }
           double d=atan2(q,p)+2*pi*eta*(rand01()-.5);g[i]=cos(d);h[i]=sin(d);
        }
        a.swap(g);b.swap(h);
        for(int i=0;i<n;i++){
           x[i]+=.5*a[i];if(x[i]<0)x[i]+=W;if(x[i]>=W)x[i]-=W;
           y[i]+=.5*b[i];if(y[i]<0||y[i]>L){hits++;b[i]*=-1;y[i]=y[i]<0?-y[i]:2*L-y[i];}
        }
      }
      if(block>=0){cout<<rep<<" "<<eta<<" "<<L<<" "<<n/(double)(W*L)<<" "<<hits/(2.*W*its)<<" "<<bulk/(.5*L*W*its)<<" "<<edge/(1.*W*its);
      for(auto x:hist)cout<<" "<<2.*x/(W*its);
      cout<<endl;}
    }
 }
}
