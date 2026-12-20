#include <algorithm>
#include <vector>
#include <iostream>
#include <cassert>
#include <climits>
#include <array>
#include <omp.h>
using namespace std;
using I=long long;
using Row=array<I,13>;
I choose(int n,int k){
 if(k<0||k>n)return 0;
 I x=1;for(int j=1;j<=k;j++)x=x*(n-j+1)/j;return x;
}
template<int n> void step(vector<Row>& h){
 constexpr int M=1<<(n-1),N=2*M;
 vector<Row> q((N+1)*(N+1));
 auto index=[](int p,int r){return (N+1)*p+r;};
 #pragma omp parallel for schedule(dynamic,1)
 for(int p=0;p<=M;p++)for(int r=p;r<=N-p;r++){
    Row best;best.fill(LLONG_MIN);
    for(int a=0;a<=p/2;a++) for(int b=max(0,r-M);b<=min(M,r);b++){
       auto &A=h[a*(M+1)+b],&B=h[(p-a)*(M+1)+r-b],&C=h[a*(M+1)+r-b],&D=h[(p-a)*(M+1)+b];
       I carry=0;
       for(int l=0;l<n;l++){
         I s=A[l]+B[l],t=C[l]+D[l];
         best[l]=max(best[l],3*s+t+carry);carry=4*s;
       }
       best[n]=max(best[n],carry);
    }
    q[index(p,r)]=q[index(r,p)]=q[index(N-p,N-r)]=q[index(N-r,N-p)]=best;
 }
 h.swap(q);
 I worst=LLONG_MIN;
 for(int l=0;l<=n;l++){
    I high=LLONG_MIN;
    #pragma omp parallel for schedule(dynamic,1) reduction(max:high)
    for(int p=0;p<=N;p++)for(int r=0;r<=N;r++){
      I x=LLONG_MIN,y=LLONG_MIN;
      for(int j=0;j<=N;j++){
        x=max(x,h[index(p,j)][l]+h[index(r,j)][l]);
        y=max(y,h[index(p,j)][l]+h[index(r,N-j)][l]);
      }
      high=max(high,x+y);
    }
    I target=(I(1)<<(3*n))*(2*choose(n-1,l)+4*choose(n-1,l-1));
    worst=max(worst,high-target);
    if(high>target)cout<<" fail "<<l<<":"<<high-target;
 }
 cout<<"n "<<n<<" maximum excess "<<worst<<endl;
 if constexpr(n<LAST)step<n+1>(h);
}
int main(){
 vector<Row> h(4);
 h[0][0]=h[3][0]=1;h[1][0]=h[2][0]=-1;
 step<1>(h);
}
