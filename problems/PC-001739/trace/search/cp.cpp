// Real part of all symmetrized invariant Fourier moments, batched over hidden states.
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstring>
using namespace std;
extern "C" double obj(int D,int K,int R,const int*T,const double *data,const double *x,double *g,double *ee){
 memset(g,0,sizeof(double)*6*D*K);
 double v=0;int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
 for(int l=0;l<R;l++){
  int a=T[3*l],b=T[3*l+1],c=T[3*l+2];
  int inds[3]={a,b,c};
  double w=0;
  for(auto &p:perm){
   auto A=x+2*K*(inds[p[0]]);auto B=x+2*K*(D+inds[p[1]]);auto C=x+2*K*(2*D+inds[p[2]]);
   #pragma omp simd reduction(+:w)
   for(int i=0;i<K;i++)
    w+=(A[i]*B[i]-A[i+K]*B[i+K])*C[i]-(A[i]*B[i+K]+A[i+K]*B[i])*C[i+K];
  }
  w=w/(6*K)-data[2*l];ee[l]=w;
  v+=data[2*l+1]*w*w;
  double y=w*data[2*l+1]/(3*K);
  for(auto &p:perm){
   auto A=x+2*K*(inds[p[0]]);auto B=x+2*K*(D+inds[p[1]]);auto C=x+2*K*(2*D+inds[p[2]]);
   auto ga=g+(A-x),gb=g+(B-x),gc=g+(C-x);
   #pragma omp simd
   for(int i=0;i<K;i++){
    ga[i]+=y*(B[i]*C[i]-B[i+K]*C[i+K]);ga[i+K]-=y*(B[i]*C[i+K]+B[i+K]*C[i]);
    gb[i]+=y*(A[i]*C[i]-A[i+K]*C[i+K]);gb[i+K]-=y*(A[i]*C[i+K]+A[i+K]*C[i]);
    gc[i]+=y*(A[i]*B[i]-A[i+K]*B[i+K]);gc[i+K]-=y*(A[i]*B[i+K]+A[i+K]*B[i]);
   }
  }
 }
 return v;
}
