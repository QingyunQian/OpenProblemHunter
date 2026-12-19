#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <cublas_v2.h>
#define OK(f) do{auto rc=(f); if(rc)throw runtime_error(string(#f)+" failed: "+to_string(int(rc)));}while(0)
struct Ctx{
 cublasHandle_t b;cusolverDnHandle_t s;
 Ctx(){OK(cublasCreate(&b));OK(cusolverDnCreate(&s));OK(cublasSetMathMode(b,CUBLAS_PEDANTIC_MATH));}
};
Ctx& ctx(){static Ctx c;return c;}
struct Dev{
 double *p;size_t bytes;
 Dev(size_t n):bytes(n*8){OK(cudaMalloc(&p,bytes));}
 ~Dev(){cudaFree(p);}
 void put(const double* a){OK(cudaMemcpy(p,a,bytes,cudaMemcpyHostToDevice));}
 void get(double* a){OK(cudaMemcpy(a,p,bytes,cudaMemcpyDeviceToHost));}
};
// Column-major D=op(A)*B+beta*D, splitting the inner dimension for accuracy.
void prod(int m,int n,int k,const double *A,const double *B,double *D,bool ta,double beta){
 const double one=1;
 for(int i=0;i<k;i+=384){
  OK(cublasDgemm(ctx().b,ta?CUBLAS_OP_T:CUBLAS_OP_N,CUBLAS_OP_N,m,n,min(k-i,384),&one,A+(ta?i:i*m),ta?k:m,B+i,k,i?&one:&beta,D,m));
 }
}
V gdiag(Mat& H){
 double tic=omp_get_wtime();
 int n=H.r;size_t sz=size_t(n)*n;ck(n==H.c&&n<=26000);
 V d(n);
 Dev h(sz),u(sz),r(sz),eig(n),info(1);
 h.put(H.a.data());OK(cudaMemcpy(u.p,h.p,sz*8,cudaMemcpyDeviceToDevice));
 int l=0,flag=0;
 OK(cusolverDnDsyevd_bufferSize(ctx().s,CUSOLVER_EIG_MODE_VECTOR,CUBLAS_FILL_MODE_LOWER,n,u.p,n,eig.p,&l));
 {Dev work(l);
 OK(cusolverDnDsyevd(ctx().s,CUSOLVER_EIG_MODE_VECTOR,CUBLAS_FILL_MODE_LOWER,n,u.p,n,eig.p,work.p,l,(int*)info.p));
 OK(cudaMemcpy(&flag,info.p,sizeof(int),cudaMemcpyDeviceToHost));ck(flag==0);}
 eig.get(d.data());double te=omp_get_wtime();double a=0,b=0,neg=-1;
 // Produce U*Lambda first. Negate on first update to obtain H*U-U*Lambda.
 OK(cublasDdgmm(ctx().b,CUBLAS_SIDE_RIGHT,n,n,u.p,n,eig.p,1,r.p,n));
 prod(n,n,n,h.p,u.p,r.p,false,neg);
 OK(cublasDnrm2(ctx().b,int(sz),r.p,1,&a));
 OK(cudaMemset(r.p,0,8*sz)); V ones(n,1);
 OK(cudaMemcpy2D(r.p,(n+1)*8,ones.data(),8,8,n,cudaMemcpyHostToDevice));
 prod(n,n,n,u.p,u.p,r.p,true,neg);
 OK(cublasDnrm2(ctx().b,int(sz),r.p,1,&b));
 printf("GPU %d %.6e %.6e solve=%.3f total=%.3f work=%d\n",n,a,b,te-tic,omp_get_wtime()-tic,l);fflush(stdout);
 ck(a<5e-10&&b<5e-10&&is_sorted(d.begin(),d.end()));
 return d;
}
void bench(int n){
 Mat h(n,n);
 for(int i=0;i<n;i++){
  h(i,i)=0.6;if(i)h(i-1,i)=h(i,i-1)=1.25;
 }
 V d=gdiag(h);double worst=0;
 for(int i=0;i<n;i++)worst=max(worst,abs(d[i]-(.6-2.5*cos(M_PI*(i+1)/(n+1)))));
 printf("exact_test n=%d error=%.6g\n",n,worst);ck(worst<1e-10);
}
