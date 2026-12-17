// Each block advances one complete eight-spin state in the computational basis.
extern "C" __global__ void run(double *inputs,double *res){
  const int i=threadIdx.x, b=blockIdx.x;
  __shared__ double x[256],y[256];
  double u=i==0, v=0;
  for(int k=0;k<64;++k){
    const double *p=inputs+259*k;
    double h=p[i], m=inputs[259*64+64*b+k];
    double c=p[256]*m,s=p[257]*m; int count=(int)p[258];
    for(int t=0;t<count;++t){
      x[i]=u; y[i]=v;
      __syncthreads();
      for(int j=22;j>0;--j){
        double a=x[i]*h,d=y[i]*h;
        #pragma unroll
        for(int l=1;l<256;l<<=1){
          double sn=(i&l)?-s:s;
          a+=c*x[i^l]-sn*y[i^l];
          d+=c*y[i^l]+sn*x[i^l];
        }
        __syncthreads();
        x[i]=u+d/j; y[i]=v-a/j;
        __syncthreads();
      }
      u=x[i];v=y[i];
    }
  }
  if(i==0){
    double r=x[85]+x[170],z=y[85]+y[170],norm=0;
    for(int k=0;k<256;++k)norm+=x[k]*x[k]+y[k]*y[k];
    res[2*b]=.5*(r*r+z*z);res[2*b+1]=norm;
  }
}
