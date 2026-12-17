#include <cmath>
#include <vector>
#include <algorithm>
extern "C" double eval2(int n, const double* __restrict__ x, const double* __restrict__ y, double* __restrict__ a, double* __restrict__ b) {
    // Pairwise force and energy. Skip the diagonal via the triangular sum.
    std::fill(a,a+n,0.);
    std::fill(b,b+n,0.);
    double total=0;
    for(int i=0;i<n;++i) {
        double gx=0,gy=0,e=0;
        double u=x[i],v=y[i];
        #pragma omp simd reduction(+:gx,gy,e)
        for(int j=0;j<i;++j) {
            double dx=u-x[j],dy=v-y[j];
            double z=1./std::sqrt(dx*dx+dy*dy);
            e+=z;
            double k=z*z*z;
            gx-=dx*k;gy-=dy*k;
            a[j]+=dx*k;b[j]+=dy*k;
        }
        total+=e;
        a[i]=gx;b[i]=gy;
    }
    return total;
}
