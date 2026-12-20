#include <vector>
#include <algorithm>
#include <cmath>
// Fourth-order symmetric triple jump. Endpoints remain fixed.
extern "C" void evolve(int n, double *state, double h, int stride, int m, double *out){
    const int l=n+2;
    double *x=state,*p=x+l;
    std::vector<double> f(n+1);
    auto drift=[&](double a){for(int j=1;j<=n;j++)x[j]+=a*p[j];};
    auto kick=[&](double a){
        for(int j=0;j<=n;j++){double r=x[j+1]-x[j];f[j]=r+r*r*r;}
        for(int j=1;j<=n;j++)p[j]+=a*(f[j]-f[j-1]);
    };
    const double w=h/(2-std::cbrt(2.)),v=h-2*w;
    for(int j=0;j<m;j++){
        drift(w/2);
        for(int step=0;step<stride;step++){
            kick(w); drift((w+v)/2); kick(v); drift((w+v)/2); kick(w);
            drift(step+1==stride?w/2:w);
        }
        std::copy(state,state+2*l,out+2*l*j);
    }
}
