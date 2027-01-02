// 1D electrostatic ions and a linearized Boltzmann electron response.
// GNU C++17, no external libraries. All times in inverse core plasma frequencies.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdio>
#include <complex>
using namespace std;
using Z=complex<double>;
const double pi=acos(-1.), k=2*pi/100, nb=.025;
void fft(vector<Z>& a,int sign){
    int n=a.size();
    for(int j=0,i=1;i<n;++i){
        int m=n>>1; while(j&m) j^=m,m>>=1;
        j^=m; if(i<j) swap(a[i],a[j]);
    }
    for(int l=1;l<n;l*=2){
        Z w=1.,d=polar(1.,sign*pi/l);
        for(int j=0;j<l;++j,w*=d)for(int i=j;i<n;i+=l+l){
            Z t=a[i+l]*w;a[i+l]=a[i]-t;a[i]+=t;
        }
    }
}
void solve(int p,int nx,int nv,double dt,int ramp){
    double dv=19./nv, T=9, t0=1850;
    vector<double> a(nx*nv),b(nx*nv),e(nx);
    vector<Z> shift(nx*nv),h(nx);
    for(int i=0;i<nx;i++)for(int j=0;j<nv;j++){
        double x=2*pi*i/nx,v=-7+j*dv;
        double s=cos(p*x);
        if(p>1)s+=.10*cos((p-1)*x+.4)+.10*cos((p+1)*x+1.2);
        a[i*nv+j]=(exp(-v*v/2)+nb*exp(-pow(v-5,2)/2))*(1+.00005*s)/sqrt(2*pi);
        shift[j*nx+i]=polar(1./nx,-dt*v*k*(i<=nx/2?i:i-nx)/p);
    }
    for(int step=0;step*dt<=3550;step++){
        double t=step*dt;
        if(ramp)T=9-2.5*clamp((t-t0)/ramp,0.,1.);
        for(int i=0;i<nx;i++){
            double s=0;for(int j=0;j<nv;j++)s+=a[i*nv+j];
            h[i]=s*dv;
        }
        fft(h,-1);
        double mass=h[0].real()/nx, power=0,side=0;
        for(int i=0;i<nx;i++){
            double q=k*(i<=nx/2?i:i-nx)/p;
            h[i]*=Z(0,-q/nx)/(q*q+(1+nb)/T);
            if(i==nx/2)h[i]=0;
            power+=2*norm(h[i]);if(i<p)side+=4*norm(h[i]);
        }
        if(step%int(10/dt)==0)
            printf("%d %d %d %.2f %d %g %.9g %.9g %.9g %.5g\n",p,nx,nv,dt,ramp,t,2*abs(h[p]),sqrt(power),sqrt(side),mass-1-nb);
        fft(h,1);
        // Velocity kick with six-point Lagrange interpolation.
        for(int i=0;i<nx;i++){
            double u=-(step?dt:dt/2)*h[i].real()/dv;
            int m=floor(u)-2;
            double w[6];
            for(int l=0;l<6;l++){
                w[l]=1;
                for(int r=0;r<6;r++)if(l!=r)w[l]*=(u-m-r)/(l-r);
            }
            for(int j=0;j<nv;j++)b[i*nv+j]=0;
            for(int l=0;l<6;l++){
                int offset=m+l;
                for(int j=max(0,-offset);j<min(nv,nv-offset);j++)
                    b[i*nv+j]+=w[l]*a[i*nv+j+offset];
            }
        }
        for(int j=0;j<nv;j++){
            for(int i=0;i<nx;i++)h[i]=b[i*nv+j];
            fft(h,-1);
            for(int i=0;i<nx;i++)h[i]*=shift[j*nx+i];
            h[nx/2]=0.;
            fft(h,1);
            for(int i=0;i<nx;i++)a[i*nv+j]=h[i].real();
        }
    }
    fflush(stdout);
}
int main(){
    for(int ref=1;ref<=2;ref++)for(int p:{1,4})for(int ramp:{0,100,600})
        solve(p,16*p*ref,768*ref,.5/ref,ramp);
}
