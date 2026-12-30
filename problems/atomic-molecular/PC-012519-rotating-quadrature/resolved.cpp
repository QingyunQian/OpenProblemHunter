// SPDX-License-Identifier: Apache-2.0
#include <cmath>
#include <complex>
#include <vector>
#include <iostream>
#include <iomanip>
using namespace std;
using C=complex<double>;
constexpr double pi=3.141592653589793, omega=.057;
struct Pulse { double Ax,Ay,Ex,Ey,Ix,Iy,I2; };
void run(double width,double F,double delta,int nt,int nr,int nphi,int nz){
    // Gaussian vector potential. Width specified for intensity in cycles.
    const double L=3.6*width*2*pi/omega;
    const double beta=2*log(2)/pow(2*pi*width,2);
    const double dt=2*L/nt;
    vector<Pulse> t;

    auto wave=[=](double x){return F/omega*exp(-beta*x*x)*polar(1.,x+delta);};
    C I=0;double I2=0;
    for(int j=0;j<nt;j++){
        double x=omega*(j*dt-L);
        C A=wave(x),B=wave(x+.5*omega*dt),D=wave(x+omega*dt);

        C E=-C(0,omega)*A+2*beta*x*omega*A;
        t.push_back({real(A),imag(A),real(E),imag(E),real(I),imag(I),I2});
        I+=dt/6*(A+4.*B+D); I2+=dt/6*(norm(A)+4*norm(B)+norm(D));
    }
    double dr=1.6/nr,dz=.12/nz,da=2*pi/nphi;
    vector<double> hist(nphi,0.);vector<C> bins(80);
    for(int i=0;i<nphi;i++){
        double a=da*i;
        for(int l=0;l<nr;l++){
            double r=.25+dr*(l+.5),px=r*cos(a),py=r*sin(a);
            for(int k=0;k<nz;k++){
                double pz=dz*(k+.5);
                double re=0,im=0,b=(1.+r*r+pz*pz)/2;
                for(int j=0;j<nt;j++){
                    const Pulse&v=t[j];double x=px+v.Ax,y=py+v.Ay;
                    double d=1.+x*x+y*y+pz*pz;
                    double w=(x*v.Ex+y*v.Ey)/(d*d*d);
                    double S=b*(dt*j)+px*v.Ix+py*v.Iy+v.I2/2;
                    re+=w*cos(S);im+=w*sin(S);
                }
                double dw=(re*re+im*im)*dt*dt*dr*r*2*dz*da;
                hist[i]+=dw;
                bins[l*80/nr]+=polar(dw,a);
            }
        }
    }
    double y=0,tot=0; C net=0;
    for(auto x:hist)y+=x;
    for(auto z:bins){net+=z;tot+=abs(z);}
    cout<<width<<" "<<nr<<" "<<abs(net)/y<<" "<<tot/y<<endl;
}
int main(){
    cout<<setprecision(10);
    for(double w:{1.,2.,3.,4.}){
        run(w,.055,0.,int(w*720),240,96,3);
        run(w,.055,0.,int(w*1080),400,128,4);
    }
}
