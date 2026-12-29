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
void run(double F,double delta,int nt,int nr,int nphi,int nz){
    // Carrier at omega, band-limited sinc^4 envelope with half bandwidth 0.95 omega.
    const double a=.95/4, L=(nt==2400?2:3)*pi/(a*omega);
    const double dt=2*L/nt;
    vector<Pulse> t;
    auto shape=[](double y){return fabs(y)<1e-10?1.:sin(y)/y;};
    auto wave=[=](double x){return F/omega*pow(shape(a*x),4)*polar(1.,x+delta);};
    C I=0;double I2=0;
    for(int j=0;j<nt;j++){
        double x=omega*(j*dt-L);
        C A=wave(x),B=wave(x+.5*omega*dt),D=wave(x+omega*dt);
        double y=a*x,ds=fabs(y)<1e-10?0.:a*(cos(y)-shape(y))/y;
        C E=-C(0,omega)*A-F*4*pow(shape(y),3)*ds*polar(1.,x+delta);
        t.push_back({real(A),imag(A),real(E),imag(E),real(I),imag(I),I2});
        I+=dt/6*(A+4.*B+D); I2+=dt/6*(norm(A)+4*norm(B)+norm(D));
    }
    double dr=1.6/nr,dz=.12/nz,da=2*pi/nphi;
    vector<double> hist(nphi,0.);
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
                hist[i]+=(re*re+im*im)*dt*dt*dr*r*2*dz*da;
            }
        }
    }
    cout<<nt<<" "<<F<<" "<<delta;
    for(auto x:hist)cout<<" "<<x;
    cout<<"\n"<<flush;
}
int main(){
    cout<<setprecision(16);
    for(int j=-5;j<=5;j++)run(.055*(1+.02*j),0.,2400,112,64,2);
    for(double d:{0.,.052,-.052}) run(.055,d,2400,112,64,2);
    for(double ratio:{.90,1.,1.10})run(.055*ratio,.021,4800,184,84,4);
}
