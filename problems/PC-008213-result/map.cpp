// One-excitation emitter and emitted-field Fisher information, C++17.
#include <complex>
#include <string>
#include <array>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace std;
using C=complex<double>;
const C i(0,1);
const double s=.30;
struct Vec {C a[2]{},b[2]{};};
struct Ker {C K[2][2]{},dK[2][2]{};};
struct Stats {double Fe,Fj,err;};
void require(bool cond){if(!cond)throw runtime_error("failed check");}
Stats run(double d,double J,double D,double H,int T,int n,bool same,double g=.025,bool emit_only=false){
 double h=double(T)/n,x[]={-d/2,d/2};
 vector<Vec> v(n+1);
 vector<Ker> E(n+1);
 for(int l=0;l<=n;l++){
    double t=l*h;
    C b=2*s*s+i*t/2.;
    C base=sqrt((2*s*s)/b)*exp(i*D*t-.5*s*s*g*g*t*t-i*g*g*t*t*t/24.);
    for(int a=0;a<2;++a)for(int c=0;c<2;++c)if(same||a==c){
        double dx=x[a]-x[c],z=(x[a]+x[c])/2.;
        E[l].K[a][c]=base*exp(-dx*dx/(4.*b)-i*g*t*z);
        E[l].dK[a][c]=E[l].K[a][c]*(-s*s*g*t*t-i*g*t*t*t/12.-i*z*t);
    }
 }
 double q=-J*J;
 auto solve=[&](C *r,C *sol){
    C A=1.+h/2.*(i*g*x[0]-h/2.*q*E[0].K[0][0]);
    C B=1.+h/2.*(i*g*x[1]-h/2.*q*E[0].K[1][1]);
    C off=-h/2.*(i*H+h/2.*q*E[0].K[0][1]);
    sol[0]=(B*r[0]-off*r[1])/(A*B-off*off);
    sol[1]=(A*r[1]-off*r[0])/(A*B-off*off);
 };
 Vec prev;
 for(int a=0;a<2;++a){
    v[0].a[a]=1/sqrt(2.);
    prev.a[a]=i*(H-g*x[a])*v[0].a[a];
    prev.b[a]=-i*x[a]*v[0].a[a];
 }
 for(int l=1;l<=n;++l){
    Vec z;
    for(int j=0;j<l;++j)for(int a=0;a<2;++a)for(int c=0;c<2;++c){
        const auto &k=E[l-j];
        double f=j==0?.5:1.;
        z.a[a]+=f*k.K[a][c]*v[j].a[c];
        z.b[a]+=f*(k.K[a][c]*v[j].b[c]+k.dK[a][c]*v[j].a[c]);
    }
    C r[2];
    for(int a=0;a<2;++a)r[a]=v[l-1].a[a]+h/2.*(prev.a[a]+h*q*z.a[a]);
    solve(r,v[l].a);
    for(int a=0;a<2;++a)r[a]=v[l-1].b[a]+h/2.*(prev.b[a]+h*q*z.b[a]-i*x[a]*v[l].a[a]);
    solve(r,v[l].b);
    for(int a=0;a<2;++a){
        prev.a[a]=2.*(v[l].a[a]-v[l-1].a[a])/h-prev.a[a];
        prev.b[a]=2.*(v[l].b[a]-v[l-1].b[a])/h-prev.b[a];
    }
 }
 double S=norm(v[n].a[0])+norm(v[n].a[1]);
 C z=conj(v[n].a[0])*v[n].b[0]+conj(v[n].a[1])*v[n].b[1];
 double Fe=4*real(z)*real(z)/(S*(1-S))+4*norm(v[n].a[0]*v[n].b[1]-v[n].a[1]*v[n].b[0])/S;
 if(emit_only){
    require(S>0 && S<1 && Fe>0);
    // Total emitter information, survival part and survival probability.
    return {Fe,4*real(z)*real(z)/(S*(1-S)),S};
 }
 double L=S,W=norm(v[n].b[0])+norm(v[n].b[1]);
 // Half-square integration. For each ordered ket and bra time integrate
 // the two affine momentum factors by complex Gaussian moments.
 for(int u=0;u<=n;++u)for(int w=u;w<=n;++w){
    double t=h*u,p=h*w;
    double f=J*J*h*h*((u==0||u==n)?.5:1.)*((w==0||w==n)?.5:1.);
    C var=1./(4*s*s+i*(p-t));
    C A=-2*s*s*t+i*t*t/2.,B=-2*s*s*p-i*p*p/2.;
    for(int a=0;a<2;++a)for(int c=0;c<2;++c)if(same||a==c){
        C k=f*E[w-u].K[a][c];
        C mu=-g*(p+t)/2.+i*(x[a]-x[c])*var;
        C a0=conj(v[n-u].a[a]),c0=v[n-w].a[c];
        C a1=conj(v[n-u].b[a])+a0*(A*mu-2*s*s*g*t*t+i*(t*x[a]+g*t*t*t/3.));
        C c1=v[n-w].b[c]+c0*(B*mu-2*s*s*g*p*p-i*(p*x[c]+g*p*p*p/3.));
        int twice=(w==u)?1:2;
        L+=twice*real(k*a0*c0);
        W+=twice*real(k*(a1*c1+a0*c0*A*B*var));
        z+=k*a0*c1;
        if(w!=u)z+=conj(k*a1*c0);
    }
 }
 double Fj=4*(W/L-norm(z/L));
 require(Fe>0 && Fj>0);
 return {Fe,Fj,abs(L-1)};
}
void response(double d,double J,double D,int T,double H,double g,int n){
 auto v=[&](int k,bool shared){return run(d,J,D,H,T,k,shared,g,true);};
 auto r=[&](int k){return v(k,true).Fe/v(k,false).Fe;};
 auto x=v(n,true),y=v(n,false);
 double lo=r(n/4),mid=r(n/2),hi=x.Fe/y.Fe;
 cout<<d<<","<<J<<","<<D<<","<<T<<","<<H<<","<<g<<","<<n<<","<<lo<<","<<mid<<","<<hi
     <<","<<x.Fe<<","<<x.Fj<<","<<x.err<<","<<y.Fe<<","<<y.Fj<<","<<y.err<<"\n";
}

int main(int argc,char**argv){
 if(argc==2 && string(argv[1])=="force"){
    cout<<fixed<<setprecision(10);
    cout<<"d,J,D,T,H,g,n,coarse,medium,ratio,Fshared,pop_shared,Sshared,Fcontrol,pop_control,Scontrol\n";
    // Matched reference slice, spacing 0.00025 including zero.
    for(double D:{1.,2.})for(int u=0;u<=160;u++)
        response(10.,.5,D,20,.001,u/4000.,1600);
    // Cross-section of the original parameter map at T=20 and finite hopping.
    for(double d:{4.,7.,10.,13.})for(double J:{.25,.36,.50,.65})
    for(double D:{.5,1.,1.5,2.})for(double g:{.0125,.025,.04})
        response(d,J,D,20,.001,g,800);
    return 0;
 }
 require(argc==1);
 cout<<fixed<<setprecision(6);
 cout<<"d,J,D,T,H,em_shared,em_control,em_ratio,joint_shared,joint_control,joint_ratio,delta_em,delta_joint,norm_defect\n";
 for(double d:{4.,7.,10.,13.})for(double j:{.25,.36,.50,.65})for(double D:{.5,1.,1.5,2.})
 for(int T:{15,20,25})for(double H:{.001,0.}){
    Stats A{},B{};
    double em=0,full=0,e=0,f=0;
    for(int m:{20,40}){
        A=run(d,j,D,H,T,T*m,true);B=run(d,j,D,H,T,T*m,false);
        double er=A.Fe/B.Fe,fr=A.Fj/B.Fj;
        e=abs(er-em);f=abs(fr-full);em=er;full=fr;
    }
    require(A.err<.002 && B.err<.002 && A.Fe<=1.01*A.Fj && B.Fe<=1.01*B.Fj);
    cout<<int(d)<<","<<j<<","<<D<<","<<T<<","<<H<<","<<A.Fe<<","<<B.Fe<<","<<em<<","<<A.Fj<<","<<B.Fj<<","<<full<<","<<e<<","<<f<<","<<max(A.err,B.err)<<"\n";
 }
}
