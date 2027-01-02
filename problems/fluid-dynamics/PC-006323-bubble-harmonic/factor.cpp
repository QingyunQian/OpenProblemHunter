// SI units, low-inventory pulse scan. Fixed external pressure, radius and shape.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cassert>
using namespace std;
const double pi=acos(-1.),rho=998.,nu=1.0e-6,sig=.0728,cs=1482.,P0=101325.,pv=2330.,kt=1.380649e-23*293.15;
constexpr int maxN=16, base=6, per=9, countY=base+(maxN-1)*per;
using State=array<double,countY>;
struct Solver{
 double w,R0,Pa,kap,hc,pg0,frac;
 int n; bool noRT=false;
 double beta=.068,amp=1.,comb=0.,cph=0.,phaseMin=0.,maxReb=0.,mainQ=0.,Rpeak=0.,atR=0.,preQ=0.; int stage=0;
 double q=0.,maxR=0.,minR=1.,vmax=0.;
 double peak[maxN+1]{},detpeak=0.,raypeak=0.,at=0.;
 int lead=0;
 Solver(double rad,double field,double freq,double pol,int degree,double eps):
 w(2*pi*freq*1.e3),R0(rad*1.e-6),Pa(field*P0),kap(pol),hc(R0/8.86),pg0(P0-pv+2*sig/R0),frac(eps),n(degree){}
 void rhs(double t,const State &s,State &d,int top){
    double r=s[0],v=s[1],ma=v/cs,cut=r*r*r-hc*hc*hc;
    assert(cut>0.);
    double pg=pg0*pow((R0*R0*R0-hc*hc*hc)/cut,kap), c=cos(w*t);
    double dp=pg+pv-2*sig/r-4*nu*rho*v/r-P0+Pa*c;
    double dpdt=-3*kap*pg*r*r*v/cut+2*sig*v/(r*r)+4*nu*rho*v*v/(r*r)-w*Pa*sin(w*t);
    double acc=((1+ma)*dp/rho+r*dpdt/(rho*cs)-1.5*(1-ma/3)*v*v)/((1-ma)*r+4*nu/cs);
    d[0]=v;d[1]=acc;
    double x=r/R0,weight=x*x*x*w/(2*pi);
    d[2]=weight;d[3]=weight*c;d[4]=weight*(2*c*c-1);d[5]=weight*sin(2*w*t);
    if(top<2)return;
    double ar=acc/r,vr=v/r,st=sig/(rho*r*r*r),vs=2*nu/(r*r),bl=sqrt(nu/w)/r;
    for(int l=2;l<=top;l++){
       int j=base+per*(l-2);
       double b=(l-1)*(l+1)*(l+2),u=1/(1+2*min(bl,0.5/l));
       double damp=vs*(-b+l*(l+2)*(l+2)*u);
       double A=(l-1)*ar-b*st+vs*vr*(-b+l*(l-1)*(l+2)*u);
       if(noRT)A-=(l-1)*max(ar,0.);
       double B=3*vr+damp;
       // monodromy and deterministic shape response per unit harmonic amplitude
       for(int i=j;i<j+6;i+=2){
           d[i]=s[i+1];d[i+1]=A*s[i]-B*s[i+1];
       }
       if(l==2)d[j+5]+=10*Pa/rho*pow(w/cs,2)*(v/w*cos(2*w*t)-r*sin(2*w*t));
       // Three Cholesky entries are advanced outside RK.
       d[j+6]=d[j+7]=d[j+8]=0.;
    }
 }
 double strength(int l, double r){
    double bl=min(sqrt(nu/w)/r,.5/l);
    double d=2*nu/(r*r)*(-(l-1)*(l+1)*(l+2)+l*(l+2)*(l+2)/(1+2*bl));
    return d*kt*(l+1)/(rho*r*r*r);
 }
 void cycle(State &s,int top,bool record){
   int D=base+max(0,top-1)*per;
   fill(s.begin()+2,s.begin()+base,0.);
   for(int l=2;l<=top;l++){
      int j=base+per*(l-2);s[j]=s[j+3]=1.;s[j+1]=s[j+2]=0.;
   }
   State a,b,c,d,z,M=s;
   double end=2*pi/w;
   for(double t=0.;t<end;){
      for(int l=2;l<=top;l++){
         int j=base+per*(l-2);
         s[j]=s[j+3]=1.;s[j+1]=s[j+2]=0.;
      }
      rhs(t,s,a,top);
      double R=s[0],gap=R-hc;
      double rate=max({w*4,abs(s[1])/gap,sqrt(abs(a[1])/gap),sqrt(3*kap*pg0/(rho*R*R))*pow(R0/R,1.5*kap),
                         sqrt((top+2.)*(top+1.)*max(top-1,1)*sig/(rho*R*R*R)),
                         4.*(top+2)*(top+2)*nu/(R*R)});
      double dt=min(end-t,frac/rate);
      assert(dt>0 && isfinite(dt) && isfinite(s[1]));
      if(record){
         if(R>Rpeak){Rpeak=R;stage=1;preQ=0.;mainQ=0.;maxReb=0.;}
         if(R<minR){phaseMin=t/end; stage=2;}
         if(stage==2 && s[1]>0.)stage=3;
         if(stage==3 && s[1]<0.)stage=4;
         maxR=max(maxR,R);minR=min(minR,R);vmax=max(vmax,abs(s[1])/cs);
         double var=0.;
         for(int l=2;l<=top;l++){
           int j=base+per*(l-2);
           assert(isfinite(s[j+6]) && s[j+6]>=0.);
           double tmp=(2*l+1)*(s[j+6]*s[j+6])/(4*pi);
           var+=tmp;
           double u=sqrt(max(0.,tmp))/R;
           peak[l]=max(peak[l],u);
           if(u>raypeak){lead=l; raypeak=u;}
         }
         if(var>q*q*R*R){q=sqrt(var)/R;at=t/end;}
         detpeak=max(detpeak,abs(s[base+4])/R);
         double ratio=sqrt(max(0.,amp*amp*var+pow(beta*s[base+4],2)))/R;
         if(ratio>comb){comb=ratio;cph=t/end;atR=R*1.e6;}
         if(stage<4)mainQ=max(mainQ,ratio);
         if(stage==3)maxReb=max(maxReb,ratio);
         if(stage==2 && s[1]<0. && a[1]<0.)preQ=max(preQ,ratio);
      }
      for(int i=0;i<D;i++)z[i]=s[i]+.5*dt*a[i];
      rhs(t+.5*dt,z,b,top);
      for(int i=0;i<D;i++)z[i]=s[i]+.5*dt*b[i];
      rhs(t+.5*dt,z,c,top);
      for(int i=0;i<D;i++)z[i]=s[i]+dt*c[i];
      rhs(t+dt,z,d,top);
      for(int i=0;i<D;i++)s[i]+=dt/6*(a[i]+2*b[i]+2*c[i]+d[i]);
      for(int l=2;l<=top;l++){
         int j=base+per*(l-2);
         double u=s[j],v=s[j+2],p=s[j+1],q=s[j+3];
         for(int i=j;i<j+4;i+=2){
            double xx=M[i],yy=M[i+1];
            M[i]=u*xx+v*yy; M[i+1]=p*xx+q*yy;
         }
         // Symmetric half injections before and after deterministic transport.
         double x=s[j+6],y=s[j+7],zz=hypot(s[j+8],sqrt(dt*strength(l,R)));
         double r1=u*x+v*y,r2=v*zz,r3=p*x+q*y,r4=q*zz;
         double nx=hypot(r1,r2);
         assert(nx>0.);
         s[j+6]=nx;
         s[j+7]=(r1*r3+r2*r4)/nx;
         s[j+8]=hypot((r1*r4-r2*r3)/nx,sqrt(dt*strength(l,s[0])));
      }
      t+=dt;
   }
   for(int l=2;l<=top;l++){
       int j=base+per*(l-2);
       for(int i=j;i<j+4;i++)s[i]=M[i];
   }
 }
 void run(int burn,int warm){
    State s{};s[0]=R0;
    for(int i=0;i<burn;i++)cycle(s,1,false);
    for(int i=0;i<warm;i++)cycle(s,n,false);
    auto prev=s; cycle(s,n,true);
    double er=max(abs(s[0]-prev[0])/R0,abs(s[1]-prev[1])/(R0*w));
    double fl=0.;
    for(int l=2;l<=n;l++){
      int j=base+per*(l-2);
      double tr=s[j]+s[j+3],det=s[j]*s[j+3]-s[j+1]*s[j+2];
      double disc=tr*tr-4*det;
      fl=max(fl,disc>=0?.5*(abs(tr)+sqrt(disc)):sqrt(det));
    }
    printf("%.4f %.3f %d %.4g %.5g %.5g %.5g %.8g %.8g %.8g %.8g %.8g %.8g %.5g %.5g %.6g %d %.5g %.9g %.9g %.6g %.8g %.8g %.8g %.6g %.5g\n",
    Pa/P0,R0*1.e6,n,frac,er,maxR*1.e6,minR*1.e6,vmax,s[3]/s[2],s[4]/s[2],s[5]/s[2],fl,q,detpeak,at,raypeak,lead,peak[2],(s[3]-12*abs(beta*s[5]))/s[2],comb,cph,mainQ,maxReb,preQ,phaseMin,atR);
    fflush(stdout);
 }
};
int main(int argc,char **argv){
 if(argc!=14){puts("R0(um) f(kHz) kappa nmax step burn warm low high delta harmonic noise disablePositiveAcceleration");return 1;}
 int n=atoi(argv[4]);assert(n>=2 && n<=maxN);
 puts("P R0 n step orbit_error max_um min_um Mach I1 I2 J2 floquet RMS forced thermalPhase single lead quadrupole marg combined phase near rebound pre minimumPhase at_um");
 for(double p=atof(argv[8]);p<atof(argv[9])+1.e-8;p+=atof(argv[10]))
    {Solver task(atof(argv[1]),p,atof(argv[2]),atof(argv[3]),n,atof(argv[5]));task.beta=atof(argv[11]);task.amp=atof(argv[12]);task.noRT=atoi(argv[13]);task.run(atoi(argv[6]),atoi(argv[7]));}
}
