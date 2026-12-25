// SPDX-License-Identifier: Apache-2.0
// Linear momentum derivatives of four-layer propagation. No external libraries.
#include <array>
#include <iostream>
#include <iomanip>
#include <complex>
#include <stdexcept>
#include <cmath>
using namespace std;
using C=complex<double>;
const C I(0,1);
constexpr int N=16;
const double pi=acos(-1.),r=.5;
void require(bool v){if(!v) throw runtime_error("pulse check failed");}
struct Mat {
    C z[N][N]{};
    Mat& operator+=(const Mat& b){
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) z[i][j]+=b.z[i][j];
        return *this;
    }
};
Mat operator+(Mat a,const Mat& b){return a+=b;}
Mat operator*(C s,Mat a){for(auto& row:a.z)for(auto& v:row)v*=s;return a;}
Mat mul(const Mat& a,const Mat& b){
    Mat t;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(a.z[i][j]!=C{})
        for(int k=0;k<N;k++)t.z[i][k]+=a.z[i][j]*b.z[j][k];
    return t;
}
Mat comm(const Mat& h,const Mat& a){
    Mat t;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(h.z[i][j]!=C{})
        for(int k=0;k<N;k++){
            t.z[i][k]+=h.z[i][j]*a.z[j][k];
            t.z[k][j]-=a.z[k][i]*h.z[i][j];
        }
    return t;
}
double trace(const Mat& a,const Mat& b){
    C t=0.;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)t+=a.z[i][j]*b.z[j][i];
    require(abs(t.imag())<1.e-9);
    return t.real();
}
double norm2(const Mat& a){double t=0.;for(auto& row:a.z)for(C v:row)t+=norm(v);return t;}
struct State{Mat x,y,s;};
State operator+(const State& a,const State& b){return {a.x+b.x,a.y+b.y,a.s+b.s};}
State operator*(double h,const State& a){return {h*a.x,h*a.y,h*a.s};}
Mat X,Y,Z,B,J,H;
State initial;
void setup(){
    Mat P;
    for(int i=0;i<N;i++){
        double tau=(i&2)?-1:1,spin=(i&1)?-1:1;
        X.z[i^3][i]=1;
        Y.z[i^3][i]=I*spin;
        Z.z[i][i]=tau;
        B.z[i^1][i]=I*spin*tau;
        J.z[i^1][i]=I*spin;
        if(i+4<N){
            H.z[i][i+4]=H.z[i+4][i]=-.5*tau;
            H.z[i][(i+4)^2]=-.5*I*spin;
            H.z[(i+4)^2][i]=.5*I*spin;
        }
        if(i<4 || i>=12){
            P.z[i][i]=.5;
            P.z[i^2][i]=(i<4?-.5:.5)*I*tau*spin;
        }
    }
    require(norm2(mul(H,P))<1.e-20);
    require(norm2(mul(P,P)+(-1.)*P)<1.e-20);
    Mat S=mul(X,B);
    for(int s:{-1,1}){
        Mat proj=.5*(P+double(s)*mul(P,S));
        require(abs(trace(proj,proj)-2.)<1.e-12);
        double v=1+s*r;
        initial.x+=(1/(v*v))*mul(proj,X);
        initial.y+=(1/v)*mul(proj,Y);
    }
}
State rhs(double t,const State& a,bool x,double scale){
    double u=sin(t);
    Mat h=H+(1-cos(u))*Z;
    if(x)h+=(-r*sin(u))*J;
    Mat hx=X+(x?r*cos(u):r)*B;
    C coeff=-I*scale;
    return {coeff*comm(h,a.x),coeff*comm(h,a.y),
            coeff*(comm(h,a.s)+comm(hx,a.x)+comm(Y,a.y))};
}
double current(double t,const State& a,bool x){
    double u=sin(t);
    Mat m=(-sin(u))*Z;
    if(x)m+=(r*cos(u))*J;
    return (3*1.202056903159594/(16*pi))*(trace(m,a.s)+(x?r*sin(u)*trace(B,a.x):0.));
}
using Harm=array<C,3>;
Harm run(bool x,double scale,int n){
    State a=initial;
    Harm v{};
    double h=2*pi/n;
    for(int k=0;k<=4*n;k++){
        double t=k*h;
        double w=(k==0||k==4*n)?1:(k%2?4:2);
        double u=w*current(t,a,x)/(6*n);
        for(int j=0;j<3;j++)v[j]+=u*exp(-I*((2*j+1)*t));
        if(k==4*n)break;
        State b=rhs(t,a,x,scale);
        State c=rhs(t+h/2,a+(.5*h)*b,x,scale);
        State d=rhs(t+h/2,a+(.5*h)*c,x,scale);
        State e=rhs(t+h,a+h*d,x,scale);
        a=a+(h/6)*(b+2.*c+2.*d+e);
    }
    return v;
}
int main(){
    setup();
    cout<<fixed<<setprecision(8)<<"ratio harmonic abs_x abs_y y_over_x\n";
    for(double s:{0.,.005,.01,.015,.02,.03,.05}){
        auto x=run(true,s,256),y=run(false,s,256);
        auto lo=run(true,s,128),ly=run(false,s,128);
        for(int j=0;j<3;j++){
            require(abs(x[j]-lo[j])<2e-7 && abs(y[j]-ly[j])<2e-7);
            cout<<s<<" "<<(2*j+1)<<" "<<abs(x[j])<<" "<<abs(y[j])<<" "<<abs(y[j]/x[j])<<"\n";
        }
    }
}
