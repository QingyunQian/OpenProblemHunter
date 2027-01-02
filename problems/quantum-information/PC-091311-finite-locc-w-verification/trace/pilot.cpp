#include <bits/stdc++.h>
using namespace std;
int H,n,N; double u,v,beta;
struct P{
 double A=0,B=0,Q=0,D=0,E=0,F=0,G=0;
 P operator+(P z)const{return {A+z.A,B+z.B,Q+z.Q,D+z.D,E+z.E,F+z.F,G+z.G};}
 P operator-(P z)const{return {A-z.A,B-z.B,Q-z.Q,D-z.D,E-z.E,F-z.F,G-z.G};}
 P operator*(double a)const{return {a*A,a*B,a*Q,a*D,a*E,a*F,a*G};}
 P operator*(P z)const{return {A*z.A,A*z.B+B*z.A,A*z.Q+B*z.B+Q*z.A,A*z.D+D*z.A,A*z.E+D*z.D+E*z.A,A*z.F+D*z.E+E*z.D+F*z.A,G+z.G};}
 P scale(double a)const{return {A,a*B,a*a*Q,a*D,a*a*E,a*a*a*F,G};}
 double val()const{return A+u*Q-v*F;}
 void show()const{cerr<<setprecision(9)<<" A "<<A<<" B "<<B<<" Q "<<Q<<" D "<<D<<" E "<<E<<" F "<<F*3/sqrt(2.)<<" entry4 "<<G*6<<" sc "<<val()<<"\n";}
};
struct Block{
 double e1=0,e2=0,e3=0,e4=0,f1=0,f2=0,f3=0,f4=0;
 void add(double y){
 e4+=e3*y;e3+=e2*y;e2+=e1*y;e1+=y;y*=y;
 f4+=f3*y; f3+=f2*y;f2+=f1*y;f1+=y;
 }
 P p()const{return {1,e2,e4,f1,f2,f3,0};}
};
double a,step;
int maxk;
P rest[401][1300],slope[401][1300];
P takeoff(double x,int m,double k){
 double y=max(0.,k-m*a);
 Block b; b.add(sqrt(x)); double pr=1;
 P z;
 for(int j=1;j<=m;j++){
 double s=b.e1, t=s*s;
 Block l=b;l.add(-s);
 double k2=k-l.e2;
 int idx=ceil((k2-1)/step);
 int r=m-j;
 P fail;
 if(idx>maxk||r==0)fail.D=y+r*a;
 else{
 double factor=k2/(1+idx*step);
 fail=(rest[r][idx]+slope[r][idx]*y).scale(factor);
 fail.D+=(1-factor)*(y+r*a);
 }
 z=z+l.p()*fail*(pr*a/(t+a));
 b.add(a/s); pr*=t/(t+a);
 }
 double t=b.e1*b.e1;
 b.add(y/b.e1);
 z=z+b.p()*(pr*t/(t+y));return z;
}
void setup(){
 a=1./H;maxk=round(2./step);
 for(int i=maxk;i>=0;i--){
 double k=1+i*step;
 rest[0][i]={};slope[0][i]={0,0,0,1,0,0,0};
 for(int m=1;m<=H;m++){
 rest[m][i]=rest[m-1][i]+slope[m-1][i]*a;
 slope[m][i]=(takeoff(a,m-1,k)-rest[m][i])*(1./(k-(m-1)*a));
 }
 }
}
const int MAX=510;
P table[MAX][MAX];
P choose(P x,P y){return x.val()>y.val()?x:y;}
vector<P> all;
void solve(int to,int rounds=2){
 for(int i=0;i<=N;i++)for(int j=0;j<=N;j++)table[i][j]={};
 all.clear();
 for(int m=0;m<=to;m++){
 if(m)for(int i=0;i<=N;i++){
 P old=table[i][0];
 for(int j=1;j<=N;j++)table[i][0]=choose(table[i][0],old+(table[i][j]-old)*(1./j));
 }
 for(int i=0;i<=N;i++)table[0][i]=table[i][0];
 if(m<=H){
 int j=H-m;
 for(int i=0;i<=N;i++){
 P z=i?takeoff(i*a,m,1):rest[m][0]+slope[m][0]*(j*a);
 Block b;for(int q=0;q<m;q++)b.add(sqrt(a));b.add(sqrt(i*a));b.add(sqrt(j*a));z.G=b.f4;
 table[i][j]=table[j][i]=choose(table[i][j],z);
 }}
 for(int w=0;w<rounds;w++){
 for(int i=0;i<=N;i++){
 int h[MAX],r=0;
 P* row=table[i];
 for(int j=0;j<=N;j++){
 if(j)row[j]=choose(row[j],row[j-1]);
 while(r>=2){
 int l=h[r-2],c=h[r-1];
 if((j-l)*(row[c].val()-row[l].val())>=(c-l)*(row[j].val()-row[l].val()))break;
 r--;
 }
 h[r++]=j;
 }
 for(int b=1;b<r;b++){
 int l=h[b-1],c=h[b];
 for(int j=l+1;j<c;j++)row[j]=row[l]+(row[c]-row[l])*((j-l)/(double)(c-l));
 }
 }
 for(int i=0;i<=N;i++)for(int j=0;j<i;j++)table[i][j]=table[j][i]=choose(table[i][j],table[j][i]);
 }
 all.push_back(table[0][0]);
 }
}
void output(int n){
 double rate=n?H/sqrt(n*(n-1.)/2):0;
 if(rate>1)return;
 P avg;double sum=0.;
 for(int i=0;i<(int)all.size()&&(!n||i<=n);i++){
 double p=!n?exp(-sqrt(2.)*H+i*log(sqrt(2.)*H)-lgamma(i+1)):rate==1?(i==n):exp(lgamma(n+1)-lgamma(i+1)-lgamma(n-i+1)+i*log(rate)+(n-i)*log1p(-rate));
 sum+=p;avg=avg+all[i]*p;
 }
 cerr<<" n "<<n<<" mass "<<sum<<" ";avg.show();
}
int main(int argc,char**argv){
 H=atoi(argv[1]);u=atof(argv[2]);v=atof(argv[3]);step=atof(argv[4]);N=2*H;
 setup();cerr<<"Rest ";rest[H][0].show();for(int i=1;i<=4;i++){cerr<<"L "<<i*.12<<" ";takeoff(.12*i,H,1.).show();}
 solve(2*H+16);cerr<<"Fixed "<<int(ceil(H*sqrt(2.)))<<" "; all[ceil(H*sqrt(2.))].show();
 output(ceil(H*sqrt(2.)+.5));output(H*2);output(0);
}
