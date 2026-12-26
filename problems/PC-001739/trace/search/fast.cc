#include <bits/stdc++.h>
using namespace std;
using D=vector<double>;using I=vector<int>;
int M,N,n,n3,L; double vis,eta,ic;
vector<int> rid,sg,sz,per;
vector<double> wt,target,normal;
vector<float> field;
mt19937 rnd;
int off(int i,int j,int k){return (i*n+j)*n+k;}
int wrap(int i,int sign,int shift,int&f){
 if(i<=1)return i;
 int r=(i-2)/M,j=(i-2)%M;
 int k=(sign*j+shift+(sign-1)/2*(r%2)+2*M)%M;
 if(r==N-1&&k>=M/2)k-=M/2,f=-f;
 return 2+r*M+k;
}
double xy[165][3];
struct Cell{int i,j,k,r,dup;};
vector<Cell> sortedCells;
void setup(string dir){
 n=2+(N-1)*M+M/2;n3=n*n*n;field.resize(n3);rid.assign(n3,-1);sg.resize(n3);
 ifstream ang(dir);xy[1][2]=1;
 for(int i=0;i<N;i++){double a;ang>>a;assert(ang);for(int j=0;j<(i==N-1?M/2:M);j++){
 int k=2+i*M+j;double u=M_PI*(2*j+i%2)/M;xy[k][0]=sin(a)*cos(u);xy[k][1]=sin(a)*sin(u);xy[k][2]=cos(a);}}
 L=0;
 for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++){
 int p=off(i,j,k);
 if(!p) {rid[0]=0;sg[0]=0;continue;}
 if(rid[p]<0){
   int cnt=0;bool kill=false;vector<int> temp;
   for(int s:{-1,1})for(int d=0;d<M;d++){
      int f=1;array<int,3> a={wrap(i,s,d,f),wrap(j,s,d,f),wrap(k,s,d,f)};sort(a.begin(),a.end());
      do{int z=off(a[0],a[1],a[2]);if(rid[z]<0){temp.push_back(z);rid[z]=L;sg[z]=f;cnt++;}
        else if(sg[z]!=f)kill=true;
      }while(next_permutation(a.begin(),a.end()));
   }
   if(kill){for(int a:temp){rid[a]=0;sg[a]=0;}continue;}
   sz.push_back(cnt);
   auto h=[](int a,int b){return xy[a][0]*xy[b][0]+xy[a][1]*xy[b][1];};
   auto z=[](int a){return xy[a][2];};
   double q=!j?eta*eta*z(k)/3:(!i?eta*(2*h(j,k)-z(j)*z(k))/3:-z(i)*z(j)*z(k)+2./3*(z(i)*h(j,k)+z(j)*h(i,k)+z(k)*h(i,j)));
   double a=!j?ic*ic:(!i?ic:1.);
   normal.push_back(a*sqrt(cnt));target.push_back(vis*q*normal.back());wt.push_back(a/sqrt(cnt));L++;
 }
 if(sg[p])sortedCells.push_back({i,j,k,rid[p],sg[p]*(i==k?1:(i==j||j==k?3:6))});
 }
 cerr<<n<<" coordinates "<<L<<" cells "<<sortedCells.size()<<" v="<<vis<<" eta="<<eta<<" effective "<<vis*pow(eta,3)<<" seed="<<rnd()<<endl;
}
struct Strategy{int a[3][168];};
D col(const Strategy&t){
 D v(L,0);
 for(auto c:sortedCells){
 int i=c.i,j=c.j,k=c.k;
 auto a=t.a[0],b=t.a[1],d=t.a[2];
 v[c.r]+=c.dup*(a[i]*(b[j]*d[k]+b[k]*d[j])+a[j]*(b[i]*d[k]+b[k]*d[i])+a[k]*(b[i]*d[j]+b[j]*d[i]));
 }
 for(int i=0;i<L;i++)v[i]=v[i]*wt[i]/6-target[i];return v;
}
double dot(const D&a,const D&b){
 double s=0;
 #pragma omp simd reduction(+:s)
 for(int i=0;i<(int)a.size();i++)s+=a[i]*b[i];return s;
}
void setfield(const D&grad){
 D e(L);for(int i=0;i<L;i++)e[i]=-grad[i]*wt[i];
 for(int i=0;i<n3;i++)field[i]=sg[i]*e[rid[i]];
}
Strategy oracle(int restarts){
 Strategy best;double vb=-1e100;
 for(int t=0;t<restarts;t++){
 Strategy p;for(int j=0;j<3;j++){p.a[j][0]=1;for(int i=1;i<n;i++)p.a[j][i]=rnd()&1?1:-1;}
 double v=0;int still=0;
 alignas(64) float ab[168*168];
 for(int s=0;s<32;s++){
 auto a=p.a[s%3],b=p.a[(s+1)%3],c=p.a[(s+2)%3];
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)ab[i*n+j]=float(b[i]*c[j]);
 v=0;bool change=false;
 for(int i=0;i<n;i++){
  int n2=n*n;auto ff=field.data()+i*n2;float tot=0;
  #pragma omp simd reduction(+:tot)
  for(int j=0;j<n2;j++)tot+=ab[j]*ff[j];
  int z=i==0?1:(tot>0?1:-1); v+=z*tot;
  if(a[i]!=z)change=true;a[i]=z;
 }
 if(!change){if(++still>=3)break;}else still=0;
 }
 if(v>vb)vb=v,best=p;
 }
 return best;
}
int main(int argc,char**argv){
 if(argc<11)return 2;
 string name=argv[1];M=atoi(argv[2]);N=atoi(argv[3]);vis=atof(argv[4]);eta=atof(argv[5]);ic=atof(argv[6]);rnd.seed(atoi(argv[7]));int amount=atoi(argv[8]),nr=atoi(argv[9]);double reg=atof(argv[10]);
 setup("r"+to_string(M)+"x"+to_string(N));
 auto start=chrono::steady_clock::now();
 vector<Strategy> S;vector<D>A,H; D w;
 int m=0;
 auto total=[&](){
 D e(L);double mass=accumulate(w.begin(),w.end(),0.);
 for(int j=0;j<m;j++){double h=w[j]/mass;for(int i=0;i<L;i++)e[i]+=h*A[j][i];}
 if(!m){e=target;for(auto &x:e)x=-x;}
 return e;};
 auto save=[&](int it,const D&e){
 ofstream file(name+".tmp");file<<setprecision(17);
 double mass=accumulate(w.begin(),w.end(),0.);
 for(int i=0;i<m;i++){file<<w[i]/mass<<" ";
 for(int j=0;j<3;++j)for(int p=1;p<n;p++)file<<(S[i].a[j][p]>0?'1':'0');
 file<<"\n";}file.close();rename((name+".tmp").c_str(),(name+".txt").c_str());
 cout<<it<<" live "<<m<<" err "<<setprecision(10)<<sqrt(dot(e,e))<<" mass "<<mass<<" time "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;};
 auto axpy=[](double* __restrict__ y,const double* __restrict__ x,double a,int d){
   for(int j=0;j<d;++j)y[j]+=a*x[j];};
 D best;
 auto add=[&](Strategy s){
  auto v=col(s);int i=0;
  D b(m),u(m+1),x=w;
  for(i=0;i<m;i++)b[i]=dot(A[i],v)+1;
  for(i=0;i<m;i++)u[i]=dot(H[i],b);
  double d=1+reg+dot(v,v)-dot(b,u);
  if(d<1e-7)return false;
  double gain=1-dot(b,x);
  if(gain<-1e-7)return false;
  u[m]=-1;
  for(i=0;i<m;i++){
   H[i].push_back(0);
   axpy(H[i].data(),u.data(),u[i]/d,m+1);
  }
  H.emplace_back(m+1,0);axpy(H.back().data(),u.data(),-1/d,m+1);
  w.push_back(0);x.push_back(0);axpy(x.data(),u.data(),-gain/d,m+1);
  A.emplace_back(move(v));S.push_back(s);++m;
  while(1){
   int out=-1;double r=1;
   for(i=0;i<m;i++)if(x[i]<-1e-16){double j=w[i]/(w[i]-x[i]);if(j<r)r=j,out=i;}
   if(out<0)break;
   for(i=0;i<m;i++)w[i]+=r*(x[i]-w[i]);
   --m;
   if(out!=m){
    swap(S[out],S[m]);swap(A[out],A[m]);swap(x[out],x[m]);swap(w[out],w[m]);swap(H[out],H[m]);
    for(i=0;i<=m;i++)swap(H[i][out],H[i][m]);
   }
   double den=H[m][m];auto p=H[m].data();
   axpy(x.data(),p,-x[m]/den,m);
   for(i=0;i<m;i++){axpy(H[i].data(),p,-p[i]/den,m);H[i].pop_back();}
   H.pop_back();A.pop_back();S.pop_back();w.pop_back();x.pop_back();
  }
  w=x;
  return true;
 };
 if(argc>11){
 ifstream fi(argv[11]);double weight;string b;
 while(fi>>weight>>b){assert((int)b.size()==3*(n-1));Strategy p;int lo=0;
 for(int j=0;j<3;j++){p.a[j][0]=1;for(int i=1;i<n;i++)p.a[j][i]=b[lo++]=='1'?1:-1;}
 add(p);}
 save(0,total());
 }
 int fails=0;
 for(int t=0;t<amount;t++){
 D e=total();
 if(dot(e,e)<2.0e-9)break;
 setfield(e);
 if(add(oracle(nr+min(16,fails*2))))fails=0;else fails++;
 if(fails>50){cerr<<"stall"<<endl;break;}
 if(t%100==99||t==4||t==24)save(t+1,total());
 }
 save(amount,total());
}
