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
 string name=argv[1];M=atoi(argv[2]);N=atoi(argv[3]);vis=atof(argv[4]);eta=atof(argv[5]);ic=atof(argv[6]);rnd.seed(atoi(argv[7]));int amount=atoi(argv[8]),nr=atoi(argv[9]),corr=atoi(argv[10]);
 setup("r"+to_string(M)+"x"+to_string(N));
 auto start=chrono::steady_clock::now();
 vector<Strategy> strats;vector<D> A,G;D w,g;
 auto total=[&](){
 D e(L);for(int j=0;j<(int)A.size();j++)if(w[j]>0)for(int i=0;i<L;i++)e[i]+=w[j]*A[j][i];
 return e;};
 auto add=[&](const Strategy&p,double x){
 auto v=col(p);int t=A.size(); D row(t+1);
 for(int j=0;j<t;j++)G[j].push_back(row[j]=dot(A[j],v));
 row[t]=dot(v,v);g.push_back(inner_product(w.begin(),w.end(),row.begin(),0.0));w.push_back(x);
 A.push_back(move(v));G.push_back(move(row));strats.push_back(p);};
 auto refresh=[&](){auto e=total();for(int i=0;i<(int)w.size();i++)g[i]=dot(A[i],e);return e;};
 auto correct=[&](int how){
 int t=A.size();auto ptr=w.data();auto gr=g.data();
 for(int rnd=0;rnd<how;rnd++){
 int j=0,k=-1;double lo=gr[0],hi=-1e300;
 for(int i=0;i<t;i++){if(gr[i]<lo)lo=gr[i],j=i;if(ptr[i]>0 && gr[i]>hi)hi=gr[i],k=i;}
 if(hi-lo<1e-16 || k==j || k<0)break;
 double len=G[j][j]+G[k][k]-2*G[j][k];if(len<1.e-14)break;
 double step=min(w[k],(hi-lo)/len);w[j]+=step;w[k]-=step;
 auto gj=G[j].data(),gk=G[k].data();
 for(int i=0;i<t;i++)gr[i]+=step*(gj[i]-gk[i]);
 }
 };
 auto save=[&](int it,D e){
 int live=0;ofstream file(name+".tmp");file<<setprecision(17);
 for(int i=0;i<(int)w.size();i++)if(w[i]>0){live++;file<<w[i]<<" ";
 for(int j=0;j<3;++j)for(int p=1;p<n;p++)file<<(strats[i].a[j][p]>0?'1':'0');
 file<<"\n";}file.close();rename((name+".tmp").c_str(),(name+".txt").c_str());
 cout<<it<<" live "<<live<<" err "<<setprecision(10)<<sqrt(dot(e,e))<<" grad "<<*min_element(g.begin(),g.end())<<" time "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;};
 if(argc>11){
 ifstream fi(argv[11]);double wgt;string b;
 while(fi>>wgt>>b){assert((int)b.size()==3*(n-1));Strategy p;int lo=0;
 for(int j=0;j<3;j++){p.a[j][0]=1;for(int i=1;i<n;i++)p.a[j][i]=b[lo++]=='1'?1:-1;}
 add(p,wgt);}
 assert(w.size()>0);refresh();correct(2000);
 }
 for(int t=0;t<amount;t++){
 D e=total();if(!w.size())e=target,for_each(e.begin(),e.end(),[](double&x){x=-x;});
 if(dot(e,e)<1e-10)break;
 setfield(e);auto p=oracle(nr);
 bool first=w.empty();add(p,first?1:0);
 if(first)g[0]=G[0][0];
 correct(corr);
 if(t%100==99||t==4||t==24)save(t+1,refresh());
 }
 for(int j=0;j<3;j++){refresh();correct(20000);save(amount+j+1,refresh());}
}
