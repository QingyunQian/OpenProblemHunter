// Search for discharging coefficients only. Final checker does not use this solver.
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <set>
#include <map>
#include <algorithm>
#include <cmath>
using namespace std;
struct row{double b;int loc;map<string,double> q;};
int main(int argc,char**argv){
    vector<row> in;
    vector<string> names;map<string,int> ix;
    for(string s;getline(cin,s);){
        row r;istringstream t(s);t>>r.b>>r.loc;
        double v;string k;
        while(t>>k>>v){r.q[k]=v;if(!ix.count(k)){ix[k]=names.size();names.push_back(k);}}
        r.b+=r.loc>0?(argc>2?atof(argv[2]):.02):(r.loc==0?.001:.01);
        in.push_back(r);
    }
    double maxval=argc>1?atof(argv[1]):800;
    for(string k:names)for(double d:{-1.,1.})in.push_back({-maxval,0,{{k,d}}});
    int m=in.size(),n=names.size(),p=2*n+1;
    // dictionary z_basic = b + sum_j Aij z_j with all variables nonnegative
    vector<int> v(p),u(m);vector<vector<double>> A(m+1,vector<double>(p+1));
    for(int i=0;i<p;i++)v[i]=i;
    int low=0;
    for(int i=0;i<m;i++){
        u[i]=p+i;auto &r=in[i];
        A[i][0]=1;A[i][p]=-r.b;
        if(r.b>in[low].b)low=i;
        for(auto [k,d]:r.q){
            int j=1+2*ix[k];A[i][j]=d;A[i][j+1]=-d;
        }
    }
    A[m][0]=-1;
    auto pivot=[&](int q,int l){
        auto &b=A[q];double s=-1/b[l];b[l]=-1;
        for(double &x:b)x*=s;
        for(int i=0;i<=m;i++)if(i!=q){
            auto &w=A[i];double z=w[l];w[l]=0;
            if(abs(z)>1e-12)for(int j=0;j<=p;j++)w[j]+=z*b[j];
        }
        swap(u[q],v[l]);
    };
    pivot(low,0);
    int t=0;
    while(t++<4000){
        int l=-1;
        for(int j=0;j<p;j++)if(A[m][j]>1e-9 && (l<0 || A[m][j]>A[m][l]))l=j;
        if(l<0)break;
        int q=-1;double opt=1e100;
        for(int i=0;i<m;i++)if(A[i][l]<-1e-9){
            double x=-A[i][p]/A[i][l];
            if(x<opt-1e-10 || (abs(x-opt)<=1e-10 && u[i]<u[q])){q=i;opt=x;}
        }
        if(q<0){cerr<<"unbounded\n";return 1;}
        pivot(q,l);
    }
    cerr<<"variables "<<n<<" dictionary "<<t<<" optimum "<<A[m][p]<<"\n";
    vector<double>x(p+m,0);
    for(int i=0;i<m;i++)x[u[i]]=A[i][p];
    ofstream out("weights.txt");
    for(auto&[k,i]:ix)out<<k<<" "<<setprecision(16)<<x[2*i+1]-x[2*i+2]<<"\n";
    double violation=-1e20;
    for(auto&r:in){
        double d=r.b;for(auto&[k,z]:r.q)d-=z*(x[2*ix[k]+1]-x[2*ix[k]+2]);
        violation=max(violation,d);
    }
    cerr<<"maximum violation "<<violation<<"\n";
    vector<pair<double,int>> support;
    for(int j=0;j<p;j++)if(v[j]>=p && A[m][j]<-1e-8)support.emplace_back(-A[m][j],v[j]-p);
    sort(support.rbegin(),support.rend());
    for(auto [z,i]:support){
        auto &r=in[i];cout<<setprecision(6)<<z<<" "<<r.loc<<" "<<r.b;
        for(auto &[k,h]:r.q)cout<<" "<<k<<" "<<h;
        cout<<"\n";
    }
}
