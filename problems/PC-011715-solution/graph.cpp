// SPDX-License-Identifier: Apache-2.0
// Exact integer implementation of Sections 2.2-2.4 vs empirical Eq. (2.3).
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

int fast(int m,int n) {
    int k=(m-n-1)/2, l=0, s=0;
    while(n!=1 && k) {
        if (2*k+1<n) {
            s+=n/(2*k+1)*(l*k+(2*l+1)*k*k);
            n%=2*k+1;
        } else if (2*k+1>2*n) {
            s+=k/n*(2*l+1)*(n*n-n)/2;
            k%=n;
        } else {
            s+=((2*l+1)*(2*k*k+n*n-n-2*n*k+k)+k)/2;
            int h=2*k-n+1;
            k=n-k-1;
            n=h;
            ++l;
        }
    }
    return s;
}

struct DS {
    vector<int> p;
    int count;
    DS(int size):p(size),count(size-1) { iota(p.begin(),p.end(),0); }
    int find(int x) {
        while(p[x]!=x) { p[x]=p[p[x]]; x=p[x]; }
        return x;
    }
    void join(int x,int y) {
        x=find(x);y=find(y);
        if(x!=y) {p[x]=y;--count;}
    }
};

int graph(int m,int n) {
    // Sorted grid lines in units of pi/(m*n), endpoints type 0.
    int N=m+n-1;
    vector<int> axis(N+1), kind(N+1), sine(N);
    for(int i=1;i<m;++i) axis[i]=n*i;
    for(int j=1;j<n;++j) axis[m-1+j]=m*j;
    axis[N]=n*m;
    sort(axis.begin(),axis.end());
    for(int i=1;i<N;++i) kind[i]=(axis[i]%n==0)?1:2;
    for(int i=0;i<N;++i) if(kind[i]==1 && kind[i+1]==1) {
        int r=(axis[i]+axis[i+1])%(2*m);
        sine[i]=min(r,2*m-r);
    }
    vector<int> v((N+1)*(N+1),0);
    int id=0;
    for(int x=1;x<N;++x)
        for(int y=1;y<x;++y)
            if(kind[x]==kind[y]) v[x*(N+1)+y]=++id;
    DS g(id+1);
    for(int i=0;i<N;++i) for(int j=i%2;j<=i;j+=2) {
        int a=i*(N+1)+j;
        int u=v[a], w=v[a+N+1], z=v[a+1], h=v[a+N+2];
        int count=(u!=0)+(w!=0)+(z!=0)+(h!=0);
        if(count==4) {
            assert(sine[i]!=sine[j]);
            if(sine[j]<sine[i]) {g.join(u,w);g.join(z,h);}
            else {g.join(u,z);g.join(w,h);}
        } else if(count) {
            assert(count<=2);
            int last=0;
            for(int b:{u,w,z,h}) if(b) {
                if(last) g.join(b,last);
                last=b;
            }
            if(count==1) g.join(last,0);
        }
    }
    return g.count;
}
int main(int argc, char**argv) {
    int limit=argc>1 ? atoi(argv[1]) : 160;
    assert(limit>1 && limit<=790);
    long long count=0,s=0;
    for(int m=2;m<=limit;++m) for(int n=1;n<m && m*m+n*n<=limit*limit;++n)
        if((m+n)%2==1 && gcd(m,n)==1){
            int f=fast(m,n), g=graph(m,n);
            if(f!=g) {cerr<<"disagree "<<m<<" "<<n<<" "<<f<<" "<<g<<endl;return 1;}
            ++count;s+=g;
        }
    cout<<"graph = recursion through k "<<limit<<" on "<<count<<" primitive modes, sum "<<s<<endl;
}
