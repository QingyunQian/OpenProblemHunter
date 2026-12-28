#include <vector>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <cassert>
#include <random>
using namespace std;
int main(){
    int L,seed; double frac;
    while(cin>>L>>seed>>frac){
        int N=L*L;
        vector<double> g(N),s(N),h(N);
        for(auto& x:g)cin>>x;
        assert(abs(accumulate(g.begin(),g.end(),0.)+1)<1e-10);
        mt19937_64 r(seed);
        auto U=[&](){return generate_canonical<double,53>(r);};
        for(auto& x:h)x=.65+.7*U();
        double load=0,stress=0,drop=0,ab1=0,ab2=0,sg1=0,sg2=0,n=0,neg=0;
        while(load<32 || n<1500){
            double m=1e9;int k=-1;
            for(int i=0;i<N;i++)if(h[i]-s[i]<m){m=h[i]-s[i];k=i;}
            assert(m>0);
            for(auto& x:s)x+=m;
            load+=m;
            double ab=0,sg=0;
            int cnt=0;
            while(k>=0){
                double a=s[k]*frac/(-g[0]);ab+=abs(a);sg+=a;
                h[k]=.65+.7*U();int z=k/L,w=k%L;
                for(int i=0;i<L;i++){
                    int base=((i+L-z)%L)*L;
                    for(int j=0;j<w;j++)s[i*L+j]+=a*g[base+L+j-w];
                    for(int j=w;j<L;j++)s[i*L+j]+=a*g[base+j-w];
                }
                k=-1;int count=0;
                for(int i=0;i<N;i++)if(abs(s[i])>=h[i]){
                    ++count;if(U()*count<1.)k=i;
                }
                ++cnt;assert(cnt<200*N);
            }
            drop+=sg;
            if(load>=8){
                ab1+=ab;ab2+=ab*ab;sg1+=sg;sg2+=sg*sg;n++;neg+=sg<=0;
                stress+=accumulate(s.begin(),s.end(),0.)/N;
            }
        }
        assert(abs(load-drop/N-accumulate(s.begin(),s.end(),0.)/N)<1e-9);
        cout<<setprecision(12)<<n<<" "<<ab1<<" "<<ab2<<" "<<sg1<<" "<<sg2<<" "<<neg<<" "<<stress/n<<"\n";
    }
}
