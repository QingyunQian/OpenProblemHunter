// SPDX-License-Identifier: Apache-2.0
// Continuous-time Randium. Tilt the Gaussian energies of occupied pairs.
// For each trial, save a reference curve or nine pairs of consecutive intervals.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
int main(int argc, char** argv) {
    const int L=stoi(argv[1]), first=stoi(argv[2]), nrep=stoi(argv[3]);
    const int n=L*L, unit=16, stop=32*unit;
    const double beta=.75;
    vector<array<int,4>> adj(n);
    for(int i=0; i<n; ++i) {
        int x=i%L,y=i/L;
        adj[i]={y*L+(x+1)%L,(i+L)%n,y*L+(x+L-1)%L,(i+n-L)%n};
    }
    vector<int> grid={0,1,4};
    vector<int> half={8,32,96};
    vector<bool> keep(stop+1);
    for(int s:grid) for(int h:half) for(int j=0;j<=2;j++) keep[s*unit+h*j]=true;
    for(int init : {75,35,65,85,115}) for(int trial=first;trial<first+nrep;trial++) {
        seed_seq ss{7412,L,init,trial};
        mt19937_64 gen(ss);
        normal_distribution<double> normal;
        uniform_real_distribution<double> unif;
        vector<double> I(n*n);
        for (int i=0;i<n;++i) for (int j=0;j<i;++j) I[i*n+j]=I[j*n+i]=normal(gen);
        for (int i=0;i<n;++i) for(int a=0;a<2;a++) {
            int j=adj[i][a];
            I[i*n+j]-=init*.01; I[j*n+i]=I[i*n+j];
        }
        vector<int> p(n);
        iota(p.begin(),p.end(),0);
        vector<vector<int>> snapshot(stop+1);
        auto overlap=[&](const vector<int>& a,const vector<int>& b){
            return inner_product(a.begin(),a.end(),b.begin(),0,plus<int>(),equal_to<int>());};
        poisson_distribution<int> draws(double(n)/unit);
        uniform_int_distribution<int> edge(0,2*n-1);
        cout << L << ' ' << init << ' ' << trial;
        for(int t=0;t<=stop;t++){
            if(t){
                int nr=draws(gen);
                for(int step=0;step<nr;step++){
                    int e=edge(gen), i=e/2, j=adj[i][e%2], a=p[i], b=p[j];
                    double d=0;
                    for(int k:adj[i]) if(k!=j) d+=I[b*n+p[k]]-I[a*n+p[k]];
                    for(int k:adj[j]) if(k!=i) d+=I[a*n+p[k]]-I[b*n+p[k]];
                    if(d<=0 || unif(gen)<exp(-beta*d)) swap(p[i],p[j]);
                }
            }
            if(keep[t]) snapshot[t]=p;
            if(init==75) cout<<' '<<overlap(snapshot[0],p);
        }
        if(init!=75) for(int s:grid) for(int h:half){
            auto& a=snapshot[unit*s];
            auto& b=snapshot[unit*s+h];
            auto& c=snapshot[unit*s+2*h];
            cout<<' '<<overlap(a,b)<<' '<<overlap(b,c)<<' '<<overlap(a,c);
        }
        cout<<'\n';
    }
}
