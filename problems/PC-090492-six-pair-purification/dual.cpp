// SPDX-License-Identifier: Apache-2.0
// Independent supporting inequality. Fourier recursion, no hulls and no memoization.
// Pair h has bits h and h+n. Only the first two measurements are symmetry reduced.
#include <bits/stdc++.h>
using namespace std;
using I=int64_t;
constexpr I A=282550,B=207131;
int dot(int a,int b,int n){
    return __builtin_parity(((a>>n)&b)^((b>>n)&a));
}
// Pick any symplectic complement of checks in checks^perp, in reverse label order.
vector<int> section(vector<int> checks,int n){
    auto constraints=checks;
    int m=n-(int)checks.size();
    vector<int> e(m),f(m);
    for(int i=0;i<m;i++){
        for(int j=(1<<(2*n))-1;j;j--){
            bool ok=true;
            for(int s:constraints)if(dot(j,s,n)){ok=false;break;}
            if(!ok)continue;
            for(int h=j-1;h;--h){
                if(!dot(j,h,n))continue;
                bool good=true;
                for(int s:constraints)if(dot(h,s,n)){good=false;break;}
                if(good){e[i]=j;f[i]=h;break;}
            }
            if(e[i])break;
        }
        assert(e[i]&&f[i]);
        constraints.push_back(e[i]);constraints.push_back(f[i]);
    }
    vector<int> v(1<<(2*m));
    for(int x=0;x<(int)v.size();x++)for(int i=0;i<m;i++){
        if((x>>i)&1)v[x]^=e[i];
        if((x>>(m+i))&1)v[x]^=f[i];
    }
    return v;
}
template<int m> struct Split {
    static constexpr int L=1<<(2*m);
    int p[L][L/4],q[L][L/4];
    void init(){
        for(int a=1;a<L;++a){
            auto v=section({a},m);
            for(int j=0;j<L/4;j++)p[a][j]=v[j],q[a][j]=a^v[j];
        }
    }
};
Split<4> T4;
Split<3> T3;
Split<2> T2;
inline I leaf(I t,I x,I y,I z){
    I h=max(z+abs(x+y),-z+abs(x-y));
    return max<I>(0,A*(t+h)-4*B*t);
}
I last(const I* F){
    I best=0;
    for(int a=1;a<16;a++){
        auto p=T2.p[a],q=T2.q[a];
        I x=F[p[1]],y=F[p[2]],z=F[p[3]];
        I u=F[q[1]],v=F[q[2]],w=F[q[3]];
        I h=leaf(F[0]+F[a],x+u,y+v,z+w)
            +leaf(F[0]-F[a],x-u,y-v,z-w);
        best=max(best,h);
    }
    return best;
}
template<int m> I opt(const I* F,const Split<m>&tbl){
    constexpr int L=1<<(2*m);
    I best=0;
    for(int a=1;a<L;a++){
        I v[L/4],w[L/4];
        for(int j=0;j<L/4;j++){
            I f=F[tbl.p[a][j]],g=F[tbl.q[a][j]];
            v[j]=f+g;
            w[j]=f-g;
        }
        if constexpr(m==3) best=max(best,last(v)+last(w));
        else best=max(best,opt(v,T3)+opt(w,T3));
    }
    return best;
}
I initF(int x){
    I v=1;
    for(int i=0;i<6;i++)v*=((x>>i)&65)?26:30;
    return v;
}
struct Job{int w,a,b,sign;};
int main(){
    T4.init();T3.init();T2.init();
    vector<Job> jobs;
    for(int w=1;w<=6;w++){
        int a=((1<<w)-1)<<6;
        for(int x=0;x<=w;x+=2)for(int z=0;z<=w-x;z++)for(int t=0;t<=6-w;t++){
            int b=((1<<x)-1)|(((1<<z)-1)<<(x+6))|(((1<<t)-1)<<w);
            if(!b||b==a)continue;
            assert(!dot(a,b,6));
            for(int s:{1,-1})jobs.push_back({w,a,b,s});
        }
    }
    cout<<"jobs "<<jobs.size()<<" four-pair nodes "<<jobs.size()*2<<endl;
    vector<I> score(jobs.size());
    #pragma omp parallel for schedule(dynamic)
    for(int h=0;h<(int)jobs.size();h++){
        auto [w,a,b,s]=jobs[h];
        auto v=section({a,b},6);
        for(int r:{1,-1}){
            I F[256];
            for(int j=0;j<256;j++){
                int y=v[j];
                F[j]=initF(y)+s*initF(y^a)+r*initF(y^b)+s*r*initF(y^a^b);
            }
            score[h]+=opt(F,T4);
        }
    }
    I maximum=0;
    for(int w=1;w<=6;w++){
        I tot=0;
        cout<<"initial weight "<<w;
        for(int s:{1,-1}){
            I best=0;
            for(size_t i=0;i<jobs.size();i++)if(jobs[i].w==w&&jobs[i].sign==s)
               best=max(best,score[i]);
            assert(best%128==0);
            cout<<" "<<best/128;
            tot+=best;
        }
        cout<<" total "<<tot/128<<"\n";
        maximum=max(maximum,tot);
    }
    cout<<"certified supporting value "<<maximum/128<<endl;
    assert(maximum==128LL*49871888242176LL);
    cout<<"OK\n";
}
