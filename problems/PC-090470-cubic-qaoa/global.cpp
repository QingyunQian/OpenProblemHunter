#include "angle.hpp"
#include "weights.hpp"
#include <ctime>
#include <limits>
#include <memory>
#include <omp.h>
using L=long double;
using M=Mat<L>;
using V=array<L,5>;
static_assert(numeric_limits<L>::digits>=64);
constexpr int cells[5]={4,10,11,5,4};
constexpr L target[5]={.4218611331L,.7984024732L,1.2179004148L,.9191354374L,.9369806192L};
constexpr L radius=.00026L;
constexpr int stages=14;
struct Box{V start,w;};
uint64_t counts[stages],tests[stages],fails[stages],unsolved,hit;
L minGap[stages],errors[stages];
CS<L> trig(L x){
    L y=-x*x, c=1,s=1;
    for(int j=14;j>0;j--){
        c=1+y*c/((2*j-1)*(2*j));
        s=1+y*s/((2*j+1)*(2*j));
    }
    return {c,x*s};
}
template<int N> constexpr int size5=N*N*N*N*N;
template<int N> using Data=array<M,size5<N>>;
template<int N> void sample(Box b,Data<N>& a){
    using W=Weights<N>;
    CS<L> t[5][N];
    for(int i=0;i<5;i++)for(int j=0;j<N;j++)t[i][j]=trig(b.start[i]+b.w[i]*W::nodes[j]);
    M* dst=a.data();
    for(auto g:t[0])for(auto h:t[1])for(auto u:t[2]){
        Outer<L> o(g,h,u);
        for(auto v:t[3]){
            Outer<L>::Inner f(o,v);
            for(auto k:t[4])*dst++=f(k);
        }
    }
}
template<int N> void transform(Data<N>& a){
    for(int d=1;d<size5<N>;d*=N)for(int i=0;i<size5<N>;i+=d*N)for(int j=i;j<i+d;j++){
        M val[N];
        for(int l=0;l<N;l++){
            M z={};
            for(int m=0;m<N;m++)z=z+a[j+m*d]*Weights<N>::mat[l][m];
            val[l]=z;
        }
        for(int l=0;l<N;l++)a[j+l*d]=val[l];
    }
}
template<int N> L error(Box b){
    using W=Weights<N>;
    L degree[]={W::d1,13,14,6,5};
    L e=1,pad=2e-12L;
    for(int j=0;j<5;j++){
        L x=b.w[j]*degree[j],q=W::err;
        for(int i=0;i<N;i++)q*=x;
        e*=1+q;
        pad*=W::norm;
    }
    return (e-1)*1.00001L+pad+1e-14L;
}
inline bool excludes(M m,L e){
    L a=m.a+.584796857526L-e,b=m.b+.584796857526L-e;
    return a>0 && b>0 && a*b>m.c*m.c+1e-16L;
}
template<int N> void split(const Data<N>& a,int d,Data<N>& left,Data<N>& right){
    for(int i=0;i<size5<N>;i+=d*N)for(int j=i;j<i+d;j++){
        M x[N];
        for(int k=0;k<N;k++)x[k]=a[j+k*d];
        for(int k=0;k<N;k++){
            left[j+k*d]=x[0];
            right[j+(N-1-k)*d]=x[N-1-k];
            for(int l=0;l<N-k-1;l++)x[l]=(x[l]+x[l+1])*.5L;
        }
    }
}
void certify(Box b,int stage);
template<int N> void prune(const Data<N>& a,Box b,int stage,int k,int d,L e){
    #pragma omp atomic
    tests[stage]++;
    bool pass=true;
    for(auto m:a)if(!excludes(m,e)){pass=false;break;}
    if(pass)return;
    if(k==5){
        #pragma omp atomic
        fails[stage]++;
        certify(b,stage+1);return;
    }
    unique_ptr<Data<N>> left(new Data<N>), right(new Data<N>);
    split<N>(a,d,*left,*right);
    b.w[k]/=2;
    prune<N>(*left,b,stage,k+1,d/N,e);
    b.start[k]+=b.w[k];
    prune<N>(*right,b,stage,k+1,d/N,e);
}
template<int N> void run(Box b,int stage){
    unique_ptr<Data<N>> a(new Data<N>);
    sample<N>(b,*a);
    transform<N>(*a);
    L e=error<N>(b);
    #pragma omp critical
    errors[stage]=e;
    prune<N>(*a,b,stage,0,N*N*N*N,e);
}
void certify(Box b,int stage){
    L r=0;
    for(int j=0;j<5;j++){
        auto s=b.start[j]-target[j];
        r+=max(s*s,(s+b.w[j])*(s+b.w[j]));
    }
    if(r<radius*radius){
        #pragma omp atomic
        hit++;
        return;
    }
    if(stage>=stages){
        #pragma omp critical
        {
            if(unsolved<10){
                printf("outside");
                for(int j=0;j<5;j++)printf(" %.10Lf",b.start[j]);
                printf(" max radius %.10Lf\n",sqrtl(r));fflush(stdout);
            }
            unsolved++;
        }
        return;
    }
    #pragma omp atomic
    counts[stage]++;
    if(stage<=1)run<6>(b,stage);
    else if(stage<=4)run<5>(b,stage);
    else if(stage<=10)run<4>(b,stage);
    else run<3>(b,stage);
}
int main(int argc,char**argv){
    int begin=argc>1?atoi(argv[1]):0,end=argc>2?atoi(argv[2]):100000000;
    int nc=1;
    for(int x:cells)nc*=x;
    end=min(end,nc);
    double t=omp_get_wtime();
    int done=0;
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=begin;i<end;i++){
        Box b;
        int z=i;
        for(int k=0;k<5;k++){
            L a=1.570796326794897L;
            b.w[k]=(k==0?a:2*a)/cells[k];
            b.start[k]=(k==0?0:-a)+b.w[k]*(z%cells[k]);
            z/=cells[k];
        }
        certify(b,0);
        #pragma omp critical
        {
            done++;
            if(done%500==0){printf("%d/%d time %.2f\n",done,end-begin,omp_get_wtime()-t);fflush(stdout);}
        }
    }
    for(int k=0;k<stages;k++)printf("depth %d samples %lu tests %lu refine %lu err %.6Le\n",k,counts[k],tests[k],fails[k],errors[k]);
    printf("cells [%d,%d) of %d within neighborhood %lu unresolved %lu seconds %.3f\n",begin,end,nc,hit,unsolved,omp_get_wtime()-t);
    return unsolved?1:0;
}
