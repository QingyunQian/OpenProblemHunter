// Uniform returns on a coupled-map torus. SPDX-License-Identifier: Apache-2.0
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <random>
#include <cstdlib>
#include <vector>
constexpr double tau=6.283185307179586;
double unit(double x){return x-std::floor(x);}
double wrap(double x){return x-std::nearbyint(x);}
int main(int argc,char** argv){
    if(argc!=6)return 1;
    double eps=std::atof(argv[1]),width=std::atof(argv[2]),pc=std::atof(argv[3]);
    int count=std::atoi(argv[4]),seed=std::atoi(argv[5]);
    std::mt19937_64 rng(seed);
    auto U=[&](){return (rng()>>11)*0x1.0p-53;};
    for(int i=0;i<count;i++){
        double q=U(),s=U(),p=.46+.08*U(),r=pc+width*(U()-.5),r0=r,p0=p;
        double Q=1,S=0,P=0,R=0,ft=0,range=0;
        int a=0,b=0,xhits=0,yhits=0,blocks=0,main=0,streak=0,largest=0;
        double sum=0,mn=r,mx=r;
        int gap=0,ymax=0,both=0,over=0,outer=0;
        for(int j=1;j<=100000;j++){
            q=unit(q+p);s=unit(s+r);
            Q+=P;S+=R;
            double h=tau*(q+s),kick=eps*std::sin(h)/tau;
            p+=1.75*std::sin(tau*q)/tau+kick;
            r+=kick;
            double z=eps*std::cos(h)*(Q+S);
            P+=1.75*std::cos(tau*q)*Q+z;R+=z;
            bool x=std::abs(wrap(p))>.46,y=std::abs(wrap(r-pc))<width*.5;
            if(x&&y)break;
            if(x){xhits++;if(!a)a=j;}
            if(y){yhits++;if(!b)b=j;}
            if(!y){gap++;ymax=std::max(gap,ymax);}else gap=0;
            range=std::max(range,std::abs(r-r0));
            sum+=p;mx=std::max(mx,r);mn=std::min(mn,r);
            if(j%50==0){
                double norm=std::sqrt(Q*Q+S*S+P*P+R*R);
                ft+=std::log(norm);
                Q/=norm;S/=norm;P/=norm;R/=norm;
                blocks++;
                if(std::abs(wrap(sum*.02))<.10){
                    main++;streak++;largest=std::max(largest,streak);
                }else streak=0;
                if(std::abs(wrap(sum*.02))>.4)outer++;
                if(gap>=50&&streak)both++;
                if(gap>=50)over++;
                sum=0;
            }
            if(j==200||j==1000||j==5000||j==25000||j==100000){
                std::printf("%d %d %d %d %d %d %.6g %.6g %.6g %d %d %.6g %.6g %d %d %d %d\n",
                    i,j,a,b,xhits,yhits,range,mx-mn,ft/j,main,largest,r0,p0,ymax,both,over,outer);
            }
        }
    }
}
