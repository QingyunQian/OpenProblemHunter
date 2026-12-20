#include "angle.hpp"
int main(){
    long double a,b,c,d,e,f;
    while(scanf("%Lf%Lf%Lf%Lf%Lf%Lf",&a,&b,&c,&d,&e,&f)==6){
        auto m=tree5(a,b,d,e,c);
        printf("%.19Lf %.19Lf %.19Lf %.19Lf\n",m.a,m.c,m.b,(1-(m.a*cos(f)*cos(f)+m.b*sin(f)*sin(f)+m.c*sin(2*f)))/2);
    }
}
