// Independent sum-rule test for the spherical multiplication matrices.
#define main archived_main
#include "caoh_cc_solver.cpp"
#undef main
int main(){
    init_fact();
    int count=0;
    double sum_error=0,diag_error=0,transpose_error=0;
    for(int L=0;L<=16;L+=2)for(int m=-L;m<=L;++m){
        double s=0;
        double d=double(L*(L+1)-3*m*m)/((2*L-1)*(2*L+3));
        diag_error=std::max(diag_error,std::abs(angular_C2p_raw(L,m,L,m,0)-d));
        for(int p=-2;p<=2;++p)for(int l=0;l<=18;l+=2){
            int w=m-p;
            if(std::abs(w)>l)continue;
            double a=angular_C2p_raw(L,m,l,w,p);
            double b=angular_C2p_raw(l,w,L,m,-p);
            if(!std::isfinite(a)||!std::isfinite(b))return 2;
            s+=a*a;
            transpose_error=std::max(transpose_error,std::abs(a-((p%2)?-b:b)));
        }
        sum_error=std::max(sum_error,std::abs(s-1));
        ++count;
    }
    printf("%d rows sum err %.4g diagonal err %.4g transpose err %.4g\n",count,sum_error,diag_error,transpose_error);
    if(count!=153 || std::max({sum_error,diag_error,transpose_error})>1e-12)return 1;
    MonomerModel mon(true);
    for(int E:{35,65,600}){
        auto dm=mon.solve(E,0,4.5,2);
        int trace=0;
        for(int i=0;i<24;++i){
            int j=dm.ry_partner[i];
            if(dm.ry_partner[j]!=i||dm.ry_phase[j]*dm.ry_phase[i]!=1||dm.m2_exact[j]!=-dm.m2_exact[i])return 3;
            if(i==j) trace+=int(dm.ry_phase[i]);
        }
        printf("E=%d reflection trace %d incident 2m=%d\n",E,trace,dm.m2_exact[15]);
        if(trace!=0||dm.m2_exact[15]!=0)return 4;
    }
}
