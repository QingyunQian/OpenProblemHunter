#define main archived_main
#include "caoh_cc_solver.cpp"
#undef main
int main(int argc,char **argv){
    init_fact();
    if(argc!=4) return 1;
    int L=std::atoi(argv[1]), M=std::atoi(argv[2]), E=std::atoi(argv[3]);
    if(L<2||L>18||L%2||M<0||M>L||(E!=35&&E!=65&&E!=600))return 2;
    MonomerModel mon(true);
    ScatterConfig c;
    c.E_vcm=E;c.ML_cut=c.Lmax=L;c.dlnr=.05;
    c.target_Mtot=M;c.use_ry_sym=(M==0);c.target_ry=1;
    auto dm=mon.solve(E,0,4.5,2);
    if(dm.m2_exact[15]!=0)std::abort();
    auto r=run_block(mon,c);
    if(r.Ninc!=(L-M)/2+1 || !std::isfinite(r.k_qu)) return 3;
    printf("%d %d %d %d %d %d %.14e %.14e %.14e",L,E,M,r.Nch,r.Nsec,r.Ninc,r.k_qu,r.k_inel,r.k_SR);
    for(int l=0;l<=L;l+=2)printf(" %.14e",r.k_qu_by_L[l]);
    puts("");
}
