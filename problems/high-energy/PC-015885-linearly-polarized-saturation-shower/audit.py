from verify_all import CPP_SOURCE
import tempfile,subprocess
from pathlib import Path
source=CPP_SOURCE.split("int main()")[0]
source=source.replace('static bool run_bk_gaussian_check()', 'static bool run_bk_gaussian_check()')
source="static double bench[4][2],qs[4]; static bool fourth=false;\n"+source
source=source.replace("double rv = Hv / Gv;", """double rv = Hv / Gv;
            qs[int(eta/2)]=Qs;
            if(xq==0.3 || xq==1.0) bench[int(eta/2)][xq==1.0]=rv;""")
source=source.replace("kernel_ab(cfg.kmode, cos_dp, a_k, b_k);","kernel_ab(cfg.kmode, cos_dp, a_k, b_k); if(fourth){a_k=std::pow(cos_dp,4);b_k=1-a_k;}")
source+=r"""
int main(){
    if(!run_bk_gaussian_check())return 1;
    for(int p:{2,4})for(double g:{0.,2.,3.,3.5,4.,4.5}){
        fourth=(p==4);
        Config cfg; cfg.gamma_dep=g; cfg.eta_max=6.; cfg.neta=300;
        auto u=solve_pde(cfg);
        double score=0;
        std::cout<<std::fixed<<std::setprecision(5)<<"p "<<p<<" gamma "<<g;
        for(int j=1;j<=3;j++){
            for(int a=0;a<2;a++){
                double k=(a?1.:.3)*qs[j];
                double r=u.H_at(2*j,k)/u.N_at(2*j,k);
                std::cout<<" "<<r;
                score+=std::pow(r-bench[j][a],2);
            }
            std::cout<<" "<<u.H_at(2*j,20.)/u.N_at(2*j,20.);
        }
        std::cout<<" RMS "<<std::sqrt(score/6.)<<std::endl;
    }
}
"""
with tempfile.TemporaryDirectory() as d:
    f=str(Path(d)/"compare")
    subprocess.run(['g++','-std=c++17','-O3','-x','c++','-','-o',f],input=source,text=True,check=True)
    subprocess.run([f],check=True)
