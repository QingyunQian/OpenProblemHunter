from verify_all import CPP_SOURCE
import tempfile,subprocess
from pathlib import Path
source=CPP_SOURCE.split("int main()")[0]
source=source.replace('static bool run_bk_gaussian_check()', 'static bool run_bk_gaussian_check()')
source="static double bench[4][5],qs[4]; static bool fourth=false;\n"+source
source=source.replace("double rv = Hv / Gv;", """double rv = Hv / Gv;
            qs[int(eta/2)]=Qs;
            bench[int(eta/2)][xq==.3?0:xq==.6?1:xq==1.?2:xq==2.?3:4]=rv;""")
source=source.replace("kernel_ab(cfg.kmode, cos_dp, a_k, b_k);","kernel_ab(cfg.kmode, cos_dp, a_k, b_k); if(fourth){a_k=std::pow(cos_dp,4);b_k=1-a_k;}")
source+=r"""
int main(){
    run_bk_gaussian_check();
    for(int p:{2})for(double g:{4.}){
        fourth=(p==4);
        Config cfg; cfg.gamma_dep=g; cfg.eta_max=6.; cfg.neta=300;
        auto u=solve_pde(cfg);
        double score=0;
        std::cout<<std::fixed<<std::setprecision(5)<<"p "<<p<<" gamma "<<g;
        for(int j=1;j<=3;j++){
            for(int a=0;a<5;a++){
                double t[]={.3,.6,1.,2.,4.};double k=t[a]*qs[j];
                double r=u.H_at(2*j,k)/u.N_at(2*j,k);
                std::cout<<" "<<r<<"/"<<bench[j][a]<<"/"<<(r-bench[j][a]);
                score+=std::pow(r-bench[j][a],2);
            }
            std::cout<<" "<<u.H_at(2*j,20.)/u.N_at(2*j,20.);
        }
        std::cout<<" RMS "<<std::sqrt(score/15.)<<std::endl;
    }
}
"""
for nr in (240,360,480):
    print("nr",nr,flush=True)
    part=source.replace("int nr = 240;",f"int nr = {nr};")
    with tempfile.TemporaryDirectory() as d:
        f=str(Path(d)/"compare")
        subprocess.run(['g++','-std=c++17','-O3','-x','c++','-','-o',f],input=part,text=True,check=True)
        subprocess.run([f],check=True)
