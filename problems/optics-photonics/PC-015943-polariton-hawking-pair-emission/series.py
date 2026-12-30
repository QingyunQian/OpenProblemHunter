from verify_all import CPP_SOURCE
import tempfile,subprocess,pathlib,os
cpp=CPP_SOURCE.split("int main() {")[0]+r"""
int main() {
 const double alpha=.7956;
 SimSpec spec={"strong",1,0,.5,std::sqrt(1.+alpha)-.001,alpha,1.,1.,0.,4.};
 std::vector<double> ts={0.,4.,8.,12.,16.,22.,32.,48.,64.,80.,96.};
 printf("t proxy G2 T R2\n");
 auto data=run_sim(spec,160,80.,ts,.035,false);
 for(auto p:data)printf("%.2f %.9g %.9g %.6f %.6f\n",p.t,p.flux_L,p.g2_peak,p.T_eff,p.R2_pl);
}
"""
with tempfile.TemporaryDirectory() as d:
    src=pathlib.Path(d)/'series.cpp'
    src.write_text(cpp)
    exe=src.with_suffix('')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp',str(src),'-o',str(exe)],check=True)
    subprocess.run([str(exe)],env={**os.environ,'OMP_NUM_THREADS':'1'},check=True)
for M,w,t,k in [(2.5,2.,.0923,.0775),(3.2,.5,.4477,.3684),(1.9,5.3,.0214,.0202)]:
    print('M,width,relative excess',M,w,t/k-1)
