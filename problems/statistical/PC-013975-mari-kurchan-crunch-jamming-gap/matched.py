from verify_all import CPP_SOURCE
import tempfile,subprocess,statistics
from pathlib import Path
s=CPP_SOURCE.split("int main()")[0]+"""
int main(){
 for(int m=0;m<10;m++){
    auto a=init_sys(3,64,1.0,false,0.2,81001ULL+109ULL*m);
    auto d=a; run_ed_inplace(d);
    std::printf("%.10f",d.phi_hat());
    for(int alg:{0,2})for(int cut:{0,1}){
        auto t=a;run_ep_inplace(t,alg,cut,0.0);
        std::printf(" %.10f",t.phi_hat());
    }
    std::puts("");
 }
}
"""
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'pairs.cpp'
    p.write_text(s)
    subprocess.run(['g++','-O3','-std=c++17',p,'-o',Path(d)/'test'],check=True)
    a=subprocess.check_output([Path(d)/'test'],text=True)
    print(a)
z=[list(map(float,l.split())) for l in a.splitlines()]
def stats(z):
    a,b,c,d,e=map(statistics.mean,zip(*z))
    return [a,b,c,d,e,c-a,e-a,(b-c)/(b-a),(d-e)/(d-a)]
print('mean and ratios',stats(z))
print('drop one min and max',[(min(v),max(v)) for v in zip(*(stats(z[:j]+z[j+1:]) for j in range(len(z))))])
