import tempfile,pathlib,subprocess,os
from verify_all import CPP_SOURCE
src=CPP_SOURCE.split('int main(')[0]+r"""
int main(){
  std::vector<Potential> ps={{"shells",0,0,0,0,{{0,1.0}}},{"dipolar",2.,1.,3.,0,{}},{"dipolar",5.,1.,3.,0,{}},{"shells",0,0,0,0,{{0,1.},{1,0.6}}}};
  for(int a:{2,3}){
    KMBand b;b.build(a,2,2,3);
    for(int k=0;k<2;k++)for(int l=0;l<3;l++){
      BlockSector s;s.init(2,3,4,4,k,l);
      for(int j=0;j<4;j++){
        auto p=ps[j];
        auto ch=s.compile_H2(b,b,p,p,p,false);
        std::vector<double> ev; std::vector<std::vector<cpx>> V;
        lanczos_solve(s.dim,3,[&](auto& x,auto& y){s.apply_H2(ch,x,y,1.0);},[](auto&){},ev,V,100,1e-10,6,415+k*3+l,false);
        for(int i=0;i<3;i++){
          std::vector<cpx> y(s.dim);
          s.apply_H2(ch,V[i],y,1.);
          double r=0;for(int m=0;m<s.dim;m++)r+=std::norm(y[m]-ev[i]*V[i][m]);
          printf("%d %d %d %d %d %.10f %.7f %.2g\n",a*2,j,k,l,i,ev[i],s.compute_S2(V[i]),sqrt(r));
          fflush(stdout);
        }
      }
    }
  }
}
"""
with tempfile.TemporaryDirectory() as d:
    p=pathlib.Path(d)/'spin.cpp'
    p.write_text(src)
    exe=p.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(p),'-o',str(exe)], check=True)
    data=subprocess.check_output([str(exe)],env={**os.environ,'OMP_NUM_THREADS':'1'},text=True)
print('q model K1 K2 index E S2 residual')
print(data)
for q in (4,6):
    for j in range(4):
        r=[list(map(float,line.split())) for line in data.splitlines() if line.startswith(f'{q} {j} ')]
        assert len(r)==18
        r.sort(key=lambda t:t[5])
        print(q,j,'lowest',[(round(t[5],6),round(t[6],4)) for t in r[:7]],'maximum residual',max(t[-1] for t in r))
