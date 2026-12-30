from verify_all import CPP_SOURCE, write_potential_table, reconstruct_potential
from pathlib import Path
import tempfile,subprocess,os
# Compare the same continuum Fourier coefficients. All modes fit below the coarsest Nyquist.
src=CPP_SOURCE.split('int main(')[0]
i=src.index('void run_3d')
j=src.index('double om =',i)
k=src.index(';',j)
src=src[:j]+'double om = kp'+src[k:]
src=src.replace('fft3d(fk, N, true);',r"""
for(int m:{1,3,9})printf("test-mode %d %d %.17g %.17g\n",N,m,fk[m].real()/N3,fk[m].imag()/N3);
fft3d(fk, N, true);""")
src+=r"""
int main(int argc,char**argv){
 FastPotential pot;pot.load(argv[1]);
 for(int N:{32,64,128})
    run_3d(pot,N,1.25,0,60.,99.,8,977.66,2.60,2.67,false,"same");
}
"""
with tempfile.TemporaryDirectory() as d:
    d=Path(d)
    write_potential_table(reconstruct_potential(delta_n=.86),d/'pot')
    (d/'test.cpp').write_text(src)
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp',str(d/'test.cpp'),'-o',str(d/'run')],check=True)
    subprocess.run([str(d/'run'),str(d/'pot')],env={**os.environ,'OMP_NUM_THREADS':'1'},check=True)
