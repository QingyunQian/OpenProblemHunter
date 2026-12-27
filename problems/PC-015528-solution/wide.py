# SPDX-License-Identifier: Apache-2.0
"""Check marginal slopes and the corners of the sampled parameter space on a wider and finer mesh."""
from pathlib import Path
import os,sys
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scan import families,hall,np
targets=[(0,3.1),(0,3.2),(0,7.7),(0,7.8),(1,6),(2,4),(3,9),(4,8),(5,3),(6,8),(7,6),(8,1),(9,12),(10,3),(11,2),(12,12),(13,12),(14,1),(14,3),(15,8)]
def test(k,r):
    w,m,q,d=families[k]
    return np.array([k,r,*hall(r,384,12,512,Dp=d,M=m,Q=q,w=w)])
if __name__=='__main__':
    if sys.argv[1:]==['--pack']:
        a=np.stack([np.loadtxt('series/w%d.dat'%i) for i in range(len(targets))])
        np.savetxt('wide.txt',a,fmt='%.14g',header='family rho Vy Vx Y Cs depletion deformation phase gap balance tail edge vi vs Li Ls Lp_scaled residual')
    else:
        rank,size=map(int,sys.argv[1:])
        Path('series').mkdir(exist_ok=True)
        for i in range(rank,len(targets),size):
            p=Path('series/w%d.dat'%i)
            if p.exists():continue
            a=test(*targets[i])
            np.savetxt(p,a[None,:],fmt='%.14g')
            print(*a[:3],a[-1],flush=True)
        print('DONE',rank)
