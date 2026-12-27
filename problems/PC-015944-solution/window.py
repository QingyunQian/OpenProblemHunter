# SPDX-License-Identifier: Apache-2.0
"""Retune the resonant drive in each disk. Separate the linear and nonlinear diagnostics."""
import os,sys
from pathlib import Path
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):os.environ[key]="1"
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import grid,np,eigvals,nonlinear

def scan():
    for R in (11,12,13,14,15,16,17,18,19,20):
        for b in (.001,.002,.003,.004,.005,.006,.008,.010):
            for N in (6*R,10*R):
                a,r,T,J=grid(3,R,N,b)
                row=[R,b,N]
                for m in range(1,6):
                    z=eigvals(J(m))
                    pos=z[z.imag>1.e-7]
                    row.append(len(pos))
                    row.extend([0.,0.] if not len(pos) else [pos[pos.imag.argmax()].real,pos.imag.max()])
                yield row

def cases():
    for b in (.001,.002,.003,.004):
        yield 52,16,.03,b,4800,0.
        yield 78,24,.02,b,2400,0.
        yield 52,40,.03,b,2400,.0001
    for b in (.0015,.0025,.0035,.0045):
        yield 52,16,.03,b,2400,0.
def generate(rank,nshard):
    import contextlib
    p=Path('windows')
    p.mkdir(exist_ok=True)
    if rank==0:
        np.savetxt('modes.txt',np.array(list(scan())),fmt='%.10g',header='R b N and five triples (number, Re omega, max Im omega before loss)')
        print('linear scan saved',flush=True)
    for i,(N,n,dt,b,end,pert) in enumerate(cases()):
        if i%nshard!=rank:continue
        f=p/('%02d.txt'%i)
        if f.exists():continue
        with f.with_suffix('.tmp').open('w') as file,contextlib.redirect_stdout(file):
            print('b',b,'pert',pert,'end',end)
            nonlinear(N,n,dt,.004,final=end,snap=120,b=b,pert=pert)
        f.with_suffix('.tmp').replace(f)
        print(i, f.read_text().splitlines()[-1],flush=True)
    print('DONE',rank,flush=True)

if __name__=='__main__':
    if sys.argv[1:]==['--pack']:
        Path('nonlinear.txt').write_text(''.join(Path('windows/%02d.txt'%i).read_text() for i,_ in enumerate(cases())))
    else: generate(*map(int,sys.argv[1:]))
