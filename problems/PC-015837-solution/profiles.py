# SPDX-License-Identifier: Apache-2.0
"""Controls, longer windows, boundary conditions, and momentum marginals."""
import sys
import time
from pathlib import Path
import numpy as np
from scipy.fft import fft2,ifft2
from waves import setup,steps,detector_terms

# Eight grid offsets. The other half obtained by central inversion gives
# the same occupancies and reflected momentum profiles for centered packets.
twists=[((2*j+1)/32,(2*k+1)/16) for j,k in enumerate([0,5,2,7,4,1,6,3])]
control=[70,126,250,350]
def series(N,K,b=.9,theta=(0.,0.),shift=0,end=32768):
    offset=(np.sqrt(10.)/b/np.sqrt(4*np.pi*N)*shift,0.,0.,0.)
    init,F,H,masks=setup(N,K/1000,b,theta,offset)
    p=init.copy()
    kick=H*H
    # Accumulate the p2 distribution of psi(t) *before* the next kick.
    # psi(t) already includes kick t. The last FFT of each block is reused.
    freq=fft2(p,workers=1)
    for l,r in zip(steps,steps[1:]):
        avg=np.zeros(5)
        prof=np.zeros(N)
        fidelity=0.
        for i in range(l+1,r+1):
            freq*=F
            p=ifft2(freq,workers=1,overwrite_x=True)
            p*=kick
            avg+=detector_terms(p,masks)
            # Deterministic 1-in-8 sampling for the auxiliary observables.
            if i%8==0:fidelity+=abs(np.vdot(init,p))**2
            freq=fft2(p,workers=1,overwrite_x=True)
            if i%8==0:
                prof+=(freq.real**2+freq.imag**2).sum(axis=0)
        avg/=(r-l)
        prof*=8/((r-l)*N*N)
        fidelity*=8/(r-l)
        assert abs(prof.sum()-1)<2e-9 and abs(avg[3]-1)<2e-9
        yield [N,K,b,*theta,shift,l,r,*avg,fidelity,*prof]
        if r==end:return

def jobs(test):
    if test=='long':
        for n in control:yield n,.9,(0.,0.),0,262144
    if test=='twist':
        for n in control:
            for theta in twists:
                yield n,.9,theta,0,32768
    if test=='packet':
        for n in control:
            for b in [.60,.90,1.75]:
                yield n,b,(0.,0.),int(b==.90),32768
    if test=='large':
        for n in [882,1250]:yield n,.9,(0.,0.),0,32768

def record(K,test,path):
    path=Path(path)
    done=set()
    if path.exists():
        for line in path.read_text().splitlines():
            if line.startswith('#'):continue
            v=list(map(float,line.split()))
            assert len(v)==14+int(v[0])
            done.add(tuple(v[:8]))
    with path.open('a') as f:
        if not done:
            print('# N K1000 b theta1 theta2 shift begin end outer either core norm ipr return p2_marginal[0:N]',file=f,flush=True)
        for n,b,theta,s,r in jobs(test):
            if (n,K,b,*theta,s,steps[steps.index(r)-1],r) in done:continue
            t0=time.perf_counter()
            print('begin',n,K,b,theta,s,r,flush=True)
            for row in series(n,K,b,theta,s,r):
                if tuple(row[:8]) in done:continue
                f.write(' '.join('%.17g'%v for v in row)+'\n')
                f.flush()
                print('saved',row[:8],np.round(row[8:11],6),round(time.perf_counter()-t0,2),flush=True)
                done.add(tuple(row[:8]))
if __name__=='__main__':
    record(int(sys.argv[1]),sys.argv[2],sys.argv[3])
