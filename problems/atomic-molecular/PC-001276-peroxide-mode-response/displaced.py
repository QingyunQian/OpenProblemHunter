"""Independent displaced Dirac-Coulomb calculations for the reference differences."""
import json,sys,time
from pathlib import Path
import numpy as np
from pyscf import scf,lib
from fragment import load,make,weak
lib.num_threads(1)
def full(x):
    m=make(x)
    mf=scf.DHF(m)
    mf.with_ssss=True
    mf.direct_scf_tol=1.e-16
    mf.conv_tol=2.e-14
    mf.conv_tol_grad=2.e-10
    mf.max_cycle=150
    mf.kernel()
    assert mf.converged
    # Re-solve the occupied subspace invariant-graph equation near the
    # converged orbitals. All states outside the occupied band are included.
    c=mf.mo_coeff
    n=m.nao_2c()
    v=c[:,mf.mo_occ==0]
    o=c[:,mf.mo_occ>0]
    e=mf.mo_energy
    denom=e[mf.mo_occ>0][None,:]-e[mf.mo_occ==0][:,None]
    x=np.zeros_like(denom,dtype=complex)
    base=mf.get_hcore()
    w=1.e21*sum(weak(m,i,5) for i in range(m.natm))
    hist=[]
    def norm(a):return np.linalg.norm(a)
    for it in range(30):
        t=o+v@x
        d=t@np.linalg.solve(np.eye(x.shape[1])+x.conj().T@x,t.conj().T)
        pv=float(2*np.einsum('ij,ji->',w,d[n:,:n]).real)
        if it==0:first=pv
        f=base+mf.get_veff(dm=d)
        r=((v.conj().T-x@o.conj().T)@f@t)/denom
        if norm(r)<2.e-13: break
        hist.append((x+r,r))
        hist=hist[-10:]
        a=np.array([[np.vdot(i,j).real for _,i in hist] for _,j in hist])
        coeff=np.linalg.lstsq(a,np.ones(len(a)),rcond=1e-14)[0]
        x=sum(t*z for (t,_),z in zip(hist,coeff/coeff.sum()))
    assert norm(r)<1.e-12,(it,norm(r),pv)
    return dict(energy=mf.e_tot,raw=first,pv=pv,final=norm(r),iterations=it)
if __name__=='__main__':
    q,m,_=load()
    for k in map(int,sys.argv[2:]):
        for h in ([0.] if k<0 else [-.08,.08,-.04,.04]):
            result=full(q+h*m[k])
            print(json.dumps(dict(i=k,h=h,cpu=time.process_time(),**result)),flush=True)
