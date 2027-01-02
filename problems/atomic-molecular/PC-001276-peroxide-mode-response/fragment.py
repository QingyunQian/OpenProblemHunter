"""Isolated atom library, scalar molecular bonding and all-centre Dirac reference."""
import functools
import itertools
import json
import sys
import time
import numpy as np
from scipy.linalg import eigh, block_diag
from pyscf import gto, scf, lib
from pyscf.x2c import x2c
from paths import BASIS, symbols, make, solve
lib.num_threads(1)
GF = 2.22255e-14
SW2 = 0.2319
NEUTRONS = {1:0,8:8}
def weak(mol, j, r):
    a,w = np.polynomial.hermite.hermgauss(r)
    xyz = np.array(list(itertools.product(a, repeat=3)))
    weights = np.einsum('i,j,k->ijk',w,w,w).ravel()/np.pi**1.5
    zeta = mol._env[mol._atm[j,gto.PTR_ZETA]]
    assert zeta > 0
    pts = mol.atom_coord(j)+xyz/np.sqrt(zeta)
    l = mol.eval_gto('GTOval_spinor',pts)
    s = mol.eval_gto('GTOval_sp_spinor',pts)*(.5/lib.param.LIGHT_SPEED)
    z = int(mol.atom_charge(j))
    pref = GF*((1-4*SW2)*z-NEUTRONS[z])/(2*np.sqrt(2))
    return pref*np.einsum('sxi,sxj,x->ij',l.conj(),s,weights)

@functools.lru_cache(None)
def atom(symbol):
    a = gto.M(atom=[(symbol,(0,0,0))],basis=BASIS,nucmod='gauss',
              spin=int(symbol=='H'),verbose=0)
    x2 = x2c.UHF(a).with_x2c
    x2.xuncontract = False
    x = x2.get_xmat()
    r = x2._get_rmat(x=x)
    v = x2.get_hcore()
    t = a.intor('int1e_spsp_spinor')*.5
    v0 = a.intor('int1e_nuc_spinor')
    w = weak(a,0,4)@x
    return v-t-v0, r.conj().T@(w+w.conj().T)@r

def two_component(q):
    mf=solve(q)
    m=mf.mol
    so,w=(block_diag(*ms) for ms in zip(*(atom(t) for t in symbols)))
    ca,cb=m.sph2spinor_coeff()
    f=mf.get_fock()
    h=ca.conj().T@f@ca+cb.conj().T@f@cb+so
    s=m.intor('int1e_ovlp_spinor')
    energies,c=eigh(h,s)
    n=m.nelectron
    p=c[:,:n]@c[:,:n].conj().T
    assert energies[n]-energies[n-1]>.01
    return np.einsum('ij,ji->',w,p).real*1.e21

def reference(q,tight=False):
    m=make(q)
    mf=scf.DHF(m)
    mf.with_ssss=True
    mf.with_gaunt=False
    mf.with_breit=False
    mf.conv_tol=2e-14 if tight else 1.e-12
    mf.conv_tol_grad=2e-10 if tight else 2e-9
    mf.direct_scf_tol=1.e-16 if tight else 1.e-15
    mf.max_cycle=100
    mf.kernel()
    assert mf.converged
    n=m.nao_2c()
    p=mf.make_rdm1()[n:,:n]
    def at(order):
        return [float(2e21*np.einsum('ij,ji->',weak(m,i,order),p).real)
                for i in range(m.natm)]
    v=at(4)
    return dict(energy=mf.e_tot,sites=v,pv=sum(v),quad6=sum(at(6)),cycles=getattr(mf,'cycles',None))
def load():
    with np.load('modes-'+BASIS.replace('*','s')+'.npz') as f:
        return f['q'],f['modes'],f['freq']

def point(mode,u,how='base'):
    q,m,f=load()
    x=q+u*m[mode]
    if how=='mirror':
        x[:,1]*=-1
    record=dict(basis=BASIS,mode=mode,step=u,check=how,model=two_component(x))
    if how!='model':
        record.update(reference(x,how=='tight'))
    record['cpu']=time.process_time()
    print(json.dumps(record),flush=True)
if __name__=='__main__':
    for cmd in sys.argv[2:]:
        i,u,h=cmd.split(',')
        point(int(i),float(u),h)
