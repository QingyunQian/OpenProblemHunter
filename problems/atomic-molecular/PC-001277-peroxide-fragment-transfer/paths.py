"""Generate the electronic reference geometry and Cartesian normal-mode paths."""
from time import process_time
import sys
import numpy as np
from scipy.optimize import minimize
from pyscf import gto, scf, lib
from pyscf.hessian import thermo, rhf

lib.num_threads(1)
BASIS = sys.argv[1] if len(sys.argv)>1 else '6-31g*'
symbols = ('O','O','H','H')
def geometry(p):
    d,r,a,f=p
    q=r*np.sin(a)
    v=r*np.cos(a)
    return np.array([[0.,0.,0.],[0.,0.,d],[q,0.,v],
                     [q*np.cos(f),q*np.sin(f),d-v]])

def make(coords):
    return gto.M(atom=list(zip(symbols,coords)),basis=BASIS,
                 unit='Bohr',nucmod='gauss',verbose=0)
def solve(coords):
    mf=scf.RHF(make(coords))
    mf.conv_tol=2e-13
    mf.conv_tol_grad=2e-9
    mf.direct_scf_tol=1e-15
    mf.max_cycle=100
    mf.kernel()
    assert mf.converged
    return mf
def surface(p):
    mf=solve(geometry(p))
    g=mf.nuc_grad_method().kernel()
    h=1e-5
    grad=[np.sum(g*(geometry(p+e)-geometry(p-e)))/(2*h)
          for e in h*np.eye(4)]
    return mf.e_tot,np.array(grad)
def paths():
    p0=[2.75,1.81,np.deg2rad(100),np.deg2rad(111)]
    opt=minimize(surface,p0,method='BFGS',jac=True,options={'gtol':3e-8})
    q=geometry(opt.x)
    mf=solve(q)
    grad=mf.nuc_grad_method().kernel()
    print('basis, equilibrium, norm of gradient, E',BASIS,opt.x,
          np.linalg.norm(grad),mf.e_tot)
    h=rhf.Hessian(mf).kernel()
    mass=np.array([15.994915,15.994915,1.007825,1.007825])
    ans=thermo.harmonic_analysis(mf.mol,h,mass=mass)
    modes=ans['norm_mode']
    print('wavenumbers cm^-1',ans['freq_wavenumber'])
    print(modes[:2])
    print('orthogonality',np.diag(np.einsum('nia,mia,i->nm',modes,modes,mass)))
    assert np.max(np.abs(grad))<3e-6
    assert np.all(ans['freq_wavenumber'].real>50)
    for u in modes:
        if u.ravel()[np.flatnonzero(abs(u.ravel())>.5*np.max(abs(u)))[0]]<0:u*=-1
    np.savez('modes-'+BASIS.replace('*','s')+'.npz',q=q,modes=modes,
             freq=ans['freq_wavenumber'])
if __name__=='__main__':
    paths()
    print('cpu',process_time())
