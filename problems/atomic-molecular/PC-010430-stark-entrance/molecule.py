"""Optional molecular response check for the entrance channel. Atomic units."""
import numpy as np
from scipy.optimize import minimize
from pyscf import gto,scf,lib
lib.num_threads(1)

atoms=['C','O','F','Cl']
start=np.array([[0.,0.,0.],[2.20,0.,0.],[-1.33,2.14,0.],[-1.8,-2.7,0.]])
mass=1822.888486*np.array([12.,15.994915,18.998403,34.968853])
def evaluate(coords,basis,dm=None):
    mol=gto.M(atom=list(zip(atoms,coords)),unit='Bohr',basis=basis,
              charge=1,spin=1,verbose=0,max_memory=1800)
    hf=scf.UHF(mol)
    hf.conv_tol=1.e-11
    hf.direct_scf=False
    hf.max_cycle=80
    energy=hf.kernel(dm0=dm)
    if not hf.converged:
        hf=hf.newton()
        energy=hf.kernel()
    assert hf.converged
    grad=hf.nuc_grad_method().kernel()
    return energy,grad,hf.make_rdm1(),hf.dip_moment(unit='AU',verbose=0),hf.spin_square()[0]

def solve(basis,coords=start,optimize=True,eps=.002):
    i=np.array([1,2,2,3,3])
    j=np.array([0,0,1,0,1])
    geom=coords.copy()
    seeds=[None]
    def obj(x):
        geom[i,j]=x
        e,g,seeds[0],dip,s=evaluate(geom,basis,seeds[0])
        print('geometry step',basis,round(e,10),round(np.linalg.norm(g),7),round(s,6),flush=True)
        return e,g[i,j]
    if optimize:
        fit=minimize(obj,geom[i,j],jac=True,method="BFGS",options={'gtol':2e-6,'maxiter':60})
        geom[i,j]=fit.x
    e,g,dm,dip,s=evaluate(geom,basis,seeds[0])
    print("geometry, gradient norm, dipole, <S2>",geom,np.linalg.norm(g),dip,s,flush=True)
    mol=gto.M(atom=list(zip(atoms,geom)),unit='Bohr',basis=basis,charge=1,spin=1,verbose=0)
    # Net charge is +1. Work from its charge center, removing the dipole.
    with mol.with_common_orig(dip):
        V=mol.intor_symmetric('int1e_rr',comp=9).reshape(3,3,mol.nao,mol.nao)
        M=-np.einsum('pqij,ij->pq',V,dm.sum(0))
    M+=np.einsum('i,ip,iq->pq',mol.atom_charges(),geom-dip,geom-dip)
    x=-dip/np.linalg.norm(dip)
    print("second moment and static charge-size correction coefficient",M,
          1.5*(np.trace(M)-5*x@M@x+2*M[2,2]),flush=True)
    z=[]
    h=[]
    for a in range(4):
        plus=geom.copy()
        plus[a,2]+=eps
        _,gp,_,dp,_=evaluate(plus,basis,dm)
        plus[a,2]-=2*eps
        _,gm,_,dm2,_=evaluate(plus,basis,dm)
        z.append((dp[2]-dm2[2])/(2*eps))
        h.append((gp[:,2]-gm[:,2])/(2*eps))
    z=np.array(z)
    h=np.array(h)
    weights=np.linalg.solve(np.vstack([geom[1:,:2].T,np.ones(3)]),[0,0,1])
    c=np.r_[1,-weights]
    gf=c/mass
    lam=gf@h@gf/(gf@c)
    print("response",basis,"Zzz",z,"sum",z.sum(),"charge and frequency cm-1",gf@z/(gf@c),
          np.sqrt(abs(lam))*np.sign(lam)*219474.63,"dipole_x",dip[0])
    print("out of plane Hessian",h,"center-plane coordinate",c,"inverse mass",gf@c,flush=True)
    assert abs(z.sum()-1)<.003
    return geom
if __name__=='__main__':
    coords=np.array([[0.,0.,0.],[2.17434246,0.,0.],[-1.697691,1.61417581,0.],[-1.08524181,-3.23231794,0.]])
    for basis,eps in [('6-31g*',.008),('6-31g*',.016),('cc-pvdz',.008)]:
        print('basis and normal displacement',basis,eps)
        solve(basis,coords,optimize=False,eps=eps)
    print("PASS")
