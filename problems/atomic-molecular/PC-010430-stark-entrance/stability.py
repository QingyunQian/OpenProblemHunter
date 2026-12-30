import numpy as np,pyscf
from molecule import atoms,mass,gto,scf
from scipy.optimize import minimize
print("PySCF",pyscf.__version__)
B="6-31g*"
ref=np.array([[0.,0.,0.],[2.17434246,0.,0.],[-1.697691,1.61417581,0.],[-1.08524181,-3.23231794,0.]])
def solve(x,dm=None,check=False):
 m=gto.M(atom=list(zip(atoms,x)),unit="Bohr",basis=B,charge=1,spin=1,verbose=0,max_memory=2000)
 hf=scf.UHF(m)
 hf.direct_scf=False
 hf.conv_tol=1e-11
 hf.max_cycle=150
 for t in range(6):
    hf.kernel(dm0=dm)
    assert hf.converged
    dm=hf.make_rdm1()
    if not check:break
    mo,_,stable,_=hf.stability(internal=True,external=False,return_status=True,tol=1.e-6)
    print("UHF energy, S2, internal stability",hf.e_tot,hf.spin_square()[0],stable,flush=True)
    if stable:break
    dm=hf.make_rdm1(mo,hf.mo_occ)
 else: raise RuntimeError("unstable")
 return hf.e_tot,hf.nuc_grad_method().kernel(),hf.dip_moment(unit="AU",verbose=0),dm
i,j=[1,2,2,3,3],[0,0,1,0,1]
geom=ref.copy()
seed=[solve(geom,check=True)[-1]]
def obj(v):
 geom[i,j]=v
 e,g,d,seed[0]=solve(geom,seed[0])
 print("search",e,np.linalg.norm(g),flush=True)
 return e,g[i,j]
fit=minimize(obj,geom[i,j],jac=True,method="BFGS",options={"gtol":2e-6,"maxiter":60})
geom[i,j]=fit.x
e,g,d,dm=solve(geom,seed[0],True)
print("geometry",geom,"gradient",np.linalg.norm(g),"charge center",d)
assert np.linalg.norm(g)<1e-5
c=np.r_[1,-np.linalg.solve(np.vstack([geom[1:,:2].T,np.ones(3)]),[0,0,1])]
inv=c@(c/mass)
direction=c/mass/inv
print("normal covector, direction, inverse mass",c,direction,inv)
for step in [.016,.008,.004]:
 vals=[]
 for h in [-step,step]:
    x=geom.copy()
    x[:,2]=h*direction
    E,G,D,_=solve(x,dm,step==.004)
    vals.append((E,G[:,2]@direction,D[2]))
 k,Z=(np.array(vals[1])-vals[0])[1:]/(2*step)
 print("step, k, second diff, Z, signed frequency",step,k,(vals[1][0]+vals[0][0]-2*e)/step**2,Z,np.sign(k)*np.sqrt(abs(k)*inv)*219474.63137)
