"""Static sensitivity check. Requires the same PySCF environment as molecule.py."""
from molecule import atoms,mass,gto,scf,np
coords=np.array([[0.,0.,0.],[2.17434246,0.,0.],[-1.697691,1.61417581,0.],[-1.08524181,-3.23231794,0.]])
weights=np.linalg.solve(np.vstack([coords[1:,:2].T,np.ones(3)]),[0,0,1])
c=np.r_[1,-weights]
a=c/mass/(c@(c/mass))
basis='6-31g*'
def state(h,field=0.,dm=None):
    geom=coords.copy()
    geom[:,2]+=a*h
    mol=gto.M(atom=list(zip(atoms,geom)),unit='Bohr',basis=basis,charge=1,spin=1,verbose=0,max_memory=1600)
    hf=scf.UHF(mol)
    hf.conv_tol=1.e-11
    hf.direct_scf=False
    hcore=hf.get_hcore()
    Z=mol.intor_symmetric('int1e_r',comp=3)[2]
    hf.get_hcore=lambda *args:hcore+field*Z
    hf.kernel(dm0=dm)
    assert hf.converged
    D=hf.make_rdm1()
    gap=min(np.min(e[o==0])-np.max(e[o>0]) for e,o in zip(hf.mo_energy,hf.mo_occ))
    return mol,D,hf.dip_moment(unit='AU',verbose=0),gap
mol,dm,dip,delta=state(0.)
print("reference charge center (bohr), minimum same-spin orbital gap (hartree)",dip,delta)
x=-dip/np.linalg.norm(dip)
def phi(m,D,R,z):
    point=dip+x*R+np.array([0.,0.,z])
    vec=m.atom_coords()-point
    nuc=sum(m.atom_charges()/np.linalg.norm(vec,axis=1))
    with m.with_rinv_origin(point):
        return nuc-np.sum(m.intor_symmetric('int1e_rinv')*D.sum(0))
for R in (480,320,240,160):
    for u in (.5,.25):
        coeff=(2*phi(mol,dm,R,0.)-phi(mol,dm,R,u)-phi(mol,dm,R,-u))*R**3/u**2
        print("R, difference step, point-force ratio",R,u,coeff)
        assert abs(coeff-1)<.01
for h in (.008,.016):
    m,D,d,g=state(h,dm=dm)
    print("height, effective dipole derivative",h,d[2]/h)
    for R in (480,320,240,160):
        u=.5
        q=(phi(m,D,R,u)-phi(m,D,R,-u))*R**3/(2*h*u)
        print("R, effective charge including spatial variation",R,q)
        assert .55<q<.9
    for f in (2.e-5,1.e-4):
        _,_,dp,_=state(h,f,D)
        _,_,dn,_=state(h,-f,D)
        alpha=(dp[2]-dn[2])/(2*f)
        print("height, probe field, even-in-field charge, transverse polarizability",h,f,(dp[2]+dn[2])/(2*h),alpha)
        assert abs(alpha)<150
print("PASS")
