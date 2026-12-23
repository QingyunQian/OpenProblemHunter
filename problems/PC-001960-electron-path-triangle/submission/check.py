import numpy as np
a=np.repeat([-1.,1.],3)
b=np.tile(np.exp(2j*np.pi*np.arange(3)/3),2)
u=np.column_stack((a,b.conj()))/np.sqrt(6)
w=u.sum(axis=1)/np.sqrt(2)
for g in (.001,.09,.2,.4,.6):
    z=g*(a+b)
    r=g*g*a*b.imag
    R=np.exp(1j*(r[:,None]-r)+np.outer(z,z.conj())-(abs(z[:,None])**2+abs(z)**2)/2)/6
    assert np.linalg.eigvalsh(R)[0]>-1e-12
    P=R.reshape(2,3,2,3).transpose(2,1,0,3).reshape(6,6)
    ans=np.vdot(w,P@w).real
    print(g,ans,np.linalg.eigvalsh(P)[0])
    if g==.001:assert np.allclose(u.conj().T@P@u/g**2,[[1,-1],[-1,0]],atol=1e-5)
    if g<=.09:assert ans<0
