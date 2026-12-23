import numpy as np
w=np.exp(2j*np.pi*np.arange(3)/3)
a,b=np.repeat(w,3),np.tile(w,3)
def symp(x,z):return np.imag(x*z.conj())
def test(t,y,nu,g,n=0):
    aa,bb=a[:,None],b[:,None]
    d=bb-b
    z=a-aa+t*d
    # PT with A swapped
    ph=symp(a,aa)+symp(bb,b)+t*symp(d,a+aa)
    H=(-nu*abs(z)**2-y*abs(d)**2)/2+1j*ph
    r=np.exp(g*g*H)/9
    q=(t*a.conj()+b.conj())/np.sqrt(9*(1+t*t))
    print(t,y,nu,g, (y-1-t*t)/2/(1+t*t), np.vdot(q,(H/9)@q).real,np.vdot(q,r@q).real/g**2,np.linalg.eigvalsh(r)[0])
    assert np.linalg.eigvalsh(r.reshape(3,3,3,3).transpose(2,1,0,3).reshape(9,9))[0]>-1e-11
for nu in [1,5,101]:
 for t,y in [(.8,.6),(.5,1.25),(.5,1.26),(1.3,1.8)]:
    for g in [.001,.2]:
        test(t,y,nu,g)
