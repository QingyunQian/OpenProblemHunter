import numpy as np
for a in (.05,.1,.2,.4,.7,1.):
 for v in [[0,a*1j],[0,a,a*1j],a*np.exp(2j*np.pi*np.arange(3)/3)]:
    n=len(v)
    A=np.repeat([-a,a],n)
    B=np.tile(v,2)
    z=A+B
    w=B.imag*A
    h=z[:,None]*z.conj()[None,:]
    R=np.exp(1j*(w[:,None]-w)+h-abs(z[:,None])**2/2-abs(z)**2/2)/(2*n)
    print(a,n,np.linalg.eigvalsh(R.reshape(2,n,2,n).transpose(2,1,0,3).reshape(R.shape))[0])
