import numpy as np
def scan(x,p,w,m,d,N,delta,V,R,dm,matfunc,control,north):
    deficit=[]
    for phi in np.linspace(0,2*np.pi,601):
        B=1-control(phi,north)/delta
        U=(V*np.exp(-1j*phi*(np.arange(d+1)-N)))@matfunc(R,lambda r:r**(-.5))
        pop=np.einsum('ij,ij->i',U@dm,U.conj()).real*B**2
        assert abs(pop.sum()-6)<1.e-10
        close=np.sqrt(1-x*x)*np.cos(p-phi)>np.cos(.78)
        deficit.append(((N+1)*w[close]-pop[close]).sum())
    print('moving cap range',round(min(deficit),8),round(max(deficit),8))
