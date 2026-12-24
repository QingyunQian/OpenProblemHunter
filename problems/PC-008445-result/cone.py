import numpy as np
def simulate(N):
 k=(np.arange(N)+.5)*np.pi/N
 K=np.zeros(4); L=4
 for x in k:
    def spectrum(t):
        m=2-t*np.cos(x)-np.cos(k)
        sd=np.linalg.svd(m[:,None,None]*np.eye(L)-np.eye(L,k=1),compute_uv=False)
        return np.hypot(np.sin(k)[:,None,None],np.hypot(sd,np.sin(x))[:,:,None]+np.array([-.5,.5])*t*np.sin(x))
    e=spectrum(1.)
    ep=(spectrum(1.000001)-spectrum(.999999))/2e-6
    K[0]+=ep.sum()/2
    for j,temp in enumerate([.04,.02,.01],1):
        K[j]-=(ep/(1+np.exp(np.minimum(e/temp,600)))).sum()/temp**3
 print(N,K/N**2)
for N in [256,512,1024]:simulate(N)
