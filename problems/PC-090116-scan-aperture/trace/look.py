from beam import *
from scipy.ndimage import minimum_filter
n=160; b=np.load('final160.npz')['u']>.5
i,j=grid(n)
i,j=i[b],j[b]
G=np.empty((161,161,13))
for l,f in enumerate(np.linspace(360,440,len(G))):
    z=2*np.pi*f*.9/(345*.133)
    gx,w=leggauss(3)
    x=(np.arange(n)[:,None]+(gx+1)/2).ravel()/n
    c=(i[:,None]*3+np.arange(3)).ravel()
    d=(j[:,None]*3+np.arange(3)).ravel()
    V=np.zeros((len(x),len(x)),complex)
    r2=x[c].reshape(-1,3,1)**2+x[d].reshape(-1,1,3)**2
    vv=H(z,r2)*np.exp(1j*z*r2)*w[:,None]*w
    V[c.reshape(-1,3,1),d.reshape(-1,1,3)]=vv
    G[l]=abs(np.cos(z*np.linspace(0,.15,161)[:,None]*x)@(V@np.cos(z*x[:,None]*np.linspace(0,1/60,13)))*z/(np.pi*n*n))**2
ix=np.array(np.where(G==minimum_filter(G,size=3))).T
print(sorted([(round(float(G[tuple(ind)]),8),[float(round(y,6)) for y in (360+ind[0]*.5,ind[1]/160,ind[2]/12)]) for ind in ix])[:16])
np.save("grid.npy",G)
