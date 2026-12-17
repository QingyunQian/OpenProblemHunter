from hop import relax
import numpy as np,sys,time
from scipy.spatial import Delaunay
seed=int(sys.argv[1])
rng=np.random.default_rng(78104+seed)
z=np.loadtxt("best341.txt")
y=z[:,0]+1j*z[:,1]
tri=Delaunay(z)
ind,N=tri.vertex_neighbor_vertices
n=np.diff(ind)
edges=[(i,j) for i in range(len(z)) for j in N[ind[i]:ind[i+1]] if i<j and (max(abs(y[i]),abs(y[j]))<.265 or ((n[i]!=6 or n[j]!=6) and max(abs(y[i]),abs(y[j]))<.853))]
edges.sort(key=lambda ij: abs(y[ij[0]])+abs(y[ij[1]]))
seams=[(i,j) for i in [316,396,462,518,567,597,632] for j in (-1,1)]
ix=np.argsort(-abs(y))
# Drive a dislocation pair along a lattice direction, or transfer a charge across an annular gap.
L=[]
for i,j in edges:
    a=(y[i]+y[j])/2
    v=(y[i]-y[j])*.47j
    u=y.copy(); u[i],u[j]=a+v,a-v
    L.append(u)
for i,j in seams:
    for k in range(4):
        u=y.copy()
        a,b=ix[i-1],ix[i]
        src,dst=(a,b) if j==1 else (b,a)
        group=ix[i:i+17] if j==1 else ix[i-17:i]
        u[src]=abs(u[dst])*np.exp(1j*(np.angle(u[group[4*k]])+.05))
        L.append(u)
start=time.time()
best=356599.6847385722
record=set()
for m,u in enumerate(L[seed::4][:75]):
    w,e,g,c=relax(np.c_[u.real,u.imag],217,280)
    if e<best+.035 or (g>.7 and e<best+.16):
        w,e,g,c=relax(w,217,850)
    record.add(round(e,4))
    if e<best-1.e-7:
        best=e
        print("new",seed,m,e,g,flush=True)
        np.savetxt('batch%d.txt'%seed,w,fmt='%.17g')
        if best<356599.63890:break
print("finished",seed,m+1,len(record),best,round(time.time()-start,2))
