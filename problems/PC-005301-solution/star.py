# SPDX-License-Identifier: Apache-2.0
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
import numpy as np,subprocess
def inspect(p):
    z=p**2
    L=len(p)
    x,y=[np.angle(z.conj()*np.roll(z,-1,axis=i)) for i in (1,0)]
    w=np.rint((x+np.roll(y,-1,axis=1)-np.roll(x,-1,axis=0)-y)/(2*np.pi)).astype(int)
    P=np.argwhere(w>0)
    pairs=cKDTree(P,boxsize=L).query_pairs(3,output_type="ndarray")
    g=coo_matrix((np.ones(len(pairs)),(pairs[:,0],pairs[:,1])),shape=(len(P),len(P)))
    _,labels=connected_components(g,directed=False)
    rows=[]
    for j,c in enumerate(np.bincount(labels)):
        if c!=2:continue
        a,b=P[labels==j]
        core=(a+((b-a+L//2)%L-L//2)/2+.5)%L
        yy,xx=np.indices(p.shape)
        y,x=[(g-v+L/2)%L-L/2 for g,v in zip((yy,xx),core)]
        d=x+1j*y
        use=(abs(d)>=2)&(abs(d)<=4)
        r=p[use]*d[use].conj()/abs(d[use])
        rows.append((r/abs(r)).mean().real)
    return len(rows),sum(np.array(rows)>.7),sum(np.array(rows)<-.7)
for g,e,v in [(0.,0.,1.35),(.08,0.,1.35),(.08,.02,1.35),(.08,0.,0.)]:
    for k in range(5):
        a=np.frombuffer(subprocess.check_output(['./sim','144',str(3917+k*831),str(g),
            str(e),str(v),'.05','1','640']),dtype=np.complex64).reshape(-1,2,144,144)
        print(g,e,v,k,*[j for im in a[-3:,0] for j in inspect(im)],flush=True)
