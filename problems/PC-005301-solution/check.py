# SPDX-License-Identifier: Apache-2.0
"""Summaries of raw per-run snapshots from generate.py."""
import numpy as np
A=np.loadtxt("samples.csv",delimiter=",")
print(A.shape)
assert A.shape==(536,39)
assert np.all(A[:,9:]>=0)
def runs(mid,L,dx=1.,dt=.05):
    b=A[(A[:,0]==L)&(A[:,1]==dx)&(A[:,2]==dt)&(A[:,3]==mid)]
    if not len(b):return None
    return b[:,6:].reshape(-1,8,33)
def vec(r):
    return ' '.join(f'{z:.3f}' for z in r)
print("model, L, dx, dt, seeds | nematic lengths t=40 80 160 240 320 400 480 640 | late L1 L2 L4 | SE L2 | -half -one +half +one | SE -half +one")
for mid in range(4):
 for L,dx,dt in ((96,1.,.05),(144,1.,.05),(192,1.,.05),(96,1.,.025),(96,.5,.0125)):
    q=runs(mid,L,dx,dt)
    if q is None:continue
    avg=q[:,-3:,:].mean(axis=1)
    v=avg.mean(axis=0)
    se=avg.std(axis=0,ddof=1)/np.sqrt(len(avg))
    print(mid,L,dx,dt,len(avg),'|',vec(q[:,:,1].mean(axis=0)),'|',vec(v[:3]),'|',vec(se[1:2]),'|',vec(v[[3,4,8,9]]),'|',vec(se[[3,9]]))
    print("Q -1,-2,...,-5+,+1,+2,...,+5+",vec(v[3:13]),"units 1/2")
    print("T -1,-2,...,-5+,+1,+2,...,+5+",vec(v[13:23]),"units 1/4")
    print("Q radius2 -half -one +half +one",vec(v[[23,24,28,29]]))
    print("early vs late half- +1",vec(q[:,2,[3,9]].mean(axis=0)),vec(q[:,-1,[3,9]].mean(axis=0)))

a=np.loadtxt("star.txt")
for block in np.split(a,4):
    print("aggregate cores, radial outward > .7, inward < -.7",
           block[:,4:].reshape(-1,3).sum(axis=0).astype(int))
