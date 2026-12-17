import numpy as np,os
from scipy.spatial import Delaunay
from hop import relax
import sys,time
def kick(X,b,rng,mode):
    p=X.copy()
    y=p[:,0]+1j*p[:,1]
    rad=np.abs(y)
    n=len(p)
    c=lambda a:rng.choice(a)
    r=rng.uniform
    if mode<3:
        # shift a cyclic interval on the outer two or three shells
        k=rng.integers(1,4)
        order=rad.argsort()[::-1]
        sizes=[173,78,61,50] if n==500 else [217,99,80,65]
        j=sum(sizes[:k]); idx=order[j:j+sizes[k]]
        if k==0:
            y[idx]=np.exp(2j*np.pi*(np.arange(b)+r())/b)
            y[idx]=y[idx][np.argsort(np.angle(y[idx]))]
            p[:b]=np.array([y[idx].real,y[idx].imag]).T
            return p
        if mode<2:
            y[idx]*=np.exp(1j*r(-np.pi,np.pi))
        else:
            y[order[j:]]*=np.exp(1j*r(-np.pi,np.pi))
    else:
        t=Delaunay(p)
        a,ids=t.vertex_neighbor_vertices
        nb=np.diff(a)
        if mode in (3,4,5):
            # relocate the charge on a degree-five site into a nearby triangle
            i=c(np.where((nb==5)&(rad<.896))[0])
            tri=t.simplices
            cent=y[tri].mean(axis=1)
            cand=np.where((abs(cent-y[i])>0.08)&(abs(cent-y[i])<r(.16,.61))&(abs(cent)<.895))[0]
            if not len(cand):return p
            vals=(nb[tri[cand]]==7).sum(axis=1)+rng.normal(size=len(cand))*.4
            j=cand[np.argmax(vals)]
            y[i]=cent[j]
        else:
            i=c(np.where((nb!=6)&(rad<.896))[0])
            sub=ids[a[i]:a[i+1]]
            sub=sub[sub>=b]
            if len(sub)==0:return p
            j=c(sub)
            if mode in [5,6]:
                z=(y[i]+y[j])/2
                delta=(y[i]-y[j])*1j*r(.27,.62)
                y[i]=z+delta;y[j]=z-delta
            elif mode==7:
                y[sub]=y[i]+(y[sub]-y[i])*np.exp(1j*r(.25,.98))
            else:
                z=y[i]
                sub=np.argsort(abs(y[b:]-z))[:rng.integers(7,26)]+b
                y[sub]=z+(y[sub]-z)*np.exp(1j*r(-2.,2.))
    y[b:]*=np.minimum(1,.958/(abs(y[b:])+1e-13))
    p[:,0]=y.real;p[:,1]=y.imag
    return p

s,b,steps,src=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
rng=np.random.default_rng(s)
p=np.loadtxt(src)
p,low,_,_=relax(p,b,700)
goal=179373.68795 if len(p)==500 else 356599.63892
best=low
base=p.copy()
t=time.time()
T=(.015,.04,.07,.12)[s%4]
print(s,low,T,flush=True)
for it in range(steps):
    mode=rng.integers(0,10)
    try:q=kick(p,b,rng,mode)
    except ValueError:continue
    q,e,g,_=relax(q,b,210)
    if e<best+.04 or (e<low+.05 and g>1.5):
        q,e,g,_=relax(q,b,720)
    if e<best-1e-8:
        best=e
        base=q.copy()
        np.savetxt("best%d.txt"%s,base,fmt='%.17g')
        print("improved",s,it,mode,e,g,round(time.time()-t,1),flush=True)
        if e<goal:break
    if e<best+max(.08,T*5) and e-low<-T*np.log(rng.uniform()):p,low=q,e
    if it%35==34:
        print("step",it,low,round(time.time()-t,1),flush=True)
        if low>best+.02:p,low=base.copy(),best
