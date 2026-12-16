"""Optional NumPy search for the directions. Only verify.py is normative."""
from pathlib import Path
from verify import signs,point,check
import numpy as np
K=np.kron(np.diag([1,1,1j,-1j]),[[0,1],[-1,0]])
H=np.array([[(-1)**((i&j).bit_count())for j in range(8)]for i in range(8)])/np.sqrt(8)
def build(k,d,u,out):
    assert d<=14
    q,p=point(k,d,u)
    v=np.repeat(p,2)*np.tile([1,-1],4)
    W=((q+1j*v)/(q-1j*v))[:,None]*(K@H)
    a=np.sort(np.angle(np.linalg.eigvals(W)))
    a=np.r_[a,a+2*np.pi]
    idx=int(np.argmin(a[4:12]-a[:8]))
    c=10**7*np.exp(-.5j*(a[idx+4]+a[idx]))
    direction=(round(c.real),round(c.imag))
    if np.sin((np.pi-a[idx+4]+a[idx])/2)>1/9+34/q+.000002:
        check(k,d,u,direction)
        out.append('%d %d'%direction)
    else:
        out.append('*')
        for s in signs:
            build(k,d+1,tuple(2*x+y for x,y in zip(u,s)),out)
if __name__=='__main__':
    rows=[]
    for k in range(4):
        build(k,0,(0,0,0),rows)
        print(k,len(rows),flush=True)
    Path('faces.new').write_text('\n'.join(rows)+'\n')
