cat > scout.py <<'PY'
import numpy as np
from scipy.optimize import linprog
import sys
def test(a,b,k1,k2,L,n=14):
    # multiply by 10 for a b
    a,b=a/10,b/10
    s0=1-b*b/L
    if s0<.5:return -1
    z=np.linspace(0,min(4,5/b),n+1)
    y=np.linspace(0,min(k1+1,5),n+1)
    c=np.round(-np.cos(np.linspace(0,np.pi,n+1)),6)
    zl,yl,cl=np.meshgrid(z[:-1],y[:-1],c[:-1],indexing='ij')
    zr,yr,cr=np.meshgrid(z[1:],y[1:],c[1:],indexing='ij')
    Y=yr
    z0=(zl+zr)*.5; y0=(yl+yr)*.5; c0=(cl+cr)*.5
    u0=1/k2 if k2>0 else 0
    u1=1/k1
    X=zr*b
    # s z < h(1+1/k-Y/L)+2 sqrt(sY(1+1/k+X/L)) c
    mask=zr < a*(1+u0-Y/L)+2*cl*np.where(cl>=0,np.sqrt(s0*yl*(1+u0)),np.sqrt(yr*(1+u1+X/L)))
    # improve by dividing by s
    # parameter v=1/Lactual <=1/L
    # z < h(1+1/k-Yv)/(1-h^2v)+2 sqrt(Y(1+1/k+Xv)/(1-h^2v)) c 
    # estimate minimum over v
    f=1+u0-np.maximum(Y-a*a*(1+u0),0)/(L-a*a)
    mask=zr < a*f+2*cl*np.where(cl>=0,np.sqrt(yl*(1+u0)),np.sqrt(yr*(1+u1+X/L)/s0))
    H=X+Y
    def density(k):
        if k==2:return (H<=3+1e-12)*2/9
        return k*(k-1)/(k+1)**2*np.maximum(1-H/(k+1),0)**(k-2)
    if k2==0:
        rho=(k1*(k1-1)/(k1+1)**2)*np.exp(-H)*np.maximum(0,1-H*H/(2*(k1+1-H)) * (H>4.5))
    else:
        rho=np.minimum.reduce([density(k) for k in range(k1,k2+1)])
    w=rho*(zr-zl)*(yr-yl)*(cr-cl)/(np.sqrt(1-np.maximum(np.maximum(cl,-cr),0)**2)*22/7)
    mask&=(w>0)
    cross=(2/3)*(yr**1.5-yl**1.5)/(yr-yl)*c0
    lo=np.minimum(cross,cross*np.sqrt(1+X/L))[mask]
    hi=np.maximum(cross,cross*np.sqrt(1+X/L))[mask]
    w=w[mask]
    m=np.array([np.ones(len(w)),z0[mask],y0[mask]])
    N=len(w)
    ans=[]
    for h in [a,b]:
        for sign in [1,-1]:
            # variables signed measures
            l,r=(lo,hi) if sign>0 else (-hi,-lo)
            eq=np.column_stack([m,-m,-np.array([h,1,h])/L])
            res=linprog(np.r_[np.zeros(2*N),-1],A_ub=[np.r_[-l,r,0]], b_ub=[0], A_eq=eq,b_eq=np.zeros(3),bounds=np.column_stack([np.zeros(2*N+1),np.r_[w,w*(2*s0-1),100]]),method="highs")
            ans.append(-res.fun)
    return min(ans)
L=int(sys.argv[1])
n=int(sys.argv[2])
step=int(sys.argv[3])
for k1,k2 in [(2,2),(3,3),(4,6),(7,15),(16,0)]:
 print(k1,[round(test(a,a+step,k1,k2,L,n),3) for a in range(0,32,step)])

PY
python3 -IB scout.py 24 14 2
