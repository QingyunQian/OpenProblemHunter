import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root
def lead(omega,h,Delta):
    g=np.sqrt(1+omega**2)
    lam=np.array([g,-g])
    C=1-h*h*(lam-Delta)
    z=np.array([C[0]+1j*np.sqrt(1-C[0]**2+0j),1/(C[1]+np.sqrt(C[1]**2-1+0j))])
    U=np.array([[1.,1.],omega-lam])
    return z,U
def build(h=.1,L=22,R=13,gap=.1,m=2,width=20,extra=0,gamma=.035):
    Delta=np.sqrt(1+gap**2)
    n=round((width+5)/h)+extra
    r=R-5+h*np.arange(1,n+1)
    a=np.clip((R+width-r)/5,0,1)
    a=a*a*(3-2*a)
    v=-np.sqrt(Delta)*R/r*a
    W=m*L/r**2*a
    loss=a*(gamma+.55*np.exp(-(r-R+5)/1.2))
    diag=Delta+h**-2+(m*m-.25)*a/(2*r*r)
    H=np.zeros((5,2*n),complex)
    H[2,::2]=diag+W-1j*loss
    H[2,1::2]=-diag+W-1j*loss
    H[1,1::2]=1;H[3,::2]=-1
    mix=-.25j*(v[:-1]+v[1:])/h
    H[0,2:]=np.tile([-.5,.5],n-1)/h**2+np.repeat(mix,2)
    H[4,:-2]=H[0,2:].conj()
    B=np.diag([-.5,.5])/h**2
    def amp(w):
        z,U=lead(w,h,Delta)
        A=H.copy()
        A[2]-=w
        b=np.zeros((2*n,2),complex);b[-2:]=B
        # A x = -B U (z c + e0/z).  x_end = U (c + e0).
        response=solve_banded((2,2),A,b,check_finite=False)
        J=response[-2:]@U
        G=U+J*z[None,:]
        D=np.linalg.det(G)
        c=np.linalg.solve(G,-U[:,0]-J[:,0]/z[0])
        return c[0],D
    return amp
def pole(A,x):
    def det(y):
        d=A(complex(*y))[1]
        return [d.real,d.imag]
    z=root(det,[x.real,x.imag],tol=1e-10)
    return complex(*z.x),np.linalg.norm(det(z.x))
if __name__=="__main__":
    A=build()
    f=np.arange(11,141)/100
    g=np.array([abs(A(w)[0])**2 for w in f])
    print("peak",g.max(),f[g.argmax()])
    found=[]
    for x in np.arange(.125,1.4,.05):
        for y in [-.025,-.08,-.16]:
            p,e=pole(A,x+1j*y)
            if .105<p.real<1.6 and -.5<p.imag<0 and e<1e-7 and all(abs(p-z)>1.e-5 for z in found):
                found.append(p)
                print("pole",p,e,flush=True)
    for h in [.2,.1,.05,.025]:
        A=build(h);C=build(h,extra=10)
        print("h",h)
        for w in [.11,.14,.17,.22,.26,.33,.55,.9]:
            r=A(w)[0]
            s=C(w)[0]
            z=lead(w,h,np.sqrt(1.01))[0][0]
            assert abs(r*z**20-s)<2.e-8
            print(w,r,abs(r)**2)
        for p in found[:5]:
            print("continuation",pole(A,p))

        for x in [.26-.067j,.328-.075j]:
            p,e=pole(A,x)
            assert e<1.e-6 and abs(p-x)<.01
            t=2.e-7
            y=t*A(p+t)[0];u=-t*A(p-t)[0]
            print("residue",p,e,y,abs(y-u))
            assert abs(y)>1.e-5 and abs(y-u)<.01*abs(y)
    for h in [.1,.05,.025]:
        for width in [20,30,40]:
            for gamma in [.035,.002]:
                for m in [2,-2]:
                    S=build(h=h,width=width,gamma=gamma,m=m)
                    vals=np.array([abs(S(w)[0])**2 for w in f])
                    print("profile",h,width,gamma,m,vals.max(),f[vals.argmax()],vals[0],vals[1])
                    if width==20 and m==2:
                        if gamma==.035:assert vals.max()<.81
                        else:assert vals[0]>1.005
