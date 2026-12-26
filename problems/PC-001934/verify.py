"""Recompute stationary orbital and trapped thermo-optic modes. SI inputs."""
import numpy as np
from scipy.special import jv,eval_genlaguerre,gammaln,roots_legendre
pi=np.pi
c,h=299792458.,1.054571817e-34
q,L,n,N,Omega=9,2e-6,1.33,100000.,2*pi*40e9
omega=c*pi*q/(n*L)
mass=h*omega*(n/c)**2
a=np.sqrt(h/(mass*Omega))
ell=L/a
delta=.168/(1.9e6*a*a*Omega)
G=(omega*4.8e-4/n)*(.63*c*h*omega/(1.9e6*n))*N/(Omega**2*a**3*2*pi*delta)

def quad(k,b):
    x,w=roots_legendre(k)
    x=(x+1)*b/2
    return x,x*w*b/2

def basis(m,r,j):
    return (np.sqrt(2)*np.exp((gammaln(j+1)-gammaln(j+m+1))/2)*
            r[:,None]**m*np.exp(-.5*r[:,None]**2)*
            eval_genlaguerre(j,m,r[:,None]**2))

def solve(J,Z,M):
    r,w=quad(M,13)
    k,v=quad(M,34)
    j=np.arange(J)
    ids=np.arange(1,Z,2)
    b=ids*pi/ell
    coeff=np.sqrt(2/ell)*2*(2*q)**2/(ids*pi*((2*q)**2-ids**2))
    def transfer(s):
        return G*v*((1/(k[:,None]**2+b**2+s/delta))@coeff**2)
    x0=basis(0,r,j)
    H=jv(0,k[:,None]*r)*w
    kern=H.T*transfer(0)
    def stationary(y):
        V=(kern@(H@y**2))/w
        val,P=np.linalg.eigh(np.diag(2*j+1)+x0.T@((w*V)[:,None]*x0))
        return x0@P[:,0]*np.sign(P[0,0]),V,val[0]
    y=x0[:,0]
    for it in range(600):
        yn,V,mu=stationary(y)
        if max(abs(yn-y))<3e-13:break
        y=.65*y+.35*yn
    else:raise ValueError("stationary iteration")
    if abs(w@y**2-1)>1.e-10:raise ValueError("norm")
    out=[]
    for m in range(3):
        X=basis(m,r,j)
        if np.max(abs(X.T@(w[:,None]*X)-np.eye(J)))>1e-9:raise ValueError("basis")
        E,Q=np.linalg.eigh(np.diag(2*j+1+m-mu)+X.T@((w*V)[:,None]*X))
        if m==0:
            if abs(E[0])>1e-10:raise ValueError("phase")
            E,Q=E[1:],Q[:,1:]
        XE=X@Q*np.sqrt(E)
        B=(jv(m,k[:,None]*r)*(w*y))@XE
        def matrix(s):
            return np.diag(E**2)+2*B.T@(transfer(s)[:,None]*B)
        instant=np.sqrt(np.linalg.eigvalsh(matrix(0)))
        for i in range(3):
            s=1j*E[i]
            for _ in range(12):
                vals,U=np.linalg.eig(matrix(s))
                idx=np.argmin(abs(vals+s*s))
                s=1j*np.sqrt(vals[idx])
            z=U[:,idx]
            if np.linalg.norm(matrix(s)@z+s*s*z)>1e-9 or s.real<=0:
                raise ValueError("root")
            u=Q@(np.sqrt(E)*z)
            u=u/u[np.argmax(abs(u))]
            out.append([m,i,instant[i],s.imag,Omega*s.real,*u[:6].real])
    return mu,np.array(out)

print("a ell delta G",*(f"{x:.9g}" for x in (a,ell,delta,G)))
rows=[]
for cfg in [(14,71,212),(21,121,279),(28,221,343)]:
    mu,r=solve(*cfg)
    rows.append(r)
    print(cfg,"mu %.10f"%mu,"dipole %.10f %.6f"%(r[3,3],r[3,4]))
r=rows[-1]
err=np.max(abs(rows[-1][:,2:]-rows[-2][:,2:]),axis=0)
print("max changes instant freq growth profile","%.2g %.2g %.2g %.2g"%(*err[:3],max(err[3:])))
if max(err[:2])>2e-6 or err[2]>.01 or max(err[3:])>1e-4:raise ValueError(err)
print("m i instant dynamic growth_per_s real_u0_to_u5")
for row in r:
    print("%d %d %.9f %.9f %.6f"%(tuple(row[:5])),*(f"{s:.6f}" for s in row[5:]))
