"""Direct check of adjoint residuals, including the physical ancillary coordinate."""
from math import sqrt
for g in [1,2,10]:
    mx=0.
    for n in range(1,129):
        v=[(-1 if j%2 else 1j)*(-1)**((j-1)//2) for j in range(1,n+1)]
        v.append(-1j*v[-1]/g)
        for R in range(2,33):
            z=v[:] if n<=R+2 else [(1-max(0,min(1,(j-2)/R)))*y for j,y in enumerate(v,1)]
            out=[0j]*(n+1)
            for j in range(n):
                c=-1j*(g if j==n-1 else 1)
                out[j]+=c*z[j+1]
                out[j+1]+=c*z[j]
            out[-1]-=g*g*z[-1]
            out[0]-=1
            err=sqrt(sum(abs(t)**2 for t in out))
            assert err<=(1e-12 if n<=R+2 else 4/sqrt(R))
            mx=max(mx,err*sqrt(R))
    print(g,"max sqrt(R) times residual",round(mx,6))
