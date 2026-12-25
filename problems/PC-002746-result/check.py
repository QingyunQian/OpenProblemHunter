def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,cos
from cmath import exp
q=1.602176634e-19
mass=40*1.66053906660e-27
m=9.1093837e-31
hb=1.054571817e-34
L=1.e-5
b=.23*L
om=2*pi*1.e6
Om=2*pi*30e6
rate=3.e5
p=.25
r=.8
def pulse(z,K):
    return 8.9875517923e9*q*b*sum((b*b+(L/2-z-2*j*L)**2)**-1.5-(b*b+(L/2+z-2*j*L)**2)**-1.5 for j in range(-K,K+1))
T=L/sqrt(2*100*q/m)
def trial(M,K,theta,k):
    nu=om/Om
    r0=.10/4
    C={j:int(j==0) for j in range(-k,k+1)}
    for _ in range(30):
        A=nu*nu-r0*(C[1]+C[-1])
        C={n:r0*(C.get(n-1,0)+C.get(n+1,0))/((nu+n)**2-A) if n else 1 for n in C}
    scale=sqrt(nu/sum((nu+n)*a*a for n,a in C.items()))
    H={n:a*scale*exp(1j*n*theta) for n,a in C.items()}
    samples=[pulse((j+.5)*L/M,K) for j in range(M//2)]
    print(k,'static %.9f scale %.8f'%(A,scale))
    F={n:2*T/M*sum(samples[j]*cos((om+n*Om)*T*((j+.5)/M-.5)) for j in range(M//2))*exp(.5j*(om+n*Om)*T) for n in H}
    # reflected electron has quarter energy and twice the transit time
    G={n:4*T/M*sum(samples[j]*cos((om+n*Om)*2*T*((j+.5)/M-.5)) for j in range(M//2))*exp(2j*(om+n*Om)*T) for n in F}

    def A(V):
        return sum((1 if i==j else r/2 if abs(i-j)==1 else 0)*H[i]*H[j].conjugate()*V[i]*V[j].conjugate() for i in F for j in F).real
    W={n:F[n]+G[n] for n in F}
    pref=rate*q*q/(2*mass*hb*om)
    exact=pref*((1-p)*A(F)+p*A(W))
    diag=pref*sum(abs(H[n])**2*((1-p)*abs(F[n])**2+p*abs(W[n])**2) for n in F)
    dc=2*T/M*sum(samples)
    white=pref*dc**2*((1-p)+9*p)*sum(abs(a)**2 for a in H.values())
    return exact,diag,white
for theta in [0,pi,pi/2]:
    a=trial(256,30,theta,4)
    c=trial(1024,100,theta,7)
    print('RF phase %.5f'%theta,'full, diagonal, white',*['%.8g'%x for x in c],'ratio %.7f'%(c[0]/c[2]))
    check(max(abs(x/y-1)for x,y in zip(a,c))<1e-5)
