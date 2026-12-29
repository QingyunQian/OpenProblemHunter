"""Symbolic clock checks and a small one-dimensional lattice eigensolver."""
import sympy as s
tau,P,D,K=s.symbols('tau P D K',positive=True)
a=(D*P*s.cosh(K*tau))**s.Rational(1,3)
def prime(z):
    return s.diff(z,tau)*P/a**2
L=s.tanh(K*tau)
q=K**2*P**2/(9*a**4)*(4*L**2-3)
assert s.simplify(s.trigsimp(q+prime(prime(a))/a))==0
assert s.simplify(prime(tau)*a**2-P)==0
print("PASS bounce frequency and constant-mode partner")
# Tridiagonal Sturm bisection in units of k.
def eigen(delta, j, t=0):
    N=int(10/delta)
    diag=[1/delta**2+(1+t)*(n*delta)**2/2 for n in range(-N,N+1)]
    off2=1/(4*delta**4)
    lo, hi=-.1,4.
    for _ in range(54):
        mid=(lo+hi)/2
        pivot,neg=0,0
        for m,b in enumerate(diag):
            pivot=b-mid-(off2/pivot if m else 0)
            if abs(pivot)<1e-25:
                pivot=-1e-25
            neg+=pivot<0
        if neg<=j:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2
last=1
for h in [1/2,1/4,1/8,1/16,1/32]:
    E=eigen(h,0)
    gap=eigen(h,1)-E
    assert abs(.5-E)<last and gap>.8
    last=abs(.5-E)
    for t in [-.5,0,.5]:
        assert eigen(h,1,t)-eigen(h,0,t)>.6
    print(f"step {h:8.5f}  E0 {E:.8f}  gap {gap:.8f}")
