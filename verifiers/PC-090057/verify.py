# SPDX-License-Identifier: Apache-2.0
"""PC-90057. Uniform full-line spectral covers near odd rational frequencies.

Python >=3.11, standard library only. Run python3 -I verify.py --self-test
or python3 -I verify.py --example > example.json and
python3 -I verify.py example.json

Input object, no extra keys. All numbers are JSON integers of at most 100
bits. The rational approximant p/q is reduced, 0<p<q, q odd from 3 to 63.
The frequency radius is 1/den. N>=1 specifies localization half-width.
bands lists q disjoint, strictly ordered pairs [l,r] in units 1/scale
inside [-4,4]. mesh/scale bounds their diameters, cost/scale bounds the
sum of the square roots of the diameters. The entire closed frequency
interval must be in (0,1). A rejection can be inconclusive.

The output certifies an explicit cover of the infinite-volume spectrum
for EVERY such frequency and phase. It supplies a finite-scale upper
bound on Hausdorff content at exponent 1/2. It does not prove any limit,
uniform typical exponent or conclusion on a spectral measure.

Proof. For any unit approximate eigenvector with residual e, localize by
all translates of the normalized first Dirichlet sine window on [-N,N].
The squared norms of localized vectors sum to 1. The l2 norm across all
translates of each commutator with a unit shift is the norm of the window
first difference, i.e. 2 sin(pi/(4N+4)) by the path eigenvalue formula.
After replacing the frequency by p/q with phase matched at each window
center, the extra potential error is at most 4*pi*N/den. The triangle
inequality on the direct sum thus gives some local residual ratio at most
e + rho, where rho = (22/7)(1/(N+1)+4*N/den). Taking e to zero proves
inclusion within rho of the union of periodic spectra. This follows from
the self-adjoint spectral theorem (approximate eigenvectors exist and
distance to spectrum is bounded by the residual ratio).

For the periodic operator, Fourier transform in the cell index diagonalizes
translation by q. An eigenmode at a Bloch multiplier of modulus one solves
the two-term recursion, so the q-step transfer product of determinant one
has trace in [-2,2]. The trace as a function of phase theta is a Laurent
polynomial of degree q in exp(i theta). Cyclic invariance under a single
site shift leaves only frequencies 0 and +/-q. The highest coefficients
are (-1)^q exp(+/- pi i p(q-1)) = -1. Thus the phase union is contained
in |P(E)|<=4 where P is the phase-zero trace plus 2, monic of degree q.
Inside each submitted interval eroded by rho the program verifies a
strict crossing between P<-4 and P>4, alternating directions. Therefore
each of P-4 and P+4 has q distinct bracketed roots. No root remains in a
gap or outside these brackets. Matching signs in every gap, and the signs
at infinity, exclude |P|<=4 there. Dilation by rho restores the submitted
intervals. This checks all real energies without sampling a phase grid.

References: Physics Commons proposal #965. All spectral reductions needed
above are included here. The rational frequencies guide the covers, not
an extrapolation of measured dimensions.
"""
from fractions import Fraction as F
from math import isqrt, gcd, factorial
import json, sys

def need(c,msg):
    if not c: raise ValueError(msg)

def integer(a):
    need(type(a) is int and a.bit_length()<=100,'integer field')
    return a

S=10**90
def pi():
    # Machin formula: tan(4 atan(1/5)-atan(1/239))=1, angle in (0,pi/2).
    def at(d):
        return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(76))
    x=16*at(5)-4*at(239)
    need(20*S<5**153 and 3<x-F(1,S)<x+F(1,S)<F(22,7),'pi enclosure')
    return x

PI=pi()
def onsite(j,q):
    # |theta|<=pi. Rounding theta costs <=3/S in angle. Every
    # truncated term costs <1/S. Taylor remainder after degree 199
    # is <=4^200/200! < 1/S. Error in twice the cosine <210/S.
    k=min(j,q-j)
    t=(2*k*S*PI)//q
    need(4**200*S<factorial(200),'Taylor bound')
    a=b=1
    y=0
    for h in range(100):
        y+=a*S//b
        a*=-t*t
        b*=S*S*(2*h+1)*(2*h+2)
    return 2*y

def extreme(E,v):
    # Fixed-point matrix update, operator infinity norm <=8.
    # For n<=63 both true and rounded products have norm <=8^n,
    # since rounded factors have norm <7.5, per-row roundoff <=2/S.
    # Induction bounds row error by n*213*8^(n-1)/S.
    # Trace error <=2*n*213*8^n/S (deliberately generous).
    a,b,c,d=S,0,0,S
    u=E*S//1
    for t in v:
        a,b,c,d=(u-t)*a//S-c,(u-t)*b//S-d,a,b
    y=a+d+2*S
    err=2*len(v)*213*8**len(v)
    if y>4*S+err: return 1
    if y< -4*S-err: return -1
    return 0

def verify(r):
    keys='p q den N scale mesh cost'.split()
    need(type(r) is dict and set(r)==set(keys+['bands']),'keys')
    p,q,h,n,g,m,c=(integer(r[k]) for k in keys)
    need(3<=q<=63 and q%2==1 and 0<p<q and gcd(p,q)==1,'approximant')
    need(min(p,q-p)*h>q and min(n,m,g,c)>=1,'domain')
    rho=F(22,7)*(F(1,n+1)+F(4*n,h))
    B=r['bands']
    need(type(B) is list and len(B)==q,'count')
    v=[onsite((i*p)%q,q) for i in range(q)]
    total=width=0
    last=-4*g-1
    for i,b in enumerate(B):
        need(type(b) is list and len(b)==2,'pair')
        l,u=map(integer,b)
        need(-4*g<=l<u<=4*g and last<l,'order')
        last=u
        width=max(width,u-l)
        total+=isqrt((u-l)*g-1)+1
        x,y=F(l,g)+rho,F(u,g)-rho
        need(x<y,'frequency uncertainty')
        expected=1 if i%2 else -1
        need(extreme(x,v)==expected and extreme(y,v)==-expected,'band edge')
    need(width<=m and total<=c,'content or diameter')
    return dict(valid=True,bands=q,alpha=[str(F(p,q)-F(1,h)),str(F(p,q)+F(1,h))],
                inflation=str(rho),max_diameter=str(F(width,g)),half_cost_upper=str(F(total,g)))

def case(p,starts,mesh,cost):
    return dict(p=p,q=len(starts),den=16*10**12,N=2000000,
          scale=1000000,mesh=mesh,cost=cost,
          bands=[[l,-r] for l,r in zip(starts,reversed(starts))])

A=case(21,[-2597742,-2596048,-2590553,-2575607,-2572350,-2529732,-2523901,-2517981,
 -2369623,-2365573,-2346263,-2331369,-2325987,-1991955,-1987260,-1976957,-1928278,
 -1923153,-1889532,-1881183,-1876281,-189846,-186101,-172434,-146063,-139366,-13353,
 -3516,9740,135042,140560,169318,182175,187756,1874666,1877913,1887222,1918092,
 1923476,1974351,1982945,1989851,2323625,2327421,2343265,2361389,2366837,2516239,
 2520421,2527836,2569801,2572736,2589207,2594287,2596853],7040,2991000)
B=case(5,[-2598954,-2548638,-2365412,-2005754,-1914639,-186450,-49044,136099,
            1855539,1930856,2323503,2495958,2571075],98100,2999000)
C=case(1,[-2732055,-732055,1999996],1464200,2921300)

def unique(pairs):
    r=dict(pairs)
    need(len(r)==len(pairs),'duplicate key')
    return r

def tests():
    for t in A,B,C,dict(B,p=8): print(verify(t))
    # Exact q=3 polynomial E^3-6E provides a separate sign check.
    for j in range(-40,41):
        E=F(j,10)
        v=E**3-6*E
        need(extreme(E,[2*S,-S,-S])==(1 if v>4 else -1 if v< -4 else 0),'cubic')
    bad=[dict(B,mesh=98000),dict(B,cost=2997000),dict(B,N=700000),
         dict(B,den=10**11),dict(B,p=4),dict(B,scale=True),
         dict(B,bands=B['bands'][1:]),dict(B,bands=B['bands'][::-1]),
         dict(B,bands=[[-2598949,-2571075]]+B['bands'][1:]),
         dict(B,q=15),dict(B,den=1),dict(B,n=12)]
    for t in bad:
        try: verify(t)
        except ValueError as e: print('reject',e)
        else: raise ValueError('false acceptance')
    print('PASS 4 positives, 81 cubic controls,',len(bad),'rejections')

if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'supply JSON file, --self-test or --example')
        a=sys.argv[1]
        if a=='--example': print(json.dumps(A))
        elif a=='--self-test': tests()
        else:
            with open(a,'rb') as f: x=f.read(65537)
            need(len(x)<=65536,'size')
            print(json.dumps(verify(json.loads(x,object_pairs_hook=unique))))
    except (ValueError,TypeError,OverflowError,OSError,RecursionError) as e:
        print(json.dumps(dict(valid=False,error=str(e)[:180])))
        sys.exit(1)
