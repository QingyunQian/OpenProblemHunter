"""All positions fractional on direct axes meeting at 120 degrees."""
import numpy as np
from math import pi,sqrt
from itertools import combinations
U=np.array([[.5,0],[1,.5],[.5,.5]])
H=np.array([[.5,0],[.5,.5],[0,.5],[-.5,0],[-.5,-.5],[0,-.5]])
# Normalized Fourier integral by the divergence theorem in fractional coordinates.
def poly(P,q):
    k=2*pi*np.array(q)
    d=np.roll(P,-1,axis=0)-P
    area=np.dot(P[:,0]+d[:,0]/2,d[:,1])
    return np.sum((k[0]*d[:,1]-k[1]*d[:,0])*np.exp(1j*((P+d/2)@k))
                  *np.sinc((d@k)/(2*pi)))/(1j*(k@k)*area)
# Independent integration by triangle fans and tensor Gauss-Legendre.
def area_check(P,q):
    a=np.mean(P,axis=0)
    x,w=np.polynomial.legendre.leggauss(20)
    x=(1+x)/2
    w=w/2
    total=norm=0
    for b,c in zip(P,np.roll(P,-1,axis=0)):
        pts=a+x[:,None,None]*((1-x[None,:,None])*(b-a)+x[None,:,None]*(c-a))
        W=(w*x)[:,None]*w[None,:]*abs(np.linalg.det([b-a,c-a]))
        total+=np.sum(W*np.exp(2j*pi*(pts@q)))
        norm+=np.sum(W)
    return total/norm

def row(q):
    h=poly(H,q).real
    a,b=poly(U,q).real,poly(U,q).imag
    return [h*h,2*h*a,a*a,b*b]
q1=(.5,-.5)
q2=(.5,.5)
a=4/pi-8/pi**2
b=8/pi**2
assert abs(poly(U,q1)-a-1j*b)<1e-14 and abs(poly(U,q2)+b)<1e-14
pool=[(i/2,j/2) for i in [1,3,5,7,9] for j in [1,-1,3,-3,5,-5,7,-7,9,-9]
      if abs(j)<=i and (i*i+i*j+j*j)<=49 and (i/2,j/2) not in [q1,q2]]
tests=[(np.linalg.det([row(q) for q in (q1,q2,q3,q4)]),q3,q4) for q3,q4 in combinations(pool,2)]
det,q3,q4=max(tests,key=lambda z:abs(z[0]))
design=[q1,q2,q3,q4]
for q in design:
    for P in (H,U):
        assert abs(poly(P,q)-area_check(P,q))<2e-13
    print(q,"hex %.9f triangle %+.9f%+.9fi"%(poly(H,q).real,poly(U,q).real,poly(U,q).imag))
print("det %.12g condition %.7g"%(det,np.linalg.cond([row(q) for q in design])))
print("matrix",np.array([row(q) for q in design]))
for kind,r,s in [('center',.5,1),('wire',a,b)]:
    m=sqrt(.25*3/(72.5*.85))/(2*s)
    # Explicit 2x2 sum compared with a nuclear peak in the same repeat.
    for cells in (4, 16, 36):
        Fn = 7.3
        nmag = cells // 4
        magnetic = nmag / 4 * 72.5 * .85 * (8*m*s)**2 / 3
        nuclear = nmag / 4 * (4*Fn)**2
        assert abs(nuclear-cells*Fn**2)<1e-10
        assert abs(magnetic/nuclear*Fn**2-.25)<1e-12
    print("single-translation peak",kind,m*sqrt(3))
    ratio=(r/s)**2*.95/.85
    print(kind,"moment %.9f endpoints %.9f %.9f ratio %.9f I1 %.9f"%
          (m,m*sqrt(.14/.25),m*sqrt(.36/.25),ratio,.25*ratio))
    for q in design:
        Z=np.exp(2j*pi*(U.mean(axis=0)@q)) if kind=='center' else poly(U,q)
        print("  ",q,"I/f^2 %.9f"%(72.5*(8*m*Z.real/4)**2/3))
print("M1 and M2 rms amplitudes per primitive cell",sqrt(.1/72.5/.95),sqrt(.25/72.5/.85))
print("hex stripe limit",sqrt(.1*3/72.5/.95))
print("wire odd/even upper at nominal intensity",sqrt(.4*.85/.95-(a/b)**2))

# Exact edge integration. Endpoints have phases that are multiples of pi/2.
import sympy as sp
def closed(P,q):
    v=[[sp.Rational(float(t)) for t in p] for p in P]
    k,l = [sp.Rational(float(t))*2*sp.pi for t in q]
    area=total=0
    for (x,y),(X,Y) in zip(v,v[1:]+v[:1]):
        a,b=X-x,Y-y
        area += (x+X)*b/2
        z=k*a+l*b
        factor=1 if z==0 else (sp.exp(sp.I*z)-1)/(sp.I*z)
        total += (k*b-l*a)*sp.exp(sp.I*(k*x+l*y))*factor
    return sp.expand_complex(sp.cancel(total/(sp.I*(k*k+l*l)*area)))
exact=[]
for q in design:
    h=closed(H,q)
    A,B=closed(U,q).as_real_imag()
    exact.append([h*h,2*h*A,A*A,B*B])
    print(q,sp.simplify(h),sp.simplify(A),sp.simplify(B))
D=sp.factor(sp.Matrix(exact).det())
print("exact determinant",D)
assert abs(float(D)-det)<1e-12 and float(D)>.028
assert sp.simplify(sp.Matrix(exact[2])-sp.Matrix(exact[1])/9-sp.Matrix([0,0,0,256/(9*sp.pi**4)]))==sp.zeros(4,1)
for q in [(1,0),(1,1),(2,-1)]:
    assert abs(6*poly(H,q)+2*poly(U,q).real)<1e-13
print("odd power identity and integer reciprocal tiling checked")

# Counts rounded as in Tables III / IV. The first pair are limits.
for Fn2, RN, IB, RM, IM, quoted in [(10.1,.54,154000,1.78,3,.06),
     (11.3,.35,71000,1.78,3,.09),(10.1,.54,77785,1.09,3.6,.23),
     (11.3,.62,89065,1.09,3.6,.26)]:
    val=1000*Fn2*RN*IM/(IB*RM)
    assert abs(val-quoted)<.006
    print("reference ratio, mbarn",round(val,5))
