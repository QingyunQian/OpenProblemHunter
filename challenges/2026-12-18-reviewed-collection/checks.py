"""Small reproducible calculations cited in the statement corrections (Python 3)."""
from fractions import Fraction as Q
from math import log, sqrt, exp, tanh, isclose
from itertools import product
if not __debug__:
    raise ValueError("Use standard Python without -O")

# PC-14335. The output label +I is assumed to denote both a term and padding.
def sample_and_min(identity):
    x=Q(1,4)
    assert x+identity<=1
    return (x,identity+(1-identity-x)),identity-x
a,e=sample_and_min(0)
b,f=sample_and_min(Q(3,4))
assert a==b and e<=0<Q(1,4)<=f
print("14335: identical distributions, minimum energies",e,f)
def accept(x,y):
    return Q((x+y)**2,2*(x*x+y*y))
assert accept(1,0)==accept(0,1)==Q(1,2) and accept(1,1)==1
print("13550: basis 1/2, nonnegative superposition 1")

# PC-1740. Exact endpoint conversions, independent of floating-point rounding.
for l,h,out_l,out_h in [('1.4397098471655953','1.451263576','0.68905470','0.69458440'),
                        ('1.44434386422','1.445215237167','0.69193845','0.69235591')]:
    assert Q('0.6875')<Q(out_l)<1/Q(h)<1/Q(l)<Q(out_h)<Q('0.69505')
    print("1740: outward bounds",out_l,out_h)

# PC-1193. Cross-boundary integral after u = log(e/t), upper cutoff U.
print("1193: truncated integrals", [round(log(u/2),5) for u in (4,16,256,65536)])
def commute(a,b):
    return sum(x!=y and 'I' not in (x,y) for x,y in zip(a,b))%2==0
assert all(commute('ZZ',w) for w in ('ZI','IZ','XX')) and not commute('ZI','XX')
print("12686: ZZ commutes with all Hamiltonian terms and the selected couplings")
for bits in product((0,1),repeat=8):
    out=list(bits)
    for j in range(1,len(bits)):
        out[j]^=out[j-1]
    assert out[-1]==sum(bits)%2
print("12688: nearest-neighbor CNOT cascade gives parity on all 256 inputs")
u,v=[1]*4,[1,1j,-1,-1j]
assert list(map(abs,u))==list(map(abs,v)) and sum(u)==4 and sum(v)==0
print("1568: equal intensities with different field spectra")

# PC-14841. On each face of [-1,1]^3 round free coordinates to multiples of 1/6.
# Normalizing to a unit vector increases this error by at most a factor 2.
assert 3*2*sqrt(2)/12+0.1<1
print("14841: positive slack for a finite spherical cover with r=1")
print("2645: fixed-cutoff tail probabilities", [round(exp(-x),6) for x in (1,2,4)])
a,b=[Q(2,5),Q(2,5),Q(1,5)],[Q(1,5),Q(1,5),Q(3,5)]
assert sum(a)==sum(b)==1 and a[0]/a[1]==b[0]/b[1] and a[0]-b[0]==Q(1,5)
print("4100: unchanged ratio, absolute population change",a[0]-b[0])
w=[(x,y,exp(x*y)) for x,y in product((-1,1),repeat=2)]
assert isclose(sum(x*y*z for x,y,z in w)/sum(z for _,_,z in w),tanh(1))
print("13255: Ising correlation at beta J = 1",round(tanh(1),8))
