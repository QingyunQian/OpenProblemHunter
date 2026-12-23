def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp, sinh, sin, cos, pi, isclose, sqrt
from fractions import Fraction as F
from itertools import combinations,product

energies=[0,0,0.25,1.,1.5,3.]
pairs=list(combinations(range(len(energies)),2))
for beta in (0.25,3.,8.,32.):
    p=[exp(-beta*x) for x in energies]
    p=[x/sum(p) for x in p]
    for i,j in pairs:
        w=energies[j]-energies[i]
        D=(p[i]-p[j])/w if w else beta*p[i]
        x=beta*w/2
        mid=x/sinh(x) if w else 1.
        check(isclose(D*mid,beta*sqrt(p[i]*p[j]),rel_tol=1e-12))
        check(0<=1-mid<=x*x)
        h=.31
        U=((cos(h),-sin(h)),(sin(h),cos(h)))
        ids=(i,j)
        energy=sum(p[ids[r]]*(energies[ids[s]]-energies[ids[r]])*U[s][r]**2 for r,s in product(range(2),repeat=2))
        check(isclose(2*energy,2*D*w*w*sin(h)**2,abs_tol=1e-13))
    nu=2*pi/beta
    def corr(s):
        return sum((p[i]*exp(-s*(energies[j]-energies[i]))+p[j]*exp(s*(energies[j]-energies[i])))*(j-i)**2 for i,j in pairs)
    grid=6000
    def integrate(fn):
        return beta/(3*grid)*sum((1 if j in (0,grid) else (4 if j%2 else 2))*fn(beta*j/grid) for j in range(grid+1))
    coeff=0.
    for i,j in pairs:
        w=energies[j]-energies[i]
        coeff+=2*(p[i]-p[j])*w*(j-i)**2/(w*w+nu*nu)
    check(isclose(coeff,integrate(lambda s:corr(s)*cos(nu*s)),rel_tol=2e-8,abs_tol=2e-10))
print("4 temperatures, 15 spectral pairs, midpoint, energy variation and Matsubara integrals passed")

edges=list(combinations(range(4),2))
base=[F(1),F(1,4),F(1,5),F(2,3),F(2,5),F(3,8)]
def fields(probs,phase):
    result=[F(0)]*4
    for flags in product(range(2),repeat=len(edges)):
        tags=list(range(4))
        prob=F(1)
        for (i,j),b,p in zip(edges,flags,probs):
            prob*=p if b else 1-p
            if b:tags=[tags[i] if a==tags[j] else a for a in tags]
        for i in range(4):
            result[i]+=prob*sum(phase[j] for j in range(4) if tags[j]==tags[i])/tags.count(tags[i])
    return result
phase=[F(i*i,11) for i in range(4)]
bs=fields(base,phase)
check(bs[0]==bs[1] and sum(bs)==sum(phase))
check(fields(base,[x+5 for x in phase])==[x+5 for x in bs])
for i in range(6):
    def at(t):return fields(base[:i]+[t]+base[i+1:],phase)
    check([3*(x-y) for x,y in zip(at(F(2,3)),at(F(1,3)))]==[x-y for x,y in zip(at(F(1)),at(F(0)))])
# A touching pair at relative position (3/5,4/5,0) in a sine shear.
check((3/5)*sin(.01*4/5)>0 and bs[0]-bs[1]==0)
print("64 graph states, forced contact, common shift, all 6 conditional derivatives passed")
