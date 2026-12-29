"""Check finite-gap screened Hessians and branch ordering in the specified EFT."""
from math import sqrt
from itertools import product

X=(4,-15.001,37.76)
C=(8,-185.101,1294.)
def coexist(model):
    P,b,c=model
    return 3*b*b/(32*P*c)
def gap(m,a):
    P,b,c=m
    return (-b+sqrt(b*b-8*P*a*c))/(2*c)
def energy(m,a):
    P,b,c=m
    z=gap(m,a)
    return z*(2*P*a+z*(b/2+c*z/3))
def diff(a):
    return energy(X,a)-energy(C,a)
lo,hi=-1,coexist(X)
assert gap(C,hi)>(2*X[1]-C[1]/2)/(C[2]/2-4*X[2])
assert diff(lo)<0<diff(hi)
for j in range(70):
    mid=(lo+hi)/2
    if diff(mid)>0: hi=mid
    else: lo=mid
assert abs(diff(lo))<1e-12
threshold=-(X[1]*2/3+X[2]*4/9)/8
print("coexistence X and C",coexist(X),coexist(C))
print("switch",lo,"X instability boundary",threshold)
assert -1<threshold<lo and gap(X,-1)<1
assert gap(C,-1)<1
print("X gap squared at switch and left end",gap(X,lo),gap(X,-1))
print("C gap squared at coexistence and switch",gap(C,coexist(C)),gap(C,lo))

def tensor(vectors):
    return [[sum(v[i]*v[j] for v in vectors)/len(vectors)/3
             for j in range(3)] for i in range(3)]
cube=list(product((-1,1),repeat=3))
rotate=[((x-y)/sqrt(2),(x+y)/sqrt(2),z) for x,y,z in cube]
for m,vs in [(X,[[v for v in cube if v[0]==s*v[1]] for s in (1,-1)]),
             (C,[cube,rotate])]:
    axes=([(1/sqrt(2),1/sqrt(2),0),(1/sqrt(2),-1/sqrt(2),0),(0,0,1)]
          if m==X else [(1,0,0),(0,1,0),(0,0,1)])
    S=[]
    for vec in vs:
        mat=tensor(vec)
        S.append([sum(u[i]*mat[i][j]*u[j] for i in range(3) for j in range(3)) for u in axes])
        for row,u in enumerate(axes):
            assert all(abs(sum(mat[i][j]*u[j] for j in range(3))-S[-1][row]*u[i])<1e-12 for i in range(3))
    low,high=(-1,lo) if m==X else (lo,coexist(C))
    for j in range(101):
        a=low+(high-low)*j/100
        z=gap(m,a)
        for d in range(3):
            u,v=S[0][d]+z,S[1][d]+z
            det=u*v-2*z*(u+v)/3
            assert (det<0)==(m==X and d<2 and a<threshold)
            assert u+v-4*z/3>0
            # Pull back to A3,A8, setting g=1 and electromagnetism off.
            r,s,t=u-2*z/3,v-2*z/3,-2*z/3
            h33=r/4
            h88=(r+4*s-4*t)/12
            h38=(-r+2*t)/(4*sqrt(3))
            assert abs(h33*h88-h38*h38-det/12)<1e-12
print("PASS 202 favored samples x three joint blocks")
