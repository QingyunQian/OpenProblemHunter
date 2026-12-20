if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import product
# Times from Claire's clock. All quantities in consistent units.
a,b=F(999,1000),F(998,1000)
T=100000
def windows(T):
    e,l=F(T)/a,F(T)/b
    delays=[[20,22],[23,19]]
    slots=[(e-d[0],l-d[1]) for d in delays]
    return l-e,min(y-x for x,y in slots)
for t in [1000,T]:
    gap,sep=windows(t)
    print('wait, gate gap, least control separation',t,round(float(gap),6),round(float(sep),6))
    assert (sep>10 and gap>60)==(t==T)
I=(1,0,0,1)
X=(0,1,1,0)
Z=(1,0,0,-1)
S=(1,0,0,1j)
def mul(a,b):
    return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2))for i,j in product(range(2),repeat=2))
def act(u,m,env,site):
    if u==I:return m,env
    # Gate on the occupied rail. Retain a common environment index per lab.
    return mul(u,m),env+[site]
def network(g,branch):
    m,e=I,[]
    for i,u in enumerate(g):
        if (i in (0,3))==(branch==0):
            m,e=act(u,m,e,i%2)
    return m
for g in product([I,X,Z,S],repeat=4):
    assert network(g,0)==mul(g[3],g[0])
    assert network(g,1)==mul(g[2],g[1])
assert network([X,Z,X,Z],0)==tuple(-x for x in network([X,Z,X,Z],1))
print('256 independent settings, opposite phase on tied X,Z')
# Compare switch Kraus pairs for two different instruments.
A=[(1,0,0,0),(0,0,0,1)]
B=[(.8,0,0,1),(0,0,.6,0)]
for i,j in product(range(2),repeat=2):
    g=A[i],B[j],A[i],B[j]
    assert (network(g,0),network(g,1))==(mul(B[j],A[i]),mul(A[i],B[j]))
print('4 shared-environment Kraus blocks')
