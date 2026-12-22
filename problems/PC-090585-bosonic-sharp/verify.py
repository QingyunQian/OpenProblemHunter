from fractions import Fraction as F
from random import Random
rand=Random(90585)
for case in range(120):
    n=rand.randrange(2,13)
    r=sorted((rand.randrange(1,101) for _ in range(n)),reverse=True)
    # Adjoin a sink to the prefix so every finite row has divergence 1.
    r.append(1)
    m=[[0]*(n+1) for _ in r]
    for i in range(n):
        m[i][i+1]=i+1
    for _ in range(n):
        cycle=rand.sample(range(n+1),rand.randrange(2,n+2))
        for i,j in zip(cycle,cycle[1:]+cycle[:1]):
            m[i][j]+=1
    for k in range(n):
        assert sum(m[i][j]-m[j][i] for i in range(k+1)
                   for j in range(k+1,n+1))==k+1
    for b in range(1,12):
        s=F(b,12)
        def hinge(i,j):
            return max(0,s*r[i]-r[j])
        edges=[hinge(i,i+1) for i in range(n)]
        assert all(hinge(i,j)>=sum(edges[i:j]) for i in range(n)
                   for j in range(i+1,n+1))
        assert sum(m[i][j]*hinge(i,j) for i in range(n+1)
                   for j in range(n+1))>=sum((i+1)*v for i,v in enumerate(edges))
print('1320 rational hinge and prefix-flux tests passed')
