# SPDX-License-Identifier: Apache-2.0
from collections import Counter
def mul(a,b,p):
    c=Counter()
    for (i,j),x in a.items():
        for (u,v),y in b.items():
            c[i+u,j+v]+=x*y
    return {key:v%p for key,v in c.items() if v%p}
one={(0,0):1}
for p,depth in [(2,8),(3,5)]:
    F={(0,0):1,(1,0):1,(0,1):1}
    H=one
    for k in range(depth):
        f={(i*p**k,j*p**k):x for (i,j),x in F.items()}
        for _ in range(p-1): H=mul(f,H,p)
        assert mul(F,H,p)=={(i*p**(k+1),j*p**(k+1)):x for (i,j),x in F.items()}
        assert len(H)==(p*(p+1)//2)**(k+1)
    print('prime',p,'spacing',p**depth,'process sites',len(H))
def project(poly,axis):
    a=Counter()
    for key,v in poly.items(): a[key[axis]]+=v
    return {k for k,v in a.items() if v%3}
prod=mul({(1,0):1,(0,0):-1},{(0,1):1,(0,0):-1},3)
assert not any(project(prod,i) for i in (0,1))
for i in range(-20,21):
    for j in range(-20,21):
        if (i,j)!=(0,0):
            f={(i,j):1,(0,0):-1}
            assert project(f,0) or project(f,1)
print('two string sectors: product kills, no common step in test box')
