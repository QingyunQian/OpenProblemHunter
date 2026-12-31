"""Finite audits of the integer slope implications, standard library only."""
from math import gcd


def possible(q, p, c):
    # q along the zero-linking longitude, p along the positive meridian.
    rho = c*q+p
    sl = q*p-rho
    return rho > 1 and sl == -1 and (abs(q)==1 or abs(p)==1)


for c in range(1, 60, 2):
    good = {(q,p) for q in range(-120,121) for p in range(-120,121)
            if possible(q,p,c)}
    if c == 1:
        assert good == {(1,i) for i in range(1,121)} | {(i,1) for i in range(1,121)}
    else:
        assert not good
print('checked longitude and meridian signs for c = 1,3,...,59')

checks=0
for a in range(1,60):
    for b in range(-60,61):
        if not b or gcd(a,b)!=1:
            continue
        sl=a*b-a-b
        assert (sl==-1)==(a==1 or b==1)
        if b<0 and a>1 and abs(b)==1:
            assert -sl==2*a-1
        checks+=1
print('checked regular fiber signs on',checks,'primitive weight pairs')
