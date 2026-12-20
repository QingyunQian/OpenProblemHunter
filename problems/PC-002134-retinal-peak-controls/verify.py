if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import permutations,product
from fractions import Fraction as F
def dot(x,y):return sum(a*b for a,b in zip(x,y))
cols=[(1,0,0,0),(0,1,1,0),(1,0,1,1)]
p=[tuple(F(x)-F(sum(c),4) for x in c) for c in cols]
s=[dot(c,c) for c in p]
T=[dot(x,y)+dot(y,z)+dot(z,x) for x,y,z in product(*(set(permutations(c)) for c in p))]
assert sum(T)==0
v=sum(x*x for x in T)/len(T)
assert v==(s[0]*s[1]+s[1]*s[2]+s[0]*s[2])/3
print(len(T),v)
