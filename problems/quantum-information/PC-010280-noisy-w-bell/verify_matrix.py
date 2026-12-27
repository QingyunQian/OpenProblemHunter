"""Independent contraction of W on the one-excitation basis with interval Pauli entries.

Run with Python 3 in the same directory as verify.py. Only the integer data
and the claimed bound are inputs. Arithmetic rounds out on a fixed grid.
"""
from itertools import product
from math import isqrt
from verify import H, Z, OFF, COEFF, LOCAL, CUT

D = 10**30


def num(a, den=1):
    return a*D//den, -((-a*D)//den)


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def neg(a):
    return -a[1],-a[0]


def mul(a,b):
    t = [i*j for i in a for j in b]
    return min(t)//D, -((-max(t))//D)


def root(a):
    return isqrt(D*a[0]),isqrt(D*a[1])+1


def times(a,b):
    return (add(mul(a[0],b[0]),neg(mul(a[1],b[1]))),
            add(mul(a[0],b[1]),mul(a[1],b[0])))


one, zero = num(1),num(0)
unit = one,zero
null = zero,zero
quarter = num(1,4)
step = (mul(add(one,root(num(5))),quarter),
        mul(root(add(num(10),neg(root(num(20))))),quarter))
mats = [((unit,null),(null,unit)),((unit,null),(null,(neg(one),zero)))]
labels = [None,None]
for t,h in enumerate(OFF):
    z = num(Z[t],H)
    for a in range(h,10,2):
        labels.append((t,a))
        w = root(add(one,neg(mul(z,z)))),zero
        for _ in range(a):
            w = times(w,step)
        mats.append((((z,zero),(w[0],neg(w[1]))),(w,(neg(z),zero))))


def canonical(x):
    def act(i,s,r):
        if i<2:
            return i
        t,a=labels[i]
        return labels.index((t,(s*a+r)%10))
    return min(tuple(sorted(act(i,s,r) for i in x))
               for s in (-1,1) for r in range(0,10,2))


states = ((0,0,1),(0,1,0),(1,0,0))
keys = {x:canonical(x) for x in product(range(17),repeat=3)}
ids = sorted(set(keys.values()))
assert len(ids)==131
coeffs = dict(zip(ids,(0,)+COEFF))
score = zero
for xyz,key in keys.items():
    re,im = zero,zero
    for a,b in product(states,repeat=2):
        w = unit
        for i,j,k in zip(xyz,a,b):
            w = times(w,mats[i][j][k])
        re,im = add(re,w[0]),add(im,w[1])
    assert im[0]<=0<=im[1]
    score = add(score,mul(num(coeffs[key]),re))
# The factor of 3 accounts for the normalization of W.
assert 36514619010468143*3*D < score[0]*10**8
assert score[1]*10**8 < 36514619010468144*3*D
assert LOCAL*10**8*3*D < CUT*score[0]
print("PASS Pauli matrix interval check:",len(keys),"triples,",len(ids)-1,"nonconstant orbits")
print("3Q numerator interval",score,"denominator",D)
