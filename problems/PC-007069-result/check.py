# SPDX-License-Identifier: Apache-2.0
"""Exact local second moments using signed coordinate axes."""
from fractions import Fraction as F

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def basis(n):
    return [tuple(int(i==j) for j in range(n)) for i in range(n)]

def act(g,p):
    if not g:
        return p
    v=[0]*len(p)
    i,j=g
    v[i]=p[j]
    v[j]=p[i] if i==0 else -p[i]
    return v

def check(d,plane=False):
    m=2 if plane else d
    letters=[(0,i) for i in range(1,m+1)]
    letters+=[(i,j) for i in range(3 if plane else 1,d+1) for j in range(i+1,d+1)]
    if not plane:
        letters.append(())
    for sign in ([-1] if plane else [-1,1]):
        pairs=[((1,)+tuple(s*b for b in x),(1,)+tuple(sign*s*b for b in x))
               for x in basis(d)[:m] for s in [-1,1]]
        for a in letters:
            for b in letters:
                mean=F(sum(dot(q,act(a,act(b,p))) for p,q in pairs),2*m)
                expected=0
                if a==b:
                    if not a:
                        expected=1+sign
                    elif a[0]==0:
                        expected=1+F(sign,m)
                    elif not plane:
                        expected=F(-2*sign,m) # unnormalized skew basis
                assert mean==expected,(a,b,sign,mean)
    print("moment table OK, d =",d,"support =",m,"letters =",len(letters))

for dim in (2,3,4,6,7,8):
    check(dim)
check(6,True)

# Cayley-Dickson basis 1,i,j,k,l,il,jl,kl.
def quat(i,j):
    if i==0 or j==0:
        return 1,i+j
    if i==j:
        return -1,0
    return (1 if j==i%3+1 else -1),6-i-j

def octonion(i,j):
    if i<4 and j<4:
        return quat(i,j)
    if i<4:
        s,k=quat(j-4,i)
        return s,k+4
    if j<4:
        s,k=quat(i-4,j)
        return (s if j==0 else -s),k+4
    s,k=quat(j-4,i-4)
    return (-s if j==4 else s),k

def cross(i,x):
    result=[0]*8
    for j in range(1,8):
        s,k=octonion(i,j)
        if k:
            result[k]+=s*x[j]
    return result

def comm(f,x):
    return [u-v for u,v in zip(f(1,f(2,x)), f(2,f(1,x)))]

e=basis(8)
for i in range(1,8):
    for j in range(1,8):
        assert cross(i,cross(i,e[j]))==[(-x if i!=j else 0) for x in e[j]]
a=comm(cross,e[4])
b=comm(lambda i,x: act((0,i),x),e[4])
assert a==[-2*x for x in e[7]] and not any(b)
print("cross bracket on l =",a,"B bracket on l =",b)
