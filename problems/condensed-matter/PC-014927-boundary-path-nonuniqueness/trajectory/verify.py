"""Finite exact checks, no estimation of a critical point."""
from fractions import Fraction as F
from itertools import product


def f(x,d):
    return x + d*x*(1-x)


def paths():
    count = 0
    for den in range(2,30):
        for num in range(1,den):
            s = F(num,den)
            for k in range(11):
                d = F(k,20)
                assert f(0,d)==0 and f(1,d)==1
                assert 1+d*(1-2*s)>=F(1,2)
                # Parametrize a crossing by its earlier time s.
                c = f(s,d)
                assert c-s == d*s*(1-s) and c<1
                assert (c>s) == (k>0)
                count+=1
    print('Exact path checks',count)


def controller():
    n = 3
    edges = [(n*i+j,n*((i+1)%n)+j) for i,j in product(range(n),repeat=2)]
    edges += [(n*i+j,n*i+(j+1)%n) for i,j in product(range(n),repeat=2)]
    for t in (F(-2,3),F(0),F(1,5)):
        sat = 0
        for spins in product([-1,1],repeat=n*n):
            walls = sum(spins[i]!=spins[j] for i,j in edges)
            energy = F(3,7)*walls - t*sum(spins)
            assert energy >= -n*n*abs(t)
            if len(set(spins))>1:
                assert energy >= -n*n*abs(t)+F(3,7)
            sat += energy == -n*n*abs(t)
        assert sat==1+(t==0)
        print('Bias',t,'saturating controllers',sat)


def rank(rows):
    basis={}
    for a in rows:
        while a:
            k=a.bit_length()
            if k not in basis:
                basis[k]=a
                break
            a ^= basis[k]
    return len(basis)


def endpoints(L):
    def e(x,y,d):
        return 1<<(2*((x%L)*L+(y%L))+d)
    sites = list(product(range(L),repeat=2))
    star = [e(x,y,0)^e(x-1,y,0)^e(x,y,1)^e(x,y-1,1) for x,y in sites]
    face = [e(x,y,0)^e(x,y+1,0)^e(x,y,1)^e(x+1,y,1) for x,y in sites]
    assert all(bin(a&b).count("1")%2==0 for a in star for b in face)
    zfix = [1<<j for j in range(2*L*L)]
    r0=rank(star)+rank(face)
    r1=rank(face+zfix)
    assert 2*L*L-r0==2 and r1==2*L*L
    print('L',L,'two-layer torus ground dimensions',2**(2*r1-2*r0),2**(r1-r0),1)


paths()
controller()
for L in (3,4,7): endpoints(L)
print('PASS')
