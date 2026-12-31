"""Exact CAR dilation test and rational Fourier-tail budget."""
from fractions import Fraction as Q
from math import factorial


def add(target,key,value):
    target[key] = target.get(key,0) + value


def act(state,u,create):
    out = {}
    for word,a in state.items():
        for i,b in enumerate(u):
            if b and bool(word >> i & 1) != create:
                sign = (-1)**bin(word % (1<<i)).count("1")
                add(out,word^(1<<i),sign*a*b)
    return out


def H(state,pairs):
    out = {}
    for u,v in pairs:
        phi = act(act(state,u,False),v,False)
        for key,val in act(act(phi,v,True),u,True).items():
            add(out,key,val)
    return out


def test_dilation():
    # A complete graph of pair penalties in a rotated basis.
    t,r = [],[]
    for a in (10,13,22,41):
        t.append(Q(a*a-1,a*a+1))
        r.append(Q(2*a,a*a+1))
    assert all(x*x+y*y == 1 for x,y in zip(t,r))
    basis = [[Q((-1)**bin(i&j).count("1"),2) for j in range(4)] for i in range(4)]
    def pairs(weights):
        a = [[w*b[j%4] for j,w in enumerate(weights)] for b in basis]
        return [(a[i],a[j]) for i in range(4) for j in range(i)]
    count = 0
    for mask in range(1,17):
        psi = {k:Q((k+2*mask)**2 % 13 - 6) for k in range(16)}
        phi = H(psi,pairs(t+r))
        projected = H(psi,pairs(t))
        assert all(phi.get(i,0) == projected.get(i,0) for i in range(16))
        lhs = sum(a*a for i,a in phi.items() if i>=16)
        number = sum(a*a*bin(i>>4).count("1") for i,a in phi.items())
        derivative = 0
        for j in range(4):
            basis_j = [Q(i==4+j) for i in range(8)]
            derivative += sum(a*a for a in act(phi,basis_j,False).values())
        # Here sum of both marginal frame operators = 3I.
        energy = sum(psi[i]*a for i,a in projected.items())
        assert 0 < lhs <= number == derivative <= 6*max(r)**2*energy
        assert energy <= sum(a*a for a in phi.values())
        count += 1
    print("Exact system/environment CAR checks:",count)


def bounds():
    # e^8 > 2900. For |j| >=1 use j^2 >= |j| in each independent sum.
    assert sum(Q(8**k,factorial(k)) for k in range(24)) > 2900
    def tail(a):
        return (1+Q(2,a-1))**2-1
    u,v = tail(2900**2), tail(2900)
    d = 2*u/(1+u)
    lower = (1-v)/(1+u)**2*(Q(1,25)-8*d)
    assert lower > Q(39,1000)
    print("Square-cell bound exceeds 39/1000:",lower)
    # Multiplicative factor altering the primitive period.
    ep = Q(1,100000)
    upper = (1+u)*(1+ep)
    d = 1-(1-u)*(1-ep)/upper
    lower = (1-v)*(1-ep)**2/upper**2*(Q(1,25)-8*d)
    assert lower > Q(39,1000)
    print("Primitive-cell variant exceeds 39/1000:",lower)


if __name__ == "__main__":
    test_dilation()
    bounds()
    print("PASS")
