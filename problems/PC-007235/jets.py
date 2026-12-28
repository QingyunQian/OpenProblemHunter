# SPDX-License-Identifier: Apache-2.0
"""Moving-eigenvector crystal. Compare raw and jet-corrected regular data."""
from mpmath import mp as m
m.dps = 50
I = m.eye(3)
f = m.matrix([1,1,1])/m.sqrt(3)
U = m.diag([2,1,3])
strength = m.mpf("1.7")


def blocks(q):
    g = m.exp(1j*q)*m.besselj(0,2*strength*m.sin(q/2))
    h = m.exp(-2j*q)*m.besselj(0,m.mpf("1.6")*m.sin(q))
    X = -m.matrix([[1,-g,0],[-m.conj(g),2,-h],[0,-m.conj(h),1]])/4
    H = (I-U*X)**-1*U
    F = (I+H*X)*f
    b = -(f.H*X*F)[0]
    return m.matrix([*X,*H,*F,b])


def interpolant(n):
    modes = list(range(-(n//2), n//2+1))
    x = [2*m.pi*j/n for j in modes]
    a = [blocks(t) for t in x]
    c = [sum(z*m.exp(-1j*l*t)/n for z,t in zip(a,x)) for l in modes]
    def evaluate(q):
        return sum(z*m.exp(1j*l*q) for l,z in zip(modes,c))
    def err(i):
        return lambda q: blocks(q)[i]-evaluate(q)[i]
    # entrywise jets. Correct X through degree 3, F through 1, b through 3.
    jets = {i:m.taylor(err(i),0,1 if i in [18,19,20] else 3)
            for i in list(range(9))+[18,19,20,21]}
    def both(q):
        y = evaluate(q)
        z = y.copy()
        for i,t in jets.items():
            z[i] += m.polyval(t[::-1],q)
        return y,z
    return both


def tests(n):
    interp = interpolant(n)
    for s in (".03",".003",".0003",".00003"):
        q = m.mpf(s)
        a = 4*m.pi/q**2
        V = U+a*f*f.H
        def dyson(x):
            return (I-V*m.matrix([[x[3*i+j] for j in range(3)] for i in range(3)]))**-1*V
        def fact(x):
            F = x[18:21,:]
            H = m.matrix([[x[9+3*i+j] for j in range(3)] for i in range(3)])
            return H+a*F*F.H/(1+a*x[21])
        true = blocks(q)
        target = dyson(true)
        def err(x):
            return max(map(abs, x-target))
        assert err(fact(true))<m.mpf("1e-26")
        y,z = interp(q)
        print(n,s, *(m.nstr(err(w),8) for w in (dyson(y),fact(y),dyson(z),fact(z))))


if __name__ == "__main__":
    print('grid q raw_X raw_factors corrected_X corrected_factors')
    for n in [7,11,17]:
        tests(n)
