"""Independent tests of the shared-workspace search and recovery in Section 3.

All arithmetic is rational. Index amplitudes use the inner product averaged
over the index, so the uniform superposition is represented by equal entries.
The tests cover noncommuting projectors, zero/sure accept and reject outcomes,
and the threshold descent with either answer allowed in the indifference band.
"""
from fractions import Fraction as F
from itertools import product


def inner(x, y):
    return sum(a*b+c*d for (a,c),(b,d) in zip(x,y))/F(len(x))


def scale(q, x):
    return [(q*a, q*b) for a,b in x]


def sub(x, y):
    return [(a-c, b-d) for (a,b),(c,d) in zip(x,y)]


def block(x, axes):
    out = []
    for (a,b),(u,v) in zip(x,axes):
        q = (a*u+b*v)/F(u*u+v*v)
        out.append((q*u,q*v))
    return out


def about_index(x):
    n = F(len(x))
    a, b = (sum(t)/n for t in zip(*x))
    return sub([(2*a,2*b)]*len(x),x)


def measurement(x, axes, steps):
    def flip(vec):
        return sub(vec, scale(2, block(vec, axes)))
    for _ in range(steps):
        x = about_index(flip(x))
    x = block(x,axes)
    for _ in range(steps):
        x = flip(about_index(x))
    return x


def test_recovery():
    count = 0
    for axes in (((1,0),)*2, ((0,1),)*3, ((1,0),(1,1),(3,-4)),
                 ((1,2),(-2,1),(3,2),(9,-4),(1,0))):
        for init in ((1,0),(F(3,5),F(4,5))):
            x = [init]*len(axes)
            for steps in (0,1,2,3,7,10):
                def P(u):
                    return measurement(u, axes, steps)
                def S(u):
                    return scale(inner(x,u),x)
                a = P(x)
                b = sub(x,a)
                p = inner(x,a)
                assert P(a) == a and inner(a,b) == 0
                assert inner(a,a) == p and inner(b,b) == 1-p
                total = F(0)
                for v in (a,b):
                    error = sub(v,S(v))
                    prob = inner(error,error)
                    assert prob == p*(1-p)
                    total += prob
                    if prob:
                        yes = P(error)
                        no = sub(error,yes)
                        ret = sum(inner(S(t),S(t)) for t in (yes,no))/prob
                        assert ret == 2*p*(1-p)
                        for t in (yes,no):
                            # Both failed branches stay on the same orthogonal line.
                            w = sub(t,S(t))
                            assert inner(w,w)*prob == inner(w,error)**2
                if total:
                    assert 1+total/ret == 2
                else:
                    assert p in (0,1)
                count += 1
    print("PASS exact pulled-back two-projector tests:",count)


def test_descent():
    # One unit is half the indifference width. Include unreachable bounds,
    # false/true promise endpoints and intermediate values.
    def descend(values, a, tau):
        assert max(values) >= a
        if len(values)==1:
            assert values[0] >= tau
            return
        half = len(values)//2
        left, right = values[:half], values[half:]
        if max(left)>a-2:
            descend(left, a-2, tau)
        if max(left)<a:
            descend(right, a, tau)
    count=0
    for b in range(2,7):
        tau = 2*((b-1).bit_length()+1)
        a = 2*tau
        for vals in product((0,tau-1,a-3,a-2,a-1,a),repeat=b):
            if max(vals)>a-2:
                descend(vals,a-2,tau)
            if max(vals)<a:
                assert max(vals)<=2*tau
            count += 1
    print("PASS threshold descent arrays:",count)


if __name__=="__main__":
    test_recovery()
    test_descent()
