"""Interval checks for the corrected point target value and an explicit layout."""
from flint import arb, ctx

ctx.prec = 160
T = arb(2).log()
p, q = arb(37).sqrt(), arb(40).sqrt()
C = (6 + 2*(q-p) - 24*((q+6)/(p+6)).log()
     - 36*((arb(1)/3).asinh()-(arb(1)/6).asinh()))
J = arb(7)/(3*(p+6))
print('point limit', C)
print('increasing assignment', J)
print('gap', J-C)
if not (C > 0 and C < J):
    raise ArithmeticError('comparison')


def S(t):
    return (3*t.exp()).asinh()


def layout(m):
    h = T/m
    cost = arb(0)
    for i in range(m):
        t, v = i*h, (i+1)*h
        a, b = S(t), S(v)
        r = b-a
        if not (r > 0 and r < h):
            raise ArithmeticError('length')
        # First the high interval, then the low one. Both shift by h.
        for start, height, length in ((t, b-h, r), (t+r, a-t-h, h-r)):
            if not (height < S(start) and height-length > 0):
                raise ArithmeticError('height')
            value = 4*(-2*start-height).exp()*(1-(-length).exp())
            # In x the delay density is 2 exp(-start-height).
            dx = 2*((-start).exp()-(-start-length).exp())
            if not value.overlaps(dx*2*(-start-height).exp()):
                raise ArithmeticError('physical cost')
            cost += value
    if not (C < cost and cost < (3*h).exp()*C):
        raise ArithmeticError('limit enclosure')
    return cost


if __name__ == '__main__':
    for m in (64, 256, 1024, 4096):
        cost = layout(m)
        print(2*m, 'facets', cost)
        if m == 256 and not (cost < arb('0.192931') < arb('0.193112') < J):
            raise ArithmeticError('512-facet counterexample')
    if not (cost < J):
        raise ArithmeticError('finite layout')
