"""Rational upper bounds for the reference DD tensor-pole correction in §2.4."""
from fractions import Fraction as F


def check(cond):
    if not cond:
        raise ArithmeticError("inequality failed")


def constants(small):
    # Absolute pair matrix bounded entrywise by the outer product
    # of (p*m/K^2, d), in (other, preferred) order.
    if small:
        mu, p, d, sine, reg = map(F, ['.08', '2.3', '1.02', '1', '4.2'])
        h, l, den, equal, mixed = map(F, ['.53', '2.17', '3', '32', '6.1'])
    else:
        mu, p, d, sine, reg = map(F, ['.315', '4', '2', '2', '7'])
        h, l, den, equal, mixed = map(F, ['1.4', '4', '11', '210', '70'])
    gap = 1 - 4*mu**2
    z = gap - F(1, 2)
    check(z > 0 and den**2 * gap**2 * z >= 4)
    check(sine**2 * ((1+z)**2 - 4*mu**2*(1-z)) >= 2)
    check(reg * gap >= 4)
    check(p**2 >= sine**2 + reg)
    check(d**2 >= 1 + reg*mu**2)
    check(p*d >= sine*(1 + 2*reg*mu**2))
    check(h >= d/2+p*mu**2 and l >= d+p/2)
    u, v, w = 8/gap, 2+2/gap, 4/gap
    check(equal >= u*h*h + v*l*l + 2*w*h*l)
    check(mixed >= u*mu**2*h*l + v*h*l + w*(h*h + mu**2*l*l))
    return den, equal, mixed


def ceil6(x):
    k = -((-x.numerator * 10**6) // x.denominator)
    return f"{k//10**6}.{k%10**6:06d}"


def report(channel, width, frequency):
    y = F(width)
    # Classical 3.14 < pi < 22/7. Only upper estimates are needed.
    m_lo, m_hi = F('3.14')/y, F(22,7)/y
    small = m_hi <= F('.08')
    check(m_hi <= F('.315'))
    den, eq, mix = constants(small)
    ratio = F(1) if not frequency else 7*F(22,7)*max(1, F(frequency)/3)/11
    if channel == 'D':
        norm, power, vertex = 8/y, 6, mix*m_hi
    else:
        norm, power, vertex = 6/y, 8, eq*m_hi**2
    pref = 2*den*ratio*2/y**3*vertex**2/norm
    bounds = [pref*c*(1 + 1/(2*m_lo*(power-2*j-1)))
              for j,c in enumerate((4,32,64))]
    print(channel, width, *map(ceil6, bounds))


if __name__ == '__main__':
    print('channel Y  constant  linear  quadratic (rounded up)')
    for y, a in [('10','9.60'), ('16','11.35'), ('25.3','14.35'),
                 ('40.1','19.10'), ('63.6','26.80'), ('100.8','38.80')]:
        report('E/M', y, a)
    for y in ('38', '81', '174', '375'):
        report('D', y, None)
