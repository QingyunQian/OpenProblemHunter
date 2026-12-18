"""Independent literal traces, reflected recurrence and sharp return tests."""
from itertools import product
from random import Random
from contract import power, trace, mv, eye, ZERO


def check(ok, data):
    if not ok:
        raise ArithmeticError(data)


def literal(x, sign):
    """One period on an actual basis vector. Keep exact root-of-unity phase."""
    y = list(x)
    phase = 0
    for start in (0, 1):
        i = 0
        while i < len(y):
            a = y[i]
            if i == 0 and start:
                phase += a**3
                y[0] = 2*a % 13
                i += 1
            elif i == len(y)-1:
                phase += 2*a**3
                y[i] = (2 if sign == 1 else 6)*a % 13
                i += 1
            else:
                b = y[i+1]
                phase += a*a*b
                y[i], y[i+1] = (4*a-2*b) % 13, (4*b-2*a) % 13
                i += 2
    return tuple(y), phase % 13


def explicit_power(n, sign, t):
    table = {}
    for x in product(range(13), repeat=n):
        y, phase = x, 0
        for _ in range(t):
            y, h = literal(y, sign)
            phase += h
        table[x] = y, phase % 13
    return table


def exact_trace(table, e, v, d, m):
    hist = [0]*13
    for x, (y, phase) in table.items():
        w, g = table[tuple((i+j) % 13 for i, j in zip(x, d))]
        if all((i+j-k) % 13 == 0 for i, j, k in zip(w, e, y)):
            b = sum(i*j for i, j in zip(x, m)) + sum(i*j for i, j in zip(w, v))
            hist[(b+g-phase) % 13] += 1
    return tuple(i-hist[12] for i in hist[:12])


def traces():
    rng = Random(4565)
    good = nonzero = complex_count = 0
    for n, times in ((2, [0, 1, 5, 14, 31]), (3, [1, 4, 14, 17]), (4, [5, 9])):
        for sign in (1, -1):
            for t in times:
                table = explicit_power(n, sign, t)
                Ut = power(n, sign, t)
                for x, (y, h) in table.items():
                    phase = sum(a*x[i]*x[j]*x[k] for (i,j,k), a in Ut[1].items())
                    check((mv(Ut[0], x), phase % 13) == (y, h), (n, sign, t, x))
                def vec():
                    return tuple(rng.randrange(13) for _ in range(n))
                for case in range(12):
                    d, m, v = vec(), vec(), vec()
                    if case == 0:
                        d = m = v = (0,)*n
                    elif case == 1:
                        d = (0,)*n
                    elif case == 2:
                        d = (1,) + (0,)*(n-1)
                        m = v = (0,)*n
                    e = tuple(-a % 13 for a in table[d][0]) if case < 10 else vec()
                    expected = exact_trace(table, e, v, d, m)
                    actual = trace(Ut, e, v, d, m)
                    check(actual == expected, (n, sign, t, case, actual, expected))
                    good += 1
                    nonzero += int(any(actual))
                    a = list(actual)+[0]
                    complex_count += int(any(a[i] != a[-i] for i in range(1, 7)))
    print('literal Weyl traces:', good, 'nonzero:', nonzero, 'nonreal:', complex_count)


def reflected(x, sign):
    # P + P^{-1}, using the unfolded order alone
    L = len(x)
    path = [*range(0,L,2), *reversed(range(1,L,2))]
    out = [0]*L
    for i,u in enumerate(path):
        v = path[(i+1) % L]
        s = sign if i == (L+1)//2-1 else 1
        out[u] += s*x[v]
        out[v] += s*x[u]
    return out


def waves():
    count = 0
    for n in range(2, 21):
        for sign in (1, -1):
            for x in eye(n):
                y = literal(x, sign)[0]
                for _ in range(4*n):
                    z = literal(y, sign)[0]
                    r = reflected(y, sign)
                    predicted = tuple((32*b+4*c-a) % 13 for a,b,c in zip(x,y,r))
                    check(z == predicted, (n, sign, x, y, z))
                    x,y = y,z
                    count += 1
    print('signed wave comparisons:', count)


def returns():
    for n in (13, 169):
        for sign, T in ((1, 3*n), (-1, n)):
            for i, x in enumerate(eye(n)):
                y = x
                h = 0
                for t in range(1, 2*T+1):
                    y, g = literal(y, sign)
                    h = (h+g) % 13
                    if i == 0 and t < T:
                        check(any(y[1:]), ('early', n, sign, t))
                    if t == T:
                        check(y == tuple(-a % 13 for a in x), ('negation', n, sign, i))
                check(tuple(x) == y and not h, ('period', n, sign, i))
            print('L', n, 'sign', sign, 'first endpoint column', T, 'all basis columns return', 2*T)
    for sign, T in ((1, 39), (-1, 13)):
        F, C = power(13, sign, 2*T)
        check(F == eye(13), 'linear period')
        coeff = {}
        for ijk, a in C.items():
            key = tuple(sorted(ijk))
            coeff[key] = (coeff.get(key, 0) + a) % 13
        check(not any(coeff.values()), 'cubic period')
        reduced = power(13, sign, (10**40+7) % (2*T))
        huge = power(13, sign, 10**40+7)
        check(reduced == huge, 'binary powering')
        # Unit Hermitian return follows from the two opposite characters.
        Z = (1,)+(0,)*12
        O = (0,)*13
        U = power(13, sign, T)
        check(trace(U, O, Z, O, Z) == (13**13,)+(0,)*11, 'character')
        check(trace(U, O, Z, O, tuple(-a for a in Z)) == ZERO, 'opposite')
        v = trace(U, Z, O, Z, O)
        # Squared modulus by exact cyclic convolution with the complex conjugate.
        h = list(v)+[0]
        w = [sum(h[i]*h[(i-j) % 13] for i in range(13)) for j in range(13)]
        check(w[0]-w[12] == 13**13 and len(set(w[1:])) == 1, 'squared modulus')
        print('L 13 sign', sign, 'X,X echo numerator in cyclotomic basis', v)
    print('all checks passed')


if __name__ == '__main__':
    traces()
    waves()
    returns()
