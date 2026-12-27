"""Small exact diagnostics for the readout proofs, Python 3.10+, no dependencies."""
from fractions import Fraction as F
from itertools import product


def require(b):
    if not b:
        raise ValueError("diagnostic failed")


def parity(i):
    return (-1)**(i.bit_count() % 2)


def causal_test():
    # Exhaust every sign function on three bits and all its restrictions.
    # The second ideal input sees the first sign, and the third sees a
    # nonlinear function of both previous sign/fault pairs.
    p = F(1,5)
    histories = list(product(range(4), repeat=3))
    data = {}
    for path in histories:
        signs = sum((v&1) << j for j,v in enumerate(path))
        bad = sum((v>>1) << j for j,v in enumerate(path))
        pre = [1, signs & 1, int(path[0] == 2 or path[1] == 3)]
        raw = sum(a << j for j,a in enumerate(pre))
        delivered = (bad & signs) | ((7^bad) & raw)
        mass = p**bad.bit_count()*(1-p)**(3-bad.bit_count())/8
        data[path] = (signs,delivered,mass)
    require(sum(z[2] for z in data.values()) == 1)
    seen = set()
    restrictions = 0
    for truth in range(256):
        for core in range(8):
            for assignment in range(8):
                if assignment & ~core:
                    continue
                restrictions += 1
                restricted = tuple(1-2*((truth >> ((v & ~core) | assignment)) & 1)
                                   for v in range(8))
                seen.add(restricted)
    for values in sorted(seen):
        c = [F(sum(values[x]*parity(x&j) for x in range(8)),8) for j in range(8)]
        A = max(i for i,z in enumerate(c) if z)
        sign = 1 if c[A] > 0 else -1
        mart = {}
        for path in histories:
            s,v,prob = data[path]
            for t in range(4):
                pre = path[:t]
                if pre in mart:
                    continue
                mask = (1<<t)-1
                val = sum(z*parity(i&v&mask) for i,z in enumerate(c)
                          if (i^A) & ~mask == 0)
                mart[pre] = sign*val*parity(A&s&mask)*p**(A&~mask).bit_count()
            require(mart[path] == sign*values[v]*parity(A&s))
        require(mart[()] == abs(c[A])*p**A.bit_count())
        for t in range(3):
            for pre in product(range(4), repeat=t):
                total = sum(mart[pre+(x,)]*(p if x>=2 else 1-p)/2 for x in range(4))
                require(total == mart[pre])
                if not any(i>>t & 1 and z for i,z in enumerate(c)):
                    require(all(mart[pre+(x,)] == total for x in range(4)))
    print("sign functions",len(seen),"restrictions",restrictions,
          "feedback histories",len(histories))


def block_test():
    # Conditional-expectation construction. Check first that the objective
    # never exceeds its starting expectation, then all supports on small n.
    p = F(1,4)
    for h,n in [(1,6),(2,8),(3,10),(4,12)]:
        score = [F(1)]*((1<<h)-1)
        cols = []
        for _ in range(n):
            v = min(range(1<<h), key=lambda x:sum(
                a*(p if parity(i&x)<0 else 1) for i,a in enumerate(score,1)))
            cols.append(v)
            new = [a*(p if parity(i&v)<0 else 1) for i,a in enumerate(score,1)]
            require(sum(new) <= sum(score)*(1+p)/2)
            score = new
        codes = [sum(1<<j for j,v in enumerate(cols) if parity(u&v)<0)
                 for u in range(1,1<<h)]
        require(sum(score) == sum(p**w.bit_count() for w in codes))
        require(sum(score) <= ((1<<h)-1)*((1+p)/2)**n < 1)
        failure = F()
        for hit in range(1<<n):
            span = {0}
            for j,x in enumerate(cols):
                if not (hit >> j & 1):
                    span |= {v^x for v in span}
            bad = len(span) < 1<<h
            require(bad == any(not (w & ~hit) for w in codes))
            if bad:
                failure += p**hit.bit_count() * (1-p)**(n-hit.bit_count())
        require(failure <= sum(score))
        print("h",h,"n",n,"columns",*cols,"iid failure",failure,"union",sum(score))


if __name__ == "__main__":
    causal_test()
    block_test()
    print("PASS")
