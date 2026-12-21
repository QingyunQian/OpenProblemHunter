"""Exact binary controls for two parts of the argument. Python 3.10+."""
from collections import Counter

ONE = frozenset([(0,0)])

def mul(a,b,m=0):
    z = set()
    for i,j in a:
        for r,s in b:
            v = (i+r,j+s)
            if m:
                v = (v[0]%m,v[1]%m)
            if v in z:
                z.remove(v)
            else:
                z.add(v)
    return frozenset(z)

def children(g,a,f):
    z = mul(mul(g,a),f)
    return [frozenset((i//2,j//2) for i,j in z if (i%2,j%2)==(u,v))
            for u in range(2) for v in range(2)]

def odd(f,s):
    q = 1 << s
    m = q-1
    r = frozenset((i+1,j) for i,j in f if j%2==0)
    states = Counter({ONE:1})
    h = ONE
    raw = ONE
    for d in range(s):
        raw = mul(raw, [(i<<d,j<<d) for i,j in f],m)
        a = ONE
        if d%2==0 and d<s//2:
            # Only choose states outside (f). Test nondivisibility by division.
            def live(g):
                while g and max(g)[0]>=max(f)[0] and max(g)[1]>=max(f)[1]:
                    x,y = (v-w for v,w in zip(max(g),max(f)))
                    g = g ^ mul([(x,y)],f)
                return bool(g)
            choices = [(count,sorted(g)) for g,count in states.items() if live(g)]
            if choices:
                g = frozenset(max(choices)[1])
                a = mul(g,r)
                assert not children(g,a,f)[0] and live(a)
        h = mul(h,[(i<<d,j<<d) for i,j in a],m)
        nxt = Counter()
        for g,count in states.items():
            for child in children(g,a,f):
                nxt[child] += count
        states = nxt
    projector = raw ^ ONE
    out = mul(projector,h,m)
    assert out and not mul(f,out,m) and not mul(f,projector,m)
    assert sum(states.values()) == q*q
    print("odd",m,"projector",len(projector),"filtered",len(out),
          "unfolded product",sum(len(g)*c for g,c in states.items()))

def branch(s):
    # Singular point of (Y+1)^2+(X+1)^3 at (1,1). Parametrize by 1+t^2,1+t^3.
    q = 1 << s
    f = [(0,2),(1,0),(2,0),(3,0)]
    def powers(k):
        a = [1]
        for _ in range(q-1):
            a.append((a[-1] ^ (a[-1]<<k)) & ((1<<q)-1))
        return a
    a,b = powers(2),powers(3)
    # Pair coefficients at complementary degrees.
    rev = [int(format(u,'0%db'%q)[::-1],2) for u in b]
    z = {((-i)%q,(-j)%q) for i,u in enumerate(a) for j,v in enumerate(rev) if (u&v).bit_count()%2}
    assert z and not mul(f,z,q)
    print("branch",q,"weight",len(z),"area",q*q)

if __name__ == '__main__':
    for f in [[(0,0),(1,0),(0,1)],[(0,0),(1,1),(2,1),(1,2)]]:
        print("support",f)
        for s in range(4,9):
            odd(f,s)
    for s in range(3,9):
        branch(s)
