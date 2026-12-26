# SPDX-License-Identifier: Apache-2.0
"""Exact small-word checks. All complex components below are small integers."""
from itertools import product
from random import Random
from collections import Counter

def gamma(v, j):
    # Jordan-Wigner: strings of Z followed by X or Y.
    b = 1 << (j//2)
    w = [0]*len(v)
    for k, t in enumerate(v):
        sign = (-1)**((k & (b-1)).bit_count())
        w[k^b] = sign*t*((-1j if k&b else 1j) if j&1 else 1)
    return w

def direct(m, word):
    # Empty state has i gamma_{2j} gamma_{2j+1} = -1.
    v = [1]+[0]*((1<<m)-1)
    for op in reversed(word):
        if len(op)==1:
            v = gamma(v, op[0])
        else:
            i,j,s = op
            u = gamma(gamma(v,j),i)
            v = [x+1j*s*y for x,y in zip(v,u)]
    return v[0]  # unnormalized by 2^t

def reconnect(m, word, initial):
    p = [j^1 for j in range(2*m)]
    switches = 0
    for op in reversed(initial+word):
        if len(op)==1:
            continue
        i,j,_ = op
        a,b = p[i],p[j]
        if a!=j:
            p[i],p[j],p[a],p[b] = j,i,b,a
            switches += 1
    assert all(p[i]==i^1 for i in range(2*m))
    return switches

def independent(xs):
    piv = {}
    for x in xs:
        while x:
            k = x.bit_length()
            if k not in piv:
                piv[k]=x
                break
            x ^= piv[k]
    return list(piv.values())

def verify(m,word):
    initial = [(2*j,2*j+1,-1) for j in range(m)]
    ops = initial+word
    edges = [op for op in ops if len(op)==3]
    t = len(edges)-m
    boundary = [(1<<i)^(1<<j) for i,j,_ in edges]
    d = 0
    for op in word:
        if len(op)==1:
            d ^= 1<<op[0]
    def phase(x):
        signs, seq = 0, []
        for op in ops:
            if len(op)==1:
                seq.extend(op)
                continue
            if x&1:
                signs += op[-1]
                seq.extend(op[:2])
            x >>= 1
        inv = sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])
        return (signs + 2*inv)%4
    Q = {}
    for x in range(1<<len(edges)):
        z = d
        for j,mask in enumerate(boundary):
            if (x>>j)&1:
                z ^= mask
        if not z:
            Q[x] = phase(x)
    amp = direct(m,word)
    assert amp == sum(1j**u for u in Q.values())
    if not Q:
        return 'incidence zero'
    x0 = min(Q)
    h = {x^x0:(y-Q[x0])%4 for x,y in Q.items()}
    basis = independent(h)
    assert 2**len(basis)==len(h)
    rows = []
    for i,x in enumerate(basis):
        row = 0
        for j,y in enumerate(basis):
            b = (h[x^y]-h[x]-h[y])%4
            assert b in (0,2)
            row |= (b//2)<<j
        assert ((row>>i)&1)==x.bit_count()%2
        rows.append(row)
    rank = len(independent(rows))
    zeros = [x for x in h if all((h[x^y]-h[y]-h[x])%4==0 for y in basis)]
    assert len(zeros)==1<<(len(basis)-rank)
    assert (amp==0)==any(h[x] for x in zeros)
    if not amp:
        return 'radical zero'
    c = 2*m-len(independent(boundary))
    R = reconnect(m,word,initial)
    assert R == 2*(m-c)+rank
    A,B = int(amp.real),int(amp.imag)
    assert A*A+B*B == 2**(2*t-R)
    assert bool(rank%2)==bool(A*B)
    if A*B:
        assert abs(A)==abs(B)
    return 'primitive' if rank%2 else 'fourth'

def decoration():
    def X(a,b,d,e):
        return 15*a*e+2*a*d*e+2*a*b*e+14*a*d*b*e
    hits = []
    for a,b,c,d,e,f in product(range(2),repeat=6):
        parity = (b*d*f+a*c*e+(a*e+b*d)*c*f+a*d*(b*f+c*e))%2
        for s in (0,1):
            dx = (-X(a,b,d,e)+X(a,b^c,d,e^f)-X(a^b,c,d^e,f)
                  +(1-2*s)*X(b,c,e,f))
            assert dx%2==0
            assert parity==(5*s*b*f+dx//2)%2
        colors = {(0,0),(a,d),(a^b,d^e),(a^b^c,d^e^f)}
        assert bool(parity)==(len(colors)==4)
        if parity:
            hits.append(f'{a}{b}{c}/{d}{e}{f}')
    assert '010/101' in hits and '001/010' not in hits
    print('Raw primitive patterns out of 64:',len(hits))
    print(' '.join(hits))

if __name__=='__main__':
    tri = [(1,2,1),(2,0,1)]
    assert verify(2,tri)=='primitive'
    assert verify(4,tri+[(5,6,1),(6,4,1)])=='fourth'
    rng = Random(15971)
    counts = Counter()
    for m in range(1,5):
        for _ in range(500):
            w = [(*rng.sample(range(2*m),2),rng.choice([-1,1]))
                 for _ in range(rng.randrange(1,9))]
            for _ in range(rng.randrange(3)*2):
                w.insert(rng.randrange(len(w)+1),(rng.randrange(2*m),))
            counts[verify(m,w)] += 1
    print('Jordan-Wigner vs ordered trace:', sorted(counts.items()))
    assert len(counts)==4
    decoration()
