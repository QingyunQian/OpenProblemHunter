# SPDX-License-Identifier: Apache-2.0
"""Integer distribution checks, without imposing a reflecting energy cutoff."""
from collections import Counter
from fractions import Fraction


def level(n, s):
    q = n-s
    residues = {1:(0,1), 0:(0,3), -1:(2,3)}
    return 4*q*q + residues[(q>0)-(q<0)][int(s<0)]


def r(n, s):
    return n, -s


def j(n, s):
    return n-s, -s


def push(weights, f):
    out = Counter()
    for x, a in weights.items():
        out[f(*x)] += a
    return out


def mean(weights):
    return Fraction(sum(level(*x)*a for x, a in weights.items()), sum(weights.values()))


labels = set()
for n in range(-300, 301):
    for s in [-1,1]:
        assert level(n,s) not in labels
        labels.add(level(n,s))
        assert level(n,s)+level(-n,-s) == 8*(n-s)**2+3
        assert r(*r(n,s)) == j(*j(n,s)) == (n,s)
        assert j(*r(n,s)) == (n+s,s)
print(len(labels), "distinct oscillator levels and both involutions checked")
p = Counter({(1,1):1, (-1,-1):1})
for l in range(200):
    initial = mean(p)
    assert initial == 4*l+Fraction(3,2)
    measured = p + push(p,r)
    p = push(push(measured,r),j)
    assert sum(p.values()) == 2**(l+2)
    assert mean(measured)-initial == 8
    assert mean(measured)-mean(p) == 4
print("200 exact cycles: Q = 8, work out = 4, final energy =",mean(p))

p = {frozenset()}
for l in range(14):
    assert not any(0 in x for x in p)
    measured = p | {x ^ {0} for x in p}
    assert 2*sum(0 in x for x in measured) == len(measured)
    p = {frozenset(i+1 for i in x) for x in measured}
    assert len(p) == 2**(l+1) and not any(0 in x for x in p)
print("14 bounded cycles: Q = work out = half a gap, final support =",len(p))

# Covariances are diagonal here. Keep each diagonal entry rational.
F = Fraction
for eta in (F(1, 16), F(1, 3), F(1), F(2), F(11), F(99)):
    a2 = 1/(1+eta)
    x = y = F(1,2)
    for n in range(120):
        assert (x,y) == (F(1,2)+n*eta*a2/2, F(1,2)+n*eta/2)
        start = (x+y)/2
        y += eta
        after = (x+y)/2
        x,y = a2*y,x/a2
        out = after-(x+y)/2
        assert out == eta**2/(4*(1+eta))
        assert after-start == eta/2 and 0 < out < eta/4
print("Gaussian oscillator: 6 resolutions, 120 exact cycles each")

for d in range(1,9):
    r = 2*d
    for a in (F(1,2),F(1,5),F(1,100)):
        # p1,...,pd,x1,...,xd
        L = [F(1)]*r
        L[0],L[d] = 1/a,a
        dest = [(j+1)%r for j in range(r)]
        scale = [(-1 if j==r-1 else 1)*L[dest[j]]/L[j] for j in range(r)]
        def omega(i,j):
            return (int(i==j+d)-int(i+d==j))
        for i in range(r):
            for j in range(r):
                assert scale[i]*scale[j]*omega(dest[i],dest[j]) == omega(i,j)

        def step(cov):
            next_cov = [F(0)]*r
            for j in range(r):
                next_cov[dest[j]] = cov[j]*scale[j]**2
            return next_cov

        D = [F(1)]+[F(0)]*(r-1)
        piece = D
        B = [F(0)]*r
        V = [z*z/2 for z in L]
        for j in range(1,r+1):
            piece = step(piece)
            for i,x in enumerate(piece):
                V[i] += x*(r-j)/r
                B[i] += x/r
        assert piece == D and step(B)==B
        assert sum(B) == (1+(r-2)*a*a+a**4)/r
        assert 1 < r*sum(B) < r
        for n in range(4*r):
            expected = [u+v for u,v in zip(V,B)]
            measured = [u+v for u,v in zip(V,D)]
            V = step(measured)
            assert V == expected and sum(measured)-sum(V)==1-sum(B)
print("One-step bound: signed symplectic cycles and constant work verified for 1 through 8 modes")

for a,s,t in [(F(1,3),F(1,5),F(7,2)), (F(1,25),F(1,1000),F(1))]:
    x,y = F(1,2),F(1,2)
    for n in range(120):
        y += s
        w1 = (x+y)/2
        x,y = x*a**2, y/a**2
        w1 -= (x+y)/2
        y += t
        w2 = (x+y)/2
        x,y = x/a**2, y*a**2
        w2 -= (x+y)/2
        assert w1+w2 == (1-a**2)*t/2
        assert y==F(1,2)+(n+1)*(s+t*a**2)
print("Two-step balance: both driving works checked for 120 cycles at two settings")

# Finite blocks of the bounded-energy example. One entry for each path slot,
# the high slot, and each r-slot. Use unrotated slots for ordinary energies.
offset = 1
total_spikes = 0
for k in range(19):
    p_k = F(1, 2**(k+1))
    h = 2**(k+2)
    m = (k+2)**2
    b,r = k+1,k+2
    size = k+2+m
    energy = list(range(offset,offset+2*(size-1),2))
    offset += 2*(size-1)
    energy.insert(b,h)
    assert len(set(energy))==size

    def measure(v):
        z = list(v)
        z[k] = z[b] = (v[k]+v[b])/2
        z[r:] = [sum(v[r:])/m]*m
        return z

    def perm(v):
        return [v[r]] + v[:k] + [v[r+1],v[k],v[b]] + v[r+2:]

    def charge(v):
        return sum(j*x for j,x in zip(energy,v))

    def atom(i):
        z = [F(0)]*size
        z[i] = F(1)
        return z

    ones = [F(1)]*size
    assert perm(measure(ones)) == ones
    assert sorted(perm(list(range(size)))) == list(range(size))
    # Positivity of a power at the looping slot and ability to return to it.
    dest = [set([i+1]) for i in range(k)]
    dest.extend([{r,r+1}]*2)
    fan = {0,b}.union(range(r+2,size))
    dest.extend([fan]*m)
    for i in {0,k,b,r,r+1,r+2}:
        y = perm(measure(atom(i)))
        assert sum(y)==1 and min(y)>=0
        assert {j for j,c in enumerate(y) if c} == dest[i]
    def reachable(lists):
        todo = [r+2]
        visited = set(todo)
        while todo:
            nexts = lists[todo.pop()]-visited
            todo.extend(nexts)
            visited.update(nexts)
        assert len(visited)==size
    rev = [set() for _ in range(size)]
    for i,targets in enumerate(dest):
        for j0 in targets:
            rev[j0].add(i)
    reachable(dest)
    reachable(rev)
    assert r+2 in dest[r+2]
    v = atom(0)
    for n in range(k+35):
        measured = measure(v)
        after = perm(measured)
        assert sum(v)==sum(after)==1 and min(v)>=0
        if n<=k:assert v==atom(n)
        if n==k:
            assert p_k*h*measured[b]==1
            assert after[r]==after[r+1]==F(1,2)
            total_spikes += 1
        else:
            assert measured[b] <= F(1,m)
        if n>k:
            assert max(measured)<=F(1,m) and max(after)<=F(1,m)
        assert v[b]<=F(1,m)
        before,mid,end = map(charge,(v,measured,after))
        assert (mid-before)-(mid-end)==end-before
        v = after
print("Bounded-energy oscillator: primitive blocks and",total_spikes,"exact unit high-level contributions")
