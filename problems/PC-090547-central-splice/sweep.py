"""PC-90547. Ordered pairs denote target, source. Python 3.12."""
def tree(leaves):
    # The last leaf stays attached to p. The other leaves end attached to it.
    for j in range(1,len(leaves)):
        z=leaves[j-1]
        yield z,leaves[j]
        for i in range(j-1):
            yield leaves[i],z

def half(n):
    u=n-1
    changes=[u-1]
    while changes[-1]>3:
        changes.append((changes[-1]+2)//2)
    assert changes[-1]==3
    # Sums 2 and 3, with the sum-4 singleton already generated.
    yield 0,2
    yield 0,2
    yield 0,3
    yield 1,2
    yield 1,0
    yield 2,3
    yield 3,4
    yield 2,3
    yield 0,3
    s=3
    for c in range(4,u+1):
        r=(c+1)//2
        m=c//2+1
        p=c-1-s
        even=(c%2==0)
        assert 0<=p<c//2
        for i in range(c//2):
            if i!=p:
                yield i,c-1-i
        if not even:
            yield r-1,p
        if c==u:
            if not even:
                yield p,s
            assert p==0 and s==u-1
            return
        change=c in changes
        # Extend by one right row. When switching, row c stays unanchored.
        yield c,c+1
        if not change:
            yield c,s
        a=c if change else s
        q=c-a
        assert 0<=q<r
        leaves=[i for i in range(r) if i!=p and i!=q]
        if p==q:
            # A boundary with pivot zero on entry and exit requires a small case.
            assert c==4 and r==2
            yield 1,0
            yield 1,0
        elif even:
            yield from tree(leaves+[p])
            yield q,p
            yield p,q
            for i in leaves:
                yield i,q
        else:
            yield from tree(leaves+[q])
            yield q,p
            yield p,q
            if change:
                yield q,s
                yield q,c
        if change:
            yield s,c
            for j in range(c//2 if even else m,c):
                if j!=s:
                    yield j,s
        s=a

def central(n):
    u=n-1
    r=n//2
    even=(u%2==0)
    leaves=list(range(1,r))
    if even:
        leaves.append(0)
    for j,x in enumerate(leaves):
        for y in leaves[j+1:]:
            yield y,x
    # Convert the spare before changing either anchored star.
    if even:
        yield r,0
        yield r,1
    for i in range(r-1):
        a,b=i+1,u-1-i
        yield a,b
        yield b,a
        if i:
            yield a,u-1
    for i in range(1,r-1):
        yield u-1-i,u-i
    if even:
        yield 0,u-r+1
    yield 0,u
    yield u,0

def circuit(n):
    assert n>=6
    left=list(half(n))
    yield from left
    yield from central(n)
    for i,j in reversed(left):
        yield n-1-i,n-1-j
