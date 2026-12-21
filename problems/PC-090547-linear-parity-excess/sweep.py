"""All gates have (target, source) order. Indices start at zero."""
def clique(p,q,r,even):
    # Rows of the other ordinary leaves start at F_i + F_p.
    leaves=[i for i in range(r) if i not in (p,q)]
    if even:leaves.append(p) # the extra zero leaf
    # Grow a processed star, with a separate pivot edge to p.
    for j,row in enumerate(leaves):
        if j:
            z=leaves[j-1]
            yield z,row
            for i in range(j-1):yield leaves[i],z
    if not even and leaves:
        z=leaves[-1]
        yield z,q
        for i in range(len(leaves)-1):yield leaves[i],z
    yield q,p
    yield p,q
    if even:
        for i in leaves[:-1]:yield i,q

def block(s,t):
    assert 2<=s<=t<2*s
    def init(c,p):
        r=(c+1)//2
        m=c//2+1
        for i in range(r):yield i,c-i
        for i in range(r):
            if i!=p:yield i,p
        if s==t:return
        if c%2==0:yield r,r+1
        for j in range(m,t):yield j,j+1
        for j in range(m,t):
            if j!=s:yield j,s
    yield from init(s,int(s>=3))
    for c in range(s,t+1):
        r=(c+1)//2
        q=c-s
        if c==s:
            if r>1:yield from clique(1,0,r,c%2==0)
        else:
            p=q-1
            # Advance all old pairs, using a single right-hand control per row.
            old=c//2
            for i in range(old):
                yield i,c-1-i
            if c%2==0:
                yield r,s
            else:
                yield r-1,p
            yield from clique(p,q,r,c%2==0)
    yield from reversed(list(init(t,t-s)))

def circuit(n):
    for rev in (False,True):
        limit=n-1-int(rev)
        t=limit
        while t>=2:
            s=t//2+1
            for i,j in block(s,t):
                yield (n-1-i,n-1-j) if rev else (i,j)
            t=s-1

def targets(n):
    return {2**a ^ 2**(a+h) ^ 2**b ^ 2**(b+h)
            for h in range(1,n) for a in range(n-h) for b in range(a+1,n-h)}

def check(n):
    unit=[1<<i for i in range(n)]
    seen=set()
    state=unit[:]
    k=0
    for i,j in circuit(n):
        assert 0<=i<n and 0<=j<n and i!=j
        state[i]^=state[j]
        seen.add(state[i])
        k+=1
    assert state==unit,(n,'restoration',state)
    goal=targets(n)
    assert goal<=seen,(n,'missing',sorted(goal-seen)[:16])
    return n,len(goal),k,k-len(goal)
if __name__=='__main__':
    for n in range(4,81):
        z=check(n)
        if n<=10 or not n%8:print(*z)
