"""Continue the even-fiber test through weight 50."""
from quartet import *
from itertools import permutations
def shift(z,k):
    return p.word(((i//15+k//15)%9)*15+(i+k)%15+(i//135)*135 for i in z)
def positions(v):
    while v:
        b=v&-v
        yield b.bit_length()-1
        v^=b
def possible(B,S):
    # B is the projection along 270, S along 15. At each pair fiber
    # choose the complementary pair by flipping all four bits.
    b=0;colsfree=[]
    def colmask(i):
        c=0
        for t in K:c^=cols[lift(i,t)]
        return c
    for q in positions(B|S):
        a=(B>>q)&1
        s=(S>>q)&1
        r=285 if a and s else 15 if a else 270
        b^=cols[lift(q,0)]^cols[lift(q,r)]
        colsfree.append(colmask(q))
    # Change any unused fiber from empty to full at extra cost four.
    slots=(50-2*(B|S).bit_count())//4
    assert 0<=slots<=1
    extra=[0]
    if slots:extra.extend(colmask(i) for i in range(270) if not ((B|S)>>i)&1)
    # Solve against the augmented columns, forcing a nonzero logical class.
    D=p.basis(colsfree)
    def normal(v):
        for i in sorted(D,reverse=True):
            if (v>>i)&1:v^=D[i]
        return v
    targets={normal(u<<540) for u in range(1,16)}
    return any(normal(b^v) in targets for v in extra)
def solve():
    payload=('18\n'+'\n'.join(' '.join(map(str,r)) for r in Z)+'\n').encode()
    result=subprocess.run(['./minimal'],input=payload,capture_output=True,check=True)
    print(result.stderr.decode().strip())
    print('streams sha256',hashlib.sha256(result.stdout).hexdigest())
    ctr=Counter();fail=Counter();bad=set();logicals={16:set(),18:set()};reps=set()
    rank=len(p.basis(x))
    for l in result.stdout.decode().splitlines():
        token,*ind=l.split()
        assert token=='C'
        block=list(map(int,ind))
        w=p.word(block)
        assert all((w&a).bit_count()%2==0 for a in z)
        islog=len(p.basis(x+[w]))>rank
        ctr[len(block),islog]+=1
        if islog:
            assert len(block) in (16,18)
            tr=[shift(block,k) for k in range(135)]
            logicals[len(block)].update(tr)
            if len(block)==16:reps.add(min(tr))
        if islog or len(block)>16:continue
        for t in K[1:]:
            if not clean(block,t):
                assert len(block)>=12
                bad.add(min(shift(block,k) for k in range(135)))
                fail[len(block),t]+=1
    print('sizes',ctr,flush=True)
    assert not any(k<6 for k,logical in ctr)
    print('unclean',fail,'translation representatives',len(bad))
    print('logical supports',[(u,len(v)) for u,v in logicals.items()])
    pairs=set()
    # Three nontrivial vectors or a trivial vector of weight >=18
    # forces at least two vectors with weight 16.
    for b in reps:
        for s in logicals[16]:
            if b!=s and 24<=(b|s).bit_count()<=25:pairs.add((b,s))
    # Smaller unclean vector plus the lighter of the two logicals.
    for s in bad:
        for b in logicals[16]|logicals[18]:
            if (b|s).bit_count()<=25:pairs.add((b,s))
    print('pair counts',Counter(tuple(sorted([b.bit_count(),s.bit_count(),(b^s).bit_count()])) for b,s in pairs))
    accepted=[]
    for a,b in sorted(pairs):
        for B,S,T in permutations((a,b,a^b)):
            if possible(B,S):accepted.append((B,S))
    print('feasible ordered pairs',len(accepted))
    if accepted:print(accepted[0])
    assert not accepted
if __name__=='__main__':solve()
