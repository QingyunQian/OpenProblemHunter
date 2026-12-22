"""Direct truth-table checks, independent of the entropy calculation."""
from itertools import product

def anf(a):
    c=list(a)
    step=1
    while step<len(c):
        for x in range(len(c)):
            if x&step:
                c[x]^=c[x-step]
        step*=2
    return [j for j,v in enumerate(c) if v]

for n in range(4,13):
    for i in range(2,n):
        values=[((x+1)^x)>>i&1 for x in range(2**n)]
        assert anf(values)==[(1<<i)-1]
        if i>=3:
            assert not any(v and x%8!=7 for x,v in enumerate(values))
print('Increment polynomials for n = 4,...,12 passed.')

# Test all affine combinations of input bits and f times input bits on five bits.
# With f=x4, the restrictions to x4=0 and x4=1 are arbitrary affine forms.
forms=[]
for a in range(32):
    forms.append([(x&a).bit_count()%2 for x in range(16)])
    if a>=16:
        forms[-1]=[1-b for b in forms[-1]]
S={tuple(u+v) for u,v in product(forms,repeat=2)}
assert len(S)==1024
for h in S:
    for k in range(32):
        p=[(x&k).bit_count()%2 for x in range(32)]
        assert tuple(a^(b*(x>>4)) for x,(a,b) in enumerate(zip(h,p))) in S
    assert max(map(int.bit_count,anf(h)),default=0)<=2
print('Shared-factor closure and degree:',len(S),'functions.')
