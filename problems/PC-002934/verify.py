"""Enumerate a conditional order-bit example and every isolated-refresh mask."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

# Six groups of two orders. Constraints (111100,001111), all nonzero rows weigh four.
def lift(mask):
    return sum(3 << (2*i) for i in range(6) if (mask>>i)&1)
rows=[lift(x) for x in (15,60,51)]
bits=list(range(1<<12))
valid=[x for x in bits if all((x&r).bit_count()%2==0 for r in rows)]
assert len(valid)==1024
def uniform(mask):
    # A binary linear image is uniform on its image
    kept=4095^mask
    return len(set(x&kept for x in valid))==1<<kept.bit_count()
count=0
for erased in bits:
    u=uniform(erased)
    assert u==all(erased&r for r in rows)
    intact=sum(not(erased & (3<<(2*i))) for i in range(6))
    assert intact>=4 or u
    count+=int(u)
print("uniform projections",count,"of",len(bits),"entropy deficit bits",2)

# Unit heat bath, keeping the orbit fixed. Test every legal syndrome of an
# even-parity cycle, all translations by a pair of adjacent check flips.
states=[x for x in range(64) if x.bit_count()%2==0]
mass={x:F(1,3)**x.bit_count() for x in states}
pairs=0
for i in range(6):
    a=(1<<i)^(1<<((i+1)%6))
    for x in states:
        y=x^a
        def jump(u,v):
            return 1/(1+F(3)**(v.bit_count()-u.bit_count()))
        assert mass[x]*jump(x,y)==mass[y]*jump(y,x)
        assert jump(x,y)==1-jump(y,x)
        pairs+=1
print("detailed balance and orbit resampling",pairs)
