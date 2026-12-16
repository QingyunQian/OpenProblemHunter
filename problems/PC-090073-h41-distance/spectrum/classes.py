"""Verify explicit light representatives from both discovery logs."""
from pathlib import Path
from instance import rank,bitset,rebuild
if not __debug__:raise RuntimeError('Enable assertions')
d=rebuild()
def orbit(v):
    return [tuple(sorted(41*(i//41)+(i%41+t)%41 for i in v)) for t in range(41)]
reps=set()
for file in ('isd.log','three.log'):
    lines=Path(file).read_text().splitlines()
    for row in lines:
        step,w,*x=map(int,row.split())
        assert len(x)==len(set(x))==w==24 and 0<=min(x)<=max(x)<328
        reps.add(min(orbit(x)))
    print(file,'supports checked',len(lines))
raw=[v for r in sorted(reps)for v in orbit(r)]
assert len(set(raw))==len(raw)==615
print('Classical rotation orbits',len(reps),'distinct words',len(raw),'span',rank(map(bitset,raw)))
for name,checks,stabilizers in [('X','hz','hx'),('Z','hx','hz')]:
    stabs=list(map(bitset,d[stabilizers]))
    check=list(map(bitset,d[checks]))
    perm=d['sector_exchange'] if name=='Z' else list(range(2993))
    # Five independent quotient functionals. Unit images are
    # obtained using a constant all-ones polynomial in light column 3.
    def projection(a):
        return sum((((a >> (328*j+123)) & ((1<<205)-1)).bit_count() % 2) << (j-3)
                   for j in range(3,8))
    for row in d[stabilizers]:
        z=bitset(perm[i] for i in row)
        assert not projection(z)
    for j in range(3,8):
        v=tuple(328*j+123+t for t in range(41))
        zz=bitset(perm[i] for i in v)
        assert all((zz&h).bit_count()%2==0 for h in check)
        assert projection(bitset(v))==1<<(j-3)
    print(name,'parity map onto 5 dimensions checked')
    piv={}
    for v in stabs:
        while v:
            i=v.bit_length()-1
            if i not in piv:piv[i]=v;break
            v^=piv[i]
    assert len(piv)==984
    rules=sorted(piv.items(),reverse=True)
    classes=set()
    for v in raw:
        for j in range(8):
            w=bitset(perm[328*j+i]for i in v)
            assert w.bit_count()==24 and all((w&h).bit_count()%2==0 for h in check)
            for i,h in rules:
                if w>>i&1:w^=h
            assert w and w not in classes
            classes.add(w)
    assert len(classes)==4920 and rank(classes)==1020
    print(name,'distinct nonzero weight-24 classes',len(classes),'quotient span',rank(classes))
