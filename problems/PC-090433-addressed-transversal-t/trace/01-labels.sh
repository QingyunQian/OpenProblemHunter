cat > check.py <<'PY'
"""Enumerate possible short column-label multiplicities by Walsh inversion."""
from itertools import product
def dot(i,j):
    return (i&j).bit_count()%2
for h in range(1,4):
    outcomes=[]
    for w in product((8,12,14),repeat=2**h-1):
        if sum(w)>14*2**(h-1):continue
        nums=[sum((2*dot(i,j)-1)*v for i,v in enumerate(w,1)) for j in range(1,2**h)]
        if any(z<0 or z%2**(h-1) for z in nums):continue
        m=[z//2**(h-1) for z in nums]
        assert all(z%2==0 for z in m)
        for i,v in enumerate(w,1):
            assert sum(z for j,z in enumerate(m,1) if dot(i,j))==v
        outcomes.append(m)
    print("rank",h,"weight profiles",len(outcomes),"even classes only")
for h in range(4,101):
    assert 8*(2**h-1)>14*2**(h-1)
assert all(sum(dot(i,j) for j in range(1,16))==8 for i in range(1,16))
print("rank-four simplex has length 15 with all multiplicities one")
# Enumerate all affine words in four coordinates.
assert {sum(dot(a,i)^b for i in range(16)) for a in range(16) for b in (0,1)}=={0,8,16}
print('affine 4-cube weight check passed')

PY
python3 -IB check.py
