"""Short independent checks for the size-16 proof, including overlap parity."""
from itertools import combinations, combinations_with_replacement
from collections import Counter


def dot(a,b):
    return (a&b).bit_count() % 2


def candidates():
    for r in range(1, 6):
        forms = list(range(1, 2**r))
        for support in [()] + [(s,) for s in forms] + list(combinations(forms, 2)):
            for delta in {0:[0], 1:[4,6,8], 2:[4]}[len(support)]:
                v = [8-delta*sum((-1)**dot(x,s) for s in support) for x in forms]
                if any(u < 0 or u % (1 << (r-1)) for u in v):
                    continue
                m = [0] + [u >> (r-1) for u in v]
                assert sum(m)<=16
                for s in forms:
                    assert sum(m[x]*dot(x,s) for x in forms)==8+delta*(s in support)
                yield r,m


def check_spectra():
    cnt=Counter()
    for r,m in candidates():
        cnt[(r,tuple(sorted(m[1:])))] += 1
        if r==2:
            assert sum(sum(m[x]*dot(x,s) for x in range(1,4)) in (8,12)
                       for s in range(1,4))>=2
        if r>=3 and sorted(m[1:]) != [1]*3+[3]*4:
            for a,b in combinations(range(1,len(m)),2):
                u,v,w=sorted([m[a],m[b],m[a^b]])
                assert u==0 or v<3
    for (r,m),num in sorted(cnt.items()):
        print('rank',r,'multiplicities',dict(Counter(m)),'spectra',num)
    assert len(cnt)==17
    print('all rank-two odd overlaps stay in one label plane after the rank-three exclusion')


def check_geometry():
    # Rank-four two-excess impossibility with f,g fixed to the lowest bits.
    J = [x for x in range(16) if dot(3,x)]
    K = [x for x in range(16) if x&3==3]
    outside = range(4,16)
    assert {tuple(x for x in K if dot(x,s)) for s in outside} == set(combinations(K,2))
    assert all(sum(dot(x,s) for x in J)==4 for s in outside)
    assert len({tuple(dot(x,s) for s in outside) for x in J})==8
    # Rank-five translated flat.
    H = [{x for x in range(16) if dot(s,x)==v} for s in range(1,16) for v in (0,1)]
    assert {len(a&b) for a,b in combinations(H,2)}=={0,4}
    assert all(len(a)==8 for a in H)
    planes = {tuple(sorted(a&b)) for a,b in combinations(H,2) if a&b}
    assert planes == {p for p in combinations(range(16),4) if p[0]^p[1]^p[2]^p[3]==0}
    assert len(planes)==140
    print('rank-four exceptional pairs',len(list(combinations(K,2))))
    print('full four-space hyperplanes',len(H),'planes',len(planes))


def check_symmetric():
    total=0
    for r in range(1,6):
        pairs=list(combinations_with_replacement(range(r),2))
        for mask in range(1<<len(pairs)):
            rows=[0]*r
            for i,(a,b) in enumerate(pairs):
                if mask>>i&1:
                    rows[a] |= 1<<b
                    rows[b] |= 1<<a
            diag=sum(v & (1<<j) for j,v in enumerate(rows))
            span={0}
            for v in rows:
                span.update([v^u for u in span])
            assert diag in span
            total+=1
    print('symmetric matrices tested',total)


if __name__=='__main__':
    check_spectra()
    check_geometry()
    check_symmetric()
    print('PASS')
