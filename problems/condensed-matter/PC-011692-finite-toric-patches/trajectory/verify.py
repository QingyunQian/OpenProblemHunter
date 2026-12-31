"""Binary ranks, local crossings, and exact heat-bath coefficients."""
from fractions import Fraction as F


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def edges(x,y):
    return (((x,y),(x+1,y)), ((x+1,y),(x+1,y+1)),
            ((x,y+1),(x+1,y+1)), ((x,y),(x,y+1)))


def disk():
    cells = {(x,y) for x in range(8) for y in range(7)
             if y < 2 or x < 2 or x >= 6}
    all_edges = {e for x,y in cells for e in edges(x,y)}
    n = 0
    for l in range(9):
        for r in range(l,9):
            for b in range(8):
                for t in range(b,8):
                    def keep(v):
                        x,y = v
                        return l <= x <= r and b <= y <= t
                    E = [e for e in sorted(all_edges) if all(map(keep,e))]
                    bits = {e: 1<<i for i,e in enumerate(E)}
                    stars = {}
                    for e,v in bits.items():
                        for x in e:
                            stars[x] = stars.get(x,0)^v
                    faces = [sum(bits[e] for e in edges(x,y)) for x,y in cells
                             if l<=x<r and b<=y<t]
                    assert rank(stars.values()) + rank(faces) == len(E)
                    assert all(bin(a & z).count('1') % 2 == 0
                               for a in stars.values() for z in faces)
                    n += 1
    print('Rank and commutation on clipped U-shaped disks:',n)


def string(r):
    box = {(x,y) for x in range(20*r) for y in range(-10*r,10*r)}
    rim = set()
    for x,y in box:
        rim.symmetric_difference_update(edges(x,y))
    top = {e for e in rim if sum(y for x,y in e)>0}
    low = rim-top
    def inside(v):
        return max(map(abs,v))<=5*r
    for path in (top,low):
        assert sum(inside(i)^inside(j) for i,j in path)==1
    def ends(path):
        ans = set()
        for e in path: ans.symmetric_difference_update(e)
        return ans
    assert ends(top)==ends(low)=={(0,0),(20*r,0)}
    print('r',r,'string lengths',len(top),len(low),'both crossings odd')


def chain():
    eta = F(1,4)
    interior = eta/(1+eta**2)
    edge = eta
    assert max(interior,edge)*2<=F(1,2)
    print('Single-neighbor influences, interior and end:',interior,edge)


disk()
for r in (2,3,5): string(r)
chain()
print('PASS')
