"""Recover a Z support from a single size-six boundary hit, using low pivots."""
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

# The transcript for free mask 65698 contains a size-six hit of weight 32.
FREE = 65698
LOW = (1<<324)-1


def recover(path):
    cols = [[] for _ in range(18)]
    for q,line in enumerate(Path(path).read_text().splitlines()[650:]):
        v,u,b,a,t = map(int,line.split())
        cols[u].append((a,(a<<(9*u))|(b<<(162+9*v))|(t<<324),1<<q))
    piv = {}
    null = []

    def reduce_col(col,vec):
        for k in sorted_keys:
            if col & k:
                r,w = piv[k]
                col ^= r
                vec ^= w
        return col,vec

    for u in range(18):
        if FREE>>u & 1:
            for _,col,vec in cols[u]:
                while col:
                    k = col & -col
                    assert k<=LOW
                    if k not in piv:
                        piv[k] = col,vec
                        break
                    r,w = piv[k]
                    col ^= r
                    vec ^= w
                if not col:
                    null.append(vec)
    assert len(null)==3
    sorted_keys = sorted(piv)
    shifts = [0]
    for v in null:
        shifts += [x^v for x in shifts]
    table = {}
    found = []
    for u,edges in enumerate(cols):
        if (FREE>>u)&1:
            continue
        # Complete each increasing prefix by the unique last local label.
        last = {a:k for k,(a,_,_) in enumerate(edges)}
        count = 0
        for size in (3,4,5):
            for part in combinations(range(36),size-1):
                local = 0
                for i in part:
                    local ^= edges[i][0]
                j = last.get(local,-1)
                if j<=part[-1]:
                    continue
                count += 1
                col,vec = edges[j][1:]
                for i in part:
                    col ^= edges[i][1]
                    vec ^= edges[i][2]
                r,w = reduce_col(col,vec)
                key,tag = r&LOW,r>>324
                for v,t,y in table.get(key,[]):
                    if t==tag or u==v:
                        continue
                    for delta in shifts:
                        word = w^y^delta
                        if word.bit_count()==32:
                            found.append([q for q in range(648) if word>>q&1])
                table.setdefault(key,[]).append((u,tag,w))
        assert count==948
    assert len(found)==1
    return found[0]


if __name__=="__main__":
    print(*recover(sys.argv[1]))
