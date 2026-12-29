"""Exhaust the two-direction orbital shapes and all triples of row choices.

One exterior coordinate per row, with all three kept distinct, maximizes
the projected weight. Internal choices are not identified under symmetries.
"""
from itertools import combinations, product
from collections import Counter


def shapes():
    for a, b in product(range(3), range(5)):
        s = 2*a+b
        for rt, ru in product((3,4), repeat=2):
            if s <= min(rt,ru) and rt+ru-s <= 4:
                yield a,b,rt-s,ru-s


def build(shape):
    parts, t, u, offset = [], [], [], 0
    for count, size in zip(shape,(4,3,2,2)):
        # The two size-two cases have different directions.
        for _ in range(count):
            parts.append(frozenset(range(offset,offset+size)))
            offset += size
    for i,comp in enumerate(parts):
        v=sorted(comp)
        if len(v)==4:
            a,b,c,d=v
            t.extend([(a,b),(c,d)])
            u.extend([(a,c),(b,d)])
        elif len(v)==3:
            a,b,c=v
            t.append((a,b))
            u.append((a,c))
        else:
            (t if i<sum(shape[:3]) else u).append(tuple(v))
    return parts,t,u,offset


def choices(t,u,n,zero,sig):
    def eligible(r):
        return all((int(a in r)^int(b in r))==bit
                   for edges,bit in zip((t,u),sig) for a,b in edges)
    for size in (3,4):
        for w in combinations(range(n),size):
            if zero in w or not eligible(w):
                continue
            yield frozenset(w)
            if size==3:
                yield frozenset((*w,n+2*sig[0]+sig[1]))


def run():
    cases, records, hist=0,0,Counter()
    for shape in shapes():
        a,b,l,m=shape
        parts,t,u,n=build(shape)
        bound=12-len(t)-len(u)-a
        for zero in range(-1,n):
            rows=[list(choices(t,u,n,zero,sig)) for sig in [(1,0),(0,1),(1,1)]]
            cases += 1
            for triple in product(*rows):
                word=triple[0]^triple[1]^triple[2]
                assert all(not p & word or p <= word for p in parts)
                assert zero not in word
                w=sum(p<=word for p in parts)+sum(i>=n for i in word)
                assert w<=bound<=6
                hist[w]+=1
                records+=1
                if w<=4:
                    continue
                if a:
                    assert a==1 and w==5 and parts[0]<=word
                else:
                    assert b>=2
                for p in parts:
                    if len(p)==3:
                        assert p<=word
                        assert all(len(row & p)==1 for row in triple)
                    if len(p)>=3:
                        # Any allowed variation here can achieve weight <= 4.
                        for i,row in enumerate(triple):
                            for alt in rows[i]:
                                if row&p==alt&p:
                                    continue
                                y=word^row^alt
                                assert sum(q<=y for q in parts)+sum(j>=n for j in y)<=4
                assert sum(len(p)>=3 and p<=word for p in parts)>=w-4
    assert hist[5] and hist[6]
    print("shapes",len(list(shapes())),"with ground options",cases)
    print("total triples",records,"by compressed weight",sorted(hist.items()))
    print("OK")


if __name__=='__main__':
    assert __debug__
    run()
