"""Finite checks for the distance-k packing proof. Python 3.8+."""
from itertools import permutations, combinations
from fractions import Fraction as Q


def pathcheck(k):
    # Paths use endpoints 0..3, inner vertices 4..9. Different endpoint
    # pairs see partly shared edge coordinates in two different graphs.
    paths = []
    for a,b in combinations(range(4),2):
        for mid in permutations(range(4,10), k-1):
            seq = (a,)+mid+(b,)
            edges = set()
            for x,y in zip(seq,seq[1:]):
                i,j = sorted((x,y))
                edges.add((i,j,a%2 if (i+j)%2 else 0))
            paths.append((edges,set(mid)))
    pairs = 0
    for (e,u),(f,v) in combinations(paths,2):
        if e&f:
            assert len(e&f)<k and len(u&v)>=len(e&f)
            pairs += 1
    return pairs


def greedycheck():
    # Two branches, each with two leaves. Deleted root still lies on paths.
    vertices = range(1,7)
    branches = [{1,3,4},{2,5,6}]
    parent = [0,0,0,1,1,2,2]
    depth = [0,1,1,2,2,2,2]
    def dist(i,j):
        a,b=i,j
        while a!=b:
            if depth[a]>=depth[b]:
                a=parent[a]
            else:
                b=parent[b]
        return depth[i]+depth[j]-2*depth[a]
    count=0
    for k in (2,3,4):
        for order in permutations(vertices):
            both,single=[],[]
            for x in order:
                if all(dist(x,y)>k for y in both):
                    both.append(x)
                if all(dist(x,y)>k or (x in branches[0])!=(y in branches[0]) for y in single):
                    single.append(x)
                assert any(depth[y]<=k for y in both)==any(depth[y]<=k for y in single)
                count+=1
    return count


def margins():
    for e in (Q(1,2),Q(1,3),Q(1,10),Q(1,50)):
        m = 1 + int(4/e**2)+1
        for b in (e/2, e):
            assert b*(e-b/2)>=3*e**2/8
            assert Q(1,2)-(m-1)*b*(e-b/2)<-1
    return "ok"


if __name__ == "__main__":
    print("shared path pairs", [pathcheck(k) for k in range(2,5)])
    print("branch prefixes", greedycheck())
    print("entropy margins",margins())
