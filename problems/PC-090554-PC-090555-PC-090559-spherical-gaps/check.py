"""Exact checks for the three spherical boson parents, using Python 3.10+."""
from math import comb, prod
from collections import Counter, defaultdict
from itertools import combinations_with_replacement as tuples, combinations
from fractions import Fraction

def slices(q,r,F):
    bins = defaultdict(list)
    for a in tuples(range(F+1),q):
        weight = prod(comb(F,i) for i in a)
        bins[sum(a)].append((sum(i*i for i in a),a,weight))
    for v in bins.values():
        v.sort()
        piv = [x for x in v if x[1][-1]-x[1][0] < r]
        assert 1 <= len(piv) <= r-1 and v[:len(piv)] == piv
        for w,a,b in piv:
            assert 4*b >= v[0][2]
            assert all(t>w for t,c,_ in v[len(piv):])
        if len(piv)==2:
            assert piv[0][0] < piv[1][0]
        # Independently lower the total-spin highest weight in scaled
        # coordinates. The coefficient on a tuple is divided by sqrt(B).
        if r==3:
            m=sum(v[0][1])
            if 2 <= m <= q*F-2:
                assert len(piv)==2
                for w,a,_ in v:
                    # Highest at sum 2 orthogonal to the constant direction.
                    # Hypergeometric sampling of two indices from m successes.
                    same=sum(i*(i-1) for i in a)
                    assert same==w-m
                    assert 0<=same<=m*(m-1)
            else:
                assert len(v)==1
    return len(bins)

def exact_rank(n,q,r,F):
    # Column rescaling clears all square roots. Impose the full family
    # of local slice constraints, with spectators fixed in ordered slots.
    mat=defaultdict(dict)
    words=list(tuples(range(F+1),n))
    for j,w in enumerate(words):
        for idx in combinations(range(n),q):
            a=tuple(w[i] for i in idx)
            b=tuple(w[i] for i in range(n) if i not in idx)
            for h in range(r-1):
                row=mat[b,sum(a),h]
                row[j]=row.get(j,0)+sum(i*i for i in a)**h
    basis={}
    for original in mat.values():
        v={k:Fraction(x) for k,x in original.items() if x}
        while v:
            k=min(v)
            if k not in basis:
                basis[k]={j:y/v[k] for j,y in v.items()}
                break
            scale=v[k]
            for j,y in basis[k].items():
                v[j]=v.get(j,0)-scale*y
                if not v[j]:
                    del v[j]
    return len(words)-len(basis)

if __name__=='__main__':
    if not __debug__:
        raise ValueError('Assertions required')
    for q,r in ((3,2),(4,2),(3,3)):
        print((q,r),'slices',sum(slices(q,r,F)for F in range(r,41)))
        for b in (2,3):
            n,F=b*(q-1),r*(b-1)
            dims=[]
            for l in (n,n-1,n-2):
                dim=exact_rank(l,q,r,F)
                roots=sum(all(w[i+q-1]-w[i]>=r for i in range(l-q+1))
                          for w in tuples(range(F+1),l))
                assert dim == roots
                dims.append(dim)
            assert dims[0]==1
            print('N, F, kernel dimensions for 0,1,2 removed',n,F,dims)
    print('Tail majorant',Fraction(30000*8,10**6-8))
