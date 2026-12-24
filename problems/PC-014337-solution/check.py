# SPDX-License-Identifier: Apache-2.0
"""Integer proof checker. Run with Python 3.10 or later, without -O."""
from itertools import combinations_with_replacement
from collections import defaultdict
from pathlib import Path
import json

D = 10**72    # scale for state, kernel charts, derivatives and preconditioners
T = 10**32    # box radius 1/T
LIMIT = 10**14

def transpose(A):
    return [list(r) for r in zip(*A)]

def norm(A):
    return max(sum(map(abs,row)) for row in A)

def inverse_seed(A):
    # Rounded elimination. Its output is untrusted until tested below.
    n = len(A)
    a = [row[:] + [D*int(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        p = max(range(j,n),key=lambda i:abs(a[i][j]))
        a[p],a[j] = a[j],a[p]
        t = a[j][j]
        assert t
        v = [D*x//t for x in a[j]]
        a[j] = v
        for i in range(n):
            if i!=j and (s:=a[i][j]):
                a[i] = [x-s*y//D for x,y in zip(a[i],v)]
    return [r[n:] for r in a]

def certify_inverse(A):
    n = len(A)
    assert all(len(row)==n for row in A)
    U = inverse_seed(A)
    assert norm(U) < LIMIT*D
    cols = [[(i,x) for i,x in enumerate(c) if x] for c in zip(*A)]
    for i,row in enumerate(U):
        err = sum(abs(D*D*(i==j) - sum(row[h]*x for h,x in c))
                  for j,c in enumerate(cols))
        assert 8*err < D*D
    return U

def positive(A):
    # Fraction-free symmetric elimination checks all leading minors.
    prev = 1
    while A:
        p = A[0][0]
        assert p>0
        A = [[(p*z-r[0]*v)//prev for z,v in zip(r[1:],A[0][1:])]
             for r in A[1:]]
        prev = p

def frames(N):
    for k in range(N//2+1):
        pairs = [(i,j) for i in range(k+1) for j in range(N-k+1)]
        if 2*k!=N:
            yield k,pairs,[[(p,1)] for p in pairs]
        else:
            for sign in (1,-1):
                yield k,pairs,[[(p,1)] if p[0]==p[1] else [(p,1),(p[::-1],sign)]
                               for p in pairs if p[0]<p[1] or (sign==1 and p[0]==p[1])]

def terms(N,rows):
    # Matrix elements of the block are signed sums of state entries.
    def cell(row,col):
        return [((c+b)*(N+1)+a+d,s*t) for (a,b),s in row for (c,d),t in col]
    return [[cell(r,c) for c in rows] for r in rows]

def system(case,cert=False):
    N,R,sel = case["N"],case["R"],case["free"]
    l = N+1
    size = l*l
    assert 6<=N<=10 and len(R)==size
    assert all(R[i*l+j]==R[j*l+i] for i in range(l) for j in range(l))
    tri = list(combinations_with_replacement(range(l),2))
    free = {}
    for j,e in enumerate(sel):
        assert 0<=e<len(tri)
        u,v = tri[e]
        assert u*l+v not in free
        free[u*l+v]=free[v*l+u]=j
    n = len(sel)+sum(len(b["X"]) for b in case["blocks"])
    F,J,H = [],[],[]
    ranks = [0]*(N//2+1)
    offset = len(sel)
    for (k,pairs,fr),block in zip(frames(N),case["blocks"],strict=True):
        r,I,X = block["r"],block["I"],block["X"]
        m = len(fr)
        assert sorted(I)==list(range(m)) and 0<r<=m
        c = m-r
        ranks[k]+=r
        assert len(X)==r*c
        v = [fr[i] for i in I]
        a = terms(N,v)
        M = [[sum(s*R[j] for j,s in cell) for cell in row] for row in a]
        if cert:
            # infinity norm of any pivot variation is <=4*m/T
            positive([[M[i][j]-int(i==j)*4*m*(D//T) for j in range(r)] for i in range(r)])
        for h in range(c):
            x = [X[i*c+h] for i in range(r)]+[D*int(j==h) for j in range(c)]
            # all top equations plus the upper triangle in the bottom block
            for i in range(r+h+1):
                F.append(sum(y*z for y,z in zip(M[i],x)))
                row = [0]*n
                for j,cell in enumerate(a[i]):
                    for idx,s in cell:
                        if idx in free:
                            row[free[idx]]+=s*x[j]
                    if j<r:
                        row[offset+j*c+h]+=M[i][j]
                J.append(row)
            # Restore the kernel vectors in the original cut coordinates.
            # Include equations from both sides of the matrix.
            for i,j in pairs:
                y = [0]*size
                for col,xj in zip(v,x):
                    for (p,q),s in col:
                        y[(p+j)*l+i+q]+=s*xj
                H.extend((y,[y[b*l+a] for a in range(l) for b in range(l)]))
        offset+=r*c
    assert len(F)==len(J)==n==offset and n>0
    if cert:
        assert max(map(abs,F))*10**55 < D*D
        certify_inverse(J)
        # Each entry of a block involves <=4 signed state entries.
        # J varies by <=8*m/T in infinity norm. A kernel column in
        # original coordinates has total variation <=2*m/T.
        assert LIMIT*8*size*8 < T and LIMIT*T*8 < 10**55
        rows = case["minor"]
        assert len(rows)==size-1 and all(0<=i<len(H) for i in rows)
        certify_inverse([H[i][1:] for i in rows])
    return tuple(ranks),F,J,H

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    profiles = defaultdict(set)
    for case in json.loads(Path(__file__).with_name("centers.json").read_text()):
        rank=system(case,True)[0]
        profiles[case["N"]].add(rank)
    for N,S in sorted(profiles.items()):
        print("N =",N,"certified profiles =",len(S))
        for r in sorted(S):
            print(r)
    assert len(profiles[6])>=4 and len(profiles[7])>=8 and len(profiles[8])>=10
