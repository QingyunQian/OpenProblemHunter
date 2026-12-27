"""Exact symmetric-slot checks. No hydrogen radial or detector simulation."""
from itertools import product
from math import comb
from fractions import Fraction as Q

def moments(word):
    # Unnormalized Dicke matrix, with i**s an exact fourth root of unity.
    n = len(word)
    z = [[0j]*(n+1) for _ in range(n+1)]
    for b in product((0, 1), repeat=n):
        out = sum(x ^ (p in "XY") for x,p in zip(b, word))
        s = sum((1 if p=="Y" else 0)+2*x*(p in "ZY") for x,p in zip(b,word))
        z[out][sum(b)] += (1,1j,-1,-1j)[s%4]
    return z

count = 0
for n in range(2,6):
    for j in range(n+1):
        assert Q(comb(n-1,j),comb(n,j)) == Q(n-j,n)
        assert Q(comb(n-1,j-1) if j else 0,comb(n,j))==Q(j,n)
    for word in product("IXYZ",repeat=n):
        z=moments(word)
        if all(c=="Y" for c in word):
            parts=[moments(a*2+"Y"*(n-2)) for a in "IXZ"]
            for i in range(n+1):
                for j in range(n+1):
                    assert z[i][j]==parts[0][i][j]-parts[1][i][j]-parts[2][i][j]
        else:
            i=next(i for i,c in enumerate(word) if c!="Y")
            assert z==moments(word[i:]+word[:i])
        count+=1
    # W using the Pauli expansion of the residual pair. Scale by 2**m.
    m=n-1
    for phase in (1,1j):
        for c in (Q(1,2),1j/4,-1j/4,0,-Q(1,4)):
            total=0j
            for word in product("XY",repeat=m):
                op=moments(("X",)+word)
                coeff=2*(phase*(1j**word.count("Y"))).real
                total+=coeff*(op[n][0]*c+op[0][n]*complex(c).conjugate())
            assert total==2**m*2*(c*complex(phase).conjugate()).real
print("PASS",count,"Dicke word identities through N=5, occupation weights and witness phases")
