"""Exact signed exterior algebra and antisymmetric four-point pole."""
from itertools import combinations
from collections import Counter
import sympy as s

basis=lambda n:list(combinations(range(8),n))
comp=lambda I:tuple(i for i in range(8) if i not in I)
def sign(I,J):
    return (-1)**sum(i>j for i in I for j in J)
def X(I,H):
    C=comp(I)
    if len(H)==2 and not set(I)&set(H):
        return tuple(sorted(I+H)),sign(I,H)
    if len(H)==6 and set(C)<=set(H):
        K=tuple(i for i in H if i not in C)
        return K,sign(I,C)*sign(C,K)
    return (),0
def prod(I,J,H):
    K,c=X(J,H)
    T,d=X(I,K)
    return T,c*d
def bracket(I,J,H):
    A,c=prod(I,J,H)
    B,d=prod(J,I,H)
    assert not c*d or A==B
    return ((A or B) if c!=d else ()),c-d
def E(i,j,H):
    if j not in H or i in H:
        return (),0
    K=tuple(h for h in H if h!=j)
    return tuple(sorted(K+(i,))),sign((j,),K)*sign((i,),K)
pairs=Counter()
for I,J in combinations(basis(4),2):
    overlap=set(I)&set(J)
    pairs[len(overlap)]+=1
    if len(overlap)==1:
        i,=overlap
        j,=set(range(8))-set(I)-set(J)
        h=next(k for k in range(8) if k not in (i,j))
        H=tuple(sorted((h,j)))
        coeff=bracket(I,J,H)[1]*E(i,j,H)[1]
        assert abs(coeff)==1
    for H in basis(2)+basis(6):
        if len(overlap)==0:
            c=sign(I,J)*(len(set(H)&set(I))-len(H)//2)
            expected=H if c else ()
        elif len(overlap)==1:
            expected,c=E(i,j,H)
            c*=coeff
        else:
            expected,c=(),0
        assert bracket(I,J,H)==(expected,c)
print("All 56 vector states checked. Unordered pairs by overlap:",sorted(pairs.items()))
# R = AD/(BC) = 1 + FG/(BC). Divide the flavor-odd residue by u.
# Fix B=-A, D=-C*(1+z) for the leading limit, z=FG/(BC).
z=s.symbols("z")
for a in range(5):
    for b in range(5):
        result=s.limit(((1+z)**(4-b)-(1+z)**(4-a))/(2*z*(1+z)),z,0)
        assert result==s.Rational(a-b,2)
print("All 25 hard occupation counts give (a-b)/2")
