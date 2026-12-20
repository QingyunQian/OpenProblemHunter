"""Arithmetic check of reciprocal PLOB expressions in the non-EB range."""
from math import log2
for eta,b in [(.5,.25),(.75,1),(.9,.5)]:
    k=1/eta
    g=(b+1)*log2(b+1)-b*log2(b)
    A=-(b*log2(eta)+log2(1-eta))-g
    B=(b+1)*log2(k)-log2(k-1)-g
    assert abs(A-B)<1e-12
    print(eta,b,A,B)
print("Bound identity only. Operational reciprocity is a cited theorem.")
