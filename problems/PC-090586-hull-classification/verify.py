from itertools import product
for k in (2,3):
    m=2*k
    V,W,U=[2**(m-i)-1 for i in range(3)]
    from functools import reduce
    from operator import xor
    cols=[1,2,4,8,3,5,6,7,9,10][:m+4]
    weights=[sum(v) for v in product(range(2),repeat=len(cols))
             if reduce(xor,(a*b for a,b in zip(cols,v)))==0]
    assert len(weights)==2**m and min(w for w in weights if w)>2
    if k==3:
        assert min(sum((sum(a*b for a,b in zip(v,x))+c)%2
                       for x in product(range(2),repeat=5))
                   for v in product(range(2),repeat=5) for c in (0,1)
                   if c or any(v))==16
    for Z in range(m,3*W):
        h=2*Z-m+4
        if k==3 and Z>=16:
            h=max(h,2*Z)
        if Z>=W:
            u,j=divmod(Z,W)
            h=max(h,u*V+2*j)
        for A in range(Z+1):
            C=max(A+k,m if A<h-Z else 0)
            assert A+U*C>V*Z-W*h
    print('binary exclusions checked for k',k,'through Z',3*W-1)
for q,k in product((2,3,4,5,7,8,9,11),range(2,10)):
    V,W,U=[q**(2*k-i)-1 for i in range(3)]
    assert V-2*W>0 and U>0
    assert V*(W//(q-1))==W*(V//(q-1))
    if q==2 and k>=3:
        assert W-1<k*U
print('simplex arithmetic passed')
