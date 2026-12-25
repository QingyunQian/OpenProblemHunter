def check(value):
    if not value: raise ArithmeticError("test failed")

# Tiny split model. Test sharp covers by direct enumeration after puncturing.
from itertools import combinations
def span(b):
    out=[0]
    for w in b:out += [i^w for i in out]
    return out
def rank(v):
    piv={}
    for x in v:
        while x:
            k=x.bit_length()
            if k not in piv:
                piv[k]=x
                break
            x ^= piv[k]
    return len(piv)
def tensor(a,b,n):
    return sum(b<<(n*i) for i in range(n) if a>>i&1)
def dual(b,n):
    return [x for x in range(1<<n) if all((x&y).bit_count()%2==0 for y in b)]
a=[7,56];b=[3,6,24,48]
n=6
mask=tensor(7,63,n)
for l,r in [(a,b),(dual(a,n),dual(b,n))]:
    M=[tensor(i,j,n) for i in l for j in r]
    check(rank(v&mask for v in M)+rank(v&~mask for v in M)==rank(M)==8)
print('both local projection ranks add')
# Four pairs of short simplex constituents of length seven, one deletion each side.
S=[sum(((i&j).bit_count()%2)<<(j-1) for j in range(1,8)) for i in [1,2,4]]
def split_puncture(t):
    return span([(s&((1<<t)-1))|((s>>(t+1))<<t) for s in S+[s<<7 for s in S]])[1:]
def cover(rows,i,j):
    for top in combinations(range(len(rows)),i):
        u=0
        for k,r in enumerate(rows):
            if k not in top:u|=r
        if u.bit_count()<=j:return True
    return False
count=0
for h,k in [(0,2),(6,7),(12,9)]:
    A,B=map(split_puncture,(h,k))
    da,db=[min(x.bit_count() for x in C) for C in [A,B]]
    check(da==db==3)
    for x in A:
        for y in B:
            r,s=(x+3*y)%13,(x*7+y)%13
            rows=[(y if i==r else 0)^(((x>>i)&1)<<s) for i in range(13)]
            w=sum(q.bit_count() for q in rows)
            check(w>=da and w>=db and cover(rows,min(13,w//db),w//da))
            count+=1
print(count,'punctured row-column tests passed')
