def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
def rad(x,n):return min(x+1,n-x)
for L in range(1,7):
    n=4*L
    # Retain output AB, input DA, with blocks A B C D in cyclic order.
    out=set(range(2*L))
    inp=set(range(L))|set(range(3*L,n))
    check(len(out&inp)==L)
    check(len(out&{(x+1)%n for x in inp})==L+1)
    for x in range(n):
        for y in range(x):
            d=min(x-y,n+y-x)
            s=1<<(d.bit_length()-1)
            check(abs(rad(x,n)-rad(y,n))<2*s)
            if x-y>=n//2:check(max(rad(x,n),rad(y,n))<=2*s)
print("ring windows and Bell-rank counts passed")
# exhaustive nonzero Pauli commutator transitions on an eight-site ring
n=8
count=0
for w in product(range(4),repeat=n):
    r=max([rad(i,n) for i,p in enumerate(w) if p]+[0])
    for a,b in ((0,1),(0,2),(1,4),(3,7)):
        d=min(abs(a-b),n-abs(a-b))
        s=1<<(d.bit_length()-1)
        # one X and one Z
        if ((w[a] not in (0,1))+(w[b] not in (0,3)))%2==0:continue
        v=list(w)
        v[a]^=1
        v[b]^=3
        R=max([rad(i,n) for i,p in enumerate(v) if p]+[0])
        for j in range(r,R):
            check(min(rad(a,n),rad(b,n))<=j<max(rad(a,n),rad(b,n)))
            check(j-2*s<r<=j<R<=j+2*s)
            count+=1
check(count>0)
print("outward cuts",count)
