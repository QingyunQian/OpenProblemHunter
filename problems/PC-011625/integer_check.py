"""Independent sign-coefficient check of the two upper bounds."""
from itertools import product

def insist(x):
    if not x:
        raise ValueError("bad certificate")

D=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def sets(maskbit,largest):
    yield D
    yield [tuple(-x for x in v) for v in D]
    for i in range(1,16):
        if i==15 or bool(i & maskbit)==largest:
            yield [tuple(s*x for x in v) for k,v in enumerate(D)
                   if (i>>k)&1 for s in (-1,1)]

def bound(a,c,h):
    coeff=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        f=9*(c[i]-a[i]-3*(a[j]*c[k]+a[k]*c[j]))
        if not h:
            f+=2*(a[i]*(sum(c)-2*c[i])-2*c[i]*(sum(a)-a[i]))
        elif i==0:
            f+=9*(-1+a[0]*(c[1]+c[2])+(a[1]+a[2])*c[0])
        else:
            f+=9*(2-a[0]*c[i]+a[1]*c[2]+a[2]*c[1])
        coeff.append(f)
    # If the maximizing signs have negative parity flip a cheapest one.
    m=sum(map(abs,coeff))
    if coeff[0]*coeff[1]*coeff[2]<0:
        m-=2*min(map(abs,coeff))
    return m

for h in range(2):
    slacks=[81*len(X)*len(Y)-sum(bound(a,c,h) for a,c in product(X,Y))
            for X,Y in product(sets(1,True),sets(1<<h,False))]
    insist(len(slacks)==100 and min(slacks)==0)
    print("case",h,"tight pairs",slacks.count(0),"minimum integer slack",min(slacks))
