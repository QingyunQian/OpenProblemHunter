from itertools import product
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def relative(a,b):
    return (a[0]-b[0],a[1]-b[1])
def crossing(x,y):
    # Oriented crossing of a generic ray in direction (2,1).
    ray=(2,1)
    p,q=det(ray,x),det(ray,y)
    assert p*q and (det(x,y)!=0 or p*q>0)
    if p*q>0:return 0
    return (1 if q>0 else -1) if (q-p)*det(x,y)>0 else 0
A=(0,1)
B=(1,1)
for L in (2,5,31):
    for direction in (1,-1):
        steps=[(L,L),(-L,L),(-L,-L),(L,-L),(L,L)][::direction]
        R=[relative((0,s),(t,t)) for s,t in steps]
        jumps=[crossing(x,y) for x,y in zip(R,R[1:])]
        rev=[tuple(-i for i in x) for x in R]
        j2=[crossing(x,y) for x,y in zip(rev,rev[1:])]
        w=sum(jumps)
        assert abs(w)==1 and sum(j2)==w
        for i,j in product(range(-8,9),repeat=2):
            ma=tuple(-w*b+i*a for a,b in zip(A,B))
            mb=tuple(-w*a+j*b for a,b in zip(A,B))
            assert det(A,ma)==w and det(B,mb)==-w
        print('L',L,'crossings',jumps,j2,'signed climb',w,-w)
