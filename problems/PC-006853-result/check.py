def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
def rank(rows):
    piv={}
    for x in rows:
        while x:
            j=x.bit_length()-1
            if j not in piv:
                piv[j]=x
                break
            x^=piv[j]
    return len(piv)
def slots(L,r,t):
    a=list(range(0,L-t*r+1,t*r))
    return [set(i+r*j+k for i in a for k in range(r)) for j in range(t)]
for t in range(2,16):
    for r in (1,2,3):
        for L in range(4*t*r,7*t*r):
            grid=slots(L,r,t)
            check(sum(map(len,grid))==len(set.union(*grid)))
            for w in grid:
                g=sorted(w)
                check(max(b-a-1 for a,b in zip(g,g[1:]+[L+g[0]]))<2*t*r)
def verify(L,t):
    V=list(product(range(L),repeat=3))
    n=3*len(V)
    def edge(x,d):
        i,j,k=x
        return 1<<(3*((i%L)*L*L+(j%L)*L+k%L)+d)
    def move(x,i,a=1):return tuple(y+a*(j==i) for j,y in enumerate(x))
    X=[]
    Z=[]
    for x in V:
        cube=0
        for d in range(3):
            i,j=(d+1)%3,(d+2)%3
            for a,b in product(range(2),repeat=2):
                cube^=edge(move(move(x,i,a),j,b),d)
            Z.append(edge(x,i)^edge(move(x,i,-1),i)^edge(x,j)^edge(move(x,j,-1),j))
        X.append(cube)
    check(all((x&z).bit_count()%2==0 for x in X for z in Z))
    R=rank(X)+rank(Z)
    check(n-R==6*L-3)
    U=(1<<n)-1
    def projected(mask):return rank(x&mask for x in X)+rank(z&mask for z in Z)
    grids=slots(L,1,t)
    check(max(sum(any(a in w for a in x) for w in grids) for x in V)<=3)
    for w in grids:
        W=sum(edge(x,d) for x in V if any(a in w for a in x) for d in range(3))
        I=U^W
        check(projected(I)==2*I.bit_count()-R+projected(W))
    print("periodic X-cube",L,"qubits",n,"logical qubits",n-R,"cleanable offsets",t)
for L,t in [(4,2),(6,3),(8,4),(9,4)]:verify(L,t)
