def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
# Pauli words as permutations with phases. Compute every joint ground sign multiplicity and the unsquared C expectation at mu=0 by projector expansion.
def mul(a,b):
    p,x,z=a;q,y,w=b
    return ((p+q+2*((z&y).bit_count()))%4,x^y,z^w)
def times(*args):
    c=(0,0,0)
    for t in args:c=mul(c,t)
    return c
def gens(m,h,s):
    a=[]
    for j in range(m):
        x=1<<(j+h);z=((1<<j)-1)<<h
        a.extend([(0,x,z),(1,x,z+x)])
    return a+[(1-s,0,((1<<m)-1)<<h)]
for m in range(1,6):
    for xi,sig,sv,sm in product([-1,1],repeat=4):
        a=gens(m,0,xi);g=gens(m,m,sig)
        c=times((2,0,0),a[-1],g[-1])
        terms=[(0,0,0)]
        for j in range(2*m):
            s=times((1+(1-sv if j==0 else 0),0,0),a[j],g[-1],g[j])
            terms+= [mul(x,s) for x in terms]
        tr=lambda t: (1j)**t[0] if t[1:]==(0,0) else 0
        check(sum(map(tr,terms))==1)
        check(-sm*sum(tr(mul(x,c)) for x in terms)==(-1)**m*sig*xi*sv*sm)
print("d=2,4,6,8,10; both Clifford signs, velocity parity and mass sign checked")
