"""Local Weyl check using direct and dual edges in a finite plane."""
from collections import Counter

def test(p,L,N):
    q=p*p
    def add(*terms):
        out=Counter()
        for a,c in terms:
            for k,x in c.items():
                out[k]=(out[k]+a*x)%q
        return {k:v for k,v in out.items() if v}
    def pair(a,b):
        return sum((-1 if t=='X' else 1)*v*
                   b.get(('Z' if t=='X' else 'X',i,j,k,l),0)
                   for (t,i,j,k,l),v in a.items())%q
    def direct(v,d,l):
        i,j=v
        return {('Z',i%L,j%L,d,l%N):1}
    def dual(v,d,l):
        i,j=v
        return {('X',(i+1-d)%L,(j+d)%L,1-d,l%N):2*d-1}
    def boundary(f,v,l):
        i,j=v
        return add((1,f(v,0,l)),(1,f((i+1,j),1,l)),
                   (-1,f((i,j+1),0,l)),(-1,f(v,1,l)))
    def A(v,l):
        return boundary(dual,(v[0]-1,v[1]-1),l)
    def B(v,l):
        return boundary(direct,v,l)
    def H(f,v,l):
        return add((1,f(v,l-1)),(1,f(v,l+1)))
    def C(v,l):
        return add((1,B(v,l)),(1,H(A,v,l)))
    def hop(v,d,l):
        return add((p,direct(v,d,l)),(-p,dual(v,d,l-1)),(-p,dual(v,d,l+1)))
    checks=[]
    for i in range(L):
        for j in range(L):
            v=(i,j)
            for l in range(N):
                checks.extend((add((p,A(v,l))),C(v,l),hop(v,0,l),hop(v,1,l)))
                assert boundary(hop,v,l)==add((p,B(v,l)),(-p,H(A,(i+1,j+1),l)))
    count=0
    for a in checks[:4]:
        for b in checks:
            assert pair(a,b)==0
            count+=1
    print(p,L,N,len(checks),'curls verified, commutation tests',count)
for p in (3,5,7):
    test(p,5,8)
