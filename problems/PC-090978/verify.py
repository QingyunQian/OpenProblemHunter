"""Exact polynomial certificates of the sign and radial derivative of K."""
import sympy as sp
r,t,z,u,v=sp.symbols("r t z u v")
# Intervals and signs of z, z+r, z+r+t in each chamber.
none=(-1,-r-t,(-1,-1,-1))
last=(-r-t,-r,(-1,-1,1))
two=(-r,0,(-1,1,1))
allpos=(0,1-r-t,(1,1,1))
regions=[
    ([(0,0),(0,1),(sp.Rational(1,2),sp.Rational(1,2))],[none,last,two,allpos]),
    ([(0,1),(sp.Rational(1,2),sp.Rational(1,2)),(1,1)],
     [(-1,-r,(-1,-1,1)),(-r,1-r-t,(-1,1,1))]),
    ([(0,1),(0,2),(1,1)],[(-1,1-r-t,(-1,-1,1))])]
def poly(intervals):
    out=0
    for a,b,sg in intervals:
        p=sp.prod((1-sign*y)**2 for sign,y in zip(sg,(z,z+r,z+r+t)))
        f=sp.Poly(p,z).integrate().as_expr()
        out+=sum(sg)*(f.subs(z,b)-f.subs(z,a))
    return sp.expand(out)

def bernstein(f,vertices,n):
    x,y=(a+(b-a)*u+(c-a)*v for a,b,c in zip(*vertices))
    p=sp.Poly(f.subs({r:x,t:y}),u,v)
    if p.total_degree()>n:
        raise ArithmeticError("degree too small")
    return [sum(a*sp.ff(i,k)*sp.ff(j,l)/sp.ff(n,k+l)
                for (k,l),a in p.terms() if k<=i and l<=j)
            for i in range(n+1) for j in range(n+1-i)]

for index,(triangle,pieces) in enumerate(regions,1):
    K=poly(pieces)
    print(index,sp.factor(K))
    for f in (-K,sp.expand(r*K.diff(r)+t*K.diff(t)-3*K)):
        for n in range(7,16):
            b=bernstein(f,triangle,n)
            if min(b)>=0 and max(b)>0:
                print("certificate",n,len(b),"min",min(b),"max",max(b))
                break
        else:
            raise ArithmeticError("sign unresolved")
