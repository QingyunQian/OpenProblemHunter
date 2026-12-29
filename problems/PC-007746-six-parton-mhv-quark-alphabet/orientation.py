import sympy as s
t=s.symbols('t',positive=True)
g=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,0,-1]])
n=s.Matrix([0,1,0,0])
z=[s.Rational(1,2),s.Rational(1,3),s.Rational(1,6)]
def audit(sign):
    r=[s.Matrix([t,0]),s.Matrix([0,sign*t])]
    r.append(-(z[0]*r[0]+z[1]*r[1])/z[2])
    p=[a*s.Matrix([1,h.dot(h)/2,*h]) for a,h in zip(z,r)]
    dot=lambda x,y:(x.T*g*y)[0]
    assert all(dot(x,x)==0 for x in p)
    assert [dot(n,x) for x in p]==z
    U=sum(p,s.zeros(4,1))
    assert U[2]==U[3]==0
    pairs=[(0,1),(0,2),(1,2)]
    S=[2*dot(p[i],p[j]) for i,j in pairs]
    a,b,c=[x/z[i]/z[j] for x,(i,j) in zip(S,pairs)]
    E=s.Matrix.hstack(n,*p).det()
    assert s.factor(4*E**2-s.prod(z)**2*(4*a*b-(a+b-c)**2))==0
    assert s.simplify(sum(S)-dot(U,U))==0
    v=s.simplify(E/dot(U,U))
    assert v!=0 and not v.has(t)
    print('fractions',z,'invariant ratios',[x/dot(U,U) for x in S],'odd invariant',v)
    return S,v
x,u=audit(1)
y,w=audit(-1)
assert x==y and u==-w
