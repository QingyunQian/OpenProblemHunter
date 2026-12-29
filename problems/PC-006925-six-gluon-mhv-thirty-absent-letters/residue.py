import sympy as s
x,b,c,d,A,B,C,D=s.symbols('x b c d A B C D', nonzero=True)
Y=s.Matrix([[x,b],[c,d]])
Z=s.Matrix([[A,B],[C,D]])
p=s.diag(1,0)
cuts=s.Matrix([(Y+Z).det(),Y.det(),(Y-p).det()])
for v,w in ((b,c),(c,b)):
    sub={d:0,w:0}
    X=s.solve(cuts[0].subs(sub),x)[0]
    jac=cuts.jacobian([x,w,d]).det().subs(sub)
    assert s.simplify(jac**2-D**2*v**2)==0
    assert cuts.subs(sub).subs(x,X)==s.zeros(3,1)
    L=[s.Matrix(z) for z in ([1,0],[X-1,v],[-X,-v])]
    brackets=[s.Matrix.hstack(L[i],L[(i+1)%3]).det().expand() for i in range(3)]
    assert brackets==[v,v,v]
    for h in [(1,1,-1),(1,s.Rational(1,2),-s.Rational(1,2)),(1,0,0)]:
        for k in range(3):
            e=h[k:]+h[:k]
            tree=s.prod(brackets[i]**(e[i]+e[(i+1)%3]-e[(i+2)%3]) for i in range(3))
            assert s.simplify(tree/v)==1
            assert s.limit(v*tree/jac,v,0)==0
    assert s.limit(v/jac,v,0)!=0
    print('coordinate',v,'Jacobian',jac,'scalar residue',s.limit(v/jac,v,0))
a,h,j,k=s.symbols('s12 s123 s34 s56')
W=a*k+(j-k)*h
assert s.cancel((1+a/(h-a))*j-k-W/(h-a))==0
