import sympy as s
i=s.I
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-i],[i,0]])
Z=s.diag(1,-1)
Q=s.Rational
for c in [Q(3,5),Q(4,5)]:
    h=s.sqrt(1-c*c)
    def pair(t):
        a=(1-t*t)/(1+t*t)
        b=2*t/(1+t*t)
        V=c*s.eye(2)+i*h*(a*Y+b*Z)
        dV=i*h*(-b*Y+a*Z)
        assert (V*V.H).applyfunc(s.expand)==s.eye(2) and s.simplify(V.det()-1)==0
        return V,dV,a,b
    for u in [Q(0),Q(1,2),Q(1),Q(2)]:
        for w in [Q(0),Q(1,3),Q(1),Q(-1)]:
            P,dP,a,b=pair(u)
            R,_,r,t=pair(w)
            for sign in [1,-1]:
                W=sign*i*X
                assert (W*R.H+R*W.H).applyfunc(s.expand)==s.zeros(2)
                assert s.simplify((W*P.H).trace())==0
                T=P*dP.H*W*R.H
                val=-s.re(T.trace())/4
                assert s.simplify(val-sign*c*h*h*(1-a*r-b*t)/2)==0
                assert s.simplify((W*R.H*P*dP.H).trace()-T.trace())==0
    print(c,'both signs, 16 angle pairs, opposite-angle magnitude',c*h**2)
