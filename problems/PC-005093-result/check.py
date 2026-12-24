def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
s=.5
c=sqrt(3)/2
Z=[(1,(1,0)),(-1,(0,1))]
X=[(a,(1/sqrt(2),a/sqrt(2))) for a in (1,-1)]
def corr(P,Q):
    E=tot=0
    for a,(x,y) in P:
        u,v,w,z=x,c*x+s*y,-s*x+c*y,y
        for b,(f,g) in Q:
            p=((f*u+g*w)**2+(f*v+g*z)**2)/4
            tot+=p
            E+=a*b*p
    check(abs(tot-1)<1e-12)
    return E
q=[corr(A,B) for A in (Z,X) for B in (Z,X)]
check(max(abs(a-b) for a,b in zip(q,[c*c,-s,s*c,c]))<1e-12)
B=sum(q)-2*q[1]
check(abs(B-(5+3*sqrt(3))/4)<1e-12)
print('correlations',*[round(a,7) for a in q])
print('Bell %.8f bound %.8f covariant bound %.8f'%(B,(B-2)/(4*sqrt(2)),abs(q[1])/2))
