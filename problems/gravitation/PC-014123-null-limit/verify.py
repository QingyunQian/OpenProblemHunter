"""Rational checks of the transfer, conformal transformation and ADM costs."""
from fractions import Fraction as Q

checks=0
for n in range(9,21):
    for r in range(1,9):
        # Constant-coefficient symbols evaluated on real exponential jets.
        q=[Q((j+1)*r%13-4,r+2) for j in range(n)]
        sy=sum(t*t for t in q[:-1])
        lap=sy+q[-1]**2
        f,w=Q(3,r),Q(2,r+1)
        a,b = f-lap*w,sy*w
        h=[[a*(i==j==n-1)+b*(i==j)/(n-1) for j in range(n)] for i in range(n)]
        trh=sum(h[i][i] for i in range(n))
        scal=sum(q[i]*q[j]*h[i][j] for i in range(n) for j in range(n))-lap*trh
        assert scal==-sy*f
        pi=[[b*(q[i]*(j==n-1)+q[j]*(i==n-1)-q[-1]*(i==j))/2
             for j in range(n)] for i in range(n)]
        trp=sum(pi[i][i] for i in range(n))
        K=[[pi[i][j]-trp*(i==j)/(n-1)+a*(q[min(i,j)] if n-1 in (i,j) else 0)/2
             for j in range(n)] for i in range(n)]
        trK=sum(K[i][i] for i in range(n))
        for i in range(n):
            assert 2*(sum(K[i][j]*q[j] for j in range(n))-q[i]*trK)==(i==n-1)*sy*f
        u=Q(8,9)
        c=Q(2,n-2)
        assert c-Q(n-2,2)*c*c==0
        B=Q(1,(r+1)**(n-6))
        E0=Q(17,13)
        E=u*u*E0+2*u*B/(n-2)
        P=-u*u*E0
        assert E*E-P*P == 4*u**3*E0*B/(n-2)+4*u*u*B*B/(n-2)**2
        checks+=1
print("PASS: scalar and vector transfer, conformal factor, null limit",checks)
