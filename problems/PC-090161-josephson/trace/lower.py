from fractions import Fraction as Q
import math
def bounds(E,W,D,n):
    R=2*n+1
    def moment(p):
        return Q(abs(sum(w*(e if p!=5 else abs(e))**p for w,e in zip(W,E))),D**(p+1)*R**(p-1))
    B=moment(1)+moment(3)+moment(5)
    tail=4*B*B*(Q(1,R**4)+Q(1,6*R**3))
    scale=10**19
    L=U=0
    for r in range(1,R,2):
        z=r*D
        A=C=0
        P=1
        for e,w in zip(E,W):
            d=z*z+e*e
            A=A*d+w*P
            C=C*d+w*P*e
            P*=d
        num=(2*C*P)**2
        den=(P*P+(z*A)**2+C*C)**2
        L+=scale*num//den
        U+=scale*num**2//den**2
    return Q(3*U,2)/(L+n+scale*tail)-1, Q(3,2)*(U+n+scale*tail)/L-1
