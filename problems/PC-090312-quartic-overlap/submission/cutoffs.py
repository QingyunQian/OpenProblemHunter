"""Exact scalar proof for PC-90312. Run without -O."""
from fractions import Fraction as R
if not __debug__:
    raise RuntimeError("Enable assertions")

def certificate(p,d,milli):
    r=4
    D=d-r
    a=R(milli,1000)
    c=R(p*D,2*D-p)
    w=R(42,1000)
    # AM-GM supports at positive rational parameter values
    h,v,t,y=R(11,10),R(443,100),R(168,100),R(473,100)
    # The polynomial is T+c*(V+G+B/D) - D*(4F+2aL).
    # It is affine in F and quadratic in L.
    def upper(F,L):
        root=(h*F+L/(2*h))/2               # sqrt(F L/2)
        s=(t+3*L/(2*t))/2                 # sqrt(3L/2)
        T=14*r*L+2*r*root-4*r*F-L*L+a*(12*r*r-2*r*L)
        B=T-r*(2*(2*L-F)+2*a*(6*r-L))
        V=3*(v*F+(9+2*s+3*L/2)/v)+2*a*(3+s)
        G=8*root+a*(y+12*L/y)
        return T+c*(V+G+B/D)-D*(4*F+2*a*L)
    g=upper(R(1),R(0))-upper(R(0),R(0))
    assert g<0
    def f(L):
        L=R(L)
        return upper(R(3,4)+2*w*(L-R(3,2))-9*w*w,L)
    c0=f(0)
    c1=(f(1)-f(-1))/2
    c2=f(1)-c0-c1
    assert c2<0
    x=-c1/(2*c2)
    peak=c0-c1*c1/(4*c2)
    assert peak==f(x) and peak<-1
    print("p=%d, d=%d, a=%s, F slope < 0, concave quadratic maximum %s (%.6f)" %
          (p,d,a,peak,float(peak)))

certificate(7,70,406)
certificate(6,66,398)
