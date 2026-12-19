cat > finite.py <<'PY'
"""Rational finite-amplitude witnesses with exp(-t) <= 2^(-floor(t))."""
from fractions import Fraction as Q
def upper(t):
    return Q(1,2**int(t))
def test(x,L):
    s=upper(2*x); t=upper(x/4); u=upper(4*x)
    p=(1-2*t)/(2*(1+s)**2)
    r=((1-2*t*t)*(1-2*u)+(1-t*t)*(1-upper(7*x/2)))/(4*(1+s)**2)
    low,high=Q(1,8),Q(5,8)
    A=[low+Q(i,2*L) for i in range(L)]
    m=min(low,Q(3,4)-high,Q(1,4*L))
    h=((1-upper(2*m*x))/(1+upper(2*m*x)))**2
    z=h*(1-u)/2
    y=Q(0)
    for j in range(L):
        assert len(A)==L-j
        for i,a in enumerate(A):
            left=Q(7,4) if not j else previous[i+1]+1
            right=Q(1) if not j else 1-previous[i]
            assert min(left-1-a,right-1+a)>=m
        y+=Q(L-j,L)*z**j*h/2
        previous=A
        A=[(a+b)/2 for a,b in zip(A,A[1:])]
    return (p+r*y)/(2+r)
for x,L in [(100,8),(400,16),(1024,32),(4096,128)]:
    result=test(Q(x),L)
    assert result>Q(1,3)
    print('alpha^2 >=',x,'bins',L,'certified lower tick (1e-6)',result*10**6//1)
print('PASS')
PY
python3 -IB finite.py
