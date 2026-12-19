cat > check.py <<'PY'
"""Independent coefficient and congruence regression, no external packages."""
from math import comb, gcd, isqrt
from collections import Counter
for q in (6,10,12,15,18,21,26):
    for a in range(q):
        for b in range(q):
            g=gcd(q,gcd(a,b))
            c=Counter((a*d-b*h)%q for h in range(q) for d in range(q))
            assert c=={x:q*g for x in range(0,q,g)}
print("Composite cyclic symplectic character fibers passed")
count=hits=0
for q in range(6,120):
    Q=q*q
    for k in range(4,2001,4):
        n=2+k*Q**2//4
        V=1+n*(Q-1)+comb(n,2)*(Q-1)**2
        S=3+k*Q*(Q-1)//2
        D=1+k*(Q-1)
        assert S%2==1 and Q*Q*(S*S-D)==8*V
        assert (S*S-D-8-k)%Q==0
        for x in (0,1,2,n//2,n):
            A=(n-x)*(Q-1)-x
            B=comb(n-x,2)*(Q-1)**2-x*(n-x)*(Q-1)+comb(x,2)
            assert 2*(1+A+B)==Q**2*(x*x-S*x)+2*V
        d=isqrt(D)
        if d*d==D:
            a,b=(S-d)//2,(S+d)//2
            assert d%2 and (q%2 or k%8==0)
            assert 6*a>Q*D and a>2*(k+8)
            assert gcd(gcd(a,b),Q) in (1,3)
            hits+=1
        count+=1
print(count,"parameter checks,",hits,"square discriminants")

PY
python3 -IB check.py
