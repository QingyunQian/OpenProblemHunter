"""Independent finite tests. Direct Walsh transform, binomial values, and cap coverage."""
from check import polynomial,GOALS,odd_counts
from itertools import product
from fractions import Fraction as F
from math import comb as C
def fwht(a):
    b=a[:]
    t=1
    while t<len(a):
        for i in range(0,len(a),2*t):
            for j in range(i,i+t):
                b[j],b[j+t]=b[j]+b[j+t],b[j]-b[j+t]
        t*=2
    return b
cnt=0
for M in range(1,14):
    for D in range(1,M+1):
        top,f,h=polynomial(M,D)
        H=fwht([h[i.bit_count()] if i.bit_count()<len(h) else 0 for i in range(2**M)])
        Y=[2*(D-x.bit_count())*a*a for x,a in enumerate(H)]
        assert Y[0]==top
        co=fwht(Y)
        shell=[f(i) for i in range(M+1)]
        assert all(v==2**M*shell[j.bit_count()]>=0 for j,v in enumerate(co))
        cnt+=1
print('direct Walsh tests',cnt)
for q in range(1,14):
    for j in range(1,q+1):
        for i,z in enumerate(odd_counts(q,j)):
            assert z==sum(1 for w in range(1<<q) if w.bit_count()==j and (w&((1<<i)-1)).bit_count()%2)
print('odd-column counts through 13 verified')
for (N,G),ref,base in zip(GOALS.items(),[37932,328287,1907473],[F(1539,8),F(31213,48),F(120185,64)]):
    # Reorder the enumeration by k and d, solve the strict inequality for m.
    count=0
    for k in range(1,N+1):
        for d in range(3,(N-k)//2+2):
            m_max=min((N+k)//2,(k*(d*d*G.denominator+G.numerator)-1)//(2*G.numerator))
            count+=max(0,m_max-(k+d-1)+1)
    assert count==ref
    print(N,count,'strict competitors, percent reduction %.4f'%float(100*(1-G/base)))
