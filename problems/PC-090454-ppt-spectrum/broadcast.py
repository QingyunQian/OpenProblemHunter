"""Rational witness in Lemma S5.1 of Parentin and Ganardi, arXiv:2612.27193v1.
All inequalities are integer comparisons. No solver or external files are needed.
"""
from math import comb

if not __debug__:
    raise SystemExit("Run with assertions enabled")

m=300
x=[int(j==291) for j in range(m+1)]
assert sum(x)==1 and sum(j*v for j,v in enumerate(x))*100==m*97
L={3:1,4:300,5:1300,6:300,8:1}

def binom(i,p):
    # numerator of Bin(m,p/20)[i]
    return comb(m,i)*p**i*(20-p)**(m-i)

den=1000*20**m
y=[2**264*sum(v*binom(j,10-p) for p,v in L.items()) for j in range(m+1)]
assert min(y)>=0
assert sum(y)==2**264*sum(L.values())*20**m < 2**265*den

def col(j):
    # 2^m times column j of B. Differentiate (1+z)^(m-j) (3-z)^j
    # and multiply by (1+z)(3-z) to obtain the recurrence.
    a=[3**j]
    for i in range(m):
        u=(3*m-4*j-2*i)*a[i]
        if i:u-=(m-i+1)*a[i-1]
        value,r=divmod(u,3*(i+1))
        assert r==0
        a.append(value)
    assert sum(a)==2**m
    return a

bx=col(291)
by=[0]*(m+1)
for j,val in enumerate(y):
    for i,c in enumerate(col(j)):
        by[i]+=c*val
for i in range(m+1):
    # Direct convolution check of Bx. The second independent formula
    # uses B Bin(m,p) = Bin(m,1/2-p) for d=2.
    assert bx[i]==sum(comb(9,h)*comb(291,i-h)*3**(291-i+h)*(-1)**(i-h)
                      for h in range(max(0,i-291),min(9,i)+1))
    assert by[i]==2**(m+264)*sum(v*binom(i,p) for p,v in L.items())
    assert by[i] >= abs(bx[i])*den
print('m = 300, Bx and By verified in two ways, 301/301 rows feasible')
print('sum y = 1902 * 2^264 / 1000 < 2^265, rate < 53/60')
