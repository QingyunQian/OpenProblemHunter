def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
def parity(x):return x.bit_count()%2
def symp(a,b):return parity(a[0]&b[1])^parity(a[1]&b[0])
checks=[(15,0),(0,15),(0,12)]
logical=[(3,0),(0,5)]
couplings=[(5,0),(2,0),(0,4),(8,0)]
check(symp(*logical)==1)
check(all(not symp(c,d) for c in checks for d in checks+logical))
def syndrome(a):return sum(symp(a,c)<<i for i,c in enumerate(checks))
for bit in (1,2,4,8):
    for x,z in [(bit,bit),(bit,0),(0,bit)]:check(syndrome((x,z))!=0)
flips=[]
for p in couplings:
    check(syndrome(p)>0 and not any(symp(p,l) for l in logical))
    flips.append(syndrome(p))
print("syndrome flips",flips)
# Heat-bath detailed balance on block syndromes, exp(-2 beta J)=1/19.
pi=[F(1,19**s.bit_count()) for s in range(8)]
for i,f in product(range(8),flips):
    j=i^f
    qij=pi[j]/(pi[i]+pi[j])
    qji=pi[i]/(pi[i]+pi[j])
    check(pi[i]*qij==pi[j]*qji)
for a,b in product([F(i,11) for i in range(42)],repeat=2):
    h=min(a,1)-min(b,1)
    check((a-b)*h>=h*h)
print("detection, logical commutants, detailed balance and clipping verified")
