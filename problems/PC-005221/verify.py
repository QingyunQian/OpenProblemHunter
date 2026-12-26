"""Small gate census for PC-5221. Use Python >=3.8 and SymPy for the small integer divisors."""
from itertools import combinations
from sympy import factorint
from math import prod

from functools import lru_cache
@lru_cache(None)
def certify(p):
    if p == 2:return
    if p<2:raise ValueError("bad divisor")
    f=checked(p-1)
    for q in f:
        if not any(pow(a,p-1,p)==1 and __import__("math").gcd(pow(a,(p-1)//q,p)-1,p)==1 for a in range(2,500)):
            raise ValueError("uncertified divisor",p)
def checked(m):
    f={int(a):int(b) for a,b in factorint(m).items()}
    if prod(a**b for a,b in f.items())!=m: raise ValueError("incomplete")
    for a in f:certify(a)
    return f

def census(L):
    period=2**L+1
    factors=checked(period)
    if prod(int(k)**int(v) for k,v in factors.items())!=period:
        raise ValueError("divisors")
    def good(S):
        # Compute the ordered powers of the companion action on the constant vector.
        p=(1<<(2*L))|(1<<L)|1
        for j in S:
            p |= (1<<j)|(1<<(2*L-j))
        def mul(a,b):
            v=0
            while b:
                if b&1:v^=a
                a<<=1
                if a>>(2*L):a^=p
                b>>=1
            return v
        def act(m):
            v=1
            for bit in bin(m)[2:]:
                v=mul(v,v)
                if bit=='1':v=mul(v,2)
            return v
        if act(period)!=1:return False
        # Test irreducibility directly as well. Closure follows from period.
        def gcdpoly(x,y):
            while y:
                while x and x.bit_length()>=y.bit_length():
                    x ^= y << (x.bit_length()-y.bit_length())
                x,y=y,x
            return x
        for q in checked(2*L):
            if gcdpoly(p,act(1<<((2*L)//q))^2)!=1:return False
        return all(act(period//int(k))!=1 for k in factors)
    for size in range(min(4,L)):
        for S in combinations(range(1,L),size):
            if good(S):
                return size,S
    return None

if __name__=="__main__":
    for n in range(1,129):
        print(n,census(n),flush=True)
