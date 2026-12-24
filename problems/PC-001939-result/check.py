def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product,groupby
from fractions import Fraction as F
# Vacuum matrix scaled by sqrt(2), material unchanged. Common factors cancel.
def refl(word):
    a=b=1
    for n in reversed(word):
        if n==1:a,b=a+1j*b,1j*a+b
        else:a,b=1j*b/2,2j*a
    def sq(z):return F(z.real)**2+F(z.imag)**2
    return sq(a-b)/sq(a+b)
def best(N,m,connected):
    return max(refl(word) for word in product([1,2],repeat=N)
       if all(len(list(g))>=m for _,g in groupby(word))
       and (not connected or all(x>=y for x,y in zip(word,word[1:]))))
for N in [4,8]:
    vals=[best(N,m,c) for m,c in [(2,True),(2,False),(1,True),(1,False)]]
    print(N,*vals)
    check(vals[0]==(0 if N==4 else F(9,25)) and vals[2]==F(9,25))
    if N==8: check(vals[1]>=F(225,289))
check(refl([2]*3+[1]*2+[2]*3)==F(225,289))
