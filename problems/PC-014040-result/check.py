def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb
from fractions import Fraction as F
for m in (1,2,5,16,64,128):
    L=8*m
    for a in range(2):
        for b in range(2):
            A=[0]*m
            B=[0]*m
            for j in range(1,L+1):
                if j<=m:A[j-1]^=a
                if 5*m<j<=6*m:A[6*m-j]^=a
                if 6*m<j<=7*m:B[j-6*m-1]^=b
                if m<=j<=5*m:check(A==[a]*m)
                check(comb(L,j-1)*(L+1-j)==comb(L,j)*j)
            check(A==[0]*m and B==[b]*m)
    tail=F(sum(comb(L,j) for j in range(L+1) if j<m or j>5*m),2**L)
    check(tail<=2*F(4,5)**m)
    for a in range(2):
        for b in range(2):
            check(F(len({(a,0),(a,1)} & {(0,b),(1,b)}),2)==F(1,2))
    print("m",m,"tail times 10^12 rounded down",tail*10**12//1)
