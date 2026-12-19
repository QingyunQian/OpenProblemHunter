"""Simultaneous intervals without an infinite-volume fit."""
from math import log,pi,exp,comb,fsum
from fractions import Fraction as F
from statistics import median
data={}
for line in open("larger.txt"):
    l,k,n,t=line.split()
    row=data.setdefault(int(l),[])
    if int(k)!=len(row) or not (0<float(t)<20 and int(n)>0):raise ArithmeticError
    row.append(float(t))
if {l:len(row) for l,row in data.items()}!={20:512,28:512,40:256}:raise ArithmeticError
def bin_cdf(k,n,p):
    return fsum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k+1))
def limit(k,n):
    # one-sided upper Clopper-Pearson for wrap probability
    if k==n:return 1.
    a,b=0.,1.
    for _ in range(55):
        t=(a+b)/2
        if bin_cdf(k,n,t)>1/120:a=t
        else:b=t
    return b
for L,row in data.items():
    row.sort()
    n=len(row)
    rank=0
    # Largest rank such that the two-sided outside probability <= 1/120.
    while 240*sum(comb(n,j) for j in range(rank+1))<=2**n:rank+=1
    low,high=row[rank-1],row[n-rank]
    k=sum(x<=-42*log(.71)/pi for x in row)
    upper=limit(k,n)
    # Round outwards, then check the tail using integers.
    m=int(10000*upper)+1
    if 120*sum(comb(n,j)*m**j*(10000-m)**(n-j) for j in range(k+1))>10000**n:
        raise ArithmeticError
    print("L, N, median, ranks, interval",L,n,round(median(row),7),rank,n-rank+1,
          round(low,7),round(high,7))
    print("wraps at static eta, exact upper",k,m/10000,
          "void at median, reversed interval",*(round(exp(-pi*x/42),7)
                                              for x in (median(row),high,low)))
    print("median tail",float(F(2*sum(comb(n,j) for j in range(rank)),2**n)))
