"""Exact numerical inequalities for the four-body Pauli lower bound."""
from fractions import Fraction as F
from math import comb

def parts(n,least):
    for x in range(least,n+1):
        for y in range(least,x+1):
            z=n-x-y
            if least<=z<=y:
                yield x,y,z

def disjoint(m):
    x,y,z=m
    return sum(F(2,comb(a+b,a))-F(2,comb(16,c)) for a,b,c in [(x,y,z),(y,z,x),(z,x,y)])

def projection(x,y,z):
    # z is the distinguished direction, with x and y the other two.
    s=51+z
    a=F(s*s,s*s+99*z*z)
    t=102+x+y
    b=F(3*t*t,3*t*t+(x-y)**2+4*99*(x*x+x*y+y*y))
    return a+b

if __name__=='__main__':
    v=min((disjoint(m),m) for m in parts(16,1))
    print("minimum separation probability",v,"times 98",98*v[0])
    if 98*v[0]<=1:raise ArithmeticError
    bounds=[]
    for x,y,z in parts(8,0):
        bound=F(2) if y==0 else max(projection(x,y,z),projection(y,z,x),projection(z,x,y))
        print((x,y,z),bound,100*float(bound))
        bounds.append(bound)
    print("100 times minimum local trace",100*min(bounds))
    if 100*min(bounds)<=161:raise ArithmeticError
    print("PASS. 161 settings are impossible.")
