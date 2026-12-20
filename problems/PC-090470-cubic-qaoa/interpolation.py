"""Compute interpolation weights and certify uniform error by rational arithmetic."""
from fractions import Fraction as F
from math import comb,factorial
def transform(a):
    n=len(a)
    x=[F(t+1000,2000)for t in a]
    def mul(r,y):
        u=[F(0)]*(len(r)+1)
        for i,v in enumerate(r):
            u[i]-=v*y;u[i+1]+=v
        return u
    def bern(r):
        m=len(r)-1
        return [sum(r[j]*F(comb(i,j),comb(m,j))for j in range(i+1)) for i in range(m+1)]
    r=[F(1)]
    for y in x:r=mul(r,y)
    def sub(b,k):
        if not k:return max(map(abs,b))
        l=[];h=[]
        while b:
            l.append(b[0]);h.append(b[-1]);b=[(y+z)/2 for y,z in zip(b,b[1:])]
        return max(sub(l,k-1),sub(h[::-1],k-1))
    err=sub(bern(r),8)/factorial(n)
    cols=[]
    for i,y in enumerate(x):
        r=[F(1)]
        for j,z in enumerate(x):
            if i!=j:r=[u/(y-z)for u in mul(r,z)]
        cols.append(bern(r))
    mat=list(zip(*cols));norm=max(sum(map(abs,row))for row in mat)
    return x,err,norm,mat
def moment(k):
    return sum(F(comb(29,i),2**29)*F(2*i-29,2)**k for i in range(30))
def constants():
    print('#pragma once')
    print('template<int N> struct Weights;')
    assert __debug__
    for a in [[-866,0,866],[-924,-383,383,924],[-951,-588,0,588,951],[-966,-707,-259,259,707,966]]:
        n=len(a)
        x,err,norm,mat=transform(a)
        def lit(v):return f'({v.numerator}.0L/{v.denominator}.0L)'
        def row(q):return '{'+','.join(map(lit,q))+'}'
        v=sum(comb(n,j)*(float(moment(2*j)*moment(2*n-2*j)))**.5 for j in range(n+1))
        d=int(v**(1/n))+1
        # Cauchy in the binomial weights
        assert 2**n*sum(comb(n,j)*moment(2*j)*moment(2*n-2*j) for j in range(n+1)) <= (d+1)**(2*n)
        print(f'// k {n}  error {float(err):.7e}  norm {float(norm):.7f}  d1 {v**(1/n):.7f}  using {d+1}  max bits {max(max(abs(t.numerator),t.denominator).bit_length() for r in mat for t in r)}')
        print(f'template<> struct Weights<{n}> '+'{')
        print(f'static constexpr long double nodes[{n}]='+row(x)+';')
        print(f'static constexpr long double mat[{n}][{n}]='+'{'+',\n'.join(map(row,mat))+'};')
        cap=f'{float(err)*1.000001:.12e}'
        assert F(cap)>err*F(10000001,10000000) and norm<int(norm)+1 
        assert max(max(abs(t.numerator),t.denominator).bit_length() for r in mat for t in r)<64
        print(f'static constexpr long double err={cap}L, d1={d+1}, norm={int(norm)+1};')
        print('};')
if __name__=='__main__':constants()
