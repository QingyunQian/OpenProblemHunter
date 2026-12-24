# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from math import comb
# Substitute into the five unsimplified amplitudes in Eqs. (4.9)-(4.11).
for i in range(1,17):
    for j in range(1,17):
        b=F(i,10000)
        x=F(j,32)
        h=b*(2-b)/x
        cs2=1/(1-h)
        gap=1-h       # in units of cs^2 Delta^2
        s,t,u=x,0,2*b-x
        y=-h*x
        a=1-b
        S,T,U=1/(s-gap),F(1,t-1),1/(u-1)
        A1=-(1+a)**2/(2*(1+y))*(3+S+T+U)
        A2=-2*(1+a)/(1+y)*(1-cs2)*gap*S
        A3=y/(1+y)*(3*(S-T-U)-2*(s-1)*S/s-1)
        A4=6*y/((1+y)*(1+a))*(1-cs2)*gap*S
        A5=-3*y*y/(2*(1+y)*(1+a)**2)*(1+3*(S+T+U))
        orig=(A1+A2+A3+A4+A5)/(1+(1-cs2)/(cs2*a))**2
        reduced=2*(2*b*b+(x+b)**2/(1-h-x)+x*x/(1+x-2*b))/(1-b-h)**2
        assert orig==reduced
print('256 rational points agree with the five-term expression')
# Independent series check in h and x. Each table has row h degree and column x degree.
K=N=32
b=[F(0)]+[F(comb(2*i,i),4**i*(2*i-1)) for i in range(1,K+1)]
def zeros():return [[F(0)]*(N+1) for _ in range(K+1)]
U=zeros()
T=zeros()
for k in range(K+1):
    for n in range(N+1):
        for P,sign in ((U,-1),(T,1)):
            P[k][n]=F(int(k==n==0))+(sign*P[k][n-1] if n else 0)
            P[k][n]+=2*sum(b[j]*P[k-j][n-j] for j in range(1,min(k,n)+1))
        assert abs(U[k][n])<=T[k][n]<=comb(k+n,n)
def S(i,j):return comb(i+j,j) if min(i,j)>=0 else 0
A=zeros()
for i in range(K+1):
    for j in range(N+1):
        if j>=2:A[i][j]=S(i,j-2)+U[i][j-2]
        for k in range(1,min(i,j)+1):
            A[i][j]+=2*b[k]*S(i-k,j-k-1)
            if k>=2:A[i][j]+=2*b[k]*(S(i-k,j-k)+2*int(k==i==j))
def divide(P):
    R=zeros()
    for i in range(K+1):
        for j in range(N+1):
            R[i][j]=P[i][j]+(R[i-1][j] if i else 0)
            R[i][j]+=sum(b[k]*R[i-k][j-k] for k in range(1,min(i,j)+1))
    return R
A=divide(divide(A))
def coeff(k,n):
    return sum(A[i][n]*F(2**(1+i),2**n)*comb(n+k-1,k-i) for i in range(k+1))
assert [coeff(k,2) for k in range(6)]==[1,8,F(93,2),229,1019,4239]
assert [coeff(k,3) for k in range(6)]==[0,3,F(67,2),F(965,4),F(2821,2),F(29083,4)]
for n in range(2,N+1):
    assert (coeff(0,n)>0)==(n%2==0)
    assert all(coeff(k,n)>=F(4,2**n)*comb(n+k-1,k-1)>0 for k in range(1,K+1))
print('published n=2,3 coefficients through k=5 verified')
print('strict signs for k=1..32, n=2..32 and crossing at k=0 checked')
