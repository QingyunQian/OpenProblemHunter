# SPDX-License-Identifier: Apache-2.0
"""Count every crossing in the radiation example for ell=5 and A/L=6."""
from flint import arb as A,ctx
from math import comb
ctx.prec=192
c=[(-1)**j*comb(5,j)*comb(5+j,j) for j in range(6)]
T0=-sum(A(v)/(2*j+4)**2 for j,v in enumerate(c))
def integral(s):
    # Evaluate int P(v) f(v+s) dv and its derivative from the two endpoints.
    lo=abs(s).log()
    hi=(1+s).log()
    w=z=A(0)
    for i in range(11):
        a=sum(c[j]*comb(2*j,i)*(-s)**(2*j-i) for j in range((i+1)//2,6))
        k=i+4
        g=1/A(k)
        w+=a*g*((1+s)**k*(hi-g)-s**k*(lo-g))
        k-=1
        g=1/A(k)
        z+=a*g*((1+s)**k*(3*hi+1-3*g)-s**k*(3*lo+1-3*g))
    return w,z
def evaluate(u):
    a,b=integral(u)
    h,d=integral(-u)
    F=1-(u/(1+u))**4
    D=-4*u**3/(1+u)**5
    return 720*(2*T0-a-h)-u**2*F**2,720*(-b+d)-2*u*F*(F+u*D)
def sign(x):
    if x<0:return -1
    if x>0:return 1
    raise ArithmeticError(str(x))
def three():
    leaves=0
    roots=[]
    q=[(1/A(4),100/A(101))]
    while q:
        l,h=q.pop()
        s=(l+h)/2
        r=(h-l)/2
        u,v=evaluate(s)
        if abs(u)>r*(abs(v)+42*r):leaves+=1;continue
        if abs(v)>84*r:
            leaves+=1
            a=sign(evaluate(l)[0])
            b=sign(evaluate(h)[0])
            if a==b:continue
            for i in range(43):
                m=(l+h)/2
                if sign(evaluate(m)[0])==a:l=m
                else:h=m
            roots.append((1/l.union(h),a))
            continue
        assert r>1/A(10)**10
        q.extend([(l,s),(s,h)])
    assert len(roots)==3 and [a for z,a in roots]==[1,-1,1]
    print('ell 5 A/L=6, cells',leaves)
    for z,a in roots:print('z',z.str(15),'sign to right',a)
    print('direct signs at z = 1.1, 1.5, 1.8, 3')
    for z in [A(11)/10,A(3)/2,A(9)/5,A(3)]:
        print(z.str(4),(evaluate(1/z)[0]*z**2).str(11))
if __name__=='__main__':three()
