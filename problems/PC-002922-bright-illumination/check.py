from fractions import Fraction as F
M=20000
B=100
k=F(1,200)
eta=F(9,10)
n=F(6,5)
V=B+1+k*n
R2=2*eta*(1+n)*B/((2*eta*n+1)*V)
a=F(97,100)
t=F(107,100)
def check(c):
    if not c:
        raise ArithmeticError
check(R2*a*a>t*t and 2*eta>1)
check(M*(1-a*a)**2/2>34)
check(M*k/(2*B)>F(7,10)**2 and t*t*M*k*n/(2*B)<F(83,100)**2)
u=F(83,100)**2/2
check((1-u+u*u/2-u**3/6)**2>F(27,100)**2*F(44,7))
gap=F(27,100)*F(7,10)*(t-1)-F(1,2**35)
check(gap>F(13,1000))
check(4*F(3,8)**10<F(1,1000))
print("endpoint squared gain",R2,"uniform gap lower",gap)
