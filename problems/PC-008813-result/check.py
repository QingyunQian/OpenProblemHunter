def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,e,pi,sqrt
def energy(x):
    a,b,c=[complex(x[i],x[i+1]) for i in (0,2,4)]
    l,m,n=[abs(x)**2 for x in (a,b,c)]
    return (-l-6*m-n+m*(l+n)+2*(-e/sqrt(2)*a.conjugate()*b*exp(-l-m)
          +e/sqrt(2)*c.conjugate()*b*exp(-n-m)
          -e**2*a.conjugate()*c*exp(-l-n)*(1-2*m)).real)
R=range(6)
def detcheck(h):
    def H(i,j):
        return sum(s*t*energy([(k in (0,4))+h*(s*(i==k)+t*(j==k)) for k in R])
                   for s in (-1,1) for t in (-1,1))/(4*h*h)
    M=[[(1 if i%2==0 else -1)*H(i^1,j)/2 for j in R] for i in R]
    def evolve(v):
        out=v[:]
        for k in range(1,66):
            v=[pi/(2*k)*sum(row[j]*v[j] for j in R) for row in M]
            out=[x+y for x,y in zip(out,v)]
        return [out[2]-1j*out[3],2*out[0],2*out[4]]
    a,b,c=[evolve(v) for v in [[0,0,.5,.5j,0,0],[.5,.5j,0,0,0,0],[0,0,0,0,0,1]]]
    def S(v,i):return v[i]-c[i]*v[2]/c[2]
    check(abs(c[2]-1)<2e-5)
    return S(a,0)*S(b,1)-S(a,1)*S(b,0)
for h in [.0004,.0002,.0001]:
    d=detcheck(h)
    check(abs(d-(pi/2+1j*(pi*pi/8-1)))<2e-5)
    print(h,'Schur %.6f %+.6fi weight %.6f'%(d.real,d.imag,1/abs(d)))
