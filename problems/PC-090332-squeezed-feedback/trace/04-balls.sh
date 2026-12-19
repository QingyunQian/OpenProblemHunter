cat > check.py <<'PY'
"""Rigorous interval verification. Requires python-flint >=0.8.0, with assertions on."""
from flint import arb as R, ctx
from math import factorial
ctx.prec=256
b=R(7)/20; B=R(113)/1000; a=R(113)/500; N=23
p=(9+b*b)**2/100
def v(u):return 1/(1+u*u)
def m(u):return 4*v(u)/R.pi()
def A(u):return v(u).sqrt()*(4+2*b*u*v(u)-b*b*u*u*(u*u-2)*v(u)**2/4)/5
def E(u):return m(u)*(4+4*b*u*v(u)-b*b*(1-2*v(u)-8*u*u*v(u)**2)/4)/5
k=b/10/R(2).sqrt()
G=[[(8+b*b)**2/100,2*A(B)/5,A(2*B)/10,k*E(B)],
   [0,R(4)/25,v(B).sqrt()/25,2*k*m(0)/5],
   [0,0,R(1)/100,k*m(B)/10],
   [0,0,0,4*k*k]]
def moment(i,j):return G[min(i,j)][max(i,j)]/p
def calculate(t):
    l=(1-t*t).sqrt();u=a*(1-t)
    c=[l.sqrt()*(-a*u/2).exp()]
    for i in range(1,N):
        c.append((u*c[-1]+(t*c[-2] if i>=2 else 0))/i)
    d=[(c[i-1] if i else 0)-a*c[i] for i in range(N)]
    e=[(l*l*((d[i-1] if i else 0)-a*d[i])-t*c[i])/R(2).sqrt() for i in range(N)]
    r=[[c[i],l*d[i],e[i]] for i in range(N)]
    tails=[1-sum(factorial(i)*r[i][j]**2 for i in range(N)) for j in range(3)]
    assert all(x<R('1e-20') for x in tails)
    T=[[factorial(i)*z for z in (x*x,y*y,w*w,x*w)] for i,(x,y,w) in enumerate(r)]
    H=[[sum(T[i][j]*moment(j,h) for j in range(4)) for h in range(4)] for i in range(N)]
    F=[[R(3)/2**(i+j+2)-sum(H[i][h]*T[j][h] for h in range(4)) for j in range(N)] for i in range(N)]
    def valid(h):
        U=[[int(i==j)*h-F[i][j] for j in range(N)] for i in range(N)]
        for i in range(N):
            if U[i][i]<0:return False
            assert U[i][i]>0
            for j in range(i+1,N):
                f=U[j][i]/U[i][i]
                for k in range(i+1,N):U[j][k]-=f*U[i][k]
        return True
    if t==0:
        assert not valid(R('0.16511'))
        print('control without squeezing > 0.16511')
    else:
        assert not valid(R('0.164905')) and valid(R('0.164906'))
        # Bound both off-block errors by twice the discarded norm.
        eps=R('0.164906')+2*R(2)**(-N)+2*R('6e-20').sqrt()
        assert eps<R('0.164907')<(R(47)/1728).sqrt()
        print('success',p,'distance between 0.164905 and 0.164907')
calculate(-R(1)/20)
calculate(R(0))
print('PASS')
PY
PYTHONPATH='' python3 -IB check.py
