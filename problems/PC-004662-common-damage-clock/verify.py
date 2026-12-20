if not __debug__:
    raise SystemExit("Enable assertions")
from math import log,exp,ceil,factorial
from statistics import mean,stdev
from random import Random
from bisect import bisect_left
rng=Random(4662)
n=4096
R=20
def surv(m,h):
    return exp(-h)*sum(h**k/factorial(k) for k in range(m))
def inv(m,q):
    a,b=0,100.
    for _ in range(60):
        u=(a+b)/2
        if surv(m,u)>q:a=u
        else:b=u
    return (a+b)/2
def creep(m,s,num):
    end=inv(m,.05*s)**(1/3)
    dt=end/num
    z=0.
    for k in range(num):
        u=dt*(k+.5)
        h=u**3
        H=m-exp(-h)*sum((m-j)*h**j/factorial(j)for j in range(m))
        g=s-H/h if h>1e-4 else s-1+sum((-1)**j*h**(m+j)/(factorial(m-1)*factorial(j)*(m+j)*(m+j+1))for j in range(5))
        z+=dt*3/(3*g)**(2/3)
    return log(s/(s-1))+z
def step(m,A):return inv(m,.5)/(A-1)**2
def cycle(m,A):return ceil(3*A*inv(m,.05)/(A-1)**3)
def events(m):
    return sorted(sum(-log(1-rng.random())for _ in range(m)) for _ in range(n))
def sim(t,s,A):
    # March from burst to burst under creep. No population CDF here.
    time=log(s/(s-1))
    x=h=0.
    for k,b in enumerate(t):
        alive=(n-k)/n
        if alive<=.05*s:break
        speed=s-alive
        new=(x**3+3*speed*(b-h))**(1/3)
        time+=(new-x)/speed
        h,x=b,new
    # Step uses first surviving count <= n/2.
    step=t[n//2-1]/(A-1)**2
    # Independent cycle tally by midpoint integration of the imposed triangle.
    M=800
    gain=sum(max(0.,abs(A*(1-4*abs((i+.5)/M-.5)))-1)**2 for i in range(M))/M
    lo=0
    while n-bisect_left(t,lo*gain)>.05*n:lo+=1
    return time,step,lo
print('m stress amplitude : prediction mean sd (creep, hold, cycles)')
for m in (3,6,12):
    samples=[events(m) for _ in range(R)]
    for s,A in [(1.03,1.3),(1.15,1.6),(1.40,2.)]:
        c=creep(m,s,1000)
        assert abs(c-creep(m,s,2000))<.0001
        pred=(c,step(m,A),cycle(m,A))
        data=list(zip(*(sim(t,s,A)for t in samples)))
        print(m,s,A,*['%.3f/%.3f/%.3f'%(a,mean(b),stdev(b)) for a,b in zip(pred,data)])
        assert all(abs(a-mean(b))<=4*stdev(b)/R**.5+(1 if i==2 else .01)
                   for i,(a,b) in enumerate(zip(pred,data)))
