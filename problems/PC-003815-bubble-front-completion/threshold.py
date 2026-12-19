from statistics import median,stdev,mean
from math import pi,log,exp,sqrt,comb
from random import Random
from fractions import Fraction as F
# positive majorant on the four polynomial coefficients
def op(u):
    return [sum(F(comb(3,j),comb(5+3-j+k,5))*u[k] for k in range(4)) for j in range(4)]
u=[F(1)]*4
for _ in range(18):u=op(u)
q=max(b/a for a,b in zip(u,op(u)))
if not q<F(170301,1000000): raise ArithmeticError
lo=3/(4*pi*float(q))
hi=log(25)/((.75/sqrt(6))**3*(5/8)**5)
print('operator cap',float(q),'threshold bounds',lo,hi,'void bounds',exp(-pi*hi/42),exp(-pi*lo/42))
print('static eta',-42*log(.71)/pi)
data={}
for line in open("wrap.txt"):
    l,r,n,x=line.split()
    y=data.setdefault(int(l),[])
    if int(r)!=len(y) or not 0<float(x)<30:raise ArithmeticError
    y.append(float(x))
if sorted(data)!=[5,7,10,14,20] or any(len(y)!=384 for y in data.values()):raise ArithmeticError
for l,y in data.items():
    # exact distribution-free median interval
    n=len(y)
    tail=2*sum(comb(n,j) for j in range(173))/2**n
    print('L',l,'median / order 173,212',*(round(z,6) for z in (median(y),sorted(y)[172],sorted(y)[211])))
print('two-sided median tail',tail)
def fit(v,k,m):
    x=[l**(-k) for l in data if l>=m]
    y=[v[l] for l in data if l>=m]
    a=mean(x);b=mean(y)
    return b-a*sum((i-a)*(j-b) for i,j in zip(x,y))/sum((i-a)**2 for i in x)
def fits(v):return [fit(v,k,m) for k in (1.14,.9,1.4) for m in (5,7,10)]
ans=fits({l:median(y) for l,y in data.items()})
rng=Random(3181)
bs=[fits({l:median(rng.choices(y,k=len(y))) for l,y in data.items()}) for _ in range(1500)]
for j,t in enumerate(ans):
    run=sorted(b[j] for b in bs)
    print('exponent', (1.14,.9,1.4)[j//3],'minimum side',(5,7,10)[j%3],
          'intercept, bootstrap SD, central 95%',*(round(x,6) for x in [t,stdev(run),run[37],run[1462]]))
print('void estimate, fits envelope',*(round(exp(-pi*v/42),6) for v in [ans[0],max(ans),min(ans)]))
