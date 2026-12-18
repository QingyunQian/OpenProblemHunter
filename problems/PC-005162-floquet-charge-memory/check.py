from math import exp
d=u=0
for w,p in [(1,.75),(3,.25)]:
    d+=p*w
    u+=p*w*exp(-w)
q=u/(d+u)
if abs(d*q-u*(1-q))>1e-14: raise ArithmeticError
print("sideband population %.9f rate %.9f"%(q,d+u))
A=[[.8,.1,.1],[.2,.7,.3],[0,.2,.6]]
v=[1,0,-1]
def step(x): return [sum(i*j for i,j in zip(row,x)) for row in A]
a,c,_=step(v)
b,E,_=step([0,1,-1])
X=[1]
for n in range(20):
    v=step(v)
    X.append(a*X[n]+sum(b*E**(n-1-j)*c*X[j] for j in range(n)))
    if abs(v[0]-X[-1])>1e-13: raise ArithmeticError
print("hidden mode recursion %.10f"%X[-1])
