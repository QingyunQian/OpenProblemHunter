"""Per-site tracial moments using translation classes of Pauli words."""
from collections import defaultdict
from fractions import Fraction as Q
from math import sqrt
# i [a,b]/2 for distinct Pauli axes. Axis labels in cyclic order 1,2,3.
def act(word,model,out,c):
    for r,h in model:
        for i in range(-r,len(word)):
            u=word[i] if i>=0 else 0
            v=word[i+r] if i+r<len(word) else 0
            if not(u or v): continue
            for a in (1,2,3):
                if (u!=0 and a!=u)==(v!=0 and a!=v):continue
                b=u if u!=0 and a!=u else v
                factor=-1 if (b-a)%3==1 else 1
                start=max(-i,0)
                y=[0]*start+list(word)+[0]*max(i+r+1-len(word),0)
                y[start+i]^=a
                y[start+i+r]^=a
                while not y[-1]:y.pop()
                while not y[0]:y.pop(0)
                out[tuple(y)]+=factor*2*h*c
def deriv(o,model):
    out=defaultdict(int)
    for w,c in o.items():act(w,model,out,c)
    return {w:c for w,c in out.items() if c}
def current(model):
    return {(x,)+(0,)*(r-1)+(y,):s*2*r*h for r,h in model for x,y,s in [(1,2,1),(2,1,-1)]}
def inner(x,y):
    return sum(v*y.get(k,0) for k,v in x.items())
def coeff(model,it):
    old={};o=current(model)
    a=inner(o,o); print('model',model,'weight',a,flush=True)
    m=Q(1);M=m;L=Q(0)
    for n in range(1,it+1):
        z=deriv(o,model)
        if n>1:
            for w,v in old.items():z[w]=z.get(w,0)+b*v
            z={w:v for w,v in z.items()if v}
        assert inner(z,o)==inner(z,old)==0
        b=Q(inner(z,z),inner(o,o))
        if n%2:ell=1/(b*m);L+=ell
        else:m=ell**(-1)/b;M+=m
        print(n,len(z),b,'M %.10f x %.10f'%(float(M),float(L)),flush=True)
        old,o=o,z
if __name__=='__main__':
    for model in [[(1,1)],[(1,3),(2,1)]]:coeff(model,6)
