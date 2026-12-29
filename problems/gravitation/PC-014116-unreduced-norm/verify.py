"""Check the local Ward-identity sign exactly on polynomial fixtures."""
from fractions import Fraction as Q

def integral(polynomial):
    return sum(c / Q(i+1) for i,c in enumerate(polynomial))

def multiply(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):
            out[i+j]+=c*d
    return out

def derivative(a):
    return [i*c for i,c in enumerate(a) if i]

# On the integration interval eta=1-x. N and its derivative vanish at both ends.
N = [0,0,1,-2,1]
eta=[1,-1]
for density in ([1],[3,-2],[1,0,5],[2,-2,1]):
    flux=multiply(N,density)
    assert integral(derivative(flux))==0
    direct=integral(multiply(eta,derivative(flux)))/integral(density)
    pullback=integral(flux)/integral(density)
    assert direct==pullback and 0<direct<=Q(1,16)
    print(density,direct)
