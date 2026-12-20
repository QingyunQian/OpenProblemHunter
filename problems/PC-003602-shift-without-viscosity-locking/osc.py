from math import exp, sqrt, factorial
import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre
def test(n):
    # P and X are canonical cyclotron coordinates.
    low=np.diag(np.sqrt(np.arange(1.,n)),1)
    X=(low+low.T)/sqrt(2)
    P=(low-low.T)/(1j*sqrt(2))
    H=np.diag(np.arange(n)+.5)
    # Exact projected cos, not the cosine of a truncated operator.
    E=np.zeros((n,n),complex)
    for i in range(n):
        for j in range(n):
            a,b=sorted((i,j))
            E[i,j]=exp(-.5)*1j**(b-a)*sqrt(factorial(a)/factorial(b))*eval_genlaguerre(a,b-a,1)
    ds=(P@X+X@P)/2
    dr=(X@X-P@P)/2
    def kubo(lam):
        acc=0.
        for j in range(48):
            d,U=eigh(H+lam*(E*np.exp(2j*np.pi*j/48)).real)
            a=U[:,0]@ds@U[:,1:]
            b=U[:,1:].T@dr@U[:,0]
            acc+=-2*np.imag(np.sum(a*b/(d[1:]-d[0])**2))
        return acc/48
    assert abs(kubo(0.)-.25)<1e-12
    assert E[1,1]==0
    for v in (.08,.04,.02,.01):
        q=kubo(v)
        estimate=(q-.25)/v**2
        print(n,v,'%.10f %.8f'%(q,estimate))
    return estimate
exact=(1-exp(-1)*sum(1/(j*factorial(j))for j in range(1,80)))/4
print('predicted coefficient %.9f'%exact)
for n in (12,24,36):
    assert abs(test(n)-exact)<.0001
