"""Direct spins versus contour twists, lifted-current variance and C4."""
import itertools
import numpy as np
from scipy.special import iv

# One square oriented cyclically. The current residues are all equal.
angles=np.arange(8)*np.pi/4
s=np.array(list(itertools.product(angles,repeat=4)))
d=s-np.roll(s,-1,axis=1)
K=3.7
mu=1.1
cutoff=40
n=np.arange(-cutoff,cutoff+1)
assert np.isclose(K,3.7)
# I_n(K) <= exp(K^2/4)*(K/2)^n/n! for positive n
from math import exp,factorial
a=K/2
tail=2*exp(a*a)*a**(cutoff+1)/factorial(cutoff+1)/(1-a/(cutoff+2))
print("single-edge discarded absolute weight below",format(tail,'.3g'))

def test(region):
    l=np.array(region)
    b=l-np.roll(l,-1)
    alpha=.217
    direct=np.zeros(3)
    dual=np.zeros(3,dtype=complex)
    for occ in itertools.product((0,1),repeat=4):
        v=np.array(occ)
        B=K*v*np.roll(v,-1)
        fug=exp(mu*sum(v))
        w=np.exp(np.cos(d)@B)
        twist=np.exp(np.cos(d+alpha*b)@B)
        variance=np.cos(d)@(B*b*b)-(np.sin(d)@(B*b))**2
        direct+=fug*np.array([w.mean(),twist.mean(),np.mean(w*variance)])
        for residue in range(8):
            j=n[n%8==residue]
            A=iv(abs(j[:,None]),B[None,:])
            x=j[:,None]*b[None,:]
            z=A.sum(axis=0)
            z1=(A*x).sum(axis=0)
            z2=(A*x*x).sum(axis=0)
            t=(A*np.exp(1j*alpha*x)).sum(axis=0)
            v2=sum(z2[i]*np.prod(np.delete(z,i)) for i in range(4))
            v2+=2*sum(z1[i]*z1[h]*np.prod(np.delete(z,[i,h]))
                      for i,h in itertools.combinations(range(4),2))
            dual+=fug*np.array([np.prod(z),np.prod(t),v2])
    assert np.allclose(direct,dual,rtol=1.e-10,atol=1.e-8)
    return direct/direct[0]/np.array([1,1,64])

for region in [(1,0,0,0),(1,1,0,0),(1,0,1,0),(1,1,1,1)]:
    a=test(region)
    for j in range(1,4):
        assert np.allclose(test(np.roll(region,j)),a,rtol=1.e-10,atol=1.e-12)
    print(region,"ratio and charge variance",*(format(v,'.10f') for v in a[1:]))
# A contact-free (vacant) vertex forces both adjacent currents zero.
# A fully occupied square admits a +1 and -1 pair with no winding residue.
j=np.array([8,0,0,0])
m=(j-np.roll(j,1))//8
assert tuple(m)==(1,-1,0,0) and iv(8,K)>0
print("unit pair, all residues zero",m)
