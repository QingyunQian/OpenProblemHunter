import numpy as np
from numpy.polynomial.hermite import herm2poly
from scipy.signal import convolve2d
rng=np.random.default_rng(6526)
m,n=4,5
labels=list(np.ndindex(m,n))
phase={a:np.pi*i/len(labels) for i,a in enumerate(labels)}
def h(i):
    return np.pad(herm2poly(np.eye(i+1)[i])/2**i,(0,max(m,n)-1-i))
P={a:np.outer(h(a[0]),h(a[1])) for a in labels}
def img(c,t):
    w=sum(v*np.exp(-1j*t*phase[a])*P[a] for a,v in c.items())
    return convolve2d(w,w.conj()).real
for top in (6,14,19):
    c={a:complex(*rng.normal(size=2)) if i%3 else 0j for i,a in enumerate(labels[:top+1])}
    a=labels[top]
    c[a]=2
    I=[img(c,t) for t in (0,1)]
    r={a:np.sqrt(I[0][tuple(2*i for i in a)])}
    for b in labels[:top][::-1]:
        d=phase[a]-phase[b]
        x,y=[(I[t]-img(r,t))[tuple(np.add(a,b))]/(2*r[a]) for t in (0,1)]
        r[b]=x+1j*(x*np.cos(d)-y)/np.sin(d)
    e=max(abs(r[b]-c[b]) for b in c)
    print(top,e)
    assert e<1e-7
