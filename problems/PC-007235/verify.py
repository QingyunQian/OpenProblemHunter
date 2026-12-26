"""Direct Hartree perturbation theory vs regular-channel interpolation."""
from itertools import product
import numpy as np
from scipy.special import betainc

pi = np.pi
e = np.array([1.,-1.])
width = .25

def lattice(d,axis):
    return np.array(list(product(axis,repeat=d)))

def cutoff(q):
    # Flat core, smooth compact transition in each reduced coordinate.
    return np.prod(betainc(9,9,np.clip((pi-abs(q))/(.87*pi),0.,1.)),axis=-1)

def weights(q,d):
    r2 = np.sum(q*q,axis=-1)
    return (2 if d==2 else 4)*pi*np.exp(-width**2*r2)/np.maximum(r2,1.e-24)**((d-1)/2)

def orbital(q):
    return np.exp(1j*(q@np.array([.38,.19,-.12])[:q.shape[-1]]))

def bare(q,regular):
    d = q.shape[1]
    gs = 2*pi*lattice(d,range(-3,4))
    if regular:
        gs = gs[np.any(gs!=0,axis=1)]
    k = q[:,None,:]+gs
    w = weights(k,d)
    u, z = w.sum(1),(w*orbital(k)).sum(1)
    if regular:
        c = weights(q,d)*(1-cutoff(q))
        u = u+c
        z = z+c*orbital(q)
    out = np.empty((len(q),2,2),complex)
    out[:,0,0] = out[:,1,1] = u
    out[:,1,0],out[:,0,1] = z,z.conj()
    return out

def polar(q):
    d = q.shape[1]
    k = 2*pi*lattice(d,np.arange(8)/8)
    t = np.array([.41,.25,.19])[:d]
    h = np.cos(k)@t
    delta = np.cos(k[None,:,:]+q[:,None,:])@t-h
    return .25*np.mean(1/(2.1+delta)+1/(2.1-delta),axis=1)

def channel(q):
    U = bare(q,True)
    l = U@e
    c = 1/(1/polar(q)+(l@e).real)
    u = c[:,None]*l
    H = U-u[:,:,None]*l[:,None,:].conj()
    return np.column_stack([c,u,H.reshape(-1,4)])

def direct(q):
    v = bare(q,False)
    chi = -polar(q)[:,None,None]*np.outer(e,e)
    return np.linalg.solve(np.eye(2)-v@chi,v)

def recover(q,z):
    c,u,H = z[:,0].real,z[:,1:3],z[:,3:].reshape(-1,2,2)
    delta = 1-orbital(q)
    f = np.column_stack([np.ones(len(q)),orbital(q)])-u*delta[:,None]
    a = weights(q,q.shape[1])*cutoff(q)
    b = a/(1+a*c*abs(delta)**2)
    return H + b[:,None,None]*f[:,:,None]*f[:,None,:].conj()

def run(d):
    directions = np.array([[1,0,0],[0,1,0],[1,1,1],[-1,2,1]],float)[:,:d]
    directions /= np.linalg.norm(directions,axis=1)[:,None]
    small = np.vstack([r*directions for r in [.025,.08,.19]])
    rng = np.random.default_rng(2200+d)
    q = np.vstack([small,rng.uniform(-pi,pi,(36,d))])
    truth = direct(q)
    identity = np.max(abs(truth-recover(q,channel(q))))
    if identity>2.e-6:
        raise ArithmeticError(identity)
    print("dimension",d,"direct check <2e-6")
    print("M | max absolute near | max absolute all | max relative Frobenius")
    for m in [9,17,33,49]:
        x = 2*pi*np.arange(-m//2+1,m//2+1)/m
        nodes = lattice(d,x)
        data = np.vstack([channel(nodes[i:i+192]) for i in range(0,len(nodes),192)])
        pred = []
        for v in q:
            w = np.array([1.])
            for a in v:
                r = (a-x)/(2*pi)
                w = np.kron(w,np.sinc(m*r)/np.sinc(r))
            pred.append(w@data)
        err = truth-recover(q,np.array(pred))
        norms = lambda a: np.linalg.norm(a,axis=(1,2))
        print(m,*(format(x,'.3e') for x in (abs(err[:len(small)]).max(),
              abs(err).max(),(norms(err)/norms(truth)).max())))

if __name__=="__main__":
    for dimension in (2,3):
        run(dimension)
