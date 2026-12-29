# SPDX-License-Identifier: Apache-2.0
"""Read saved spectral states, re-solve Stokes and measure scale transfer."""
import sys
import numpy as np
from scipy.fft import rfft2, irfft2
from scipy.optimize import linear_sum_assignment

n = int(sys.argv[1])
L = 32
zeta = 8
la = .4
y,x = np.mgrid[:n,:n]
ix = x[:,:n//2+1]
iy = y[:,:n//2+1].copy()
iy[iy>n//2] -= n
active = ix**2+iy**2 < n*n//16
kx,ky = (2*np.pi/L)*np.stack([ix,iy])
k2 = kx*kx+ky*ky
D = 1/(k2+(k2==0))
G = np.exp(-.5*np.array([.65,1.2])[:,None,None,None]**2*k2)*active
Ga = G[0,0]
mean = lambda a: np.mean(a,axis=(-2,-1))
ft = lambda a:rfft2(a,norm="forward")*active
real = lambda a:irfft2(a,norm="forward")
def mul(a,b):
    return (a*b).sum(-3)


def winding(p):
    a,b = p
    def crosses(axis):
        u,v = np.roll(p,-1,axis)
        return ((b>0)!=(v>0))*((a*v-b*u)*(v-b)>0)*np.sign(v-b)
    c,d = crosses(-1), crosses(-2)
    w = c+np.roll(d,-1,-1)-np.roll(c,-1,-2)-d
    assert w.sum()==0 and np.max(abs(w))<=1
    return [(np.stack(np.where(w==s),axis=1)+.5)*L/n for s in (1,-1)]


def process(P):
    p = real(P)
    pos = winding(p)
    q = real(1j*np.stack([kx*P,ky*P])).reshape(4,n,n)
    ax,bx,ay,by = q
    a,b = p
    h0 = (1-a*a-b*b)*p
    H = ft(h0)-k2*P
    h = real(H)
    hx,hy = h
    # Diagonal, symmetric and antisymmetric deviators of the stress.
    A = -.5*(ax*ax+bx*bx-ay*ay-by*by+la*(a*hx-b*hy)+zeta*(a*a-b*b))
    B = -ax*ay-bx*by-.5*la*(a*hy+b*hx)-zeta*a*b
    O = .5*(a*hy-b*hx)
    W = ((kx*kx-ky*ky)*ft(B)-2*kx*ky*ft(A)-k2*ft(O))*D
    u,v,e,f,o = real(np.array([-1j*ky*D*W,1j*kx*D*W,kx*ky*D*W,.5*(ky*ky-kx*kx)*D*W,.5*W]))
    T = np.stack([la*(e*a+f*b)+o*b,la*(f*a-e*b)-o*a])-u*q[:2]-v*q[2:]
    Tt = ft(T)
    gradient = .5*mean(mul(q,q))
    work = zeta*mean(e*(a*a-b*b)+2*f*a*b)
    visc = 4*mean(e*e+f*f)
    diss = mean(mul(h,h))
    error = work-visc+mean(mul(h,T))
    # Projection of the local molecular field in the work identity.
    rep = mean(mul(real(ft(h0)),u*q[:2]+v*q[2:]))
    assert abs(error+rep)<1e-10
    buf = [len(pos[0]),gradient,work,visc,diss,error,.25*mean((1-a*a-b*b)**2)]
    Q = (1j*np.stack([kx*P,ky*P])).reshape(4,n,n//2+1)
    def transport(X):
        return -u*real(1j*kx*X)-v*real(1j*ky*X)
    def spin(q):
        A,B,C,D = np.moveaxis(q,-3,0)
        return np.stack([B+C,D-A,D-A,-B-C],axis=-3)*o
    adv = transport(Q)
    rot = spin(q)
    assert abs(mean(mul(q,adv)))+abs(mean(mul(q,rot)))<1e-10
    Qg = G*Q
    qg = real(Qg)
    # Pointwise commutators remove ordinary translation of a filtered pattern.
    pa = mul(qg,transport(Qg)-real(G*ft(adv)))
    pr = mul(qg,spin(qg)-real(G*ft(rot)))
    flux = pa+pr
    # Total filtered gradient energy rate from flow and from molecular relaxation.
    m = real(k2*G*P)
    relax = mean(mul(m,real(G*H)))
    flow = mean(mul(m,real(G*Tt)))
    # Independent evaluation of the exchange term after removing transport.
    dT = (1j*np.stack([kx*Tt,ky*Tt])).reshape(Q.shape)
    exchange = mean(mul(qg,real(G*(dT-ft(adv+rot)))))
    assert np.max(abs(flow+mean(flux)-exchange))<1e-10
    for vals in zip(mean(pa),mean(pr),exchange,relax,.5*mean(mul(qg,qg))):
        buf.extend(vals)
    return pos, np.array(buf), np.concatenate([pa,pr])


def periodic(dx):
    return dx-L*np.round(dx/L)


def match(a,b,limit):
    dist = np.linalg.norm(periodic(a[:,None]-b[None,:]),axis=2)
    i,j = linear_sum_assignment(np.where(dist<=limit,dist,1.e5))
    keep = dist[i,j]<=limit
    return dict(zip(i[keep],j[keep]))


def link(a,b):
    return [match(a[s],b[s],1.0) for s in range(2)]


def sample(transfer,pos):
    centre = np.floor(pos*n/L).astype(int)
    dx = np.arange(-int(np.ceil(2*n/L)),int(np.ceil(2*n/L))+1)
    yy,xx = np.meshgrid(centre[0]+dx,centre[1]+dx,indexing="ij")
    radius = np.hypot((yy+.0)*L/n-pos[0],(xx+.0)*L/n-pos[1])
    return np.array([np.mean(transfer[:,yy[radius<=r]%n,xx[radius<=r]%n],axis=1) for r in (1.,2.)])


def event(past,here,future,next2,transfer):
    # Baseline ordinary cores must persist across both adjacent intervals.
    before = link(here,past)
    after = link(here,future)
    second = link(future,next2)
    indices = [np.array([i for i,j in after[s].items() if i not in before[s] and j in second[s]],int) for s in range(2)]
    aa,bb = [here[s][indices[s]] for s in range(2)]
    pairs = match(aa,bb,2.0)
    return [sample(transfer,aa[i]+periodic(bb[j]-aa[i])/2) for i,j in pairs.items()]


def analyze(path):
    raw=np.fromfile(path,np.complex64).reshape(-1,2,np.count_nonzero(active))
    P=np.zeros((2,n,n//2+1),complex)
    window=[]
    base=[]
    events=[]
    for frame,z in enumerate(raw):
        if frame<298:
            continue
        P[:,active]=z
        data = process(P)
        window.append(data)
        if len(window)<5: continue
        (aa,_,_), (bb,_,_), (cc,stats,pi), (dd,_,_), (ee,_,_) = window
        base.append(stats)
        prev,nxt=link(cc,bb),link(cc,dd)
        selected=[event(bb,cc,dd,ee,pi),event(dd,cc,bb,aa,pi),
                  [sample(pi,cc[s][i]) for s in range(2) for i in sorted(set(prev[s])&set(nxt[s]))]]
        for kind,values in enumerate(selected):
            if len(values):
                events.append([len(base)-1,kind,len(values),*np.mean(values,axis=0).ravel()])
        window.pop(0)
    np.savez_compressed(path+'.npz',base=np.asarray(base),events=np.asarray(events))
    print(path,len(base),np.asarray(base).mean(axis=0),flush=True)


for path in sys.argv[2:]:
    analyze(path)
