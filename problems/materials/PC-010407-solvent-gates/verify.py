"""Reversible 48-state kinetics. Energies in eV except dimensionless potentials."""
from itertools import product
import mpmath as mp
mp.mp.dps = 55
m, ex, log, sqrt = mp.mpf, mp.exp, mp.log, mp.sqrt
t = m('8.617333262e-5') * 298
hbar = m('6.582119569e-16')
rt = t * m('23.06055')
states = list(product(range(3), [0,1], [-1,1], [0,1]))
N = len(states)
def avg(ws,f,inds):
    return sum(ws[i]*f[i] for i in inds) / sum(ws[i] for i in inds)
def listing(*x):
    print(' '.join(a if isinstance(a,str) else mp.nstr(a,10) for a in x))
def run(odds, lam, amp, verbose=False):
    def base(l,h,w,z):
        return w*(m('.15')*l-m('.50')*h)+z*(-log(9)+m('1.1')*h-m('.30')*w)
    d, dg, H = [], [], []
    for l,h,w,z in states:
        norm = sum(ex(base(l,0,v,y)) for v,y in product([-1,1],[0,1]))
        b = m(['0','1.1','8.2'][l])/rt
        d.append(ex(b+h*(log(odds)+m('.45')*l)+base(l,h,w,z))/norm)
        dg.append(t*(m('.6')*z-(m('.8')+m('.35')*l)*h + m('.8')*w))
        H.append(m('0.00010')*ex(-m('.7')*m(['2.5','.9','0'][l])+amp*w-m('.3')*z))
    def marc(v,g):
        return 2*mp.pi*v*v / (hbar*sqrt(4*mp.pi*lam*t))*ex(-(lam+g)**2/(4*lam*t))
    a = [x*ex(-g/t) for x,g in zip(d,dg)]
    k = [marc(v,g) for v,g in zip(H,dg)]
    r = [marc(v,-g) for v,g in zip(H,dg)]
    Q = mp.matrix(2*N)
    for c,u in enumerate([d,a]):
        for i,x in enumerate(states):
            for j,y in enumerate(states):
                diff = [b for b in range(4) if x[b]!=y[b]]
                if len(diff)!=1 or abs(x[0]-y[0])>1: continue
                freq = [m('1e12')*ex(-m('3.7' if min(x[0],y[0])==0 else '1.5')/rt),
                        m('1e8'),m('1e11'),m('1e9')][diff[0]]
                Q[c*N+i,c*N+j]=freq*min(1,u[j]/u[i])
            Q[c*N+i,(1-c)*N+i]=[k,r][c][i]
            Q[c*N+i,c*N+i]=-sum(Q[c*N+i,:])
    rho = d+a
    assert all(abs(sum(Q[i,:]))<m('1e-38') for i in range(2*N))
    for i,j in product(range(2*N),repeat=2):
        assert mp.almosteq(rho[i]*Q[i,j],rho[j]*Q[j,i],rel_eps=m('1e-44'))
    S = -Q[:N,:N]
    F = S**-1
    assert mp.norm(S*F-mp.eye(N))<m('1e-37')
    occ = (mp.matrix(d).T*F)/sum(d)
    assert min(occ)>0 and abs(sum(occ[i]*k[i] for i in range(N))-1)<m('1e-37')
    out = []
    for name,L in [('O',[0]),('M',[1]),('T',[2]),('I',[1,2])]:
        J = [i for i,x in enumerate(states) if x[0] in L]
        flux = sum(occ[i]*k[i] for i in J)
        rate = flux/sum(occ[i] for i in J)
        eq = avg(d,k,J)
        split = avg(d,[marc(m('.0001')*ex(-m('.7')*m(['2.5','.9','0'][l])),0)
                       for l,h,w,z in states],J)
        mean = avg(d,[marc(avg(d,H,[j for j,s in enumerate(states) if s[0]==l]),
                           avg(d,dg,[j for j,s in enumerate(states) if s[0]==l]))
                       for l,h,w,z in states],J)
        if verbose:
            listing(name,avg(d,[x[1] for x in states],J),rate,eq,split,rate/split,
                    mean,rate/mean,flux)
        out.append(rate)
    if verbose:
        listing('mean first passage seconds',sum(occ))
    return out
for o in [m('.1'),m('1')]:
    print('buffer odds',o)
    print('class deprot rate initial split ratio mean-field ratio branch')
    run(o,m('1.9'),m('.35'),True)
print('sensitivity: lambda amp O_low O_high I_low I_high')
for lam,amp in product(map(m,('1.8','1.9','2.0')),map(m,('0','.35','.7'))):
    lo,hi=[run(o,lam,amp) for o in [m('.1'),m('1')]]
    listing(lam,amp,lo[0],hi[0],lo[3],hi[3])
