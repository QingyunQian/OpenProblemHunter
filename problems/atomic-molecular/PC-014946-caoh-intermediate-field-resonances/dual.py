"""Exact dual certificate for entrance weighting on all three fields."""
from convergence import Q,fig,fields,Lvals,rows,vectors
from itertools import combinations
from math import sqrt
def optimize(r,L):
    a,b,c=(vectors(r,L,E) for E in fields)
    assert all(min(a[j],b[j],c[j])>0 for j in a)
    p={j:(a[j]*fig[65]/(b[j]*fig[35]),c[j]*fig[65]/(b[j]*fig[600])) for j in a}
    # Minimize max(x,z) over conv(p). Check a single vertex and every crossing x=z.
    cand=[(max(x,z),j,j,Q(1)) for j,(x,z) in p.items()]
    for j,k in combinations(p,2):
        x,z=p[j]; y,w=p[k]
        if (x-z)*(y-w)<0:
            v=(w-y)/(x-z+w-y)
            assert 0<v<1 and v*x+(1-v)*y==v*z+(1-v)*w
            cand.append((v*x+(1-v)*y,j,k,v))
    m,j,k,v=min(cand)
    x,z=[v*u+(1-v)*w for u,w in zip(p[j],p[k])]
    # Find a supporting positive functional at the candidate, and verify it on ALL inputs.
    lo,hi=Q(0),Q(1)
    for a0,c0 in p.values():
        if a0>c0: lo=max(lo,(m-c0)/(a0-c0))
        elif a0<c0: hi=min(hi,(m-c0)/(a0-c0))
        else: assert a0>=m
    assert lo<=hi and all(lo*u+(1-lo)*w>=m for u,w in p.values())
    print('L',L,'points',len(p),'m',float(m),'dual',float(lo),'support',j,k,'mass',float(v),'achieved x,z',float(x),float(z),'factor',sqrt(float(m)))
    if L==16:print('exact m, dual, primal mass',m,lo,v)
    assert min(x,z)>=1 and max(x,z)==m
    return m
if __name__=='__main__':
    r=rows('scan.txt')
    for L in Lvals:optimize(r,L)
    # Stress test even if one mixes channels obtained with different cutoffs.
    # Fix one rational functional across the whole pool.
    t=Q('0.89')
    best=None
    for L in Lvals:
        a,b,c=(vectors(r,L,E) for E in fields)
        for j in a:
            score=(t*a[j]/fig[35]+(1-t)*c[j]/fig[600])*fig[65]/b[j]
            best=min(best or (score,L,j),(score,L,j))
    print("pooled witness t=0.89, min score, L, channel",float(best[0]),best[1:])
    print("with 20% independent figure allowances, factor at least",sqrt(float(best[0]*Q(2,3))))
    assert best[0]>6
