"""Reproduce the axial sensitivity check and matched protocol. Run from this folder."""
import sensitivity as s
import math, csv
import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcx

def stability(e):
    m = s.make_model(e)
    n, g, h = m['bar_n'], m['g_eff'], m['g_lhy']
    def derivative(w):
        return (w-w**-3)/2 - n*g/(2*w*w) - 0.6*h*(n/w)**1.5/w
    def curvature(w):
        k = math.pi/2
        q = k*w/math.sqrt(2)
        v = (g-3*m['g_dd']*math.cos(m['alpha'])**2*math.sqrt(math.pi)*q*erfcx(q))/w
        return k*k/2+2*n*v+3*h*(n/w)**1.5
    w = brentq(derivative,0.5,5.0)
    print('epsilon, relaxed width, fixed and relaxed brackets',e,w,curvature(1),curvature(w),flush=True)
    if e==1.55:
        assert curvature(w)<0<curvature(1)

def experiment(stripes, resolution, e, axis, report):
    n,_,lx,ly,dx,dy,X,Y,kx,ky=s.make_grid(stripes,4.,resolution)
    m=s.make_model(e)
    g=s.solve_1d_unit_cell(m,ny_cell=resolution)
    _,_,k2,v=s.make_kernel_2d(m,kx,ky)
    u=np.broadcast_to(np.tile(g['psi1d'],stripes),(n,n)).astype(complex).copy()
    pair=[(12.,10.,1),(12.,14.,-1)] if axis=='y' else [(10.,10.,1),(14.,10.,-1)]
    psi=s.prepare_pinned_vortices(u,m,k2,v,X,Y,lx,ly,g['mu'],pair,relax_steps=130)
    samples,_=s.evolve_egpe(psi,m,k2,v,g['mu'],dx,dy,.005,8400,gamma_d=.09,sample_every=20)
    assert sorted(int(a[2]) for a in samples[0][1])==[-1,1]
    for t,points in samples:
        assert sum(int(a[2]) for a in points)==0
        for x,y,sign in points:
            report.writerow([stripes,resolution,e,axis,round(t,3),float(x),float(y),int(sign)])
        if not points:
            report.writerow([stripes,resolution,e,axis,round(t,3),'','',0])
    print(stripes,resolution,e,axis,'first empty',samples[-1][0] if not samples[-1][1] else '>42','max count',max(len(p) for t,p in samples),flush=True)

if __name__=='__main__':
    for e in [1.55,1.65,1.68]:
        stability(e)
    with open('signed.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow('stripes resolution epsilon axis time x y winding'.split())
        for q,r in [(6,16),(8,16)]:
            for e in [1.55,1.68]:
                for axis in ['x','y']:
                    experiment(q,r,e,axis,writer)
                    out.flush()

