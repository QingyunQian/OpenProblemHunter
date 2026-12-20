"""Run next to the pinned verify_all.py with BLAS threads limited to one."""
from pathlib import Path
import math,time,ast,textwrap,concurrent.futures
import numpy as np
from scipy.special import erfcx
from scipy.optimize import brentq,minimize
src=Path('verify_all.py').read_text()
def chunk(a,b):return src[src.index(a):src.index(b,src.index(a))]
# Only load the numerical routines used below. Symbolic suite is not invoked.
exec(chunk("def q5_real","def suite_1_symbolic"))
obs=textwrap.dedent(chunk("    def run_obs","        n_pos = sum(1 for v in vl"))+"    return len(vl)\n"
obs=obs.replace('gs["psi1d"], 6','gs["psi1d"], stripes')
exec(obs)
def work(job):
    global stripes,gs_map,nx,ny,lx,ly,dx,dy,X,Y,kx,ky,dt,d_s
    stripes,res,e=job
    dt=.005;d_s=4.
    nx,ny,lx,ly,dx,dy,X,Y,kx,ky=make_grid(stripes,4.,res)
    m=make_model(e);g=solve_1d_unit_cell(m,ny_cell=res)
    gs_map={e:(m,g)}
    KX,KY,k2,vk=make_kernel_2d(m,kx,ky)
    start=np.broadcast_to(np.tile(g["psi1d"],stripes),(nx,ny)).astype(complex).copy()
    def pair(v,relax,T,gamma,step,Qy=0.):
        psi=prepare_pinned_vortices(start.copy(),m,k2,vk,X,Y,lx,ly,g["mu"],v,relax_steps=relax)
        t,_=evolve_egpe(psi,m,k2,vk,g["mu"],dx,dy,dt,round(T/dt),gamma_d=gamma,sample_every=step,Qy=Qy,KX=KX,KY=KY)
        assert len(t[0][1])==2
        return t
    def event(t):
        return t[-1][0] if len(t[-1][1])==0 else '>'+str(t[-1][0])
    s=pair([(9.25,10.,1),(14.75,10.,-1)],130,10,0.,25)
    # Both vortices at troughs, half a periodic box apart. Even stripe count.
    a=pair([(lx/2,6.,1),(lx/2,6.+ly/2,-1)],120,10,.1,100,.25)
    assert all(len(v)==2 for _,v in a)
    xy=np.array([next(q[:2] for q in v if q[2]==1) for _,v in a])
    xy=np.unwrap(xy,period=lx,axis=0)
    vx,vy=(xy[-1]-xy[len(a)//3])/(a[-1][0]-a[len(a)//3][0])
    count=run_obs(e,'perp(y)',.5)
    ridge=pair([(12.,10.,1),(12.,14.,-1)],130,42,.09,100)
    row=[stripes,res,e,float(g['contrast']),event(s),float(vx),float(vy),float(abs(vx/vy)),count,event(ridge)]
    print(time.strftime('%FT%T%z'),row,flush=True)
    return row
if __name__=='__main__':
    jobs=[(s,r,e) for s,r in [(6,16),(6,20),(8,16),(8,20)] for e in (1.55,1.68)]
    print(time.strftime('%FT%T%z'),jobs,flush=True)
    with concurrent.futures.ProcessPoolExecutor(4) as p:
        rows=list(p.map(work,jobs))
    for a,b in zip(rows[::2],rows[1::2]):
        print('stripes,grid,channeling ratio,proliferation ratio,tau ratio',a[:2],b[7]/a[7],b[8]/a[8] if a[8] else 'undefined',a[4]/b[4] if isinstance(a[4],float) and isinstance(b[4],float) else (a[4],b[4]))

