"""Time-step and censoring check for the same-trough initial pair."""
import sensitivity as s
from concurrent.futures import ProcessPoolExecutor
import time
def work(job):
    q,r,dt,e=job
    n,_,lx,ly,dx,dy,X,Y,kx,ky=s.make_grid(q,4.,r)
    m=s.make_model(e)
    g=s.solve_1d_unit_cell(m,ny_cell=r)
    _,_,k2,vk=s.make_kernel_2d(m,kx,ky)
    u=s.np.broadcast_to(s.np.tile(g['psi1d'],q),(n,n)).astype(complex).copy()
    psi=s.prepare_pinned_vortices(u,m,k2,vk,X,Y,lx,ly,g['mu'],[(9.25,10.,1),(14.75,10.,-1)],relax_steps=130)
    t,_=s.evolve_egpe(psi,m,k2,vk,g['mu'],dx,dy,dt,round(30/dt),gamma_d=0.,sample_every=round(.025/dt))
    assert len(t[0][1])==2
    print(time.strftime('%FT%T%z'),q,r,dt,e,'last_time',t[-1][0],'last_count',len(t[-1][1]),'max_count',max(len(v) for _,v in t),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(work,[(q,r,dt,e) for q,r,dt in [(6,16,.005),(8,16,.005),(8,20,.005),(8,16,.0025),(10,16,.005)] for e in [1.55,1.68]]))
