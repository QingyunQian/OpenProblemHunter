import sensitivity as s
from concurrent.futures import ProcessPoolExecutor
def work(job):
    q,r,e=job
    s.stripes=q
    s.dt=.005
    s.d_s=4.
    s.nx,s.ny,s.lx,s.ly,s.dx,s.dy,s.X,s.Y,s.kx,s.ky=s.make_grid(q,4.,r)
    m=s.make_model(e)
    s.gs_map={e:(m,s.solve_1d_unit_cell(m,ny_cell=r))}
    return q,r,e,s.run_obs(e,'perp(y)',.5)
if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        for row in pool.map(work,[(q,r,e) for q in (6,8) for r in (16,20) for e in (1.65,1.66)]):print(row,flush=True)
