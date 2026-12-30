import verify_all as ev
for nr in [48,72,96,144]:
 nt=nr//2
 s=ev.PolarQ1EVSolver(Nr=nr,Nt=nt,R=80.,r_stretch=2.5,M=1.,exact_schw_bc=True)
 def fields(b):return b['nu'],b['B'],b['mu']
 seed=s.solve([dict(type='iso_poly',weight=1.,E0=.942,k=0.)],tol=1e-10,anderson_depth=3,n_gl_h=24)
 assert seed["converged"]
 def path(w,Ls,depth):
    init=fields(seed)
    for L in Ls:
        c=[dict(type='disk_gauss',weight=1.,E0=.942,k=1.5,L0=L)]
        if w:c.append(dict(type='iso_poly',weight=w,E0=.960,k=1.5))
        r=s.solve(c,init=init,maxiter=140,tol=1e-9,theta=1.,anderson_depth=depth,n_gl_h=24)
        if not r['converged']:
            print(nr,w,L,depth,'failed',r['reason'],flush=True)
            break
        d=r['diag']
        print(nr,w,L,depth,ev.is_regular(r,nt),*[round(t,8) for t in (d['comp_stats'][0]['aspect_rms'],d['grv2_corr'],d['M_flux'],d['invC'])],r['res_max'],flush=True)
        if not ev.is_regular(r,nt):break
        init=fields(r)
 path(0,[1.4778,1.45,1.43,1.425],3)
 path(0,[1.425,1.43,1.44,1.45,1.46,1.47,1.4778],6)
 path(1,[1.20,1.2012],3)
 path(1,[1.2012,1.20],6)
