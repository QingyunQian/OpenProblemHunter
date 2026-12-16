from refine import *
for n in [216,220,224,240,256]:
    d=np.load("seed192.npz")
    phase,p,pts=d['phase'],d['p'],d['pts']
    K=kernel(n,pts,2)
    val=(p*np.exp(-1j*phase)@K).real
    m=n*n//4
    v,p,val=solve_smooth(K,m,top(val,m),loops=7,tau=.035)
    np.savez(f'seed{n}.npz',v=v,p=p,val=val,phase=np.angle(K@v),pts=pts)
    print(n,'seed',min(abs(K@v))**2,flush=True)
    del K
    import subprocess
    subprocess.run([sys.executable,"-u","fine.py",str(n)],check=True)
    data=json.load(open(f'a{n}.json'))['rectangles']
    rows=[(x,y) for x,_,y,_ in data if x>=0 and y>=0]
    x,y=len(set(i for i,j in rows)),len(set(j for i,j in rows))
    print(n,'shape',x,y,9*x*y,'bytes',Path(f'a{n}.json').stat().st_size,flush=True)
