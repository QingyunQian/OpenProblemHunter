from beam import *
n0=56
pts=points(6,11,1)
v=np.load("s56_0.npz")['v']
K=kernel(n0,pts,2)
phase=np.angle(K@v)
p=np.load("s56_0.npz")['p']
print('weights',[(s.tolist(),round(d,5)) for s,d in zip(pts,p) if d>1e-6],flush=True)
for n in [96,128,160,192]:
    m=n*n//4
    K=kernel(n,pts,2)
    val=(p*np.exp(-1j*phase)@K).real
    v,p,val=solve_smooth(K,m,top(val,m),loops=8,tau=.035)
    phase=np.angle(K@v)
    print(n,'mins',min(abs(K@v))**2,min(abs(K@top(val,m)))**2,min(abs(K@np.clip(.5+(val-np.partition(val,-m)[-m])/.003,0,1)))**2,flush=True)
    print('weights',[(s.tolist(),round(d,5)) for s,d in zip(pts,p) if d>1e-6],flush=True)
    np.savez(f'seed{n}.npz',v=v,p=p,val=val,phase=phase,pts=pts)
