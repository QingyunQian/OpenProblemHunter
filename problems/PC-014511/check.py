import numpy as np
G=4/3
def obs(t,r,k,s,n,d):
    x=t/r
    return [x,x/d,k*k*r*min(1,r*(G/k)**.5),x*s**.5/n,x,s*s*r*r]
for r,k,p in [(.08,.32,8/3),(.32,.11,1)]:
    n=1.;s=.1;l=1.02
    assert l*l*s<=k*l**p
    assert n*r/(2*np.pi*np.sqrt(s/G))<.3
    a=obs(100,r,k,s,n,.24)
    b=obs(100/l**2,r/l**2,k*l**p,s*l*l,n*l,.24)
    assert np.allclose(a,b,rtol=1e-12,atol=0)
    M=np.array([[1,-1,0,0,0,0],[1,-1,0,0,0,-1],
        [0,2,1.5,0,0,0] if p>1 else [0,1,2,0,0,0],
        [1,-1,0,.5,-1,0],[1,-1,0,0,0,0],[0,2,0,2,0,0]])
    print("K exponent",p,"rank",np.linalg.matrix_rank(M),"ranks omitting one row",[int(np.linalg.matrix_rank(np.delete(M,j,0))) for j in range(6)])
