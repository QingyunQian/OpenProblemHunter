# Independent disorder stream, fixed energy windows rather than index windows.
from sample import *
from itertools import product
def signstat(Y):
    Y2=Y*Y
    b=2*(Y2.sum(1)**2).sum()-(Y2**2).sum()
    return ((Y@Y)**2).sum()-b,b
def direct_test():
    m=np.triu(np.random.default_rng(7).normal(size=(4,4)),1)
    y=m+m.T
    values=[]
    for v in product([1,-1],repeat=6):
        r=m.copy();r[np.triu_indices(4,1)]*=v
        values.append(signstat(r+r.T)[0])
    assert abs(np.mean(values))<1.e-10
    assert abs(np.var(values)-8*signstat(y*y)[0])<1.e-10
def save(seed):
    n=12
    sz,c,X,Y=model(n)
    r=np.random.default_rng(seed)
    h=r.uniform(-.6,.6,n)
    H=X+sp.diags(sz@h)
    D=len(sz)
    E,Q=np.linalg.eigh(H.toarray())
    de=(E[3*D//5]-E[2*D//5])/(3*D//5-2*D//5)
    ids=np.arange(D//4,3*D//4)
    V=Q[:,ids]
    e=E[ids]
    B=V.T@((Y+sp.diags(sz@(c*h)))@V)
    np.fill_diagonal(B,0)
    window=(e-e.min())/(8*de)
    z=np.floor(window)
    data=np.zeros((2,3))
    alt=np.zeros(21)
    for k in np.unique(z):
        i=np.flatnonzero(z==k)
        a=B[np.ix_(i,i)]
        f=(e[i,None]-e[i][None,:])/de
        # positive resonance-suppressing polynomial with scale 3 spacings
        u=.1+.9*(1-(f/3)**2)**2
        assert np.max(abs(a*u/u-a))<1.e-12
        # fixed positive Lorentzian envelope for reweighting
        for j,w in enumerate([a,a*np.sqrt(1+(f/13.)**2)]):
            x,b=signstat(w)
            var=8*signstat(w*w)[0]
            data[j]+=np.array([x,b,var])
    # independent exact generalized-mode audit at physical time 32*pi/16
    w=sz@c
    out=[]
    t=2*np.pi
    for M in [B,V.T@(V*w[:,None])]:
        M=M.copy();np.fill_diagonal(M,0)
        phase=(e[:,None]-e[None,:])*t
        out.append(abs(((M*M)*(np.cos(phase)-np.cos(t*.0005*np.rint(phase/(t*.0005))))).sum())/(M*M).sum())
    return data,out
def summarize():
    direct_test()
    data=np.load('witness.npz')
    v=data['parts'].sum(0)
    for x,b,var in v:
        print('signed fraction %.6f, conditional z %.5f, two-test Chebyshev upper %.6f'%(x/b,x/np.sqrt(var),2*var/(x*x)))
    print('largest paired relaxation quadrature difference %.8f'%data['errors'].max())
if __name__=='__main__':
    if not Path('witness.npz').exists():
        with Pool(4) as pool:
            a,b=zip(*pool.map(save,range(890300,890400)))
        np.savez('witness.npz',parts=a,errors=b)
    summarize()
