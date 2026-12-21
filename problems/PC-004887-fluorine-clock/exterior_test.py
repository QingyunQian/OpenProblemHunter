"""Ten moving sites with all 16 frozen exterior configurations of cluster A."""
from bath import np, conditional, bonds, cluster, report, binning, eigh, exact
from itertools import product

def profile(axis, coupled, step):
    r=cluster(14)
    n=10
    assert np.array_equal(r[:n],cluster(n))
    A=conditional(r,axis)
    D=bonds(r,axis)
    B=D[:n,:n]
    a=A[1]-A[0]
    y=np.zeros(2*int(20000/step)+1)
    bits=np.arange(2**n)
    total=np.zeros(2)
    for k in range(n+1):
        states=bits[np.bitwise_count(bits)==k]
        z=((states[:,None]>>np.arange(n))&1)-.5
        H=np.diag(.5*np.sum((z@B)*z,axis=1))
        for i in range(n):
            for j in range(i):
                u=np.flatnonzero(z[:,i]>z[:,j])
                w=np.searchsorted(states,states[u]^(1<<i)^(1<<j))
                H[u,w]=H[w,u]=-B[i,j]/4
        for e in product((-.5,.5),repeat=4):
            field=(D[:n,n:]@e)*coupled
            levels=[]
            for Aj in A:
                diag=z@(Aj[:n]+field)+Aj[n:]@e
                levels.append(eigh(H+np.diag(diag),driver='evd'))
            (g,U),(f,V)=levels
            w=((V.T@U)**2/2**14).ravel()
            x=(f[:,None]-g).ravel()
            total+=w.sum(),w@(x*x)
            y+=binning(x,w,step)
    assert abs(total[0]-1)<1e-10 and abs(total[1]/(a@a/4)-1)<1e-10
    assert y.sum()>.999
    return report(y,step)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    for axis in (1,0):
        out=[]
        for coupled in (False,True):
            coarse=profile(axis,coupled,.25)
            fine=profile(axis,coupled,.125)
            assert abs(coarse[9]-fine[9])<.05
            assert max(abs(coarse[1:7]-fine[1:7]))<3e-6
            out.append(fine)
            print('axis',axis,'coupled',coupled,'C',fine[1:7],'FWHM',fine[9])
        print('delta',out[1][3]-out[0][3],out[1][9]-out[0][9])
