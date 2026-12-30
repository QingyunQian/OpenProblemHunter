"""Record-projector tests. Python 3 and NumPy."""
import numpy as np
from fractions import Fraction as F

for n in [1,8,64]:
    for rho in [0.,1/4,1.]:
        # Columns are normalized record states with one common component.
        V=np.vstack([np.full(n,np.sqrt(rho)),np.sqrt(1-rho)*np.eye(n)])
        b=np.ones(n)
        G=V.T@V
        T=V@np.linalg.pinv(G)@V.T
        assert np.linalg.norm(T@T-T)<1e-11
        y=np.linalg.lstsq(V.T,b,rcond=None)[0]
        val=b@np.linalg.pinv(G)@b
        assert abs(val-n/(1+(n-1)*rho))<1e-10
        assert abs(y@y-val)<1e-10
        print("labels, overlap, rank, joined weight",n,rho,np.linalg.matrix_rank(G),round(val,9))

for n in [4,16,64]:
    for mode in ['fast','slow']:
        probs=[F(1,2**j) for j in range(1,n+1)]
        v=[F(1) if mode=='fast' else p for p in probs]
        amp2=[p/s for p,s in zip(probs,v)]
        norm=sum(amp2)
        source=sum(s*s*q for s,q in zip(v,amp2))
        current=sum(s*q for s,q in zip(v,amp2))
        assert current==1-F(1,2**n)
        assert norm==(current if mode=='fast' else n)
        assert source<=1
        print("channels, speed, current, projected norm squared",n,mode,float(current),float(norm))

# Lie-algebra argument in the defining (nonunitary) representations.
for d in [2,3]:
    def boost(i):
        x=np.zeros((d+1,d+1),int)
        x[0,i]=x[i,0]=1
        return x
    def br(a,b):
        return a@b-b@a
    for i in range(1,d+1):
        for j in range(1,d+1):
            if i==j:continue
            K,L=boost(i),boost(j)
            J=br(K,L)
            assert np.array_equal(br(K,J),L)
            for s in [1,-1]:
                assert np.array_equal(br(K,L+s*J),s*(L+s*J))
    print("boost eigenvectors checked for hyperbolic dimension",d)
print("PASS")

for j in range(1,9):
    e=2.**(-j)
    g=np.sqrt(1-e*e)
    M=np.array([[1.,g],[g,1.]])
    for delta in (e,e*e):
        b=np.array([1.,g+delta])
        assert abs(b@np.linalg.solve(M,b)-1-(delta/e)**2)<1.e-8
print('Gram increments verified for both residual rates')
