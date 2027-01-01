import itertools as it
import numpy as np
for n in range(2,10):
    for k in range(n+1):
        states=[set(s) for s in it.combinations(range(n),k)]
        idx={tuple(sorted(s)):i for i,s in enumerate(states)}
        M=np.zeros((len(states),len(states)))
        for j,S in enumerate(states):
            M[j,j]+=8*k
            for q in range(n-1):
                edge={q,q+1}
                if len(edge&S)==1:
                    M[j,j]-=2
                    M[j,idx[tuple(sorted(S^edge))]]=-2
        F=M.copy()
        for j,S in enumerate(states):
            F[j,j]-=4*sum(q in S and q+1 in S for q in range(n-1))
        bound=sum(4-4*np.cos(j*np.pi/(n+1)) for j in range(1,k+1))
        assert np.linalg.eigvalsh(F)[0]>=bound-1e-10
        assert np.linalg.eigvalsh(M)[0]>=np.linalg.eigvalsh(F)[0]-1e-10
    print(n,'all sectors passed')
