# Test that the constant and quadratic slice rows are the invariant span
# for total-spin square. Work directly in the divided coordinates.
from itertools import combinations_with_replacement
from fractions import Fraction
for F in range(3,31):
    for u in combinations_with_replacement(range(F+1),3):
        m=sum(u)
        # Jminus Jplus on the weight space. Its constant eigenvalue
        # is m*(3F-m+1), the second eigenvalue is lower by 2*(3F-1).
        W=sum(t*t for t in u)
        mass=energy=0
        for i in range(3):
            for j in range(3):
                v=list(u)
                v[i]-=1
                factor=u[i]*(F-v[j])
                v[j]+=1
                mass+=factor
                energy+=factor*sum(t*t for t in v)
        assert mass==m*(3*F-m+1)
        mean=m+Fraction((F-1)*m*(m-1),3*F-1)
        assert energy==mass*W-2*(3*F-1)*(W-mean)
print('Spin-square action through flux 30 passed')
