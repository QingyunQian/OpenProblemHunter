"""Direct contractions in the original unsorted graph basis. Python 3, standard library."""
from cmath import exp, pi
from math import sqrt

def check(d, with_control):
    w = exp(2j*pi/d)
    F = [[w**(j*k)/sqrt(d) for k in range(d)] for j in range(d)]
    E = [1]*(d-1)+[-1]
    D = [1]*d if d==3 else [exp(.13j*j*j) for j in range(d)]
    # rows of ideal E-teleported map, columns arbitrary input
    target = [[sum(F[o][k]*E[k]*F[k][j]*D[j] for k in range(d))
               for j in range(d)] for o in range(d)]
    minfid, avg, worst = 1., 0., 0.
    for m in range(d):
        for n in range(d):
            # plus plus, graph j-k-o, the two measurement bras
            K = [[sum(w**(j*k+k*o)/d * F[m][j]*D[j]*F[n][k]*E[(k+m*with_control)%d]
                      for k in range(d)) for j in range(d)] for o in range(d)]
            for i in range(d):
                for j in range(d):
                    z = sum(row[i].conjugate()*row[j] for row in K)
                    worst = max(worst, abs(z-(i==j)/d**2))
            C = [[d*w**(m*o)*K[(o-n)%d][j] for j in range(d)] for o in range(d)]
            fidelity = abs(sum(C[o][j]*target[o][j].conjugate()
                               for o in range(d) for j in range(d))/d)**2
            expected = 1 if with_control or not m else (1-4/d)**2
            if abs(fidelity-expected)>1e-10:
                raise ValueError((d,m,n,fidelity))
            avg += fidelity/d**2
            minfid = min(minfid,fidelity)
    if worst>1e-11:
        raise ValueError("a branch is biased")
    print("d=%d controlled=%s outcomes=%d uniform=yes F_min=%.9f F_avg=%.9f" %
          (d,with_control,d*d,minfid,avg))

if __name__ == "__main__":
    for d in (3,4,5,7):
        for flag in (True,False):
            check(d,flag)
