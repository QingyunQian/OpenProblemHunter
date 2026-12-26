"""Mode phase sorting, preparation and stabilizers, and all inequivalent cuts.
Python 3, standard library. Label arithmetic modulo d also for d=4.
"""
from cmath import exp, pi
from itertools import product
from math import sqrt

def check(d):
    w = exp(2j*pi/d)
    J = 1+3*d
    worst = 0.
    for b,c in product(range(d),repeat=2):
        # Split in arms, apply cyclic delay eigenvalues, recombine and sort shapes.
        for out_b,out_c in product(range(d),repeat=2):
            val = sum(w**(s*c+J*b*k-out_b*k-s*out_c)
                      for k,s in product(range(d),repeat=2))/d**2
            worst = max(worst,abs(val-int((b,c)==(out_b,out_c))))
    if worst>1e-10:
        raise ValueError("sorter")
    # Start with three correlated pairs. Evaluate the three Fourier layers
    # and then the two local masks in the physical ordering of the paper.
    state = {}
    for a,b,c in product(range(d),repeat=3):
        for i,j,k in product(range(d),repeat=3):
            v = (a,i,b,j,c,k)
            state[v] = d**(-1.5)*(w**(a*i)/sqrt(d))*(w**(b*j)/sqrt(d))*(w**(c*k)/sqrt(d))*w**(i*b+j*c)
    if abs(sum(abs(z)**2 for z in state.values())-1)>1e-10:
        raise ValueError("normalization")
    for v,z in state.items():
        for i in range(6):
            other = list(v)
            other[i] = (v[i]+1)%d
            power = (v[i-1] if i else 0)+(v[i+1] if i<5 else 0)
            if abs(z*w**power-state[tuple(other)])>1e-11:
                raise ValueError("stabilizer")
    sizes = []
    for mask in range(1,63,2):
        left = [i for i in range(6) if mask>>i&1]
        right = [i for i in range(6) if not (mask>>i&1)]
        image = {tuple(sum(x[t] for t,j in enumerate(left) if abs(i-j)==1)%d for i in right)
                 for x in product(range(d), repeat=len(left))}
        sizes.append(len(image))
    if min(sizes)!=d or max(sizes)!=d**3 or len(sizes)!=31:
        raise ValueError("cross maps")
    # Negative control: omit the mask between vertices 2 and 3.
    overlap = sum(abs(z)**2*w**(-v[1]*v[2]) for v,z in state.items())
    if abs(abs(overlap)**2-1/d**2)>1e-10:
        raise ValueError("missing edge control")
    print("d=%d sorted=yes amplitudes=%d stabilizers=6 cuts=%d min=%d max=%d missing_edge_F=%.9f" %
          (d,len(state),len(sizes),min(sizes),max(sizes),abs(overlap)**2))

if __name__=="__main__":
    for d in (2,3,4,5):
        check(d)
