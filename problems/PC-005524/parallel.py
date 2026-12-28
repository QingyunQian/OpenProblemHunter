# SPDX-License-Identifier: Apache-2.0
"""One variable bar in parallel with an auxiliary loaded spring.
A fixed point is only a proposal. All bounds are certified by rational tests."""
from fractions import Fraction as Q
from time import process_time
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    from verify import inverse_shoot, B, feasible

beta = Q(29,40)


def mean(w):
    return sum(Q(B,a) for a in w)/len(w)


def value(t):
    return (2*t/(1+t))**2


def fit(n, cap):
    l, h = 0., 20.
    for step in range(62):
        mid = (l+h)/2
        if inverse_shoot(n, B/cap, mid) is None:
            l = mid
        else:
            h = mid
    return inverse_shoot(n, B/cap, h)


def solve(n, joint):
    start = process_time()
    if joint:
        low, high = 1., 4.
        for _ in range(32):
            mid = (low+high)/2
            w, y = fit(n, mid)
            t = sum(B/a for a in w)/n
            if mid > float(beta)*(1+t):
                high = mid
            else:
                low = mid
        w, y = fit(n, low)
    else:
        w, y = fit(n, 4.)
    proposal = process_time()
    for pad in (0,1,2,4,8,16,32,64,128,256):
        v=[a+(pad*(B-a)+B-1)//B for a in w]
        if feasible(v, B//4, True):
            witness = mean(v)
            if not joint or Q(B,min(v)) <= beta*(1+witness):
                break
    else:
        raise ValueError("no witness")
    verified = process_time()
    const = slope = 0
    t = 0
    for a,z in zip(reversed(w),reversed(y)):
        t += z
        s = Q(B,a)
        b = 3*n*n*Q(z*z,B**4)
        c = 1-Q(t*t,B**4)
        derivative = c+b/(4*s+1)**2
        intercept = c*s+b*s/(4*s+1)-derivative*s
        if derivative>0:
            if joint:
                intercept += beta*derivative
                v = beta*derivative
                slope += -((-v.numerator*B**2)//v.denominator)
            else:
                intercept += 4*derivative
        else:
            intercept += derivative
        const += -((-intercept.numerator*B**2)//intercept.denominator)
    assert slope < n*B**2
    upper = Q(const, n*B**2-slope)
    assert upper>=witness
    gap = value(upper)/value(witness)-1
    assert gap < Q(1,10**6)
    end = process_time()
    print(n,"joint" if joint else "frequency", "L U gap", *(f"{float(x):.12g}" for x in
             (value(witness), value(upper), gap)), "ms proposal primal bound",
          *(f"{1000*x:.4g}" for x in (proposal-start, verified-proposal, end-verified)),flush=True)
    return value(witness), value(upper)


if __name__ == "__main__":
    for n in (8,32,128,512):
        f = solve(n,False)
        j = solve(n,True)
        assert j[1] < min(f[0], (2*beta)**2)
        print(n,"stress only",float((2*beta)**2),"exact from the summed inequalities")
