"""Two-way error budget under the specified component model. SI except ps."""
from math import pi, sin, cos, exp, log, sqrt, asin
from random import Random
from cmath import exp as cis


def bell_check():
    # A, R1 form a pair, R2, B form another. Bin 0 is low and 1 high.
    delay = (0, 5000, 0, 5000)  # ns, no delay spools
    assert delay[1] == 5000 + delay[2]
    nominal = delay[1]+delay[3]-delay[0]-delay[2]
    assert nominal == 10000
    herald = delay[1]+1000+5000
    assert max(delay[0], 5000+delay[3]) < herald == 11000
    print("Zero optical storage. Nominal path %d ns, herald %d ns."%(nominal,herald))
    f = .04
    tau = (17.4, 9.2, 2.3, 21.8)  # arbitrary perturbation in ps
    v = {}
    for a in (0,1):
        for c in (0,1):
            b,d = 1-a,1-c
            if b == c:
                continue
            sign = 1 if (b,c)==(1,0) else -1
            phase = sum((bit-.5)*t for bit,t in zip((a,b,c,d),tau))
            v[a,d] = sign*cis(2j*pi*f*phase)/(2*sqrt(2))
    assert abs(sum(abs(z)**2 for z in v.values())-.25)<1e-12
    dt = tau[1]+tau[3]-tau[0]-tau[2]
    assert abs(-v[0,1]/v[1,0]-cis(2j*pi*f*dt))<1e-12
    print('Antisymmetric relay projection: probability 1/4. Phase and herald times verified.')


def envelope(f, B=.001):
    # f and B in inverse picoseconds. Autocorrelation of normalized cosine.
    s = abs(f)/(2*B)
    return ((1-s)*cos(pi*s)+sin(pi*s)/pi) if s<1 else 0.


def budget():
    N = 400000
    trials = 1e7
    q, a = .10, .6
    single = q*q*.25*a**4*10**(-.2*2/10)
    print("Spool-free rate factor over old 6.6 km model %.6f"%10**(.2*(6.6-2)/10))
    false = 2e-6+6e-6*q*q+15e-12
    eps = .01
    assert false/single < eps
    print('Clean success %.9g, spoilage / nominal success %.6f'%(
          single,false/single))
    print('Clean coincidences/s total %.4f, per mode %.4f, nominal seconds %.3f'%(
          single*trials, single*trials/4, 4*N/(trials*single)))
    rad = sqrt(4*log(24/.01)/N)
    print('Simultaneous sampling radius %.8f'%rad)
    errors = []
    for f in (.0001,.008,.040):
        damp = exp(-(2*pi*f*4)**2)
        contrast = envelope(f)**2 if f<.001 else .94*.5
        phase_slack = 5.10 if f<.001 else .20
        mu = (1-eps)*contrast*damp*cos(2*pi*f*phase_slack)
        bound = asin((eps+rad)/mu)/(2*pi*f)
        errors.append(bound)
        print('GHz %g min Fourier amplitude %.7f 99pct phase-time bound %.5f ps'%(
              1000*f,mu,bound))
    assert 3000+errors[0]+10<5000
    assert errors[0]+10+errors[1]<62.5
    assert errors[1]+errors[2]+1<12.5
    assert errors[2]+.30<1
    print('Unwrapping passes. Two-way total bound %.5f ps'%(errors[2]+.30))
    print('Calibrated clean Bell fidelity floor %.5f'%((1+.94)/2))
    return errors


if __name__ == '__main__':
    bell_check()
    budget()


def simulate():
    """Synthetic time tags sampled from the relayed coherent density.
    Uses low-rate errors, time smearing and a nonzero unknown path delay.
    """
    from math import tan
    from cmath import phase
    rng = Random(3993)
    B = .001
    def draw():
        while True:
            s = tan(pi*(rng.random()-.5))
            if abs(abs(s)-.5) < 1e-12:
                v = 1.
            else:
                v = cos(pi*s)/(pi*(.25-s*s))
            if rng.random()*12 <= pi*(1+s*s)*v*v:
                return s/(2*B)
    def direction(sigma):
        # No nominal delay or true offset enters the estimator or its lift.
        rel = 873.7 + sigma*1618.2
        # effective branch-dependent calibration offset, in ps
        rel += sigma*.08
        out = {}
        for f in (.008,.040):
            z,w = 0j,0j
            n = 400000
            for _ in range(n):
                if rng.random() < .009:
                    d = 55.3
                else:
                    while True:
                        dt = draw()-draw()
                        if 2*rng.random() < 1-.94*cos(2*pi*f*dt):
                            break
                    d = rel+dt+sigma*.09+rng.gauss(0,sqrt(2)*4)  # drift
                z -= cis(2*pi*1j*f*d)
                if f==.008:
                    w += cis(2*pi*1j*.0001*d)
            out[f] = z/n
            if f==.008:
                out[.0001] = w/n
        estimate = 0
        for f in (.0001,.008,.040):
            principal = phase(out[f])/(2*pi*f)
            estimate = principal + round(f*(estimate-principal))/f
            print('direction',sigma,'GHz',1000*f,'magnitude %.5f'%abs(out[f]),
                  'lifted delay ps %.5f'%estimate)
        return estimate
    inferred = .5*(direction(1)-direction(-1))
    print('Simulated offset ps %.5f error ps %.5f'%(inferred,inferred-1618.2))
    assert abs(inferred-1618.2)<1
    print('PASS synthetic test')


if __name__ == '__main__':
    simulate()
