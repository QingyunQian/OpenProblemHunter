from pathlib import Path
import math
import sys
import hashlib
import subprocess
import tempfile

# Obtain Fig. 6 as a one-bit image. No part of the image is redistributed.
def extract(pdf):
    with tempfile.TemporaryDirectory() as d:
        stem = Path(d)/"fig"
        subprocess.run(["pdfimages", "-f", "4", "-l", "4", str(pdf), str(stem)],
                       check=True)
        data = (Path(d)/"fig-001.pbm").read_bytes()
    assert data.startswith(b'P4\n1200 961\n')
    pixels = data.split(b'\n',2)[-1]
    assert len(pixels) == 150*961
    # PBM stencil can be inverted. Use the color opposite the empty interior.
    def is_set(x,y):
        return (pixels[y*150+x//8] >> (7-x%8)) & 1
    base = is_set(1000,209)
    values = []
    for left,right,top,bottom in windows:
        yy = [y for y in range(top,bottom+1) for x in range(left,right+1)
              if is_set(x,y) != base]
        values.append((min(yy), max(yy)))
    print('observed ranges',values)
    return values

windows = [(838,886,30,352),(998,1046,30,352),(804,853,530,849)]
if len(sys.argv)>1:
    print('pdf',hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())
    assert extract(sys.argv[1]) == [(189,317),(56,77),(693,733)]

def entropy(p):
    if p == 1 or p == 0:
        return 0
    return -p*math.log2(p) - (1-p)*math.log2(1-p)


def Phi(x):
    return 0.5*math.erfc(-x/math.sqrt(2))


print("digitized ranges, two-pixel allowance and distance from one")
intervals = []
for (lo,hi),zero,scale in [((189,317),91,66.5),((56,77),91,66.5),((693,733),689,166.5)]:
    a,b = 10**((zero-hi-2)/scale),10**((zero-lo+2)/scale)
    intervals.append((a,b))
    print(f"{a:.6g} {b:.6g} {max(a-1,1-b,0):.6g}")
assert intervals[0][1] < .04 and intervals[1][0] > 1.5
assert intervals[2][1] < .98
print("contrast, conservative display cutoffs",1.5/.04)
mean = 70/500
for cap in [.5,.6,.7,1]:
    print(f"peak {500*cap:.0f}/s, duty {mean/cap:.7f}, "
          f"supremum {500*(entropy(mean)-mean*entropy(cap)/cap):.7f} bit/s")

# Illustrate the increasingly fine two-level codes on standard normal X.
# E is exact up to a Gaussian-tail truncation at 9 standard deviations.
cap = .6
def mass(a,b,f,w):
    return sum(Phi(min(b,(n+w)/f))-Phi(max(a,n/f))
               for n in range(-9*f,9*f) if max(a,n/f)<min(b,(n+w)/f))


for tau in [2,10]:
    d = [1+math.pi**(-j) for j in range(1,66)]
    weights = [2.**(-j) for j in range(1,66)]
    scale = sum(v/t for v,t in zip(weights,d))/tau
    assert abs(sum(v/(scale*t) for v,t in zip(weights,d))-tau) < 1e-12
    # For a 25-bin rectangular average the first normalized coefficient
    # times the innovation in s gives a lower bound on the innovation in X.
    r = [sum(v*math.exp(-2*i*scale*t) for v,t in zip(weights,d))
         for i in range(25)]
    var = sum(r[abs(i-j)] for i in range(25) for j in range(25))
    v0 = (1-math.exp(-4*scale))/var
    for f in [1,4,16,64]:
        a,b = 0.,1.
        for _ in range(52):
            w = (a+b)/2
            if cap*mass(-9,9,f,w) < mean:
                a=w
            else:
                b=w
        m = cap*mass(-9,9,f,w)
        assert abs(m-mean)<1.e-12
        probs = [cap*mass(l,u,f,w)/(Phi(u)-Phi(l))/mean
                 for l,u in [(-1.5,-.8),(.8,1.5)]]
        # Error in output probability using the first geometric upper bound.
        z = max(1.e-200, math.exp(-2*math.pi**2*f*f*v0))
        delta = 4*cap*z/(1-z)
        gap = min(500.,500*delta*math.log2(math.e/delta)) if delta < .5 else 500
        print(f"tau={tau} ms f={f} w={w:.7f} relative projection means "
              f"{probs[0]:.6f} {probs[1]:.6f} analytic gap estimate {gap:.5g} bit/s")
        if f == 64:
            assert max(abs(t-1) for t in probs)<.045 and delta<1.e-8
print("checks passed")

# Independent two-level channel. Test covariance lower bound on admissible pairs.
q,b=.14,.6
def h2(x):return -x*math.log2(x)-(1-x)*math.log2(1-x)
print('independent threshold bit/s',(h2(q)-q*h2(b)/b)/.002)
for j in range(-19,121):
    d=j/1000
    prod=[q*q,q*(1-q),q*(1-q),(1-q)**2]
    joint=[x+y for x,y in zip(prod,[d,-d,-d,d])]
    assert min(joint)>0
    I=sum(x*math.log2(x/y) for x,y in zip(joint,prod))
    assert I+1.e-12>=8*d*d/math.log(2)
print('pair inequality: 140 tests')
