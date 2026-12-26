"""Bar benchmark. Float proposals, exact integer/rational verification."""
from fractions import Fraction as Q
from math import sqrt
from time import process_time
from sys import argv

B = 10**8

def psd_strict(w):
    n = len(w)
    d = 3*n*n
    p, q = 0, 1
    for i, a in enumerate(w):
        b = w[i+1] if i+1 < n else 0
        p, q = q, (d*(a+b)-4*B-a)*q-(d*a)**2*p
        if q <= 0:
            return False
    return True

def feasible(w, lo, freq):
    return (min(w) >= lo and max(w) <= B and
            (not freq or psd_strict(w)))

def shoot(n, lo, F):
    t = 1/(3*n*n)
    y, w = [0.], []
    for i in range(n):
        r = y[-1]
        slope = (t*r+sqrt(1-t+t*r*r))/(1-t)
        a = min(1., max(lo/B, F/slope))
        w.append(round(a*B))
        y.append(r+F/a)
        F -= (4+a)*t*y[-1]
        if F <= 0:
            return None
    return w, [round(v*B) for v in y]

def certificate(n, lo):
    l, h = 0., 20.
    for step in range(62):
        mid = (l+h)/2
        if shoot(n, lo, mid) is None:
            l = mid
        else:
            h = mid
    w, y = shoot(n, lo, h)
    d = 3*n*n
    # Rank-one dual for min sum(theta), box already minimized.
    num = 0
    for u, v in zip(y,y[1:]):
        z = d*(B*B-(v-u)**2)+v*v
        num += 4*v*v*B + min(lo*z,B*z)
    lb = Q(num,d*B**3*n)
    for pad in (0,1,10,100,1000,10000):
        v = [a + (pad*(B-a)+B-1)//B for a in w]
        if feasible(v,lo,True):
            break
    else:
        raise ValueError("no primal")
    ub = Q(sum(v),B*n)
    if not Q(lo,B) <= lb <= ub <= 1 or ub-lb > Q(1,100000):
        raise ValueError((lb,ub))
    return v,lb,ub

def actual(w):
    return (sum(Q(B,a) for a in w)/len(w))**2

def step_design(n,lo):
    # Feasible witness only. No reliance on monotonicity.
    l,r = 0,n
    while r-l > 1:
        m = (l+r)//2
        if feasible([B]*m+[lo]*(n-m),lo,True):
            r=m
        else:
            l=m
    return [B]*r+[lo]*(n-r)

def run(n,lo,freq):
    start = process_time()
    if freq:
        v,lb,ub=certificate(n,lo)
    else:
        v,lb,ub=[lo]*n,Q(lo,B),Q(lo,B)
    bound=lambda z: (1+(1-z)*Q(B,lo))**2
    if bound(ub)>bound(lb):
        raise ValueError("order")
    middle = process_time()
    w=step_design(n,lo) if freq else [lo]*n
    if not all(feasible(a,lo,freq) for a in (v,w)):
        raise ValueError("infeasible")
    val=max(actual(v),actual(w))
    if val>bound(ub):
        raise ValueError("upper estimate for gap not applicable")
    end=process_time()
    tag="both" if freq and lo==B//2 else ("freq" if freq else "stress")
    print("%4d %-6s %.8f %.8f %.8f %.8f %.5f%%" %
          (n,tag,lb,ub,val,bound(lb),100*(bound(lb)/val-1)))
    if "--time" in argv:
        print("CPU_ms bound %.4g witness %.4g" %
              (1000*(middle-start),1000*(end-middle)))

print("n case mean_lo mean_hi feasible bound gap")
for size in [8,32,128,512]:
    for l,f in [(B//4,True),(B//2,False),(B//2,True)]:
        run(size,l,f)

def inverse_shoot(n, lo, F):
    d=3*n*n
    v=0.
    w=[]
    y=[]
    for i in range(n):
        if F*F <= 1:
            a=lo/B
        elif v==0:
            a=1. if F*F*(1-1/d)>1 else lo/B
        else:
            a=max(lo/B,min(1.,(sqrt(d*(F*F-1))-F)/v))
        v+=F/a
        w.append(round(a*B))
        z=(4+a)*v/d
        F-=z
        y.append(round(z*B*B))
        if F<=0:
            return None
    return w,y

def inverse(n,lo):
    start=process_time()
    l,h=0.,20.
    for step in range(62):
        mid=(l+h)/2
        if inverse_shoot(n,lo,mid) is None:
            l=mid
        else:
            h=mid
    w,y=inverse_shoot(n,lo,h)
    stop1=process_time()
    for pad in (0,1,10,100,1000,10000):
        v=[a+(pad*(B-a)+B-1)//B for a in w]
        if feasible(v,lo,True):
            break
    else:
        raise ValueError("inverse primal")
    low=actual(v)
    stop2=process_time()
    # Exact tangent dual, with upwards rounding of the entire sum.
    t=0
    p=0
    for a,z in zip(reversed(w),reversed(y)):
        t+=z
        s=Q(B,a)
        b=3*n*n*Q(z*z,B**4)
        c=1-Q(t*t,B**4)
        derivative=c+b/(4*s+1)**2
        v=c*s+b*s/(4*s+1)+derivative*((Q(B,lo) if derivative>=0 else 1)-s)
        p+=-((-v.numerator*B**2)//v.denominator)
    high=Q(p,n*B**2)**2
    end=process_time()
    if high<low or high-low >= Q(7,10**8)*low:
        raise ValueError("dual")
    print("%4d %-6s %.10f %.10f %.6g" %
          (n, "freq" if lo==B//4 else "both",low,high,float(high/low-1)))
    if "--time" in argv:
        print("CPU_ms propose %.4g verify_feasible %.4g dual %.4g" %
              ((stop1-start)*1000,(stop2-stop1)*1000,(end-stop2)*1000))

print("Inverse SDP: n case lower upper relative_gap")
for size in [8,32,128,512]:
    for l in (B//4,B//2):
        inverse(size,l)
