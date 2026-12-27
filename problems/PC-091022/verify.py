"""PC-91022. Integer interval and rational certificates. Python 3.9+."""
from fractions import Fraction as R
from math import isqrt, factorial

def check(b, s='failed bound'):
    if not b:
        raise ArithmeticError(s)

def lower():
    # Machin, alternating arctangent series
    def at(q, n):
        return sum(R((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
    pi = R('3.14159265358979')
    check(16*at(5, 14)-4*at(239, 5) > pi)
    m = R('.82611476')
    # K/(pi/2) and (K-2E)/(pi/2)
    k = a = R(1)
    diff = R(-1)
    for j in range(1, 161):
        a *= m*R(2*j-1, 2*j)**2
        k += a
        diff += a*R(2*j+1, 2*j-1)
    check(diff+3*m**161/(1-m) < 0)
    omega = 2*pi*k
    check(2*(2*m-1)*omega**2 > R('112.439'))
    check(omega**4 > R('7429.8'))
    # Right sum of an increasing function, with integer lower square roots
    z = R('9.775')
    N = 500000
    D = 1000*N
    U = 112439*(D**2//1000)
    B = 74298*(D**4//10)
    scale = 10**15
    total = 0
    for i in range(1, N+1):
        y = (9775*i)**2
        l = isqrt(y*y+U*y+B)
        total += (y*scale+l-1)//l
    beta = z*total/(N*scale)
    bound = R('12.002')
    check(0 < beta < pi and (2*pi-beta)**2-pi*pi > (bound-z)**2)
    print("Using ordinary comparison: beta(9.775) <", R(int(beta*10**9)+1, 10**9),
          "and robust T > 12.002")

# Center, then 48 arc midpoint bearings, then 48 half-increments (radians).
data = """
14.590747626814355
-0.068392590830323216
-0.047423289039232673
-0.0057314562995914569
0.056171955318293706
0.13748036310765718
0.23705283363849608
0.35337806607513522
0.48455344768633585
0.62829213877943657
0.7819688708179231
0.94270948219478412
1.1075208108981476
1.2734484435995774
1.4377428573409927
1.5980121501559261
1.7523426477850803
1.8993759087515261
2.0383393483899606
2.1690351283198024
2.2917964404129014
2.4074215945054318
2.5170951798762551
2.6223031808716226
2.7247463082270968
2.8262535915819136
2.9286967189373878
3.0339047199327553
3.1435783053035786
3.2592034593961086
3.3819647714892076
3.5126605514190499
3.6516239910574839
3.7986572520239301
3.9529877496530839
4.1132570424680175
4.2775514562094328
4.4434790889108626
4.6082904176142261
4.7690310289910869
4.9227077610295735
5.0664464521226744
5.1976218337338747
5.3139470661705142
5.4135195367013527
5.4948279444907167
5.5567313561086014
5.5984231888482432
5.6193924906393331
0.0052534661442348906
0.015699534207693367
0.025958503566501749
0.035891460785179602
0.045341176189910661
0.054130689437665941
0.062067595028006003
0.068954876674864135
0.07460795494393814
0.07887596996135289
0.081663658514840531
0.082949200905230419
0.082793744701048916
0.081340110615119837
0.078800893211085965
0.075438742472597173
0.07154308449742823
0.067407529118390139
0.063311028357066104
0.059504190639813048
0.056200684107569211
0.053572738997643705
0.05174941953962213
0.050816418034483932
0.050816418034482974
0.05174941953962061
0.053572738997640486
0.056200684107567477
0.059504190639817683
0.063311028357067534
0.067407529118390416
0.071543084497428466
0.075438742472592579
0.078800893211086853
0.081340110615126596
0.082793744701047542
0.08294920090523028
0.081663658514842336
0.078875969961351086
0.074607954943937529
0.068954876674861207
0.062067595028004081
0.054130689437665733
0.045341176189911674
0.035891460785177111
0.025958503566500618
0.015699534207692351
0.0052534661442399282
"""
center = list(map(R, data.split()))
N = 48
free = (0, 48, 14, 1)
check(len(center) == 1+2*N)
D = 10**78
class I:
    """Closed intervals in units of 1/D."""
    def __init__(self, a, b):
        check(a <= b)
        self.l, self.h = a, b
    def __neg__(self):
        return I(-self.h, -self.l)
    def __add__(self, o):
        o = iv(o)
        return I(self.l+o.l, self.h+o.h)
    __radd__ = __add__
    def __sub__(self, o):
        return self + (-iv(o))
    def __rsub__(self, o):
        return -self + iv(o)
    def __mul__(self, o):
        o = iv(o)
        p = (self.l*o.l, self.l*o.h, self.h*o.l, self.h*o.h)
        return I(min(p)//D, -((-max(p))//D))
    __rmul__ = __mul__
    def div(self, n):
        check(isinstance(n, int) and n > 0)
        return I(self.l//n, -((-self.h)//n))
    def mid(self):
        return R(self.l+self.h, 2*D)
    def mag(self):
        return R(max(-self.l, self.h), D)

def iv(v):
    if isinstance(v, I):
        return v
    x = R(v)*D
    return I(x.numerator//x.denominator, -((-x.numerator)//x.denominator))

def cs(x):
    """cos(sqrt(x)), sinc(sqrt(x)) with analytic sinc(0)=1."""
    check(x.l >= 0 and x.h <= 49*D)
    c = s = iv(1)
    for k in range(58, 0, -1):
        c = 1-(c*x).div(2*k*(2*k-1))
        s = 1-(s*x).div(2*k*(2*k+1))
    e = I(-1, 1)
    return c+e, s+e

check(7**118*D < factorial(118))

def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)

def raw(point, rho):
    # Full chronological integration, including the reversed half.
    T = iv(point[0])
    t = (T*iv(rho)).div(4*N)
    x = y = iv(0)
    arcs = []
    for i in range(1, N+1):
        theta, b = iv(point[i]), iv(point[N+i])
        C, S = cs(theta*theta)
        S = S*theta
        c, W = cs(b*b)
        x, y = x+W*C, y+W*S
        u, v = cs(t*t+b*b)
        a, r, z = u*c+b*b*v*W, t*v, b*(v*c-u*W)
        arcs.append((a, r*C, r*S, z))
    q = (iv(1), iv(0), iv(0), iv(0))
    for p in arcs:
        q = mul(q, p)
    for a, b, c, d in reversed(arcs):
        q = mul(q, (a, b, c, -d))
    check(q[3].l <= 0 <= q[3].h)
    return [x.div(N), y.div(N), q[0]]

def inverse(M):
    A = [row+[R(i == j) for j in range(4)] for i, row in enumerate(M)]
    for i in range(4):
        j = max(range(i, 4), key=lambda r:abs(A[r][i]))
        A[i], A[j] = A[j], A[i]
        p = A[i][i]
        check(p != 0)
        A[i] = [v/p for v in A[i]]
        for k in range(4):
            if k != i:
                A[k] = [v-A[k][i]*w for v, w in zip(A[k], A[i])]
    return [row[4:] for row in A]

def upper():
    h = R(1, 10**18)
    radius = R(1, 10**10)
    check(center[0]+radius+h < R('14.590748') and center[0]-radius > 14)
    def vals(p):
        f = raw(p, 1)
        c1 = raw(p, 1+h)[2]
        return f + [(c1-f[2])*iv(1/h)]
    y = vals(center)
    J = []
    for i in free:
        p = center[:]
        p[i] += h
        J.append([(a-b)*iv(1/h) for a, b in zip(vals(p), y)])
    J = list(zip(*J))
    A = inverse([[v.mid() for v in row] for row in J])
    def dot(a, b):
        return sum(iv(s)*t for s, t in zip(a, b))
    for i, row in enumerate(A):
        L = sum(map(abs, row))
        # At center, only the fourth residual uses a difference.
        err = dot(row, y).mag()+abs(row[3])*1000*h
        # Mixed forward differences, then translation to the whole cube.
        drift = 1000*(2*h+4*radius)
        q = sum((iv(i == j)-dot(row, v)).mag() for j, v in enumerate(zip(*J)))+4*L*drift
        check(err < radius/100 and q < R(1, 1000))
        print("row", i, "residual < 1e-12, Lipschitz row sum < 0.001")
    print("symmetric feasible T < 14.590748")

if __name__ == '__main__':
    lower()
    upper()
