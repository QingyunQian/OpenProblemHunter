"""Optional high-accuracy corner check for the pinned aperture in issue 1700."""
from fractions import Fraction as F
from math import factorial as fact
from pathlib import Path
import hashlib
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from nodes import check_constants, receiver, trig, z_ratio, PI, P, OFF
from bounds import FREQ

OTHER = "933e2567e666c64dc58ebfd53f8d367f0b0eac3f7bd8d2d681c15e5f5db26171"


def corner(path):
    check_constants()
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != OTHER:
        raise ValueError("expected the pinned issue 1700 geometry")
    obj = json.loads(raw)
    n = 216
    rects = obj["rectangles"]
    if obj["version"] != 2 or obj["kind"] != "rectangles" or len(rects) != n*n:
        raise ValueError("unexpected format or area")
    cells = set()
    for a,b,c,d in rects:
        if (not all(type(v) == int for v in (a,b,c,d)) or (b,d) != (a+1,c+1)
            or max(a*a,b*b)+max(c*c,d*d) > n*n):
            raise ValueError("invalid square")
        cells.add((a,c))
    if len(cells) != n*n or any((-i-1,j) not in cells or (i,-j-1) not in cells for i,j in cells):
        raise ValueError("duplicate or missing reflection")
    ratio = z_ratio(FREQ)
    z = ratio.numerator * PI // ratio.denominator
    h = receiver(z)
    # Subdivide each axis in three before applying the same tensor Gauss rule.
    m = 3*n
    X = [((2*i+1)*P+g*OFF)//(2*m) for i in range(m) for g in (-1,0,1)]
    W = [5,8,5]*m
    C = [w*trig(3*z*x//(20*P))[0] for x,w in zip(X,W)]
    D = [w*trig(z*y//(60*P))[0] for y,w in zip(X,W)]
    phase = [trig(z*x*x//(P*P)) for x in X]
    real = imag = 0
    for ix,iy in sorted(cells):
        if ix < 0 or iy < 0:
            continue
        for i in range(9*ix,9*ix+9):
            a,b = phase[i]
            for j in range(9*iy,9*iy+9):
                c,d = phase[j]
                e = (a*c-b*d)//P
                f = (a*d+b*c)//P
                r = (X[i]**2 + X[j]**2)//P
                re = im = 0
                for u,v in h:
                    re = u+re*r//P
                    im = v+im*r//P
                real += C[i]*D[j]*((e*re-f*im)//P)
                imag += C[i]*D[j]*((e*im+f*re)//P)
    power = (real**2+imag**2)*(4*ratio/(m*m*18**2*P**3))**2
    d6 = sum(F(fact(6)*140**(6-2*k)*60**k,fact(6-2*k)*fact(k)) for k in range(4))
    error = 1600*F(fact(3)**4,m**6*7*fact(6)**3)*d6 + F(2,10**9)
    lo = ratio*PI/(1152*P)
    hi = ratio*(PI+1)/(1152*P)
    lower = (power-error)/(1-lo**2/6+lo**4/120)**2
    upper = (power+error)/(1-hi**2/6+hi**4/120-hi**6/5040)**2
    return dict(sha256=OTHER, frequency_kHz=440, source_mm=["9/2","1/2"],
                point_lower_billionths=lower*10**9//1,
                point_upper_billionths=-((-upper*10**9)//1),
                confirms_upper=upper<F(5556881,10**6))


if __name__ == "__main__":
    result = corner(Path(sys.argv[1]))
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result["confirms_upper"] else 1)
