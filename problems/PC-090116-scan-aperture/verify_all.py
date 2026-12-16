"""Standalone certificate for the continuous scan strip. No third-party code."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from bounds import FREQ, LONG, SHORT, SCALE, TARGET, stencil, errors
from nodes import check_constants, load_design, slab, z_ratio, PI, P

def transform(values,matrix):
    out=[]
    for i in range(len(values)-7):
        a,b,c,d,e,f,g,h=values[i:i+8]
        for u,v,w,x,y,z,s,t in matrix:
            out.append(a*u+b*v+c*w+d*x+e*y+f*z+g*s+h*t)
    return out

def slab_minima(grid):
    A,D,_=stencil()
    # Each transform is a concatenation of degree-seven Bernstein coefficient lists.
    first=[[transform(v,A) for v in zip(*column)] for column in zip(*grid)]
    best=[None]*FREQ
    for i in range(8*FREQ):
        second=[transform([column[j][i] for column in first],A) for j in range(SHORT+7)]
        for row in zip(*second):
            low=min(transform(row,A))
            if best[i//8] is None or low<best[i//8]:
                best[i//8]=low
    return [F(v,D**3*SCALE) for v in best]

def verify(path):
    check_constants()
    raw=path.read_bytes()
    cells=load_design(raw)
    data=[]
    for k in range(-3,FREQ+4):
        data.append(slab(cells,k))
    mins=slab_minima(data)
    ei,er,eq=errors()
    bounds=[]
    for k,lo in enumerate(mins):
        # sinc is positive and decreasing here. Round the left endpoint down.
        x=z_ratio(k)*PI/(P*1152)
        sinc_upper=1-x*x/6+x**4/120
        bounds.append(max(F(0),lo-ei-er-eq)/sinc_upper**2)
    lower=min(bounds)
    worst=bounds.index(lower)
    bound=lower*10**6//1
    # One real point at 440 kHz and the source (4.5, 0.5 mm) bounds J from above.
    sinc_lower=1-F(55,1152)**2/6
    upper=(F(data[-4][-4][-4]+2,SCALE)+eq)/sinc_lower**2
    return dict(sha256=hashlib.sha256(raw).hexdigest(),
                cells=[FREQ,LONG,SHORT],sample_count=(FREQ+7)*(LONG+7)*(SHORT+7),
                worst_slab_zero_based=worst,bernstein_min_in_worst_slab=str(mins[worst]),
                interpolation=str(ei),rounding=str(er),
                quadrature=str(eq),lower_exact=str(lower),
                lower_millionths=bound,upper_millionths=-((-upper*10**6)//1),
                threshold=str(TARGET),
                independent_strict_improvement=F(bound,10**6)>TARGET,
                above_issue_1700_upper=bound>5556881)

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent / "submission" / "aperture.json"
    output=verify(path)
    print(json.dumps(output,indent=2))
    raise SystemExit(0 if output['independent_strict_improvement'] else 1)
