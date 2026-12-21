# Fig. 8 source arrays in Hz and pW/m^3. The original files use W/m^3.
from fractions import Fraction as F
f=[0,.001,.01,.1,.2,.25,.3,.4,.5,.6,.7,.8,.9,1,1.5,2]
j=list(map(F,"8.877 9.314 9.263 9.129 8.043 7.253 6.068 2.908 1.154 .4725 .2396 .1847 .1736 .1629 .09315 .06780".split()))
def radius(y):return max(max(y[i:])-v for i,v in enumerate(y))/2
d=j[f.index(.2)]-j[f.index(.9)]
assert d==F('7.8694') and radius(j)==F('.2185') and radius(j[3:])==0
print("contrast, radii",float(d),float(radius(j)),float(radius(j[3:])))
for drive in [2,12]:
    damping=d+drive
    C=damping-drive
    bounds=(C-drive-1,C-drive+1)
    print("C G D and contrast bounds",*(float(x) for x in (C,drive,damping,*bounds)))
    assert bounds[0]*bounds[1]>0 and (bounds[0]>0)==(drive==2)

def interval(j0,j1,s0,s1,g0,g1):
    if j0<0 or j1<j0 or s1<s0 or j1+s1<0 or g1<max(0,g0):
        return None
    return max(0,j0+s0)-g1,j1+s1-max(0,g0)
assert interval(1,2,-2,0,-9,3)==(-3,2)
assert interval(1,2,-2,0,-9,-1) is None
assert interval(1,2,-4,-3,1,2) is None
assert interval(d,d,0,0,-1,0)==(d,d)
assert interval(d,d,0,0,1,3)==(d-3,d-1)
print("PASS clipped drive, zero crossing and infeasible boxes")
