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
