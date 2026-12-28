from math import pi,atan
from itertools import combinations
f=[1,1+.5*atan(.5),1+pi/4]
def compare(tag,v,s):
    a=[x/z for x,z in zip(v,f)]
    b=[x/z for x,z in zip(s,f)]
    d,i,j=max((abs(a[i]-a[j])/(b[i]+b[j]),i,j) for i,j in combinations(range(3),2))
    fit=(a[i]*b[j]+a[j]*b[i])/(b[i]+b[j])
    lower=max(x-y for x,y in zip(a,b))
    upper=min(x+y for x,y in zip(a,b))
    print(tag,'values',v,'widths',s)
    print('radii',a,'lambda',d,'pair',i,j,'optimum',fit,'nominal range',lower,upper)
    if abs(max(abs(x-fit)/y for x,y in zip(a,b))-d)>1e-12:raise ValueError('optimum')
    # common additive displacement of the rows
    h=(f[1]-f[0])/(f[2]-f[0])
    rem=v[1]-(1-h)*v[0]-h*v[2]
    print('free intercept radius',abs(rem)/(s[1]+(1-h)*s[0]+h*s[2]))
    return d
D=compare('fixed',[x/20-11/720 for x in [.438,.462,.524]],[x/20 for x in [.001,.005,.008]])
U=compare('unfixed',[7*x/1440 for x in [1.34,1.55,2.15]],[7*x/1440 for x in [.09,.27,.27]])
if not (D>1 and U<1):raise RuntimeError('sensitivity')

# Vary one input at a time, without reinterpreting this as an inferred uncertainty.
illustration=compare('cube sensitivity',[x/20-11/720 for x in [.438,.462,.524]],[x/20 for x in [.0056,.005,.008]])
assert .98<illustration<1.02
