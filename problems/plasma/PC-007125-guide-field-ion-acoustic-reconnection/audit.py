from math import sqrt
for tag,beta,amp in [('PSP',.1,.05),('corona',.01,.05),('1AU',1.,.05)]:
    r=sqrt(1836*beta/40)
    print(tag,'rho_i/de, 3de/rho_i, heating scale',r,3/r,(3*amp/r)**2)
x1,y1=.04112,.10939
x2,y2=.04311,.03511
print('change perpendicular, parallel',x2-x1,y2-y1)
print('perp/parallel',x1/y1,x2/y2,'parallel share of change in x-y',(y1-y2)/((x2-y2)-(x1-y1)))
assert x1<y1 and x2>y2 and y2<x1
