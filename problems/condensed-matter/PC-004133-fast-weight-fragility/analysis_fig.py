"""PC-4133. Read Fig. 20b (2022 Entropy 24, 1101), fit one shared scale, delete-one and microscopic checks."""
from pathlib import Path
import numpy as np
from itertools import permutations
import sys
if len(sys.argv)>1:
    from PIL import Image
    from scipy.ndimage import label,center_of_mass
    im=np.array(Image.open(sys.argv[1]).convert('RGB'),float)
    assert im.shape[:2]==(696,912)
    mask=(im[:,:,2]-im[:,:,0]>90)&(im[:,:,1]<140)
    lab,n=label(mask)
    data=[]
    for i in range(1,n+1):
        if (lab==i).sum()<150:continue
        y,x=center_of_mass(mask,lab,i)
        R=(x-164)*.2/(716-164)
        m=(545-y)*100/(545-47)
        print('markers',round(x),round(y),round(R,2),round(m))
        data.append([R,m])
    assert len(data)==6
    a=np.array(sorted(data))
    np.savetxt('points.txt',a,fmt='%.6f')
else:
    a=np.loadtxt('points.txt')
r,m=a.T
r=np.round(r,2)
m=np.rint(m)
# Use rounded markers to avoid fictitious precision
assert list(m)==[22,44,50,60,81,90]
assert np.array_equal(np.rint(r*100),[5,8,10,13,14,20])
assert abs(1.e4*(r@r)-954)<1.e-9 and abs(100*(r@m)-4676)<1.e-9
def fit(x,y):
    return x@y/(x@x)
def check(e):
    return np.array([np.mean(abs(e)),np.sqrt(np.mean(e**2)),np.max(abs(e))])
c=fit(r,m)
print('slope, d/a and in-sample MAE RMS max',c,np.sqrt(2*c*np.log(10)),check(c*r-m))
loo=[]
for i in range(len(m)):
    j=np.arange(len(m))!=i
    pred=fit(r[j],m[j])*r[i]
    loo.append(pred)
    print('R measured fitted omitted signed-err',r[i],m[i],c*r[i],pred,pred-m[i])
print('delete one MAE RMS max',check(np.array(loo)-m))
print('delete one mean-only MAE RMS max',check((sum(m)-m)/5-m))
print('intercept alternative slope intercept',np.polyfit(r,m,1))
print('rank test, two-sided',sum(int(np.all(np.diff(p)>0) or np.all(np.diff(p)<0)) for p in permutations(m)),720)
# conservative perturbation box: R +-0.002 and m +-1
print('coordinate-only bounds', (r-.002)@(m-1)/((r+.002)@(r+.002)),(r+.002)@(m+1)/((r-.002)@(r-.002)))
# activated independent-region test. Inverse temperature reported in units of inverse Tg.
# Hold s fixed and solve for h/(kBTg) using the 100 s criterion for each n.
L=14*np.log(10.)
for n in [12,20,40,60]:
    s=2.5
    u=s+L/n
    rr=n*u/(c*np.log(10.))
    def logtime(x):
        return -12+n*(u*x-s)/np.log(10.)
    numerical=(logtime(1+1.e-5)-logtime(1-1.e-5))/2.e-5
    assert abs(logtime(1)-2.)<1e-12 and abs(numerical-c*rr)<1e-7
    print('example n h/kTg R m',n,u,rr,numerical)
# Integrated spectra with independent relaxation rates and oscillator widths.
from scipy.integrate import quad
for gam,w,gamv in [(.2,1.,.05),(.3,1.2,.17),(.06,.7,.08)]:
    fq=quad(lambda v:2*gam/(gam**2+v**2)/np.pi,0,np.inf)[0]
    fb=quad(lambda v:2*gamv*w*w/((w*w-v*v)**2+gamv*gamv*v*v)/np.pi,0,np.inf)[0]
    print('areas (unit variance)',fq,fb)
    assert abs(fq-1)+abs(fb-1)<1.e-7
