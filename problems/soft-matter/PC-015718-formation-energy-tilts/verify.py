"""Reconstruct the aggregate formation-energy fits from published marker positions.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
np.set_printoptions(precision=4,suppress=True)
def fit(x,y):
    x=x-x.mean()
    slope=x@y/(x@x)
    return -slope,np.sqrt(np.mean((y-y.mean()-slope*x)**2))
def record(title,x,loga,logw,err):
    n=loga+5*logw
    E,rms=fit(x,n)
    f=fit(x,loga)[0]; g=fit(x,logw)[0]
    assert abs(E-f-5*g)<1e-10
    e=err*np.abs(x-x.mean()).sum()/np.sum((x-x.mean())**2)
    print(title,'x, logN, W/Wwarm')
    print(np.round(np.column_stack((x,n,np.exp(logw-logw[0]))),4))
    print('effective E, A contribution, 5W contribution, log residual, pixel bound',
          np.round([E,f,5*g,rms,e],4))
    print('neighbor secants, total and frequency term',
          np.round(np.vstack([-np.diff(n)/np.diff(x),-5*np.diff(logw)/np.diff(x)]),3))
    print('omit each marker, slope range',np.round(np.ptp(
         [fit(np.delete(x,i),np.delete(n,i))[0] for i in range(len(n))]),4))
# Rainone et al., Fig. 5, inverse-T axis and count. Fig. 4, matching dipole means.
xr=np.array([164.8,200.5,238.9,266.5,303.,326.1,354.5,388.6,431.2,486.1,527.4,559.6])
yr=np.array([78.5,79.,75.1,68.1,64.1,74.5,92.1,122.8,174.9,236.2,284.3,314.3])
yw=np.array([310.3,310.2,307.,299.5,272.6,245.4,211.7,176.9,143.8,113.2,95.6,84.5])
# The coldest point corresponds to Tp=1/3, the next to about .35.
x=.5+(xr-132.5)/170.8
ln=(63.5-yr)*np.log(10)/133
w=np.log(.8+(335.4-yw)/218.6)
record('Rainone cold',x[6:],(ln-5*w)[6:],w[6:],2*np.log(10)/133)
print('warm E',fit(x[:5],ln[:5]),'all E',fit(x,ln))
print('sensitivity cold start shifted by one',fit(x[5:],ln[5:]),fit(x[7:],ln[7:]))
# Richard et al., Fig. 9a low-frequency coefficient and Fig. 9b frequencies.
# 9c used independently to check slopes from 9a and b.
for d,t,ya,yw,yd,yn in [
    (2,[.5,.4,.35,.30,.25,.20],[480,556,630,699,801,897],
       [796,753,726,698,672,646],[780,720,693,669,646,625],[1109,1166,1238,1304,1414,1518]),
    (3,[.6,.55,.50,.45,.40,.35,.30],[412,468,525,590,673,764,866],
       [807,772,723,664,594,518,440],[800,762,716,665,615,571,526],
       [1207,1243,1274,1313,1372,1443,1531])]:
    x=.6/np.array(t)
    la=(410.5-np.array(ya))*np.log(10)/130.9
    lp=np.log(1+(854.-np.array(yw))/322)
    ld=np.log(1+(854.-np.array(yd))/322)
    ln=(1115.-np.array(yn))*np.log(10)/165.6
    print(d,'D, E from c',fit(x,ln))
    record('PHM',x,la,lp,3*np.log(10)/130.9+5*3/310)
    record('dipole',x,la,ld,3*np.log(10)/130.9+5*6/310)
    idx=(x>=1.2-1.e-6)&(x<=2.0+1.e-6)
    print('on common [1.2,2.0] interval, PHM and dipole E',
          [fit(x[idx],(la+5*z)[idx]) for z in [lp,ld]])
# Gonzalez-Lopez et al. same-composition ratios, below the high-T plateau.
# The common frequency normalization in Figs. 8 and 10a cancels in A*W^5.
for rc,xw,xc,ya,yw in [
    (1.1,141.5,107.0,[329.4,345.4],[120.0,119.]),
    (1.2,169.7,122.0,[171.6,181.8],[161.2,154.7]),
    (1.3,167.5,129.0,[130.2,153.1],[218.9,197.5]),
    (1.5,165.0,134.5,[73.1,117.3],[300.4,253.7])]:
    tp=.5+(np.array([xw,xc])-105.0)/107.0
    dw=1.2+(316.8-np.array(yw))/191.9
    la=(75.8-np.array(ya))*np.log(10)/108.4
    bound=3*np.log(10)/108.4+5*3/(1.2*191.9-3)
    ratio=la[1]-la[0]+5*np.log(dw[1]/dw[0])
    print('PSS',rc,'warm and cold Tp/Tco, N(cold)/N(warm), Esecant, E3.3 ratio, log ratio pixel bound',
          np.round([*tp,np.exp(ratio),-ratio/np.diff(1/tp)[0],
                    np.exp(-3.3*np.diff(1/tp)[0]),2*bound],4))
# Independent identity check for a discrete quadrature of a positive density
# of parent states, with both frequency and count probes, no physical fit.
from itertools import product
e=np.array([.1,.33,.7,.93,1.2,2.15])
weights=np.array([1.,1.1,4.,2.,1.2,3.1])
b=np.array([.12,.2,.9,.45,1.2,2.6])
w=np.array([2.2,1.7,1.9,1.2,1.3,.91])
def moments(beta,probe):
    p=weights*probe*np.exp(-beta*e)
    q=p/p.sum()
    return np.array([np.log(p.sum()),q@e,q@((e-q@e)**2)])
def tilt(beta):
    return moments(beta,b)+5*moments(beta,w)-6*moments(beta,1.)
grid=np.array(list(product(range(len(e)),repeat=6)))
energy=e[grid].sum(1)
beta=2.
p=np.prod(weights[grid],axis=1)*np.exp(-beta*energy)
q=p*b[grid[:,0]]*np.prod(w[grid[:,1:]],axis=1)
direct=(q@energy)/q.sum()-(p@energy)/p.sum()
delta=.0001
dv=(tilt(beta+delta)-tilt(beta-delta))/(2*delta)
errors=np.array([abs(tilt(beta)[1]-direct),abs(dv[0]+direct),abs(dv[1]+tilt(beta)[2])])
assert errors.max()<1e-7
print('six-copy energy and finite-difference errors below 1e-7')
print('PASS')
# Independent-defect and elastic-background example in the revision.
from math import comb
def glass(M,b):
    gap,eps,a=3.,1.,2.5
    p=1/(1+np.exp(b*gap))
    q=1/(1+np.exp(b*eps))
    tilt=lambda t: q*np.exp(t*a/M)/(1-q+q*np.exp(t*a/M))
    def V(u):return u*(1-u)
    e=gap*(1-p)+eps*M*(tilt(5)+5*tilt(-1)-6*q)
    mismatch=-gap**2*V(p)+eps**2*M*(V(tilt(5))+5*V(tilt(-1))-6*V(q))
    w=(1-q+q*np.exp(-a/M))**M
    n=p*(1-q+q*np.exp(5*a/M))**M*w**5
    if M==32:
        k=np.arange(M+1)
        def law(r):return np.array([comb(M,j)*r**j*(1-r)**(M-j) for j in k])
        prob=law(p)[:,None]*law(q)[None,:]
        U=gap*k[:,None]+eps*k[None,:]
        def mom(weight):
            f=prob*weight
            mean=(f*U).sum()/f.sum()
            return np.array([mean,(f*(U-mean)**2).sum()/f.sum()])
        direct=mom(k[:,None]*np.exp(5*a*k[None,:]/M))+5*mom(np.exp(-a*k[None,:]/M))-6*mom(1.)
        assert np.allclose(direct,[e,mismatch],rtol=0,atol=1.e-10)
    return np.array([w,n,e,mismatch])
for M in (32,256,4096,65536):
    for b in (1.,2.,3.):
        h=1.e-4
        w,n,e,mismatch=glass(M,b)
        x,y=glass(M,b-h),glass(M,b+h)
        assert abs((np.log(x[1])-np.log(y[1]))/(2*h)-e)<2.e-6
        assert abs((x[2]-y[2])/(2*h)-mismatch)<2.e-6
        print('finite model M beta W N E mismatch',M,b,w,n,e,mismatch)
