import numpy as np
from scipy.optimize import least_squares
# Galactic longitude/latitude degrees. RACS-low3 is evaluated in equatorial coordinates.
rotation=np.array([[-.0548755604,-.8734370902,-.4838350155],[.4941094279,-.4448296300,.7469822445],[-.8676661490,-.1980763734,.4559837762]])
def eq(l,b):
    l,b=np.deg2rad([l,b])
    x,y,z=rotation.T @ [np.cos(l)*np.cos(b),np.sin(l)*np.cos(b),np.sin(b)]
    return np.rad2deg(np.arctan2(y,x))%360,np.rad2deg(np.arctan2(z,np.hypot(x,y)))
def solve(n,include):
    rows=np.loadtxt('fit.txt',usecols=range(1,10))
    rows=rows[rows[:,0]==n]
    assert np.all(rows[:,-1]==1)
    def amps(v):return np.array([np.interp(v,rows[:,1],x) for x in rows[:,2:7].T])
    def residual(theta):
        l,b,v=theta
        ra,dec=eq(l,b)
        a=amps(v)
        r=np.array([(a[0]-.00123357)/.00000036,(a[1]-.0148)/.0016,(a[2]-.0123)/.0025,
              (a[3]/(.00123357*(2+.85*1.8))-4.07)/.72,
              (l-264.021)/.011,(b-48.253)/.005,(l-238)/7,(b-31)/5,
              (l-196)/13,(b-46)/10,(ra-165.1)/9.3,(dec+18)/11.5])
        if not include:return np.delete(r,[3,10,11])
        return r
    fit=least_squares(residual,[264.,48.,-93.],bounds=([130.,0.,-115.],[300.,80.,-35.]),xtol=1e-13,ftol=1e-13)
    assert fit.success
    print(n,'RACS',include,'axis and velocity',fit.x,'eq',eq(*fit.x[:2]))
    print('amplitudes (last is held out)',amps(fit.x[-1]))
    r=residual(fit.x)
    k=4 if include else 3
    print('pulls',r,'amplitude cost',r[:k]@r[:k],'direction cost',r[k:]@r[k:],'total',r@r)
    if include: assert abs(fit.x[-1]+93.066)<.04 and r[k:]@r[k:]>49
for n in [24,48]:
    for include in (False,True):solve(n,include)
