"""Rank-resolved dynamical economies. Annual steps, simulated shocks, no panel data."""
import numpy as np
from numpy.linalg import inv, norm
from scipy.stats import linregress

anchors={'BRA':(.92,1.00),'CAN':(.82,1.01),'CHE':(1.21,1.13),'CHL':(1.17,1.21)}
m=128
z=-np.log(np.arange(1,m+1)/m)
z-=z.mean()
res=z*z-(z*z).mean()-z*(z@z**2)/(z@z)
res*=.06/res.std()
def cities(x,b):
    s=np.exp(x*z)
    n=2.e7*s/s.sum()
    y=n**(1+b)*np.exp(res)
    assert abs(n.sum()-2.e7)<1.e-6
    return np.log(n),np.log(y)
def obs(x,b,keep=m):
    n,y=cities(x,b)
    return np.array([linregress(z[:keep],n[:keep]).slope,
                     linregress(n[:keep],y[:keep]).slope-1])
models={'common':(0,0),'size-to-output':(0,-.09),
        'output-to-size':(.30,0),'feedback':(.30,-.09)}
def propagate(state,g,h,base):
    # Realize the update using normalized migration odds and productivity per resident.
    x,b=state
    dx,db=state-base
    ln,ly=cities(x,b)
    odds=np.exp(ln+(-.30*dx+g*db)*z)
    pop=2.e7*odds/odds.sum()
    out=pop*np.exp(res+(.55*db+h*dx+base[1])*np.log(pop))
    return np.array([linregress(z,np.log(pop)).slope,
                     linregress(np.log(pop),np.log(out)).slope-1])

print('anchor    alpha  beta   top-half beta   corrected beta')
for country,(a,B) in anchors.items():
    base=np.array([1/a,B-1])
    x,b=base
    assert np.allclose(obs(x,b),base,rtol=0,atol=1.e-13)
    top=obs(x,b,m//2)
    q=linregress(z[:m//2],res[:m//2]).slope
    print('%s      %.2f   %.2f     %.6f       %.6f'%(country,a,B,1+top[1],1+top[1]-q/top[0]))
    assert abs(top[1]-q/top[0]-b)<1.e-12
    for label,(g,h) in models.items():
        J=np.array([[.7,g],[h,.55]])
        impulses=np.diag([.05,.02])
        state=lambda u:obs(*(base+u))
        D=np.column_stack([state(u)-base for u in impulses.T])
        R=np.column_stack([propagate(state(u),g,h,base)-base for u in impulses.T])
        fitted=R@inv(D)
        assert norm(fitted-J)<1.e-11
        test=np.array([-.04,.015])
        sim=state(test)
        for k in range(1,13):
            sim=propagate(sim,g,h,base)
            assert norm(sim-base-np.linalg.matrix_power(fitted,k)@test)<1.e-11
        if country=='BRA':
            print('%-17s  beta response %.5f, x response %.5f, radius %.5f'%
                  (label,R[1,0],R[0,1],max(abs(np.linalg.eigvals(J)))))
a,b=np.array(list(anchors.values())).T
print('Four-anchor descriptive alpha,beta correlation %.6f'%np.corrcoef(a,b)[0,1])
print('All 16 economy and mechanism pairs passed the two shocks and 12 held-out annual steps.')
