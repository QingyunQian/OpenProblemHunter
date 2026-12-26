# SPDX-License-Identifier: Apache-2.0
import math
import numpy as np
from scipy.special import log_ndtr, roots_hermitenorm
from scipy.integrate import quad
from scipy.optimize import brentq
def phi(x):
    return np.exp(-.5*np.asarray(x)**2)/math.sqrt(2*math.pi)
def mills(x):
    return np.exp(-.5*np.asarray(x)**2-.5*math.log(2*math.pi)-log_ndtr(x))
def moments(x):
    return (quad(lambda u:phi(u)*mills(u+x),-16,16,epsabs=5.e-14,epsrel=5.e-14)[0],
          quad(lambda u:u*phi(u)*mills(u+x),-16,16,epsabs=5.e-14,epsrel=5.e-14)[0])
def peak():
    x=brentq(lambda y:np.dot([1,y],moments(y)),.15,2.,xtol=1.e-14)
    J=x*moments(x)[0]
    t,w=roots_hermitenorm(256)
    alt=(w @ ((t*x)*log_ndtr(t+x)))/math.sqrt(2*math.pi)
    assert abs(J-alt)<5.e-13
    print('peak x, density, Delta, M4, kurtosis', *['%.10f'%v for v in (x,1/J,2*x*x,12*x**4,3)])
    return 1/J

def static_shell(n,ph):
    """Independent direct sampling in a ball large enough to contain every possible hit."""
    rng=np.random.default_rng(408811)
    d=8
    T=1/math.sqrt(d)
    vol=(1+T)**d-1
    def one():
        k=rng.poisson(ph*d*vol)
        c=rng.normal(size=(k,d))
        c*=(1+rng.uniform(size=(k,1))*vol)**(1/d)/np.linalg.norm(c,axis=1,keepdims=True)
        x=np.zeros(d)
        v=rng.normal(size=d)
        v/=np.linalg.norm(v)
        t=T
        hits=0
        while k:
            r=c-x
            h=r @ v
            disc=h*h-(r*r).sum(1)+1
            t0=h-np.sqrt(np.maximum(disc,0))
            t0[(disc<=0)|(h<=0)]=np.inf
            j=np.argmin(t0)
            if t0[j]>t:break
            assert t0[j]>0
            x+=t0[j]*v
            t-=t0[j]
            n=x-c[j]
            v-=2*(v @ n)*n
            hits+=1
        x+=t*v
        y=d*(x @ x)
        return [y,y*y,hits]
    return np.array([one() for i in range(n)])

def run():
    ph=peak()
    a=np.loadtxt('blocks.dat').reshape(8,48,5,14)
    d=np.array([8,16,24,32,48,64,96,128])
    t=np.array([.5,1,2,4,8])
    np.testing.assert_array_equal(a[:,0,0,0],d)
    assert np.all(a[...,0]==d[:,None,None]) and np.all(a[...,1]==np.arange(1,49)[None,:,None])
    assert np.all(a[...,2]==256) and np.all(a[...,3]==t)
    y=a[...,4:]
    # Exact flux and no-hit probabilities at the stationary vacant origin.
    from scipy.special import gammaln
    counts=(ph*np.sqrt(d/np.pi)*np.exp(gammaln(1+d/2)-gammaln(.5+d/2)))[:,None]*t
    mu=y.mean(1)
    se=y.std(1,ddof=1)/np.sqrt(48)
    flux_z=np.max(abs(mu[...,7]-counts)/se[...,7])
    prob=np.exp(-counts)
    z0=np.max(abs(mu[...,9]-prob)/(np.sqrt(prob*(1-prob)/12288)+1./12288))
    print('max standardized collision count and regularized no-hit deviations %.4f %.4f'%(flux_z,z0))
    assert flux_z<6. and z0<6.
    # Independent shell sampling at d=8, scaled lag 1.
    ind=static_shell(4096,ph)
    sel=[0,1,7]
    z=(ind.mean(0)-mu[0,1,sel])/np.sqrt(ind.var(0,ddof=1)/len(ind)+se[0,1,sel]**2)
    assert np.max(abs(z))<6
    print('independent shell minus tube, z(Y,Y^2,hits)', *['%.4f'%v for v in z])
    # Paired diagnostics for conditional angular averaging through order 6.
    fac=np.stack([np.ones(len(d)),3*d/(d+2),15*d*d/(d+2)/(d+4)],axis=1)
    diff=y[...,4:7]-y[...,:3]*fac[:,None,None,:]
    err=np.max(abs(diff.mean(1))/diff.std(1,ddof=1))*np.sqrt(48)
    print('max standardized paired angular discrepancy %.4f'%err)
    assert err<6.
    rng=np.random.default_rng(4147)
    B=2000
    boot=np.stack([(rng.multinomial(48,np.ones(48)/48,B)/48 @ x.reshape(48,-1)).reshape(B,5,10) for x in y])
    samp=np.concatenate((mu[:,None],boot),axis=1)
    K=fac[:,None,None,1]*samp[...,1]/samp[...,0]**2
    M6=fac[:,None,None,2]*samp[...,2]/samp[...,0]**3
    cv=samp[...,1]/samp[...,0]**2-1
    print('d lag MSD angular_M4 angular_K SE_K Var(Y)/mean(Y)^2 K6 hits repeat_fraction')
    for i,D in enumerate(d):
        for j,T in enumerate(t):
            v=(mu[i,j,0],fac[i,1]*mu[i,j,1],K[i,0,j],K[i,1:,j].std(ddof=1),cv[i,0,j],M6[i,0,j],mu[i,j,7],mu[i,j,8]/mu[i,j,7])
            print(D,T,*['%.6f'%w for w in v])
    print('observable, lag, linear intercept (d>=32), bootstrap 95%, quadratic (d>=16), linear (d>=48)')
    def intercept(x,p,c):
        use=d>=c
        mats=np.stack([(32./d[use])**i for i in range(p+1)],axis=1)
        return np.linalg.pinv(mats)[0] @ x[use]
    for name,v in [('K',K),('K6',M6),('relative_radial_variance',cv)]:
        for j,T in enumerate(t):
            x=v[:,:,j]
            r=intercept(x,1,32)
            print(name,T,*['%.6f'%y for y in (r[0],*np.quantile(r[1:],[.025,.975]),intercept(x,2,16)[0],intercept(x,1,48)[0])])

if __name__=='__main__':
    run()
