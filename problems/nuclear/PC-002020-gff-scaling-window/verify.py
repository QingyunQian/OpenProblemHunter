from math import sqrt, log
import numpy as np
# Hackett et al. Table III. rows A,J,D, columns dipole norm, mass,
# z-polynomial coefficients, and marginal standard errors.
d={
'g':[
([.501,1.262,.271,-.648,-.089],[.027,.018,.014,.035,.078]),
([.255,1.399,.1539,-.301,-.26],[.013,.049,.0054,.024,.11]),
([-2.57,.538,-.303,2.20,-5.2],[.84,.065,.028,.30,1.1])],
'q':[
([.510,1.477,.314,-.591,-.06],[.025,.044,.013,.039,.13]),
([.251,1.62,.1658,-.290,-.01],[.021,.13,.0085,.042,.23]),
([-1.30,.81,-.378,1.49,-1.1],[.49,.14,.043,.45,1.7])]}
def z(x):
    t=4*.17**2
    t0=t*(1-sqrt(1+4/t))
    return (np.sqrt(t+x)-sqrt(t-t0))/(np.sqrt(t+x)+sqrt(t-t0))
def F(part,model,x,shift=None):
    arr=np.array([q[0] for q in d[part]])
    if shift is not None:
        arr+=shift*np.array([q[1] for q in d[part]])
    def val(a,m,p,q,r):
        return a/(1+x/m**2)**2 if model=='dip' else p+q*z(x)+r*z(x)**2
    A,J,D=map(lambda row:val(*row),arr)
    return np.array([A,J,2*J-A,D])
def power(part,m,l=1.,h=2.,shift=None):
    x,y=F(part,m,l,shift),F(part,m,h,shift)
    return np.where(x*y>0,np.log(abs(x/y))/log(h/l),np.nan)

def corr(l=1.,h=2.,gammaA=2.16,gammaB=1.84,cut=.2):
    beta=log(log(h/.154**2)/log(l/.154**2))/log(h/l)
    end=2*log(log(h/cut**2)/log(l/cut**2))/log(h/l)
    return np.array([-gammaA*beta]*2+[-gammaB*beta+end]*2)
targets=np.array([2.,2.,3.,3.])
np.set_printoptions(precision=5)
print('reference log slope corrections',corr())
for pc in [.15,.2,.3]:
    print('cut',pc,'correction',corr(cut=pc))
for part in ['q','g']:
    for m in ['dip','z']:
        print('sector shape',part,m,'A,J,B,D')
        print('left,right',F(part,m,1.),F(part,m,2.))
        P=power(part,m)
        fit=P+corr()
        print('raw, corrected',P,fit)
        print('residual coefficient ratio required',2**(targets-fit))
        for l,h in [(.75,1.5),(1.25,2),(1.5,2)]:
            print('window',l,h,power(part,m,l,h)+corr(l,h))
        # Marginal one-input-at-a-time sensitivity without pretending independence.
        variations=[fit]
        for i in range(15):
            for sign in [-1,1]:
                shift=np.zeros(15)
                shift[i]=sign
                variations.append(power(part,m,shift=shift.reshape(3,5))+corr())
        print('one-coefficient displacement min,max,sign issue',
              np.nanmin(variations,axis=0),np.nanmax(variations,axis=0),
              np.isnan(variations).sum(axis=0))
        # Best slope from varying each log factor in the specified box.
        hi=P+corr(gammaA=2.16,gammaB=1.84,cut=.3)
        lo=P+corr(gammaA=2.80,gammaB=2.80,cut=.15)
        print('DA and endpoint variation',lo,hi)
        print('reference passes at tolerance .25 .5 1',
              [list(np.where(abs(targets-fit)<=tol)[0]) for tol in (.25,.5,1.)])
        assert np.allclose(2*F(part,m,1.3)[1]-F(part,m,1.3)[0],F(part,m,1.3)[2])
    # Dipole derivative on the full measured x range is monotone.
    raw=4./(2+np.array([row[0][1] for row in d[part]])**2)
    print('dipole A,J,D maximum raw local slope through 2',raw)
    print('necessary x for dipole A,J to meet .25 before log removal',
          np.array([row[0][1] for row in d[part][:2]])**2*7.)
# finite-window identity for a two-component hard-plus-endpoint mixture
for target in [2.,3.]:
    for soft in [0.,1.]:
        for tol in [.25,.5]:
            frac=(2**tol-1)/(2**(target-soft)-1)
            print('target, soft, tolerance, maximum soft fraction at x=1',target,soft,tol,frac)
            assert abs(-np.log2((1-frac)*2**(-target)+frac*2**(-soft))-(target-tol))<1.e-12

# Conservative upper bound on any derivative over 1 <= x <= 2.
# Separate maxima of -gamma/log(x/Lambda^2) and +2/log(x/cut^2).
for part in ['q','g']:
    A,J,B,D=F(part,'dip',1.)
    assert A>0 and J>0 and B>0
    mA,mJ,mD=[row[0][1] for row in d[part]]
    assert mJ>mA
    extra=2/log(1/.3**2)-1.84/log(2/.154**2)
    ub=np.array([4/(2+mA**2),4/(2+mJ**2),4/(2+mJ**2)+extra,4/(2+mD**2)+extra])
    print('any subwindow central dipole upper bounds A,J,B,D',part,ub)
    assert np.all(ub<targets-.5)
beta=log(log(2/.154**2)/log(1/.154**2))/log(2)
for delta in [.08,.16,.32,.64,.96]:
    print('delta gamma, multiplicative DA change, exponent shift',
          delta,2**(-beta*delta),-beta*delta)
# Simultaneous marginal-error boxes. Endpoint ratio cuts are linear in z coefficients.
for part in ('q','g'):
    a,j,dd=[np.array(row)[:,2:] for row in d[part]]
    for k,(coef,scale) in enumerate([a,j,np.array([2*j[0]-a[0],2*j[1]+a[1]]),dd]):
        sign=-1. if k==3 else 1.
        c=coef*sign
        basis=lambda t:np.array([1.,t,t*t])
        lo,hi=z(1.),z(2.)
        def lowval(c):
            pts=[lo,hi]
            if c[2]>0:pts.append(np.clip(-c[1]/(2*c[2]),lo,hi))
            return min(c@basis(t) for t in pts)
        rflip=c@basis(hi)/(scale@basis(hi))
        print(part,'AJBD'[k],'right-end sign radius',rflip)
        assert lowval(c)>0
        for tol in [.5,.25,0.]:
            ratio=2.**(targets[k]-tol-corr()[k])
            w=basis(lo)-ratio*basis(hi)
            r=-(c@w)/(scale@abs(w))
            witness=c+r*scale*np.sign(w)
            assert abs(witness@w)<1e-12 and 0<r<rflip and lowval(witness)>0
            from math import erfc
            print("conditional one-sided p upper",.5*erfc(r/sqrt(2)))
            print('target minus',tol,'necessary box radius',r,'minimum',lowval(witness),'signed coefficients',witness)
        if k<2:
            for radius in [1.,2.]:
                if lowval(c-radius*scale)>0:
                    from itertools import product
                    cc=c+radius*scale*np.array(list(product([-1.,1.],repeat=3)))
                    p=np.log2((cc@basis(lo))/(cc@basis(hi)))+corr()[k]
                    print('box',radius,'slope range',p.min(),p.max())
