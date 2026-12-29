"""Linear background profiling in the orbital helium data. SPDX-License-Identifier: Apache-2.0"""
from pathlib import Path
import numpy as np
from scipy.stats import t as student
from itertools import product

t,c,s=np.loadtxt(Path(__file__).with_name('normal.csv'),delimiter=',').T[2:]
# Table II joint anchor rows alpha, A-, B-.
anchors=[(-.01264,5.6537,460.19),(-.01321,5.695,443.76),
         (-.01254,5.6458,463.11),(-.01264,5.6537,460.20),
         (-.01278,5.6623,455.80),(-.01269,5.657,458.55),
         (-.01323,5.697,443.27),(-.01275,5.662,456.89)]
def profile(mode='free',anchor=0,floor=.6,keep=None,da=0.,delta=.529,
            high=0.,slope=0.,tshift=0.,return_row=False):
    a,A,B=anchors[anchor]
    u=t-tshift/2.1768
    j=np.ones(len(u),bool) if keep is None else keep
    if floor is None:
        w=np.ones(len(t))
    else:
        w=1/np.maximum(s,floor)
    F=A*u**(-a)*(1+high*u**delta)
    r=c-B-da-F/a-slope*u
    X=[-F]
    if mode!='common':X.append(np.ones(len(t)))
    if mode=='Wegner':X.append((u/1e-6)**(delta-a))
    if mode=='linear':X.append(u/1e-6)
    X=np.stack(X,axis=1)
    H=X[j]*w[j,None]
    y=r[j]*w[j]
    L=np.linalg.pinv(H)
    coeff=L@y
    resid=y-H@coeff
    lev=(H*L.T).sum(1)
    hc=np.sqrt(((L[0]*resid/(1-lev))**2).sum())
    if return_row:return coeff,L[0]*w[j],resid,H
    return coeff[0],hc,coeff[1] if mode!='common' else da,np.dot(resid,resid)
def show(mode,**opts):
    ans=profile(mode,**opts)
    print(mode,opts.get('floor',.6),*[f'{z:.4f}' for z in ans])
def joint(free,fminus=.02,fplus=.6,delta=.529,regular=False,high=0.,top=1e-2):
    from scipy.optimize import least_squares
    # Reconstruct the cold branch from percentage deviations about Table II, row 1.
    x,y,b=np.loadtxt(Path(__file__).with_name('lower.csv'),delimiter=',').T[2:]
    x,y,b=[z[x<top] for z in (x,y,b)]
    a,A,B=anchors[0]
    C0=B+A/a*x**(-a)*(1-.0157*x**.529+.3311*x**1.058)
    cm=C0*(1+y/100)
    err=C0*np.maximum(fminus,b)/100
    def residual(z):
        alpha,Am,Bm,ac,bc,P=z[:6]
        low=Bm+Am/alpha*x**(-alpha)*(1+ac*x**delta)
        low+=bc*x if regular else Am*bc/alpha*x**(2*delta-alpha)
        hi=Bm+(z[6] if free else 0)+Am*(1/alpha-P)*t**(-alpha)*(1+high*t**delta)
        return np.r_[(low-cm)/err,(hi-c)/np.maximum(s,fplus)]
    z0=[a,A,B,-.0157,-130 if regular else .3311,4.154]+([0] if free else [])
    p=least_squares(residual,z0,x_scale='jac',max_nfev=5000,
                    ftol=1e-11,xtol=1e-11,gtol=1e-11)
    assert p.success
    m=np.linalg.pinv(p.jac)
    lev=(p.jac*m.T).sum(1)
    se=np.linalg.norm(m[5]*p.fun/(1-lev))
    return np.array([p.x[0],p.x[5],se,p.x[6] if free else 0.,2*p.cost])

def run():
    print('joint fits: change, free B+, alpha P HC3 dB weighted RSS')
    for key,opts in [('base',{}),('thin',dict(fminus=.01)),('wide',dict(fminus=.04)),
      ('regular',dict(regular=True)),('d-',dict(delta=.52)),('d+',dict(delta=.538)),
      ('cut',dict(top=.003)),('hot-',dict(high=-.1)),('hot+',dict(high=.1))]:
        for free in [False,True]:
            print(key,free,*['%.6g'%x for x in joint(free,**opts)])

    print('normal bins',len(t),'range',t.min(),t.max())
    print('mode, floor, P, HC3 scale, B+ minus B-, weighted RSS')
    for f in [.4,.6,.8,1,None]:
        for mode in ['common','free']:show(mode,floor=f)
    for mode in ['linear','Wegner']:show(mode)
    print('alternative anchors: common, free')
    for j in range(len(anchors)):
        print(j+1,*[round(profile(m,anchor=j)[0],4) for m in ('common','free')])
    for m in ('common','free'):
        def span(label,values):print(label,'%.4f %.4f'%(min(values),max(values)))
        print(m)
        span('high-side Wegner a+', [profile(m,high=b,delta=d)[0]
          for b,d in product([-.1,.1],[.520,.538])])
        span('regular slope', [profile(m,slope=z)[0] for z in (-200,200)])
        span('plus or minus 1 nK (above side)',[profile(m,tshift=z)[0] for z in (-1e-9,1e-9)])
        span('leave one bin out',[profile(m,keep=np.arange(len(t))!=i)[0] for i in range(len(t))])
        print('without two highest t bins',np.round(profile(m,keep=t<1e-6)[:2],4))
        coef,weights,res,h=profile(m,return_row=True)
        a,A,B=anchors[0]
        # Vertex and tick rounding envelope. Independent shifts bounded per row.
        print('linearized bin readout envelope %.4f'%(np.linalg.norm(weights,1)*.03))
        if m=='free':
            assert abs(weights.sum())<1e-10
            assert abs(coef[0]-profile(m,da=3.0)[0])<1e-10
            # Verify projection formula independently by weighted centering.
            W=h[:,1]**2
            x=-A*t**(-a)
            x-=np.average(x,weights=W)
            yp=c-B-A*t**(-a)/a
            assert abs(np.dot(W*x,yp)/np.dot(W,x*x)-coef[0])<1e-10
            mean=sum(W*t**(-a))/sum(W)
            print('information left',1-mean**2/(sum(W*t**(-2*a))/sum(W)))
            print('weighted slope standard-error inflation',1/np.sqrt(1-mean**2/(sum(W*t**(-2*a))/sum(W))))
            print('conditional HC3 t interval',np.round(coef[0]+np.array([-1.,1.])*student.ppf(.975,18)*profile(m)[1],4))
        else:
            print('dP/dDeltaB',round(-weights.sum(),6))
            for goal in (4.01,4.154,4.20,4.40):
                shift=(goal-coef[0])/(-weights.sum())
                p,_,_,rss=profile('common',da=shift)
                assert abs(p-goal)<1e-10
                print('target P %.3f, required offset %.4f, cost above free minimum %.4f'%(goal,shift,rss-profile('free')[3]))
    print('PASS')
if __name__=='__main__':run()
