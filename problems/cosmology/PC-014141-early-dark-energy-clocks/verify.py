import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.special import ndtr,ndtri,roots_legendre
from scipy.stats import qmc
# Table 1, Boylan-Kolchin & Weisz
h0,om=71.01,.3022
tc,sc=13.246,.17
def clock(H,Om,F,theta,zc):
    Or=4.18e-5/(H/100)**2
    xc=-np.log1p(zc)
    lam=1-Om-Or
    def std(x):
        return Om*np.exp(-3*x)+Or*np.exp(-4*x)+lam
    bc=std(xc)
    def U(th):return (1-np.cos(th))**3
    def integ(par,stop,grid=False):
        m,b=np.array([bc**.5,bc])*np.exp(par)
        def flow(x,y):
            t,q,age=y
            h=np.sqrt(std(x)+b*(.5*q*q+U(t)))
            return [m*q/h,-3*q-m*3*(1-np.cos(t))**2*np.sin(t)/h,977.79222168/(H*h)]
        return solve_ivp(flow,(-26,stop),(theta,0.,0.),rtol=2e-10,atol=1e-13,dense_output=grid,method='DOP853')
    def target(par):
        th,q,_=integ(par,xc).y[:,-1]
        density=.5*q*q+U(th)
        n=(3*Om*np.exp(-3*xc)+4*Or*np.exp(-4*xc))/bc
        return (np.log(np.exp(par[1])*density*(1-F)/F),3*q*q/density-n)
    global_p=np.log([2.85 if theta>3 else 1.7,1.6*F/U(theta)])
    for _ in range(2):
        sol=root(target,global_p,tol=1e-9)
        assert np.linalg.norm(target(sol.x))<1e-7
        global_p=sol.x
        ans=integ(sol.x,0.,True)
        x=np.linspace(-23,0,6001)
        th,q,a=ans.sol(x)
        d=bc*np.exp(sol.x[1])*(.5*q*q+U(th))
        lam=1-Om-Or-d[-1]
        assert abs(d[-1])<1e-5
    peak=max(d/(d+std(x)))
    print('background',H,Om,F,theta,zc,'peak',round(peak,7),'age',round(a[-1],7),'late fraction',d[-1])
    assert abs(peak-F)<1e-4
    return a[-1],lambda z: ans.sol(-np.log1p(z))[2]
age,delay=clock(h0,om,.097,2.553,10**3.61)
assert abs(age-tc)<.015
bf,_=clock(71.15,.3029,.105,2.722,10**3.559)
assert abs(bf-13.210)<.015
for f,t,z in ((.065,1.993,3.49),(.129,3.113,3.73)):
    clock(h0,om,f,t,10**z)
def flat(H,m):
    return 977.79222168/H*2*np.arcsinh(np.sqrt((1-m)/m))/(3*np.sqrt(1-m))
ah=-flat(h0,om)/h0*1.05
am=(flat(h0,om+.0052)-flat(h0,om-.0052))/2
rho=(sc*sc-ah*ah-am*am)/(2*ah*am)
print('age response terms, implied correlation',ah,am,rho)
assert abs(rho)<1
def test(k):
    U=qmc.Sobol(d=8,scramble=True,seed=11382).random_base2(k).T
    z=ndtri(U)
    h=h0+1.05*z[0]
    m=om+.0052*(rho*z[0]+np.sqrt(1-rho*rho)*z[1])
    cos=tc+flat(h,m)-flat(h0,om)
    # formation prior uniform in log(1+z) over z=10..30
    zf=11*(31/11)**U[2:4]-1
    d=np.array([delay(x) for x in zf])*h0/h*np.sqrt(om/m)
    print('draws',1<<k,'formation quantiles',np.round(np.quantile(d,[.16,.50,.84]),4))
    for j,l in enumerate(('full','72-74','72.5-73.5','LCDM')):
        mask=[h>0,(h>=72)&(h<=74),(h>=72.5)&(h<=73.5),h>0][j]
        age=cos if j!=3 else 13.797+.023*z[0]
        ds=d if j!=3 else d*h/67.36*np.sqrt(m/.3153)
        print(l,int(mask.sum()),'mean age and sd',round(age[mask].mean(),4),round(age[mask].std(),4))
        def cases(form,stat1,stat2,sys1,sys2,cor):
            # positive means stars older than available time
            g=13.61+form[0]+stat1*z[4]+sys1*z[6]-age
            s=13.80+form[1]+np.where(z[5]<0,.16,.20)*stat2*z[5]+sys2*(cor*z[6]+np.sqrt(1-cor**2)*z[7])-age
            av=.62*g+.38*s
            return np.array([(v[mask]<0).mean() for v in (g,s,av)])
        for tag,args in [('nominal',(ds,.25,1,.23,.4,0)),
                         ('shared',(ds,.25,1,.23,.4,1)),
                         ('early',([.1,.1],.25,1,.23,.4,1)),
                         ('late',([.35,.35],.25,1,.23,.4,1)),
                         ('common formation',([ds[0],ds[0]],.25,1,.23,.4,1)),
                         ('wider',(ds,.25,1,.46,.8,1))]:
            p=cases(*args)
            print(tag,np.round(p,5),'signed normal',np.round(-ndtri(p),3))
test(17)
test(19)
