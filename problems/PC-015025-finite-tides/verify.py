from math import pi,sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
import subprocess,io
c=299792.458
m=1.4*4.925490947e-6
def bsk(w,l):
    return w*c/(2*pi),w*sqrt(15*l/(4*pi*m*c))
def point(x,y):
    f=500+500*((x-54.316)/.57985-127.047297)/(208.210529-127.047297)
    h=10**(((312.601-y)/.57985-218.246475)/(275.157746-218.246475))
    return f,.01*(f/600)*sqrt(h/.24)*12
cases={'B2':bsk(.0039057097,.36797),'B1':bsk(.00577308945,2.18507),
       'Bc':bsk(.00643829,.0594),'N1':point(130.730754,211.771127),
       'N2':point(144.958666,217.528901),'Q1':point(143.490214,189.615166)}
def mismatch(f,ph):
    df=f[1]-f[0]
    a=f**(-7/3)/((65/f)**4+1+(f/400)**2)
    a[[0,-1]]*=.5
    a/=a.sum()
    b=2*pi*(f-a@f)
    # bracket every global maximum of the squared discrete match.
    n=64*2**int(np.ceil(np.log2(len(f))))
    dt=1/(df*n)
    spec=abs(np.fft.fft(a*np.exp(1j*ph),n))**2
    var=a@(b*b)
    trial=np.where(spec>=spec.max()-var*(dt/2)**2-1e-13)[0]
    ts=(np.where(trial>n//2,trial-n,trial))*dt
    left,right=min(ts)-dt*.50001,max(ts)+dt*.50001
    # P'' < 0 over the whole interval by a third derivative bound
    def z(t):
        h=a*np.exp(1j*(ph-t*b))
        return h.sum(),h@(-1j*b),h@(-b*b)
    u,v,w=z((left+right)/2)
    curv=2*((w*u.conjugate()).real+abs(v)**2)
    assert curv+2*var*2*pi*(f[-1]-f[0])*(right-left)/2<0
    def grad(t):
        u,v,_=z(t)
        return (v*u.conjugate()).real
    t=brentq(grad,left,right,xtol=1e-18)
    u=z(t)[0]
    loss=.5*(a@abs(np.exp(1j*(ph-t*b))-u/abs(u))**2)
    return loss,(2*loss)**-.5,t
def case(label,r,rq,lo,df,angle,fac,save=False):
    out=subprocess.check_output(['./integrate',*map(str,(r,rq,lo,df,angle,fac))],text=True)
    D,s,I=map(float,out.splitlines()[0][1:].split())
    mn,mx,err=map(float,out.splitlines()[-1][1:].split())
    f,en,j,t,p=np.loadtxt(io.StringIO(out),unpack=True)
    assert abs(4*I/D-(32/5)*.25**2*(2*m*pi*r)**(10/3)/(pi*r))<1e-17
    def crossing(x):
        i=np.where(en>=x)[0][0]
        return brentq(CubicSpline(f,en-x),f[i-1],f[i])
    l,h=map(crossing,(.1,.9))
    def time(x):
        return -3*r/(8*s*s)*(x/r)**(-8/3)+CubicSpline(f,t)(x)
    width=time(h)-time(l)
    cut=f>=80
    impulse=-2*pi*D*np.maximum(f-r,0.)
    if save:
        np.savetxt(label+'.tsv',np.array([f,en,j,t,p,impulse]).T[::int(1/df)],fmt='%.11g',delimiter='\t',
              header='Hz\tE/E_sp\tJ/J_sp\tdelta_t_s\tPsi_finite\tPsi_impulse')
    mat=np.array([mismatch(f[cut],arr[cut]) for arr in [p,impulse,p-impulse]])
    print(label,'r, RQ, s, D, range, defect',*(f'{x:.8g}' for x in [r,rq,s,D,mn,mx,err]))
    print('edges, widths (Hz,ms), Psi(r), Psi(1300), Emax',*(f'{x:.8g}' for x in [l,h,h-l,width*1000,CubicSpline(f,p)(r),p[-1],max(en)]))
    for which,row in zip(['F0','I0','FI'],mat):
        print(which,'loss rho time',*(f'{x:.10g}' for x in row))
    return np.r_[h-l,width,mat[:,0]]
if __name__=='__main__':
    for name,(r,rq) in cases.items():
        coarse=case(name,r,rq,60,.25,.11,1)
        fine=case(name,r,rq,60,.125,.055,.5,True)
        early=case(name,r,rq,45,.125,.055,.5)
        print('relative change mesh/start',np.max(abs(coarse/fine-1)),np.max(abs(early/fine-1)))
        if name in ('N2','Q1'):
            case(name+'-alt',r,rq/sqrt(2),60,.125,.055,.5)
