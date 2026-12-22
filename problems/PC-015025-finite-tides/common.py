"""A finite-band phase slope convention and a common-advance sharp control."""
from verify import cases, mismatch, np, pi, subprocess, io, sqrt

def controls(f,p,D,r):
    h=-2*pi*np.maximum(f-r,0)
    good=f>=80
    def metric(a):
        return mismatch(f[good],a[good])[:2]
    for begin in (1100,1150,1200):
        tail=(f>=begin)&(f<=1300)
        x=f[tail]-f[tail].mean()
        late=-(x@p[tail])/(2*pi*(x@x))
        assert late>0
        residual=p-late*h
        assert abs(x@residual[tail]/(x@x))<1e-12
        print(begin,'ms, I_late vs 0 (loss,rho), F vs I_late (loss,rho)',
              *(format(y,'.10g') for y in (late*1000,*metric(late*h),*metric(residual))))
    return late,metric(late*h)[1],metric(residual)[1]

if __name__=='__main__':
    r,L=cases['Q1']
    for scale in (1,1/sqrt(2)):
        runs=[]
        for df,ang,fac in ((.25,.11,1),(.125,.055,.5)):
            s=subprocess.check_output(['./integrate',*map(str,(r,L*scale,60,df,ang,fac))],text=True)
            D=float(s.splitlines()[0][1:].split()[0])
            f,_,_,_,p=np.loadtxt(io.StringIO(s),unpack=True)
            print('L,df,analytic ms',L*scale,df,1000*D)
            runs.append(controls(f,p,D,r))
        print('max relative grid change',max(abs(np.array(runs[0])/runs[1]-1)))
        assert np.allclose(*runs,rtol=.002,atol=0)
