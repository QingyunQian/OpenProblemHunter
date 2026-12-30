import numpy as np
from verify_all import S2_T,S2_SIG_PK_CODE,fit_qnm_modes
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline,Akima1DInterpolator,PchipInterpolator,make_interp_spline
A=np.array([.007633,.008996,.009562,.010083,.04899,.05875,.06616,.07049,.07386])
B=np.array([.0004411,.0005226,.0005522,.0005808,.004006,.005089,.006077,.006739,.007579])
for a in (1.0419,2.2794/1.49,2.2794):
    def errors(x):return abs(x[0]*A+a*np.exp(1j*x[1])*A*A)/B-1
    fit=min([least_squares(errors,[.058,p]) for p in np.linspace(0,np.pi,24)],key=lambda z:z.cost)
    print(a,fit.x,np.sqrt(np.mean(fit.fun**2)),fit.fun)
w=.3736716844-.0889623157j
v=.3467109969-.2739148753j
f=[w,v,.3010534546-.4782769832j,2*w]
for typ in [CubicSpline,Akima1DInterpolator,PchipInterpolator]:
    t=np.linspace(8.2,38.4,3021)
    t=t[(t>=15)&(t<=max(S2_T))]
    y=1.3*typ(S2_T,S2_SIG_PK_CODE)(t)
    m,_=fit_qnm_modes(t,y,f)
    for tone in (w+.3132825-.170001j,w+v):
        z,c=fit_qnm_modes(t,y,f+[tone])
        print(typ.__name__,tone,m/z,abs(c[3])/abs(c[0])**2)
