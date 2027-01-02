"""Small-signal and packet calculations. Python 3, NumPy and SciPy."""
import numpy as np
from scipy.special import wofz
from scipy.optimize import root
from scipy.integrate import cumulative_trapezoid
om=2*np.pi*9000
k0=2*np.pi/100
def mode(k,T,b=0.025,h=1,u=5.0):
    def eq(z):
        s=k*k
        for n,v,t,m in [(1,0,1,1),(b,u,h,1),(1+b,u*b/(1+b),T,1/1836)]:
            a=(complex(*z)-v)*np.sqrt(m/(2*t))
            s+=n/t*(1+1j*np.sqrt(np.pi)*a*wofz(a))
        return [s.real,s.imag]
    r=root(eq,[np.sqrt(T+3),0],tol=1e-11)
    assert np.linalg.norm(eq(r.x))<1e-10
    return k*complex(*r.x)
print('Table-like state gamma',mode(k0,6.5,h=2.75,u=6.63).imag)
for k in (k0/2,k0,2*k0):
    for T in [10,9,8,7,6.5,6,5.5]:
        w=mode(k,T)
        print("k %.5f T %4.1f phase %.5f gamma %+.7f signed ms %+.3f"%
              (k,T,w.real/k,w.imag,1000/om/w.imag))
for s in (0.002,0.01,0.03,0.1):
    times=np.linspace(0,s+0.1,1201)
    w=np.array([mode(k0,10-3.5*min(t/s,1)) for t in times])
    loga=om*cumulative_trapezoid(w.imag,times,initial=0)
    j=loga.argmax()
    ix=np.where(loga[j:]-loga[j]<=-1)[0]
    print("ramp ms",s*1000,"peak to 1/e ms",round(1000*(times[j+ix[0]]-times[j]),3) if len(ix) else None)
E=0.002
print("bounce period ms",2*np.pi*1000/(om*np.sqrt(E*k0)))
for L in [5,10,30,100,200]:
    dk=k0/L
    shift=(mode(k0+dk,10).real-mode(k0-dk,10).real)/2
    print("waves and phase mixing ms",L,round(1000*np.sqrt(2)/om/shift,3))
print("critical ramp ms at flat E (max slope criterion)")
print(3500*max(abs((mode(k0,T+0.001)-mode(k0,T-0.001)).real/(0.002*k0))
      for T in np.linspace(6.5,10,301))/(E*om))
