import math
import numpy as np
kT=310*1.380649e-23
sigma=1.67
tr=80*8.8541878128e-12/sigma
def check(a,r,n,c,g,band,s):
    f0,f1=band
    f=np.linspace(f0,f1,10001)*1e6
    w=2*math.pi*f
    A=math.pi*a*a
    R=2*a/(sigma*r*r)
    H=1j*w*A
    G=n*g
    load=G+1j*w*n*c
    E=H*(1+1j*w*tr)/(1+R*G+1j*w*(tr+R*n*c))
    assert (np.diff(abs(E))>0).all()
    def rms(z):
        p=abs(z)**2
        return s*1e-12*math.sqrt((p[1:].mean()+p[:-1].mean())*(f[-1]-f[0])/2)
    V=rms(E)
    I=G*V*V/.010
    score=I*math.sqrt(6*3600/(2*kT*G))
    threshold=s*math.sqrt(f1-f0)*1e-3/math.sqrt(score)*1000
    bound=(A*s*1e-12*math.sqrt(f[-1]-f[0])*math.hypot(1,w[-1]*tr)/(R*n*c))**2/.010*math.sqrt(6*3600*G/(2*kT))
    assert score<bound
    print('%d-%d %5d'%(f0,f1,n),*(format(q,'.7g') for q in (rms(H),rms(E*load),V,score,threshold,bound)))
print('MHz N emf_V total_A cell_V detectability threshold_nT analytic_upper')
for b,s in [((75,85),2.53),((140,150),2.813),((235,245),3.601)]:
    for n in (1,100,1000):check(.002,.0002,n,5e-12,1e-7,b,s)
print('upper geometry, higher conductance, lower capacitance')
check(.003,.00025,1,3e-12,1e-6,(75,85),2.53)
