import hashlib, os, subprocess, tempfile, urllib.request
from pathlib import Path
import numpy as np

def data():
    if 'WAVE_DATA_DIR' in os.environ:
        pdf=(Path(os.environ['WAVE_DATA_DIR'])/'wavecor.pdf').read_bytes()
    else:
        url='https://arxiv.org/pdf/2601.21520'
        with urllib.request.urlopen(url,timeout=180) as u:
            pdf=u.read()
    assert hashlib.sha256(pdf).hexdigest()=='2251b48a580acf7542eed575a7adb36510b46f68e9b671ae0ef2f9ac74b8e4f9'
    with tempfile.TemporaryDirectory() as d:
        (Path(d)/'wave.pdf').write_bytes(pdf)
        subprocess.run(['pdfimages','-f','8','-l','8','wave.pdf','map'],cwd=d,check=True)
        with (Path(d)/'map-000.ppm').open('rb') as f:
            assert f.readline().strip()==b'P6'
            assert f.readline().split()==[b'2328',b'870']
            assert f.readline().strip()==b'255'
            return np.frombuffer(f.read(),np.uint8).reshape(870,2328,3)
a=data()
cs=np.sqrt(.005*5/3)
zgrid=np.arange(.2,.651,.025)
def analyze(P=7.1,start=14.,reg=0):
    mod=[]
    for z in zgrid:
        i=np.arange(round(136+start*683/30),815)
        t=(i-136)*30./683
        r=a[round(477-152.5*z),i].astype(float)
        p=a[round(475-152.5*z)+reg,i+742+reg].astype(float)
        ok=(r.max(axis=1)>245)&(p.max(axis=1)>245)
        rho=1+.5*(r[:,0]-r[:,2])/255
        pre=1+(p[:,0]-p[:,2])/255
        assert np.all(rho[ok]>.1) and np.all(pre[ok]>.1)
        signals=np.array([rho,pre,rho**2,rho*pre,rho**3/np.maximum(pre,.01),
                          (pre-1)*.005/cs]).T
        phase=2*np.pi*t/P
        B=np.array([np.ones_like(t),t-t.mean(),np.cos(phase),np.sin(phase),
                    np.cos(2*phase),np.sin(2*phase)]).T
        fit=np.linalg.lstsq(B[ok],signals[ok],rcond=None)[0]
        mod.append([fit[2]-1j*fit[3],fit[4]-1j*fit[5]])
    return np.array(mod)
def phase_speed(m,P,q=1):
    ph=np.unwrap(np.angle(m[:,q-1]),axis=0)
    co=np.polyfit(zgrid,ph,1)
    return -2*np.pi*q/P/co[0],np.sqrt(np.mean((ph-np.outer(zgrid,co[0])-co[1])**2,axis=0))
np.set_printoptions(precision=5)
for P,t,r in [(7.1,14,0),(7.1,14,-1),(7.1,14,1),(8.1,14,0),(7.1,16,0)]:
    m=analyze(P,t,r)
    print('P, t_start, pixel shift',P,t,r,'half-period apparent speeds then phase RMS: rho,p,I0,I+1,I-1,acoustic',phase_speed(m,P,2))
    print('median amplitudes P, P/2',np.median(abs(m),axis=0))
m=analyze()
for j in (0,4,8,12,16):
    print('z',round(zgrid[j],2),'amplitudes P and P/2',abs(m[j]))
speed,rms=phase_speed(m,7.1,2)
assert np.all((speed>.13)&(speed<.16)) and max(rms)<.2
# Momentum-only straight untwisted spine projection at the second harmonic.
u=-.005*np.gradient(m[:,1,1],zgrid)/(1j*4*np.pi/7.1)
for theta in [0,30,60,90]:
    ang=np.radians(theta)
    print('view',theta,'projected equilibrium slow speed, median acoustic Doppler',
          round(cs*np.sin(ang),6),round(np.median(abs(m[:,1,-1]))*np.cos(ang),6))

# Same photospheric-side leg, cylinder of radius .05, impact zero through z=.425.
# Integrate the linear fluctuating component with uniform equilibrium emissivity.
for theta in (15,30,60,90):
    ang=np.radians(theta)
    z=.425+.05/np.tan(ang)*np.linspace(-1,1,201)
    def mean(y):
        return np.trapezoid(np.interp(z,zgrid,y),dx=1/200)
    v=np.cos(ang)*mean(u)
    q=mean(m[:,1,2])
    print('chord',theta,'I0 harmonic, momentum Doppler, cosine phase alignment',
          round(abs(q),6),round(abs(v),6),
          round(float((v*q.conjugate()).real/abs(v*q)),4) if theta<90 else 'null')
assert np.cos(np.pi/2)<1.e-14
