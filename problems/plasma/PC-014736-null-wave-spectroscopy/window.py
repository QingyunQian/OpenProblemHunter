import hashlib, os, subprocess, tempfile, urllib.request
from pathlib import Path
import numpy as np


def data():
    if 'WAVE_DATA_DIR' in os.environ:
        pdf = (Path(os.environ['WAVE_DATA_DIR']) / 'wavecor.pdf').read_bytes()
    else:
        url = 'https://arxiv.org/pdf/2601.21520'
        with urllib.request.urlopen(url, timeout=180) as u:
            pdf = u.read()
    assert hashlib.sha256(pdf).hexdigest() == '2251b48a580acf7542eed575a7adb36510b46f68e9b671ae0ef2f9ac74b8e4f9'
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / 'wave.pdf').write_bytes(pdf)
        subprocess.run(['pdfimages', '-f', '8', '-l', '8', 'wave.pdf', 'map'], cwd=d, check=True)
        with (Path(d) / 'map-000.ppm').open('rb') as f:
            assert f.readline().strip() == b'P6'
            assert f.readline().split() == [b'2328', b'870']
            assert f.readline().strip() == b'255'
            return np.frombuffer(f.read(), np.uint8).reshape(870, 2328, 3)


a = data()
cs = np.sqrt(.005 * 5 / 3)


def analyze(zgrid, P=7.1, start=14., reg=0):
    mod = []
    for z in zgrid:
        i = np.arange(round(136 + start * 683 / 30), 815)
        t = (i - 136) * 30. / 683
        r = a[round(477 - 152.5 * z), i].astype(float)
        p = a[round(475 - 152.5 * z) + reg, i + 742 + reg].astype(float)
        ok = (r.max(axis=1) > 245) & (p.max(axis=1) > 245)
        rho = 1 + .5 * (r[:, 0] - r[:, 2]) / 255
        pre = 1 + (p[:, 0] - p[:, 2]) / 255
        assert np.all(rho[ok] > .1) and np.all(pre[ok] > .1)
        signals = np.array([
            rho, pre, rho ** 2, rho * pre,
            rho ** 3 / np.maximum(pre, .01), (pre - 1) * .005 / cs,
        ]).T
        phase = 2 * np.pi * t / P
        B = np.array([
            np.ones_like(t), t - t.mean(),
            np.cos(phase), np.sin(phase),
            np.cos(2 * phase), np.sin(2 * phase),
        ]).T
        fit = np.linalg.lstsq(B[ok], signals[ok], rcond=None)[0]
        mod.append([fit[2] - 1j * fit[3], fit[4] - 1j * fit[5]])
    return np.array(mod)


def phase_speed(m, zgrid, P, q=1):
    ph = np.unwrap(np.angle(m[:, q - 1]), axis=0)
    co = np.polyfit(zgrid, ph, 1)
    return -2 * np.pi * q / P / co[0], np.sqrt(np.mean((ph - np.outer(zgrid, co[0]) - co[1]) ** 2, axis=0))


np.set_printoptions(precision=5)


for lo,hi in [(.2,.65),(.7,1.),(1.05,1.50)]:
    z=np.arange(lo,hi+.001,.025)
    for P,start in [(7.1,14),(7.1,16),(7.1,17),(7.1,18),(10,14),(14,14)]:
        m=analyze(z,P,start)
        x,y=abs(m[:,:,2]).T
        speed,rmse=phase_speed(m,z,P)
        print('band',lo,'P',P,'start',start,'n',len(z),'med1 med2 max2 n2>1 speed phase_err',*np.round([np.median(x),np.median(y),max(y),sum(y>x),speed[2],rmse[2]],6))
# Resolution-preserving holdout comparison. Same linear trend in both models.
P=7.1
for lo,hi in [(.2,.65),(.7,1.),(1.05,1.50)]:
    z=np.arange(lo,hi+.001,.025)
    losses=[]
    for h in z:
        i=np.arange(round(136+14*683/30),815)
        t=(i-136)*30./683
        r=a[round(477-152.5*h),i].astype(float)
        p=a[round(475-152.5*h),i+742].astype(float)
        ok=(r.max(axis=1)>245)&(p.max(axis=1)>245)
        train=ok&(t<22.7)
        test=ok&(t>=22.7)
        y=(1+.5*(r[:,0]-r[:,2])/255)**2
        q=2*np.pi*t/P
        X=np.column_stack((t**0,t-20,np.cos(q),np.sin(q),np.cos(2*q),np.sin(2*q)))
        def error(mask):
            y0=y[test]
            design=X[:,mask]
            coeff=np.linalg.lstsq(design[train],y[train],rcond=None)[0]
            return np.sqrt(np.mean((design[test]@coeff-y0)**2))
        losses.append([error(list(range(j))) for j in (1,2,4,6)]+[error([0,2,3,4,5])])
    a1=np.array(losses)
    print("holdout",lo,"n",len(z),"median rmse",np.median(a1,axis=0),"full beats trend, mean",sum(a1[:,3]<a1[:,1]),sum(a1[:,3]<a1[:,0]),"no trend beats mean",sum(a1[:,4]<a1[:,0]))
