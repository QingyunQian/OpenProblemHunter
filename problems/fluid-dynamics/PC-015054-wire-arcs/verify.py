"""Re-read the three raster figures in the publisher PDF. Requires NumPy, pdfimages."""
# SPDX-License-Identifier: Apache-2.0
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import sys
import numpy as np

pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == "d16744afa7e320c793a4f740c4f02984497ddef123d9483cf16aa01875c5af81"


def load(path):
    with path.open("rb") as file:
        assert file.readline().strip() == b"P6"
        w, h = map(int, file.readline().split())
        assert file.readline().strip() == b"255"
        return np.frombuffer(file.read(), dtype=np.uint8).reshape(h, w, 3).astype(float)


with TemporaryDirectory() as tmp:
    run(["pdfimages", "-f", "6", "-l", "7", str(pdf), tmp+"/img"], check=True)
    f4, f5, f6 = [load(Path(tmp)/("img-%03d.ppm" % i)) for i in range(3)]
assert [t.shape[:2] for t in (f4, f5, f6)] == [(536,1382),(367,1382),(626,1181)]


def circle(mask):
    y, x = np.where(mask)
    a, b, c = np.linalg.lstsq(np.c_[2*x, 2*y, np.ones_like(x)], x*x+y*y, rcond=None)[0]
    return np.array([a,b]), np.sqrt(a*a+b*b+c)


np.set_printoptions(precision=5)
for contrast in (20, 55, 90):
    r,g,b = f4.transpose(2,0,1)
    region = np.indices(r.shape)[1] > 760
    c0,r0 = circle(region & (r > g+contrast))
    c1,r1 = circle(region & (g > r+contrast))
    dc = np.linalg.norm(c0-c1)
    a = 1-dc/r0
    r = r1/r0
    print("Fig4 contrast / red centre, radius / green centre, radius", contrast, c0, round(r0,4),c1,round(r1,4))
    print("relative centre, radius, inferred alpha/D0, peak/linear", np.array([a,r,1/a,(a+r)/2]))
    if contrast == 20:
        obs = a,r
assert .49 < obs[0] < .51 and .88 < obs[1] < .90


def samples(left, right, contrast=20):
    r,g,b = f5.transpose(2,0,1)
    values = []
    for i in range(left,right):
        rows = np.where((g[:,i]>r[:,i]+contrast) & (g[:,i]>b[:,i]+contrast))[0]
        if rows.size:
            values.append([10**((i-420.5)/235), .1*10**((108-rows.mean())/171)])
    return np.array(values).T


def fit(x0,x1,y0,y1,contrast=20):
    f,v = samples(x0,x1,contrast)
    d0 = v@f/(v@v)
    u,w = samples(y0,y1,contrast)
    a,b = np.polyfit(w*w,w*u,1)
    dev = np.sqrt(np.mean((a*w+b/w-u)**2))
    print("Fig5 windows",x0,x1,y0,y1,contrast,"samples",len(f),len(u))
    print("Fmin Fmax Vmin Vmax D0 alpha beta RMS A/R0",np.array([u.min(),u.max(),w.min(),w.max(),d0,a,-b,dev,d0/a]))
    return d0,a,-b


d0,alpha,beta = fit(220,390,435,490)
d = d0/alpha
assert 0 < d < obs[0] and beta > 0
print("F nN / A / R (both m/s) / R/R0 / peak fraction / F reconstructed at Nyquist apex")
for force in [1.30,1.50,1.70,1.90,2.0]:
    A = force/(2*alpha)
    R = np.sqrt(A*A+beta/alpha)
    v = A+R
    print(np.array([force,A,R,R*2*d0/force,v*d0/force,alpha*v-beta/v]))
    assert abs(force-alpha*v+beta/v)<1e-12
s = sum(obs)/2
force = np.sqrt(beta/(s*(alpha*s/d0-1)/d0))
print("match apex fraction only, F nN and predicted A/R0, R/R0",np.array([force,d,2*s-d]))
for x0,x1,y0,y1,c in [(220,330,435,465,20),(300,400,435,480,20),
                      (220,390,435,520,20),(220,390,435,490,55),
                      (220,390,435,490,90)]:
    fit(x0,x1,y0,y1,c)

# Three distinct occupied horizontal cuts on the branches in the 1.43 K detail.
for y in (214,216,218):
    print("Fig6 row",y,"speed",round(.15*np.exp((177-y)/1160),6))
    for lo,hi in [(680,740),(920,980),(1020,1060)]:
        x = np.where(np.ptp(f6[y,lo:hi,:],axis=-1)>20)[0]+lo
        assert x.size
        print("range pixels, forces nN", [min(x),max(x)],np.exp((np.array([min(x),max(x)])-1016.5)/1502))
