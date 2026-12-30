"""SPDX-License-Identifier: Apache-2.0
Lee and Moser (JFM 774, 2015) channel DNS. Accepts local copies by filename.
"""
from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256
import os
import io
import numpy as np

digests = {
    "RSTE_uu_prof": "1e4d33e213fbde0baeb5b28389e02ca3c7f3f979c2ae95d3d72e5eed88fd81c1",
    "mean_prof": "18de4d02a11bcdcba1698776d7e1b700b41397da29293216c086d1a2ca4cd0f2",
    "vel_fluc_prof": "df6cf6f39b653396f2cf437db23f60e31935b5be5875853d11bf1ddb95e14285",
}

def load(name):
    f = "LM_Channel_5200_"+name+".dat"
    override = os.environ.get("LM_DATA_DIR")
    p = (Path(override) if override else Path(__file__).parent)/f
    if override and not p.is_file():
        raise FileNotFoundError(p)
    buf = p.read_bytes() if p.is_file() else urlopen(
        "https://turbulence.oden.utexas.edu/channel2015/data/"+f, timeout=60).read()
    a = np.loadtxt(io.BytesIO(buf), comments="%")
    if name=="RSTE_uu_prof":
        global rawR
        rawR=a[(a[:,1]>=12)&(a[:,1]<=65)].T
    if name=="vel_fluc_prof":
        global anchors
        anchors=a[(a[:,1]>=14)&(a[:,1]<20),1:3].T
    rows = a[(a[:,1] >= 20) & (a[:,1] <= 140)]
    if sha256(rows.astype("<f8").tobytes()).hexdigest() != digests[name]:
        raise ValueError("DNS band checksum failed for "+f)
    return rows.T


R = load("RSTE_uu_prof")
F = load("vel_fluc_prof")
U = load("mean_prof")
assert np.allclose(R[:2], F[:2]) and np.allclose(R[:2], U[:2])
Y, z, P, T, V, H, D, E, err = R
f = F[2]
shear = U[3]/(1-Y)
assert np.max(abs(P+T+V+H+D-E-err)) < 1e-12
print("nodes", len(z), "Re_tau %.3f" % np.mean(z/Y))
print("z, shear%, F, production, transport, viscous, pressure-strain, loss, closure")
for level in (20, 24, 30, 50, 80, 110, 140):
    i = np.argmin(abs(z-level))
    print("%.2f %.2f %.4f" % (z[i], shear[i]*100, f[i]),
          " ".join("%.6f" % v[i] for v in [P,T,V,H,E,err]))

# Green integral of a linear interpolant of the measured second derivative.
a, b = z[0], z[-1]
G = (np.minimum.outer(z,z)-a)*(b-np.maximum.outer(z,z))/(b-a)
weights = np.zeros_like(G)
dz = np.diff(z)/6
weights[:, :-1] += dz*(2*G[:, :-1]+G[:, 1:])
weights[:, 1:] += dz*(G[:, :-1]+2*G[:, 1:])
line = f[0]+(z-a)*(f[-1]-f[0])/(b-a)
pieces = np.array([line, weights@P, weights@T, weights@(H+D),
                   -weights@E, -weights@err])
rec = pieces.sum(axis=0)
assert np.max(abs(rec-(line-weights@V))) < 1e-9
print("Max reconstruction errors with V and with unclosed terms only",
      "%.6f %.6f" % (max(abs(rec-f)), max(abs(rec+weights@err-f))))
print("At z nearest 50, chord, P,T,H+D,-E,-closure, summed, observed")
i = np.argmin(abs(z-50))
print(" ".join("%.6f" % v for v in [*pieces[:, i],rec[i],f[i]]))


def compare(lo, hi, g):
    mask = (z>=lo) & (z<=hi)
    t = np.log(Y[mask])
    y = g[mask]
    w = np.ones(len(t))/len(t)
    avg = lambda q: np.dot(w,q)
    norm = lambda q: np.sqrt(avg(q*q))
    def fit(x):
        u = (x-avg(x))/norm(x-avg(x))
        return u, avg(y*u)*u+avg(y)
    u, log = fit(t)
    v, pow4 = fit(np.exp(t/4))
    corr = avg(u*v)
    print("%3d %3d %2d %.6f %.5f %.5f %.5f %.5f" %
          (lo, hi, len(t), corr, norm(y-log), norm(y-pow4),
           norm(log-pow4), np.sqrt(1-corr*corr)*norm(y-avg(y))))
    assert norm(log-pow4) <= np.sqrt(1-corr*corr)*norm(y-avg(y))+1e-10


print("lo hi n predictor_corr log_RMSE power_RMSE fit_difference bound")
for lo,hi in [(20,70),(20,100),(20,140),(30,100),(40,140)]:
    compare(lo,hi,f)
print("Reconstructed profile")
compare(20,100,rec)
compare(20,140,rec)
from scipy.interpolate import CubicSpline
print('near wall')
for hi in (35,40,45,50,55,60):
    compare(20,hi,f)
    ix=z<=hi
    print('fit coefficients log and power',np.polyfit(np.log(Y[ix]),f[ix],1),
          np.polyfit(Y[ix]**.25,f[ix],1))
def digest(x):
    return sha256(x.T.astype('<f8').tobytes()).hexdigest()
assert digest(anchors)=='c8b7be1a3e5f3538730b67f6418d8f41897773e8c9fcb516816881c436d061d5'
assert digest(rawR)=='b1e9661c2fb3e5ca621908945fdb0ffc7b8ff458a2e071c6d44b719675f655fb'
print('anchor rows',anchors,digest(anchors))
print('budget 12 to 65',rawR.shape,digest(rawR))
xx=rawR[1]
terms=rawR[[2,3,5,6,7]]*np.array([-1.,-1.,-1.,-1.,1.])[:,None]
za,fa=anchors
for step in (1,2,3):
    ix=z<=45
    test=z[ix]
    assert xx[0]<=za.min() and xx[::step][-1]>test.max()
    def predict(ar):
        G=CubicSpline(xx[::step],ar[:,::step],axis=1).antiderivative(2)
        slopes,offsets=np.polyfit(za,G(za).T,1)
        pieces=G(test)-slopes[:,None]*test-offsets[:,None]
        return np.vstack([np.polyval(np.polyfit(za,fa,1),test),pieces])
    pieces=predict(terms)
    estimate=pieces.sum(0)
    t=np.log(Y[ix])
    amp=lambda y:np.polyfit(t,y,1)[0]
    print('stride predicted actual slope maxerr rmse',step,amp(estimate),amp(f[ix]),max(abs(estimate-f[ix])),np.mean((estimate-f[ix])**2)**.5)
    print('signed slopes',*[round(amp(part),6) for part in pieces])
    print('slope when held constant above 20')
    for j in (0,1,2,4):
        tmp=terms.copy()
        tmp[j,xx>=z[0]]=tmp[j,np.flatnonzero(xx>=z[0])[0]]
        print(j,amp(predict(tmp).sum(0)))
