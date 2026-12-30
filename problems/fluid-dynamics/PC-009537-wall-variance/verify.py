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

print('near wall')
for hi in (35,40,45,50,55,60):
    compare(20,hi,f)
    ix=z<=hi
    print('fit coefficients log and power',np.polyfit(np.log(Y[ix]),f[ix],1),
          np.polyfit(Y[ix]**.25,f[ix],1))
import h5py
fn='LM_Channel_5200_1d_energy_spectra.h5'
root=Path(os.environ.get('LM_DATA_DIR',Path(__file__).parent))
path=root/fn
with open(path,'rb') as stream:
    h=sha256()
    for buf in iter(lambda:stream.read(2**20),b''):h.update(buf)
assert h.hexdigest()=='92cb1394d42d447eb36d39e23bc6b492e8c2ee2a28610257f1fc91bd7f3429f2'
sel=z<=45
def fits(u):
    t=np.log(Y[sel])
    s,a=np.polyfit(t,u,1)
    b,c=np.polyfit(np.exp(t/4),u,1)
    el=s*t+a-u
    ep=b*np.exp(t/4)+c-u
    return np.array([s,b,np.mean(el**2)**.5,np.mean(ep**2)**.5])
def report(label,u):
    print(label,*np.round(fits(u),7))
report('DNS',f[sel])
with h5py.File(path) as Fh:
    zz=Fh['Y_plus'][:]
    keep=(zz>=20)&(zz<=45)
    np.testing.assert_allclose(zz[keep],z[sel],rtol=1e-9)
    tau=Fh['u_tau'][0]
    Re=Fh['Re_tau'][0]
    for axis,cuts in [('kx',(500,1000,2000)),('kz',(100,200,400))]:
        k=Fh[axis][:]
        dk=k[1]-k[0]
        np.testing.assert_allclose(np.diff(k),dk)
        e=Fh['Euu_'+axis][:,keep]*dk/tau**2
        total=e.sum(axis=0)
        rem=f[sel]-total
        print(axis,'max absolute discrepancy',np.max(abs(rem)))
        assert max(abs(rem))<.015
        report('total',total)
        report('profile minus total',rem)
        for cut in cuts:
            ix=k<=2*np.pi*Re/cut
            large=e[ix].sum(axis=0)
            small=e[~ix].sum(axis=0)
            np.testing.assert_allclose(fits(small)[:2]+fits(large)[:2],fits(total)[:2],atol=1.e-10)
            report(str(cut)+' short',small)
            report(str(cut)+' long',large)
        if axis=='kx':ref=total
        else:print('axis discrepancy',max(abs(total-ref)))
    assert max(abs(total-ref))<1.e-11

pairs={
'0550':('5f5aa9f476525388897235794b1e8eaac3e67dce868392ee6e01a48d651f2d12','6e56f48957c81f6b1bb50dc772fc17f61eb8554049e7a8f663e3ad07a64bdacd'),
'1000':('49af700da7b044dd9559b807dfe0bfbea0a74b74c9369acf06b716ec7e339f14','a954c18f7bce35eced212d3ec30a617da408df3e17829eac6a8bb30323a12caa'),
'2000':('47fff705bd69c7337d9105fd96cee5837688a989d264a89987d03b7a4c73346f','b24ef3f48b27c2ebf400459c4896ec213384cb721278c72af8e89338420e49ff')}
for case,(vh,eh) in pairs.items():
    base='LM_Channel_'+case+'_'
    vp=root/(base+'vel_fluc_prof.dat')
    ep=root/(base+'1d_energy_spectra.h5')
    assert sha256(vp.read_bytes()).hexdigest()==vh and sha256(ep.read_bytes()).hexdigest()==eh
    Y,z,f=np.loadtxt(vp,comments='%')[:,:3].T
    sel=(z>=20)&(z<=45)
    report(case+' DNS',f[sel])
    with h5py.File(ep) as Fh:
        np.testing.assert_allclose(Fh['Y_plus'][:][sel],z[sel])
        for axis,cut in [('kx',1000),('kz',200)]:
            k=Fh[axis][:]
            e=Fh['Euu_'+axis][:,sel]*k[1]/Fh['u_tau'][0]**2
            short=e[k>2*np.pi*Fh['Re_tau'][0]/cut].sum(axis=0)
            total=e.sum(axis=0)
            print(axis,'n and profile difference',sel.sum(),max(abs(total-f[sel])))
            report('total',total)
            report('short',short)
            report('long',total-short)
