"""SPDX-License-Identifier: Apache-2.0
Grouped predictions from digitized Fullerton & Berthier simulation data.
"""
from pathlib import Path
import numpy as np

data = np.loadtxt(Path(__file__).with_name("derived.tsv"),skiprows=1)
g,f,s,m,l = data.T
tol = np.max(abs(m-l-s))
print("paired",len(s),"largest log10 cross-panel error %.5f"%tol)
assert len(s)==93 and tol<.003
keep = f<g
g,f,s=g[keep],f[keep],s[keep]
print("decompression pairs",len(s),"preparations",len(np.unique(g)))

def predictors(g,f):
    return (1-f/g)[:,None]*np.stack((np.ones(len(f)),f-20,g-30,(f-20)*(g-30)),axis=1)

def solve(X, y):
    return np.linalg.lstsq(X,y,rcond=None)[0]

def cv(X,groups):
    y = np.zeros(len(g))
    for tag in np.unique(groups):
        out = groups==tag
        y[out]=X[out]@solve(X[~out],s[~out])
    return y

def report(r):
    return " ".join("%.4f"%v for v in [np.sqrt(np.mean(r*r)), np.median(abs(r)), max(abs(r))])

X=predictors(g,f)
b=solve(X,s)
print("coefficients",*[round(i,6) for i in b])
print("CV log10 RMSE, median absolute, max absolute")
for label,groups in [("preparation",g),("melting",f)]:
    for name,model in [("jump only",X[:,:1]),("linear",X[:,:3]),("interaction",X)]:
        print(label,name,report(cv(model,groups)-s))
oos=cv(X,g)
for p in np.unique(g):
    mask=g==p
    print("preparation",p,"size",mask.sum(),"CV errors",report(oos[mask]-s[mask]))
i = np.argmax(s)
print("largest observed ratio at",g[i],f[i],"log10 observed %.5f left-out %.5f fitted %.5f"%
      (s[i],oos[i],(X@b)[i]))
print("paired pressure and volume path examples at pf=20.65")
for p in (25.70,30.47,33.90,38.52):
    y = predictors(np.array([p]),np.array([20.65]))@b
    SP=10**y[0]
    SV=(SP**(-3)+(1-SP**(-3))*100**(-3))**(-1/3)
    print("pg %.2f SP %.3f SV %.3f"%(p,SP,SV))
assert np.sqrt(np.mean((oos-s)**2))<.15
# Sensitivity to legend digitization, one perturbation per color.
rng=np.random.default_rng(16133)
levels,idx=np.unique(g,return_inverse=True)
rms=[]
for _ in range(200):
    gj=g+rng.uniform(-.05,.05,len(levels))[idx]
    test=cv(predictors(gj,f),g)
    rms.append(np.sqrt(np.mean((test-s)**2)))
print("legend sensitivity, CV RMSE range over 200 draws %.4f %.4f"%(min(rms),max(rms)))
# Compare crossover factors for the observed range of compressed exponents.
ratios = [(2-100**(-gamma))**(-1/gamma) for gamma in (2.8,3,4.2)]
assert [round(z,2) for z in ratios] == [.78,.79,.85]
