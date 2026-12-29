# SPDX-License-Identifier: Apache-2.0
"""Read the supplied data or regenerated text files with n/4-1 shell columns after four diagnostics."""
import sys
from pathlib import Path
import numpy as np
source = Path(sys.argv[1]) if len(sys.argv)>1 else None
if source is None:
    archive = np.load(Path(__file__).with_name("curves.npz"))
def read(tag):
    z = np.loadtxt(source/(tag+".txt")) if source else archive[tag]
    assert np.all(np.isfinite(z)) and np.all(z[:,4:]>=0)
    return z[(z[:,0]>=20) & (z[:,0]<80)]

dk=2*np.pi/64
# Exact counts and Brinkman factors on a square Fourier lattice.
x,y=np.mgrid[-48:49,-48:49]
d=np.hypot(x,y)
def shell(a):
    return np.bincount(np.rint(d).astype(int).ravel(),weights=a.ravel())[1:40]
count=shell(np.ones_like(d))
response=lambda q:q**2/(.25+q**2)**2
weight=shell(response(d*dk))
i=np.arange(1,40)
q=i*dk


def slope(data,left,right):
    mask=(i>=left)&(i<=right)
    return np.polyfit(np.log(q[mask]),np.log(data[mask]),1)[0]


def measure(z):
    raw=z[:,4:43].mean(axis=0)
    spec=raw*i/count
    reduced=raw/weight
    corrected=reduced*q**3
    return np.array([slope(corrected,1,4),slope(corrected,1,6),slope(spec,1,4),
                     slope(spec,4,8),slope(spec,8,15),slope(spec,15,25),
                     slope(spec,20,30),slope(raw,8,15),slope(spec,12,18),
                     q[np.argmax(spec)],slope(reduced,4,8)])


np.set_printoptions(precision=4,suppress=True)
print("outputs: corrected(1-4,1-6), kinetic (1-4,4-8,8-15,15-25,20-30), raw (8-15), kinetic (12-18), peak q, projected stress (4-8)")
for group in "abcdefg":
    docs=[read(group+str(seed)) for seed in (60,61)]
    d=np.concatenate(docs)
    print(group,"mean |p|^2, pair count, global polarization, pair count SD",np.r_[d[:,1:4].mean(axis=0),np.std(d[:,2])])
    print("estimate",measure(d))
    if group in "defg":
        assert np.all(np.asarray([np.mean(a[:,2]) for a in docs])>1)
        print("two seeds",* [measure(z) for z in docs])
        blocks = np.array([measure(chunk) for z in docs for chunk in np.array_split(z,3)])
        print("block SD",blocks.std(axis=0,ddof=1))
        halves = [measure(np.concatenate([np.array_split(z,2)[k] for z in docs])) for k in range(2)]
        print("half difference",halves[0]-halves[1])
        print("corrected shell stress / mean of first four")
        stress = d[:,4:43].mean(axis=0)/weight
        print((stress/stress[:4].mean())[:8])
for tag in ["d62","g62"]:
    r=read(tag)
    print("refined",tag,r[:,1:4].mean(axis=0),measure(r))
print("mechanical white stress expectation (1-4,4-8)",np.array([slope(weight*i/count,a,b) for a,b in [(1,4),(4,8)]]))
