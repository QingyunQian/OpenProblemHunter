"""SPDX-License-Identifier: Apache-2.0
Synthetic correlation and measurement geometry checks.
"""
import numpy as np

q = np.array([1e-4,1e-3,1e2,1e3])
C = (1+q*q)**(-1.5)
# Thin-section integral with k_z = q tan(theta).
theta = np.pi*((np.arange(65536)+.5)/65536-.5)
plane = np.array([np.pi*np.mean((1+np.sin(theta)**2)*
                   (1+(v/np.cos(theta))**2)**(-1.5)) for v in q])
print("Low and high slopes in matched shell conventions")
for name, y, lo, hi in [
    ("bulk 3D", C, 0,-3),
    ("thin optical plane, 2D ring",plane,0,-3),
    ("selected vertical mode, 2D ring",C/q,-1,-4),
    ("planar direct polar, 2D ring",q*C,1,-2),
    ("screened mixed, 2D ring",q*np.exp(-q*q)+q**3*C/(1+q*q)**2,1,-4)]:
    slopes = np.diff(np.log(y))/np.diff(np.log(q))
    print(name, "%.5f %.5f" % (slopes[0],slopes[2]))
    assert abs(slopes[0]-lo)<.005 and abs(slopes[2]-hi)<.005

# Two scalar already-transferred contributions, same total power.
ones = np.ones(2)
for Cp,Cq in ((.01,.99),(.99,.01),(.5,.5)):
    M = np.diag([Cp,Cq])
    total = ones@M@ones
    omitted = []
    for i in (0,1):
        projected = (ones@M[:,i])**2/M[i,i]
        omitted.append(1-projected/total)
    print("power",total,"missing from polar and nematic",*[round(v,4) for v in omitted])
    assert np.allclose(omitted,[Cq,Cp])

# Hidden polar state contributes dynamically despite a pure tensor output.
F = np.array([[.5,0.],[.6,.3]])
noise = np.eye(2)-F@F.T
assert min(np.linalg.eigvalsh(noise))>0
gain = (F@F.T)[1,1]-F[1,1]**2
print("extra one-step predictive power from hidden polarization",round(gain,4))
assert abs(gain-.36)<1e-12
print("All checks passed.")
