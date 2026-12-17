"""Numerical stress tests only. The continuous guarantees are proved separately."""
import numpy as np
z=np.fromfile('out.bin',dtype='<f8').reshape(2048,2)
u=z[:,0];err=abs(z[:,1]-1).max()
print('maximum absolute norm-squared error',err)
print('F at -0.02, 0, +0.02',u[100],u[500],u[900])
print('minimum for 801 static samples inside [-.02,.02]',u[100:901].min())
print('minimum for 1047 biased signed-segment jitters',u[1001:].min())
assert err<1e-10
assert np.max(abs(u[[100,500,900]]-[.995403049200,.999005186619,.996252483937]))<1e-10
assert u[1001:].min()>.995 and u[100:901].min()>.995
assert u[0]<.995 and u[1000]<.995
print('PASS')
