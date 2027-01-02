"""Run after post.cpp. The sampled decay time is relative to t=1850."""
import numpy as np
a=np.loadtxt("post.dat").reshape(12,-1,10)
assert a.shape[1]==356
for line in a:
    p,n,_,_,ramp=line[0,:5]
    assert abs(line[:,9]).max()<1e-8
    b=line[185:]
    def crossing(i):
        q=np.where(b[:,i]<=b[0,i]/np.e)[0]
        return int(q[0]*10) if len(q) else '-'
    print('%d %3d %3d initial %.6f %.6f, times %s %s, low modes %.6f, final total %.6f'%(
        p,n,ramp,b[0,6],b[0,7],crossing(6),crossing(7),max(b[:,8]),b[-1,7]))
