cat > diagnostic.py <<'PY'
"""Separate diagnostic. Uses the oscillator matrix exponential, not the Fock recurrence."""
import numpy as np,json
from scipy.linalg import expm
from scout import M
b=.35; B=.113; a=.226; r=np.arctanh(-.05); p=(.9+.1*b*b)**2
G=M(b,B)/p
V=np.zeros((5,5));V[:3,:3]=G[:3,:3]
V[3:,:3]=G[3,:3]/2
V[:3,3:]=V[3:,:3].T
V[3,3]=V[4,4]=G[3,3]/2
d=10
c=np.diag(np.sqrt(np.arange(1,40)),1)
U=(expm(a*(c.T-c))@expm(r*(c.T@c.T-c@c)/2))[:d,:3]
W=np.array([np.kron(U[:,j],U[:,i]) for j,i in [(0,0),(1,1),(2,2),(2,0),(0,2)]])
l=np.subtract.outer(np.arange(d),np.arange(d)).ravel()
rho=(W.T@V@W)*(l[:,None]==l)
print('cutoff mass',rho.trace())
out=dict(kind='fock_output',m=2,eps=np.sqrt(47/1728),r=np.arctanh(.5),cutoff=d-1,
   p_success=p,rho_input_pt_norm=1.8,tau_real=(rho/rho.trace()).tolist())
with open('diagnostic.json','w') as f:json.dump(out,f)
PY
python3 -B diagnostic.py
python3 -IB ../v32.py --check-json diagnostic.json |tee verdict.txt
