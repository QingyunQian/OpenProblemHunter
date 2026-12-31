from pathlib import Path
import numpy as np
s=Path("verification_output.txt").read_text()
for key,n in [("(2B) Multi-Harmonic",6),("(2C) Stellar-Origin",9)]:
 a=s.split(key)[1].strip().splitlines()[2:2+n]
 v=np.array([float(l.split()[-5 if "decoupled" in l else -4]) for l in a])
 print(key,v)
rng=np.random.default_rng(35)
for i in range(100):
 A=rng.normal(size=(19,4))
 B=rng.normal(size=(19,5))
 y=rng.normal(size=19)
 P=np.eye(19)-A@np.linalg.pinv(A)
 W=P@B
 x=np.linalg.lstsq(W,P@y,rcond=None)[0]
 z=np.linalg.lstsq(np.c_[A,B],y,rcond=None)[0]
 assert np.allclose(x,z[4:])
 assert np.allclose((W@x)@(W@x)+np.linalg.norm(P@y-W@x)**2,np.linalg.norm(P@y)**2)
print("100 simultaneous fits")
