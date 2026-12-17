from lower import bounds
import numpy as np
e,w=np.loadtxt('d17.txt').T
D=10**6
E,W=[list(map(int,np.rint(d*D))) for d in (e,w)]
print(E,W,sep='\n')
for n in [131072,262144]:
 a,b=bounds(E,W,D,n)
 print(n,float(a),float(b))
