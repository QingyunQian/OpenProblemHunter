s=open('radial.py').read().split(' def show')[0].replace(' return',' return')
exec(s+'''
 import scipy.special as sp
 F=[r**abs(j-1)*np.sqrt(r)*np.exp(-(r/w)**2/2)*np.cos(x*r/w) for w in [.25,.5,1.,2.,4.]for x in [0,2,4]]
 f=np.stack(F,axis=1);f=f/np.linalg.norm(f,axis=0)
 def show2(U):
  h=f.T@U@f
  a=eigh(h,eigvals_only=True);return np.round([a.min(),a.max(),*np.diag(h)[::3]],8)
 print(n,L,j,'Y-q',show2(Y-q),'q-R',show2(q-Q)[:2],flush=True)
''')
for n,L in [(520,32),(1040,32),(1480,28),(1380,65)]:
 for j in [1,0,-1]:one(n,L,j)
