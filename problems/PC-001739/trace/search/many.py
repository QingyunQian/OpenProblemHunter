from cap import *
rng=np.random.default_rng(3187);alpha=np.arange(80)*2*np.pi/80
t=np.r_[.001,.005,.01,.02,.03,.05,.06,np.linspace(.075,np.pi/2,120)]
a=np.array([np.outer(np.sin(t),f(alpha)) for f in [np.cos,np.sin]]+[np.outer(np.cos(t),np.ones(len(alpha)))])
best=np.ones(len(t))*1e6
for axis in list(K.equations[::7,:3])+list(rng.normal(size=(80,3))):
 w=axis/np.linalg.norm(axis)
 u=np.cross(w,[0,1,0]);u/=np.linalg.norm(u);B=np.c_[u,np.cross(w,u),w]
 H=(v@B@a.reshape(3,-1)).max(axis=0).reshape(len(t),-1).mean(axis=1)
 best=np.minimum(best,H)
bb=(best/.9792-1)/np.sin(t)**2
for l in list(range(0,8))+list(range(10,len(t),10)):print(round(t[l],4),round(best[l],7),round(bb[l],6))
print('min',bb.min(),t[bb.argmin()])
