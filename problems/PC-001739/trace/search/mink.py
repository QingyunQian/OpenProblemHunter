from cap import *
for h in [10,20,30,40,50,60,100,180,360,720]:
 u=np.arange(h)*2*np.pi/h
 # Use nearest support averaged
 x=v[:,0,None]*np.cos(u)+v[:,1,None]*np.sin(u)
 t=np.linspace(0,np.pi/2,721)
 H=np.array([np.mean((np.sin(b)*x+np.cos(b)*v[:,2,None]).max(axis=0))for b in t])
 print(h,H.min(),t[np.argmin(H)]*180/np.pi,np.sqrt((((H[1:]/.9792)**2-np.cos(t[1:])**2)/np.sin(t[1:])**2).min())-1,flush=True)
