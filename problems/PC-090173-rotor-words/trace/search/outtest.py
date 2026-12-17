from simulate import *
y,q=np.meshgrid(np.linspace(0,2*pi,801),np.linspace(0,.5*pi,321))
v=np.sqrt(3.5+2*np.cos(y));x=np.zeros_like(y);p=v*np.cos(q);q=np.sqrt(3)*v*np.sin(q)
y0=y.copy();q0=q.copy()
def step(h):
 global x,y,p,q
 x+=h*p/2;y+=h*q/2
 p-=h*np.sin(x)*(2*np.cos(x)+np.cos(y));q-=3*h*np.cos(x)*np.sin(y)
 x+=h*p/2;y+=h*q/2
mn=100;h=.008
for i in range(1,1600):
 step(h)
 mn=min(mn,np.min(x+y))
 bad=(x+y<=-2*pi)
 if np.any(bad):
  print('bad',i*h, y0[bad][:4],q0[bad][:4],x[bad][:4],y[bad][:4]);break
 mask=~((x>pi)|(x<0)|(x+y>2*pi)|(y-x>2*pi)|(y-x<-4*pi))
 if not np.any(mask):print('OK',i*h,mn);break
 x,y,p,q,y0,q0=[a[mask] for a in (x,y,p,q,y0,q0)]
 if i%100==0:print(i*h,len(x),mn,'example',y0[0],q0[0],x[0],y[0],flush=True)
