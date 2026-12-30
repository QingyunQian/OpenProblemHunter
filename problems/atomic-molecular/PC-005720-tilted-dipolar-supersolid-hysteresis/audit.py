import numpy as np
r=np.array([.03,.06,.12,.25])
for y in ([.791,1.231,1.742,3.346],[-.097,.327,.992,1.990],[1.483,1.699,2.056,2.942]):
    for n in (3,4):
        for p in (2/3,.5):
            c,b=np.polyfit(r[:n]**p,y[:n],1)
            print(n,p,b,c)
    if y[0]>.1:
        p,c=np.polyfit(np.log(r[:3]),np.log(y[:3]),1)
        print('through zero',p,np.exp(c),np.exp(c)*r[:3]**p)
T=np.array([30.,60.,100.])
t=np.array([33.3,26.4,15.])
print('pair slopes', np.diff(np.log(t))/np.diff(1/T))
print('pooled slope and ratios',np.polyfit(1/T,np.log(t),1)[0],30.3/T)
