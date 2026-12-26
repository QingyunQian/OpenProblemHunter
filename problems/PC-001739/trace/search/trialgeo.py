from cap import *
phi=(1+np.sqrt(5))/2
u=lambda x:np.asarray(x)/np.linalg.norm(x)
I=u([0,1,phi]);D=u([1,1,1]);H=u([1,phi+1,phi]);B=np.array([I,D,H])
tau=.97914
Y=np.array([u(c@B) for c in np.array([[17710,50600,35555],[3728,0,6272],[39,61,0]])])
print(Y@B.T)
for p,q in [(D,I),(I,H),(H,D)]:
 ugrid=np.arange(100001)*1e-5;xx=ugrid[:,None]*(q-p)+p
 xx/=np.linalg.norm(xx,axis=1,keepdims=True)
 ok=(xx@Y.T>=tau).all(axis=1)
 print(ok.sum(),ugrid[ok][:1],ugrid[ok][-1:])
def val(s,t):return s*(1+(2*.005-t)/3)/(1+s*(2*.005+7*t)/3)
print(val(.491051,.0002),val(.49105,.00025))
