from scipy.spatial import ConvexHull
import numpy as np, json, base64
d=base64.b64decode(json.load(open('pol61.json'))['content'])
a=np.frombuffer(d[19:],'<d').reshape((3,61)).T.copy()
v=np.r_[a,-a];K=ConvexHull(v)
U=K.equations[:,:3]/-K.equations[:,3:]
print(len(U),1/np.linalg.norm(U,axis=1).max())
def test(m=720,n=721):
 t=np.arange(m)*np.pi*2/m;c=np.cos(t);s=np.sin(t)
 b=np.arange(n)*np.pi/2/(n-1)
 scores=[]
 for y in b:
  f=(U[:,0,None]*c+U[:,1,None]*s)*np.sin(y)+U[:,2,None]*np.cos(y)
  r=1/f.max(axis=0)
  scores.append([np.mean(r),1/np.mean(f.max(axis=0)),r.min(),r.max(),180*y/np.pi])
 for j in [0,1]:print(min(scores,key=lambda v:v[j]))
 print([tuple(round(x,5)for x in row) for row in scores[::60]])
if __name__=='__main__':test()
