from cap import *
# cluster by valence
ng=[set()for _ in v]
for t in K.simplices:
 for j in t:ng[j].update(t)
import collections
print(collections.Counter((len(x)-1,round(max(v[i]@v[j] for j in x if j!=i),5))for i,x in enumerate(ng)))
print(np.sort(np.unique(K.equations[:,3].round(9))))
print(v[:12])
