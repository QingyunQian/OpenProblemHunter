from scipy.spatial import Delaunay,cKDTree
import numpy as np
from collections import Counter
for n in (6250,7500,8750,10000):
 p=np.loadtxt('p%d.txt'%n);tri=Delaunay(p)
 d=np.diff(tri.vertex_neighbor_vertices[0]);r=np.linalg.norm(p,axis=1);dist=cKDTree(p).query(p,8)[0];q=dist[:,1]/dist[:,6]
 print(n,Counter(d),[(a,Counter(d[(r<a)&(r>=a-.1)]))for a in (.5,.7,.9,1.)])
 C=np.where((r<.93)&(d!=6))[0]
 print('worst',[(i,d[i],round(r[i],3), round(q[i],3)) for i in C[np.argsort(q[C])[:6]]])
