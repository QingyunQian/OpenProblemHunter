"""Exact control showing why permitting internal bar crossings for free fails."""
from sympy import Rational as R,Matrix
import json
from pathlib import Path
nodes=[(0,-1),(0,1),(5,0),(R(233,100),-R(107,100)),(R(233,100),R(107,100))]
edges=[(i,j) for i in range(3) for j in (3,4)]
M=Matrix.zeros(6)
for r,(i,j) in enumerate(edges):
    for k in (0,1):
        m=nodes[j][k]-nodes[i][k]
        if i==2:M[k,r]=m
        M[2*(j-2)+k,r]=-m
t=M.inv()*Matrix([0,2,0,0,0,0])
vol=sum(abs(t[r])*sum((nodes[j][k]-nodes[i][k])**2 for k in (0,1)) for r,(i,j) in enumerate(edges))
print('volume',vol,float(vol),'below k5 target',vol<R(3483593,80000))
data=dict(schema=1,nodes=[[str(x),str(y+R(5,2))] for x,y in nodes],bars=[[i,j,str(t[r])] for r,(i,j) in enumerate(edges)])
Path(__file__).with_name('crossing.json').write_text(json.dumps(data,indent=2)+'\n')
