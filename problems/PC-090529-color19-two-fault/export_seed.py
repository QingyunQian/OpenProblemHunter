from cal529 import *
d=REC_COLOR19_72CX
hx=rows_to_masks(COLOR19_H)
c=[]
x=[]
z=[]
rx=[]
rz=[]
loc=list(range(21));w=19
for i,(g,a,*u) in enumerate(d['ops']):
 if g in ['RX','RZ']:
  if a>=19:loc[a]=w;w+=1
  (rx if g=='RX' else rz).append(loc[a])
 elif g=='CX':c.append((loc[a],loc[u[0]]))
 elif g=='MX':z.append(loc[a])
 elif g=='MZ':x.append(loc[a])
with open('529.in','w') as f:
 for v,rows in [(x,gf2_nullspace(hx,19)),(z,hx)]:
  s=[sum(((a>>i)&1)<<j for j,a in enumerate(rows)) for i in range(19)]+[0]*10
  for i,q in enumerate(v):s[q]=1<<(i+10)
  print(*s,file=f)
 print(*[int(i in rx)for i in range(29)],file=f)
 for j,(a,b) in enumerate(c):
  print(a,b,file=f)
  if 28<=j<=47: print(j,a,b)
