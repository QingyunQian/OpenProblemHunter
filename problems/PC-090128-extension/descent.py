from xy_verify import *
def main0():
 g=load('odd.txt.gz')
 r=apply(g);r[0]-=S; a=norm(r)
 # coordinate descent restricted to neighbors of largest residuals
 v=apply(dict(sorted(r.items(),key=lambda it:(-abs(it[1]),it[0]))[:12000]))
 r=apply(g);r[0]-=S
 for _ in range(12):
  for x in sorted(v,key=lambda x:(-abs(v[x]),x))[:15000]:
   if x&safe!=x:continue
   t=apply({x:1}); e=sum(c*r.get(y,0) for y,c in t.items());u=norm(t)
   dx=(e+u//2)//u
   for y,c in t.items():r[y]-=dx*c
   g[x]=g.get(x,0)-dx
  print('exact',norm(r),dec(Q(norm(r),S*S)),flush=True)
 z=apply(g);z[0]-=S
 require(norm(z)==norm(r),'mismatch')
 print("final",norm(z),Q(norm(z),S*S),norm(g))
 require(Q(norm(z),S*S)<Q("0.94032"),"no gain")
if __name__=='__main__':main0()
