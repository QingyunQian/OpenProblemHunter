"""First exploratory check. Propagate a single column using literal open layers."""
for n in [3,4,5,6,7,8,13,169,2197]:
 for r in [2,6]:
  x=[1]+[0]*(n-1)
  for t in range(1,6*n+1):
   for k in [0,1]:
    if k: x[0]=2*x[0]%13
    if (n-1)%2==k: x[-1]=r*x[-1]%13
    for j in range(k,n-1,2):
     a,b=x[j:j+2]; x[j]=(4*a-2*b)%13;x[j+1]=(4*b-2*a)%13
   if not any(x[1:]):
    print(n,r,t,x[0],flush=True);break
  else: print(n,r,'none by',6*n,flush=True)
