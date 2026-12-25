def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
for r in (3,6,12,24,48):
 N=r*r
 diag=[Q(a*(a-1)+b*(b-1)+(r-a-b)*(r-a-b-1),r*(r-1))-Q(1,2) for a in range(r+1) for b in range(r-a+1)]
 check(sum(diag)==0 and max(diag)==Q(1,2))
 print(N,len(diag),sum(diag),max(diag),Q(r-1,2*N),Q(r*(r-1),2*N*(N-1)))
 for n0 in range(r+1):
  n1=r-n0
  x=[0]*n0+[1]*n1
  direct=sum(Q(int(x[i]==x[j]),1)-Q(1,2) for i in range(r) for j in range(i))/ (r*(r-1)//2)
  check(direct==Q(n0*(n0-1)+n1*(n1-1),r*(r-1))-Q(1,2))

# Two sectors across a sharp cutoff. The observable does not preserve it.
# The inside and outside amplitudes at the edge are each sqrt(1/N).
for N in (16,64,256,1024):
    q=N//2
    # Charge eigenvalues (0,q,q+1). Swap the last two levels.
    second=Q(q*q+(q+1)**2,N)
    cross=Q(1,N)
    check(second<=N and q*q*cross*cross<=Q(1,N)*second)
    check((q+1)**2-q*q>0 and (q+1)-q==1)
    print("edge sectors",N,"second moment",second,"one cross term",cross)
