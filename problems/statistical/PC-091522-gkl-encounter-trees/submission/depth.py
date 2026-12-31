from collections import Counter
from math import comb
def tr(a):
 t=l=r=0
 w=a.bit_length()
 while a:
    l=max(l,t+1-(a&-a).bit_length())
    r=max(r,a.bit_length()-w)
    a=a&((a>>1)|(a>>3))|~a&(a<<1)&(a<<3)
    t+=1
 return l,r
def tables(W):
 # overcount by counting every admissible binary parenthesization
 words=[[] for _ in range(W+1)]
 A=Counter()
 for w in range(1,W+1):
    stack=[(1,0,1)]
    def add(a,n,z):
        l,r=tr(a)
        A[w,l,r,n,z]+=1
        if l+r and w<=W-5: words[w].append((a,l,r,n,z))
    while stack:
        a,b,n=stack.pop()
        if b==w-1:add(a,n,w-n+3)
        for j in range(1,min(3,w-b-1)+1):stack.append(((a<<j)|1,b+j,n+1))
    for i in range(2,w-4):
        for j in range(2,w-i-2):
            g=w-i-j
            for a,l,r,n,z in words[i]:
                if r<g-2:continue
                for b,k,s,m,y in words[j]:
                    if k>=g-2:add(a|(b<<(i+g)),n+m,z+y+min(3,g-3))
    print('width',w,'count',len(words[w]),flush=True)
 return A
def test(A,W,p):
 q=1-p
 L=Counter();R=Counter()
 for (w,l,r,n,z),c in A.items():
    v=p**n*q**z*c
    if l:L[w,l]+=v
    if r:R[w,r]+=v
 h=[0,1]
 for j in range(2,W+1):h.append(sum(p*q**(d-1)*h[j-d] for d in (1,2,3) if j>d))
 # missing tail via first uncounted prefix and all extensions
 T=sum(p*q**3*h[j]*p*q**(d-1)*((j+d+1)/q**3+sum(p*i*q**(i-1) for i in (1,2,3))/q**6) for d in (1,2,3) for j in range(W+1-d,W+1))
 C=0
 for (j,l),v in L.items():
    for (i,r),u in R.items():
        for g in range(max(3,W+1-j-i),3+min(l,r)):
            T+=u*v*q**min(g-3,3)*(j+i+g+1)
 for D in [L,R]:
    for (j,l),v in D.items():
        C+=sum(v*q**min(3,g-3)*(1+(j+g)/(W+2)) for g in range(3,3+l))
 print(p,'base',round(T,7),'linear',round(C,5),'test',round(C+(4*(6*q**3+3*(1+q+q*q-3*q**3)/(W+2))*T)**0.5,6))
if __name__=='__main__':
 import sys
 W=int(sys.argv[1])
 A=tables(W)
 for p in [.22,.23,.24,.245,.25,.255,.26,.27]:test(A,W,p)
