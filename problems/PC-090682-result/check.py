def check(value):
    if not value: raise ArithmeticError("test failed")

# All masks and all inequivalent pairs of parallel seams on the 4-torus.
L=4
def site(i,j): return 1 << ((i%L)*L+j%L)
edges=[(site(i,j),site(i+a,j+b)) for i in range(L) for j in range(L)
       for a,b in [(1,0),(0,1)]]
per=[]
for m in range(65536):
    b=sum(bool(m&u)!=bool(m&v) for u,v in edges)
    per.append(b)
    check(4*m.bit_count()-b==2*sum(bool(m&u and m&v) for u,v in edges))
count=0
for swap in (False,True):
    f=lambda i,j:site(j,i) if swap else site(i,j)
    for k in (0,1):
        pairs=[(f(k+i,j),f(k-1-i,j)) for i in range(2) for j in range(4)]
        for m in range(65536):
            l=sum(u+v for u,v in pairs if m&u)
            r=sum(u+v for u,v in pairs if m&v)
            check(l.bit_count()+r.bit_count()==2*m.bit_count())
            check(per[l]+per[r]==2*per[m]-2*sum(bool(m&u)!=bool(m&v) for u,v in pairs))
            count+=1
check(max(per[(1<<i)-1] for i in range(17))==2*L+2)
print("binary masks",len(per),"mask-cut checks",count)
