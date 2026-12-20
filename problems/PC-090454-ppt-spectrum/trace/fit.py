from testiso import *
for n in range(100,701,100):
    a=list(map(abs,coeff(n,n*97//100)))
    for d in (20,40):
        den=d**n
        w=[[(d-p)**(n-i)*p**i*comb(n,i) for i in range(n+1)] for p in range(d//2+1)]
        b=[0]*(n+1)
        m=[0]*len(w)
        for i in sorted(range(n+1),key=lambda i:-a[i]):
            if b[i]>=a[i]*den:continue
            j=max(range(len(w)),key=lambda j:w[j][i])
            v=(a[i]*den-b[i]+w[j][i]-1)//w[j][i]
            m[j]+=v
            b=[u+v*e for u,e in zip(b,w[j])]
        print(n,d,log2(sum(m))/n-1,[(p,round(log2(t)/n-1,3))for p,t in enumerate(m) if t and log2(t)/n-1>0.85])
