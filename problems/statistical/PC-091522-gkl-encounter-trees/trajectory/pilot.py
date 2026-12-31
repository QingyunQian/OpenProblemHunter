from itertools import product
for p in [.08,.1,.12,.15,.18,.2,.25]:
 W=C=B=0
 for n in range(2,11):
    for ds in product(range(1,4),repeat=n-1):
        w=sum(ds)+1
        v=p**n*(1-p)**(w-n)
        x=1
        for d in ds:x=(x<<d)|1
        t=L=R=0
        while x:
            L=max(L,t-(x&-x).bit_length()+1);R=max(R,x.bit_length()-w)
            x=x&((x>>1)|(x>>3))|~x&(x<<1)&(x<<3)
            t+=1
        if max(L,R)>0:
            W+=(w+1)*v
            C+=(L+R)*v
        if t>5:B+=(w+1)*v
 print(p,W,C,B)
