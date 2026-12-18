from collections import defaultdict
for n in range(2,10):
    for sign in [-1,1]:
        amp={}
        for a in range(1<<n):
            b=a
            v=1
            for j in range(n):
                bit=a>>(n-1-j)&1
                if bit: v*=sign*(-1)**j
                b|=(1-bit)<<(n+j)
            amp[b]=v
        if len({i>>n for i in amp})!=1<<n: raise ArithmeticError
        out=defaultdict(int)
        for b,v in amp.items():
            for i in range(2*n-1):
                x=(b>>i)&3
                out[b^(3<<i)]+=v*(8+(6 if x in (1,2) else -6))
            for i in range(2*n-2):
                out[b]+=v*5*(-1)**((b>>i)&7).bit_count()
        if any(out[b]!=14*sign*amp.get(b,0) for b in set(out)|set(amp)): raise ArithmeticError
    print(2*n, "both residuals zero, Schmidt rank",1<<n)
