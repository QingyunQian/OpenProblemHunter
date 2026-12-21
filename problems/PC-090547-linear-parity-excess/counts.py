from sweep import circuit,check
def overhead(n):
    extra=0
    for t in (n-1,n-2):
        while t>=2:
            s=t//2+1
            def setup(c):
                r=(c+1)//2
                m=c//2+1
                z=2*r-1
                return z if s==t else z+(c%2==0)+2*(t-m)-1
            extra+=setup(s)+setup(t)-s//2
            extra+=t-s
            extra+=(t-s+1)+(t+1)//2-s//2
            if s==2:extra-=1
            t=s-1
    return extra

if __name__=='__main__':
    for n in range(4,101):
        row=check(n)
        assert row[-1]==overhead(n) and row[-1]<=20*n,(row,overhead(n))
        if n in (4,5,6,7,8,16,32,63,64,65,96,100):print(*row,flush=True)
    for n in [128,256,512,1024,10**4,10**6,10**9,10**15]:
        print(n,'excess from formula',overhead(n))
