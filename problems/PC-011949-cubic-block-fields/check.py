def rank(cols):
    d={}
    for v in cols:
        while v:
            j=v.bit_length()-1
            if j not in d:
                d[j]=v
                break
            v^=d[j]
    return len(d)

def table(b,i,j):
    a={(i,j)}
    for _ in range(b):
        t=set()
        for k,l in a:
            t.symmetric_difference_update([(k,1)] if not l else [(k,1),(k+1,1),(k,0),(k+1,0),(k+2,0)])
        a=t
    return [(k//b,k%b+b*l) for k,l in a]

def dim(L,b):
    s=L//(b or 1)
    m=2*b or 1
    cols=[]
    for x in range(s):
        for y in range(s):
            for z in range(s):
                def at(i,j,k,r):
                    return 1<<(((((x+i)%s)*s+(y+j)%s)*s+(z+k)%s)*m+r)
                for r in range(m):
                    a=at(0,0,0,r)^at(1,0,0,r)^at(0,1,0,r)^at(0,0,1,r)
                    if b:
                        c=at(0,1,0,r)
                        for h,t in table(b,r%b,r//b): c^=at(h,0,0,t)
                    else:
                        c=at(0,0,0,0)^at(1,1,0,0)^at(1,0,1,0)^at(0,1,1,0)
                    cols.extend([a,c])
    return m*s**3-rank(cols)
for L in range(1,13):
    d=dim(L,0)
    bs=[b for b in (1,2,4,8) if L%b==0]
    if any(dim(L,b)!=d for b in bs): raise ArithmeticError
    if L in (1,2,4,8) and d!=2*L-1: raise ArithmeticError
    print(L,2*d,bs)

copies=0
for r in range(1,11):
    copies=1+2*copies
    b=2**r
    if 2+4*copies!=4*b-2:raise ArithmeticError
    for m in (1,2,4,8):
        if m**3*(2+4*copies)<4*m*b-2:raise ArithmeticError
print("bifurcation counts and 40 finite-period storage comparisons verified")
