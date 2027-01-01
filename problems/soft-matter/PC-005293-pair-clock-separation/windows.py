"""Closed form continuous minimax and exact discrete support calculation."""
from math import log, exp
def cost(a,b,c,d,m=0):
    assert max(c,d)<a<b
    p=log((b-c)/(a-c))/log((b-d)/(a-d))
    x=(d-p*c)/(1-p)
    def contrast(t):
        return log((t-c)/(a-c))-p*log((t-d)/(a-d))
    grid=[a,b,x] if not m else [a+(b-a)*j/m for j in range(m+1)]
    f=[contrast(t) for t in grid]
    return p,(max(f)-min(f))/2
for name,tc,ec,tx,ex in [('Al',645,14,680,20),('BLJ',491,8,502,23),('CuZr',792,9,900,20)]:
    print(name,"gap range",tx-tc-ex-ec,tx-tc+ex+ec)
    for off in [10,50,100]:
        a=tx+off
        for w in [0.05,0.15]:
            b=a*(1+w)
            p,l=cost(a,b,tc,tx)
            print("%g..%.2f exponent ratio %.5f log cost/nu %.6f, 3 and 6 nodes %.6f %.6f, factor(nu=2) %.5f"%
                  (a,b,p,l,cost(a,b,tc,tx,2)[1],cost(a,b,tc,tx,5)[1],exp(2*l)))
