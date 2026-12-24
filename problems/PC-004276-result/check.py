def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
for N in (3,4,5):
    for L in range(1,8):
        total=surv=norm=over=nonempty=0
        for word in product(range(N),repeat=L):
            w=[]
            ok=True
            for x in word:
                if w and w[-1]==x:w.pop()
                else:w.append(x)
                if not w:ok=False
            z=lambda a:int(a==0)-int(a==1)
            q=z(w[0]) if w else 0
            over+=z(word[0])*q
            norm+=q*q
            nonempty+=bool(w)
            surv+=ok
            total+=1
        check(N*over==2*surv and N*norm==2*nonempty)
        check(F(over*over*N,2*norm*total)>=F(N-2,N-1)**2)
    print(N,L,"protected fraction",F(over*over*N,2*norm*total))
