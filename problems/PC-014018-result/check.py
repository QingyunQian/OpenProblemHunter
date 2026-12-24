def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
for prob in (F(1,10),F(1,4),F(3,4)):
    for m in (1,20,200):
        s=(1-prob)**m
        for dr in (F(0),F(1,10000)):
            for x,y in product(range(2),repeat=2):
                keep=win=early=late=F(0)
                for a,b,d in product(range(2),repeat=3):
                    px=s if x!=b else 1
                    py=s if y!=a else 1
                    w=F(1,8)*px*py*(1-dr)**4
                    keep+=w
                    win+=w*(b==x if d==0 else a==y)
                    if d==0:
                        early+=F(1,8)*(1-(1-dr)*px)
                        late+=F(1,8)*dr
                check(keep==((1+s)/2)**2*(1-dr)**4)
                check(win/keep==1/(1+s))
                check(early*late==dr/4*(dr+(1-dr)*(1-s)/2))
                if m==200:check(win/keep+F(85,100)>F(7,4))
print("72 exact setting-resolved retention, score and product checks passed")
