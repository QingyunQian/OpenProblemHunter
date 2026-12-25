from fractions import Fraction as F
def outer(x,y):return [[a*b for b in y]for a in x]
def plus(A,B):return [[a+b for a,b in zip(x,y)]for x,y in zip(A,B)]
for d in (2,3,4,7):
    for j in range(d):
        u=[int(i==j)for i in range(d)]
        L=[[F(1+j+i,11) for j in range(d)]for i in range(3)]
        def move(b):return [sum(x*y for x,y in zip(row,b))for row in L]
        v=[F(1,9)]*3
        def corr(b):return outer([a+c for a,c in zip(v,move(b))],b)
        pair=plus(corr(u),corr([-x for x in u]))
        if pair!=outer(move(u),[2*x for x in u]):raise ArithmeticError
        if not any(any(row)for row in pair):raise ArithmeticError
        for k in range(d):
            if k!=j and any(row[k]for row in pair):raise ArithmeticError
print("nonzero input dependence violates correlation affinity on antipodal pairs in dimensions 2,3,4,7")
