from fractions import Fraction as F
def interval(a,b):
    w=F(1,1000)
    E=F(1,5000)
    L=4*b
    lo=hi=0
    pos=[]
    neg=[]
    for j in range(-2000,2001):
        x=j*w
        y=a-b*x*x
        if y>E:pos.append(x)
        if y<-E:neg.append(x)
        if j<2000:
            lo+=w*max(0,y-E-L*w)
            hi+=w*max(0,y+E+L*w)
    return (pos[-1]-pos[0], min(x for x in neg if x>0)-max(x for x in neg if x<0)),(lo,hi)
A=interval(1,1)
B=interval(F(9,16),4)
for u,v,t,p in zip(A,B,[2,F(4,3)],[F(3,4),F(9,32)]):
    if not v[0]<=p<=v[1]<u[0]<=t<=u[1]:raise ArithmeticError
print("recovery 2 -> 3",A,B)
