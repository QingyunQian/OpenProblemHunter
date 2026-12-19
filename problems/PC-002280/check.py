from fractions import Fraction as F
a,b,c=F(1,10),F(4,5),F(1,20)
m,s=F(2,25),F(1,25)
lo=m*m/s;hi=((a+b)*m-s)/(a*b)
def table(dist):
    q=[(w,c+(1-c)*p) for w,p in dist]
    return [sum(w*z**k*(1-z)**(2-k) for w,z in q) for k in [0,1,1,2]]
x=(m-a*hi)/(b-a)
U=table([(1-hi,0),(hi-x,a),(x,b)])
L=table([(1-lo,0),(lo,s/m)])
assert U==L and sum(U)==1
print("occupation",lo,hi,"00, 01, 10, 11",U)
