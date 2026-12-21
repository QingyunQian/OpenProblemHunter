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

from math import comb, pi, exp, factorial
n,k=24,6
def sf(theta):
    return sum(comb(n,h)*theta**h*(1-theta)**(n-h) for h in range(k,n+1))
budget=F(1,100)
q=sf(F(1,10))
assert q+budget<F(5,100)
print("null 0.1, occupancy tail and total error bound",float(q),float(q+budget))
lo,hi=F(0),F(1)
for _ in range(32):
    mid=(hi+lo)/2
    if sf(mid)<F(4,100): lo=mid
    else: hi=mid
print("one-sided lower bracket",float(lo),float(hi))
D=20*1e6*3.08567758e18
counts=1e39/(4*pi*D**2)*200*20000/(2*1.602176634e-9)
angle=4.30091e-3*1e6/50**2/(20e6)*206265e3
print("reference counts, angular influence radius mas",counts,angle)
assert counts>25 and angle>17
# Illustrative detection cut. This is a sensitivity computation only.
def below15(mean):
    return exp(-mean)*sum(mean**k/factorial(k) for k in range(15))
print("ideal trigger probability, background tail",1-below15(counts+1),1-below15(1))
assert 1-below15(counts+1)>.98
# A population compatible with the prospective two-visit table.
# f=1/3, p=1/2 gives 1/12 in each nonempty cell.
assert [v*24 for v in table([(F(2,3),0),(F(1,3),F(1,2))])] != [18,2,2,2]  # old c is positive
c=F(0)
assert [v*24 for v in table([(F(2,3),0),(F(1,3),F(1,2))])]==[18,2,2,2]
for occupied in [F(1,3), F(2,3), F(1)]:
    dark=occupied-F(1,3)
    latent=[(1-occupied,0),(dark,0),(F(1,3),F(1,2))]
    assert [24*v for v in table(latent)]==[18,2,2,2]
print("PASS prospective design and dark augmentation")
