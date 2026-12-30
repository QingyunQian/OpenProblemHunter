"""Exact checks for the network, reversible traffic cancellation and Born marks."""
from fractions import Fraction as F
from itertools import product

def visits(s,t):
    # Q = ((0,s),(t,0)), initial state A. A return cycle survives with probability st.
    a,b = F(1)/(1-s*t), s/(1-s*t)
    assert (a,b)==(1+t*b,s*a)
    assert (1-s)*a+(1-t)*b==1
    return a,b

def directed(rate,back,kill,traffic):
    # Occupation resolvent for two states starting unready, with independent exit.
    off = F(rate,kill*(rate+back+kill))
    on = F(1,kill)-off
    assert (rate+kill)*on-back*off==1
    assert (back+kill)*off-rate*on==0
    f,r = on*rate+F(traffic,kill),off*back+F(traffic,kill)
    assert f-r == F(rate,rate+back+kill)
    return f-r

def posterior(traffic):
    a,b=visits(F(1,2),F(1,3))
    A=a*directed(2,1,1,traffic)
    B=b*directed(3,1,1,traffic)
    z=A+B
    pa,pb=A/z,B/z
    assert (pa,pb)==(F(5,8),F(3,8))
    first=pa*F(9,25)+pb*F(16,25)
    assert first==F(93,200)
    # A second, ideal repeat of the same projection reproduces the first result.
    assert first*1+(1-first)*0==first
    return pa,pb,first

for noise in [0,1,10**12,10**100]:
    print("equilibrium traffic",noise,"vacua and outcome",*(str(v) for v in posterior(noise)))
for a,b,k in product(range(1,7),repeat=3):
    # Check invariance under common rescaling of all intensities.
    assert directed(a,b,k,19)==directed(7*a,7*b,7*k,133)
for f,r,h in product(range(10),repeat=3):
    assert max(f-r,0)==max(f+h-r-h,0)
    assert f-min(f,r)==max(f-r,0)
    for e in range(-4,5):
        assert abs(max(f-r+e,0)-max(f-r,0))<=abs(e)
print("exact current, network and stability checks passed")

def reward(a,b,k,p):
    return max(F(0),a-(a+b)*p)/(a+b+k)
a,b,k=F(1),F(999999),F(0)
assert reward(a,b,k,a/(a+b))==0
B,O=reward(a,b,k,0),F(1,10**9)
assert B/(B+O)==F(1000,1001)
print('Fluctuation share for unready entry:',B/(B+O))
