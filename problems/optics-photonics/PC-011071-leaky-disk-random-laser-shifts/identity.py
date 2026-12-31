from fractions import Fraction as F
for g in [1,2,3]:
 for k in [1,2,7,30]:
    for r in [F(1,10),F(-1,3),F(4,5),F(1,2)]:
        for s in [F(-1,3),F(0),F(1,6)]:
            d=g*r
            b=d+k*(r+s)/(1-r*s)
            assert (b-d)*g-k*d==s*((b-d)*d+k*g)
            assert d-F(g,g+k)*b==-s*F(k*g,g+k)*(1+r*r)/(1-r*s)
print("144 exact SVEA identities")
