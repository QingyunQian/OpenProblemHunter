from fractions import Fraction as Q
from math import prod
pairs=[('0.01059254','4762.33104001696'),('1.05925373','2.28341658742'),
 ('1.12201845','2.82165373499'),('6.30957344','0.48936211147'),
 ('6.68343918','0.39328890005'),('237.13737057','0.01095280423'),
 ('251.18864315','0.00421528464'),('10000','0.00505699503')]
p=[(Q(t),Q(w)) for t,w in pairs]
def fit(y):
    return Q('2.01')**2/y**2/(1+y**4/225)+Q('.463')**2/y
def trial(y):return sum(w/(1+y**4/t**2) for t,w in p)
if any(8<=t<=24 or min(t,w)<=0 for t,w in p):raise ValueError('mixture')
out=[trial(Q(i,256))/fit(Q(i,256)) for i in range(256,3622)]
mx=max(abs(x-1) for x in out)
print('knots, maximum relative power discrepancy',len(out),float(mx))
if mx>Q(96,10000) or Q(6,8*128**2)>Q(5,100000):raise ValueError('knots')
# for the power ratio, exp(m) <= 1/(1-m), exp(-m) >= 1-m
margin=Q(5,100000)
if (1+mx)/(1-margin)>Q('1.005')**2 or (1-mx)*(1-margin)<Q('.995')**2:
    raise RuntimeError('continuum')
ys=list(map(Q,['1.414','1.772','2.555','3.739','5.404','7.65','9.487']))
roots=list(map(Q,['148.41','.1913','.0067']))
X=[y**4/225 for y in ys]
c=[prod((x+u)**2 for u in roots)/prod(z-x for z in X if z!=x) for x in X]
r=[a*fit(y) for a,y in zip(c,ys)]
gap=-sum(r)/sum(map(abs,r))
print('relative power lower bound',float(gap))
if gap<Q('.00798'):raise ArithmeticError('separation')
for t in map(Q,[0,1,100]):
    if sum(a/(x+t) for x,a in zip(X,c))!=prod((u-t)**2 for u in roots)/prod(x+t for x in X):
        raise ValueError('partial fractions')
