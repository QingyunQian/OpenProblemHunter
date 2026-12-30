# Input data as tabulated in the earlier comparison, excluding calibration and baryon data.
if True:
    DATA_DS_D0 = [
        ("LEP e+e- 91.25 GeV",     "ee",    2.0,    0.1697, 0.0189, 0.0189),
        ("ALICE pp 5.02 TeV MB",   "pp",    5.48,   0.1860, 0.0372, 0.0605),
        ("ALICE pp 7 TeV MB",      "pp",    5.96,   0.1780, 0.0690, 0.0720),
        ("ALICE pp 13 TeV MB",     "pp",    6.89,   0.1600, 0.0235, 0.0393),
        ("ALICE p-Pb 5.02 TeV MB", "pPb",   16.81,  0.2169, 0.0330, 0.0475),
        ("ALICE Pb-Pb 30-50%",     "PbPb",  415.0,  0.2667, 0.0810, 0.0945),
        ("ALICE Pb-Pb 0-10%",      "PbPb",  1764.0, 0.2772, 0.0906, 0.0680),
        ("STAR Au-Au 10-40%",      "AuAu",  310.0,  0.4200, 0.1170, 0.1170),
    ]
points=[d for d in DATA_DS_D0 if d[1] in ['pp','pPb']]
assert len(points)==4
def sq(p,row):
    _,_,_,y,lo,hi=row
    return ((p-y)/(hi if p>y else lo))**2
print('pull squares', [sq(.172,d) for d in points])
def score(p):return sum(sq(p,d) for d in points)
print('constant score',score(.172))
# The convex piecewise quadratic minimum occurs at a knot or a weighted mean.
knots=sorted(row[3] for row in points)
opts=knots.copy()
for a,b in zip(knots,knots[1:]):
    w=[1/(hi if (a+b)/2>y else lo)**2 for _,_,_,y,lo,hi in points]
    opts.append(sum(wi*row[3] for wi,row in zip(w,points))/sum(w))
x=min(opts,key=score)
print('best constant, score, maximum possible improvement',x,score(x),score(.172)-score(x))
