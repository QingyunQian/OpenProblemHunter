from fractions import Fraction as Q
# Scale a=C=1 by choice of units only in these algebraic tests.
# Extremal scalar nuisance block H = -1/b, mixed entry b0.
for d in (Q(0), Q(1,4), Q(1,2), Q(3,4), Q(1)):
    r=Q(1,2)
    for t in (r/2,r,r*2):
        # profile W = -x^2/2 + t*x^2/2 + t*x*y - (1-d*t)*y^2/2
        # solve W_y = 0 for y. Here t is an abstract perturbation.
        if 1-d*t<=0:continue
        h=-1+t+t*t/(1-d*t)
        if t<=r:assert h<=0
        print('normalized perturbation and profiled curvature',d,t,h)
# sharp test for the full combined-block perturbation bound
# rotate the negative spatial eigenvector toward the nuisance block
for c,s in [(Q(3,5),Q(4,5)),(Q(5,13),Q(12,13))]:
    assert c*c+s*s==1
    # -I + vv^T has vanishing profiled curvature
    assert -1+c*c-(c*s)**2/(-1+s*s)==0
print("rank-one boundary check passed")
