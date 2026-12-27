"""Conservative Choi margins for two brickwork examples, exact fractions."""
from fractions import Fraction as F
for gamma in [F(1,2),F(1,10),F(1,100)]:
    q=1-gamma
    m=q/(2-gamma)
    theta=F(1,64)
    h=1
    v=q
    while 4*v>theta*m*m/32:
        v*=q
        h+=1
    radius=theta*m*m/(128*h)
    alpha=F(1,256*h)
    assert 4*v+4*h*radius <= theta*m*m/4
    assert theta+2*h*alpha< F(1,16)
    print("gamma",gamma,"slab",2*h,"radius",radius,"Haar fraction",alpha)
