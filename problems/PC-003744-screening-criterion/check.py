from math import sqrt
for D in (.01,100.):
    for t in (1/16,1/2):
        F=lambda z:1/(z+t)+D/((z-1)**2+1)
        moat=F(1)>F(0)
        osc=sqrt(t)>sqrt((sqrt(2)-1)/2)
        if moat!=(D>1) or osc!=(t>.25):raise ArithmeticError
        print(D,t,"moat",moat,"leading oscillations",osc)
