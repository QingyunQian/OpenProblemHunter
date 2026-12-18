from math import sin,cos,pi,sqrt
for a in [.2,.5,.68]:
    vals=[]
    for m in (64,128):
        A=B=C=0.
        for i in range(m):
            x=2*pi*i/m
            for j in range(m):
                y=2*pi*j/m
                c=sqrt(1-a*a*(cos(x)**2+cos(2*y)**2))
                A+=2*c*cos(2*x)
                B+=c*sin(2*x)**2*cos(4*y)
                C+=c*sin(2*x)*sin(2*x+4*y)
        if A>=0 or B>=0 or abs(B-C)>1e-8: raise ArithmeticError
        vals.append(4*A*B/m**4)
    if abs(vals[0]-vals[1])>1e-6: raise ArithmeticError
    print(a,"outward flux",*(format(v,'.9f') for v in vals))
