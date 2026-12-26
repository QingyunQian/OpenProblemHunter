from math import pi

for r in (4,8,12,16,20):
    def barrier(u):
        p=2/u
        W=4*pi*(u*u/3+4)
        R=(3*W/(2*pi*p))**(1/3)
        return R,p*R/2
    R,X=barrier(r)
    S,Y=barrier(2*r)
    I=(S*Y-R*X)/(S-R)
    print(r,round(4*pi*r**3/3),format(I,'.5f'))
    if (r>=16)!=(abs(I-1)<0.01):
        raise ArithmeticError
for a in (4,8):
    print(a,format((a+2)/(3*(6*a/pi)**(1/3))-1,'.6f'))
