from math import acos,cos,pi
a=acos((2*1.01**2-1)/2)
if not a>2*pi/7 or not 1.4*cos((2*pi-5*a)/2)>1.01:raise ArithmeticError
print("angular margins",a-2*pi/7,1.4*cos((2*pi-5*a)/2)-1.01)
for n in (4,8,16,32):
    X={(i,j) for i in range(n) for j in range(n)}
    D=sum((i+x,j+y) not in X for i,j in X for x,y in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)])
    if D!=8*n-2:raise ArithmeticError
    print(n*n,D)
