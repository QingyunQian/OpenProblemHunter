from math import sin,cos
# Frame e3=(sin a,0,cos a), e1=(cos a,0,-sin a).
def rot(a,v):
    x,y,z=v
    return (x*cos(a)+z*sin(a),y,-x*sin(a)+z*cos(a))
for a in (.2,.8,1.3):
    v=(.1,.3,-.6);h=1e-6
    d=[(x-y)/(2*h) for x,y in zip(rot(a+h,v),rot(a-h,v))]
    if max(abs(x-y) for x,y in zip(rot(-a,d),(v[2],0,-v[0])))>1e-8:raise ArithmeticError
for ratio in (8,64,512,4096):
    print("Delta/ell and strain, stress bounds for h=1/3",ratio,ratio**(-2/3),ratio**(-1/3))
