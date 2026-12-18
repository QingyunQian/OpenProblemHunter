def gram(x,y,w,v):
    return ((x+y)**2*w+(x-y)**2*v)/2
for w,v in ((1.,0.),(.2,.8),(.5,.5)):
    for x,y in ((1,-2),(2,3),(-1,1)):
        a=gram(x,0,w,v);b=gram(0,y,w,v)
        c=(gram(x,y,w,v)-a-b)/2
        if c*c>a*b+1e-12:raise ArithmeticError
        for t in (-1,.3,1,2):
            if abs(gram(x*t,y,w,v)-(b+2*t*c+t*t*a))>1e-12:raise ArithmeticError
        if x==1:print(w,v,"A B C gain",a,b,c,a+2*c)
if gram(1,-2,1,0)-gram(0,-2,1,0)!=-1.5:raise ArithmeticError
