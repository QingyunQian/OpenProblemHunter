from math import exp,log,inf
def run(g,start,A):
    x=0
    first=inf
    for t in range(10):
        b=g*(start<=t<start+3)+A*(.2*(t<3)-.6*(1<=t<4)+.3*(4<=t<7))
        if first==inf and b>1:
            dt=log((b-x)/(b-1))
            if dt<=1: first=t+dt
        if t>=first: b+=2
        x=b+(x-b)*exp(-1)
        if t<first<t+1: x+=2*(1-exp(first-t-1))
    return first*20,18-6*x
for g,i,case in [(1.6,0,'advance'),(1.8,1,'delay'),(1.2,1,'prevent'),(.9,4,'trigger')]:
    t,x=run(g,i,0)
    u,y=run(g,i,1)
    if not dict(advance=u<t<inf,delay=t<u<inf,prevent=t<inf and u==inf,trigger=u<inf and t==inf)[case]: raise ArithmeticError
    print(case,"years %.4f %.4f transport at 200 yr %.4f %.4f"%(t,u,x,y))
