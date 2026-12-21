import numpy as np
p,v,e=.91,.92,.9155
b=1-e
m=1-p
q,t=p*v,1-2*p
T=np.diag([q,q,t])
z=np.array([0,0,1.])
u=2*b*m/e
D=q*q-t*t
y=t*u/(2*D)
R=2*q*q+u*u/2+2*D*y*y
eq=2*b*b+2*np.sqrt(2)*e**2*q
assert eq<2
for s in (1,-1):
    x=y+s*u*np.sqrt(R/(D*(4*D+u*u)))
    c=(t*t*(x-y)**2-(t*(x+y)+u)**2)/(4*q*q*np.sqrt((1-x*x)*(1-y*y)))
    assert max(abs(x),abs(y),abs(c))<1
    B=np.array([[np.sqrt(1-x*x),0,x],[np.sqrt(1-y*y)*c,np.sqrt((1-y*y)*(1-c*c)),y]])
    A=s*np.array([T@(B[0]+B[1])+u*z,T@(B[0]-B[1])])
    A/=np.linalg.norm(A,axis=1)[:,None]
    S=0
    for i,a in enumerate(A):
        for j,d in enumerate(B):
            for l in (-1,1):
                for r in (-1,1):
                    P=(1+l*m*a[2]+r*m*d[2]+l*r*(a@T@d))/4
                    assert P>=0
                    S+=(-1)**(i*j)*P*(b+e*l)*(b+e*r)
    bound=2*s*b*b+e*e*(s*u*y+np.sqrt(R*(4+u*u/D)))
    print(eq,s,S,bound)
    assert abs(s*S-bound)<1e-12 and (s<0 or S>2.00043)
