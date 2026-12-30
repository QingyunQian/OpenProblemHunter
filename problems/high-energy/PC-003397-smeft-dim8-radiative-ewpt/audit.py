from scipy.optimize import brentq
# Leading thermal ansatz. The parameter A is tuned to coexistence at T=100 GeV.
E=.010; bb=.020; a=.85; k=2.6; g=.65; c=-.40; yt=1.
for mass in (850.,950.,1200.):
    h=(100/mass)**2
    r=k*h/2
    B=a*a*r/8
    b=bb+yt**2*c*h/2
    D=yt**2*c*c*h*h/32
    assert b>0 and 1-2.5*r>0
    def coeff(y,order):
        t=r*y*y
        if order==6:return 1.,0.
        if order==8:return 1.-t,-1.
        return 1/(1+t),-1/(1+t)**2
    def w(y,order):
        return -E*y+b*y*y/4+y**4*(B*coeff(y,order)[0]+(D if order!=6 else 0))
    def dw(y,order):
        f,df=coeff(y,order)
        return -E+b*y/2+y**3*(B*(4*f+2*r*y*y*df)+(4*D if order!=6 else 0))
    Y=[];A=[]
    for order in (6,8,0):
        yc=brentq(dw,0.,1.,args=(order,))
        assert abs(dw(yc,order))<1.e-11 and w(yc,order)<0
        Y.append(yc);A.append(-2*w(yc,order))
        print(int(mass),order,"x proxy, v/T, A, expansion variable",b/g**2,yc,A[-1],r*yc*yc)
    assert abs(A[0]-A[2])<=2*(D+B*r)+1.e-14
    assert abs(Y[0]-Y[2])<=2*(4*D+6*B*r)/b+1.e-14
    assert 0<=A[1]-A[2]<=2*B*r*r+1.e-14
    assert 0<=Y[1]-Y[2]<=16*B*r*r/b+1.e-14
    print("uniform A and y bounds",2*B*r*r,16*B*r*r/b)
