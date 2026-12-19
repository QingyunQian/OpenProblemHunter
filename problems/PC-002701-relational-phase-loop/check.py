from cmath import exp,pi
for R,d in ((4,1),(3,.2),(10,1.5)):
    a=[[1/(R+(j-b)*d) for j in range(2)] for b in range(2)]
    z=a[0][0]+a[1][1]-a[1][0]-a[0][1]
    if abs(z+2*d*d/(R*(R*R-d*d)))>1e-13:raise ArithmeticError
    for beta in (0,pi/2,pi):
        for j in (0,1):
            p=abs(1+exp(1j*(j*z-beta)))**2/8
            if abs(p-(1+exp(1j*(j*z-beta)).real)/4)>1e-14:raise ArithmeticError
    print(R,d,"mixed phase at unit prefactor",z)

for mass in (1.,10.,100.):
    for dist in (10.,20.,40.):
        d=1.; dx=d/mass
        val=mass*(1/dist-1/(dist+d)-1/(dist+dx)+1/(dist+d+dx))
        if not 0<val<=2*d*d/dist**3+1.e-13:raise ArithmeticError
print("9 exact collinear recoil contributions within support bounds")
