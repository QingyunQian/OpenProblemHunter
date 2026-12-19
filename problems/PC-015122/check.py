from scipy.integrate import quad
a=b=.3
R,H,c,Om=70,70,299792.458,.3
s=R*(b/(a+b))**(1/3)
I=a*s*s/2+b*(R**3*(1/s-1/R)-(R*R-s*s)/2)
def g(r):return min(a*r**3,b*(R**3-r**3))/r**2
assert abs(quad(g,0,R,points=[s])[0]-I)<1e-8
z=.5*Om*H*I/(c*100)
print("switch Mpc, integral, maximal fractional shift",s,I,z)
assert 0<z<2.01e-4
