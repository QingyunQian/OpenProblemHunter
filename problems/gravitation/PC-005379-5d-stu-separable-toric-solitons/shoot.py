import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
r = sp.Symbol('rho',positive=True)
ys = sp.symbols("y0:6")
F,Fp,Fpp,F3,F4,F5=ys
def D(g):return sp.diff(g,r)+sum(sp.diff(g,yi)*yj for yi,yj in zip(ys,ys[1:]))
Phi=(Fpp-2)/(12*r)
theta=-Fpp/(12*r)+Fp/(6*r*r)-1/(6*r)
S=36*Phi*theta
L=-6*D(F*D(Phi))/r+24*(theta**2-Phi**2)
omega=-r*(L-S)/48
eq=sp.factor(r*D(L-S)-2*S)
t,p,b,c,d=sp.symbols('t p b c d')
at={r:1,F:0,Fp:p,Fpp:2*b,F3:6*c,F4:24*d}
c0=sp.factor(sp.solve(omega.subs(at),c)[0])
d0=sp.factor(sp.solve(eq.subs(at).subs(c,c0),d)[0])
print("bolt b3 b4",c0,d0)
coefs=sp.lambdify((p,b),(c0,d0),"numpy")
v5=sp.factor(-eq.subs(F5,0)/eq.diff(F5))
# Cross-check against the minimal radial equation in Lucietti-Ovchinnikov (65).
# For a monomial r0^(-j) * Z(rho), rho=r0^2/4, r0 d/dr0 gives (2 rho D-j)Z.
jets=[F/r**2]
for j in range(5):
    jets.append(2*r*D(jets[-1])-j*jets[-1])
v,v1,v2,v3,v4,v_5=jets
check=(3*v*v_5+6*v1*v4+30*v*v4+44*v1*v3+(47*v-32)*v3+
       8*v2**2-3*(13*v+32)*v2+26*v1*v2-34*v1**2+3*v1*(13*v+32))
assert sp.cancel(check.subs(F5,v5))==0 and sp.cancel(check.diff(F5))!=0
wref=(-3*v2**2-64*v2+23*v1**2+v1*(6*v3+28*v2-320)+
        2*v*(3*v4+30*v3+77*v2+115*v1-192)+192*v**2+192)/(2304*4*r)
assert sp.cancel(wref-omega)==0
print("Radial equation and omega verified against (65) and (67).")
d5=sp.lambdify((r,*ys[:5]),v5,"numpy",cse=True)
observe=sp.lambdify((r,*ys[:5]),(Phi/2,omega),"numpy",cse=True)
def solve(p,b,e=1e-4,R=1e4,method='DOP853',rtol=2e-11):
    c,d=coefs(p,b)
    y0=[p*e+b*e**2+c*e**3+d*e**4,p+2*b*e+3*c*e**2+4*d*e**3,2*b+6*c*e+12*d*e**2,6*c+24*d*e,24*d]
    def rhs(z,y):
        x=np.exp(z)
        return x*np.array([*y[1:],d5(x,*y)])
    out=solve_ivp(rhs,(np.log1p(e),np.log(R)),y0,method=method,rtol=rtol,atol=1e-14,dense_output=True)
    assert out.success
    xx=np.geomspace(1+e,R,1001)
    Y=out.sol(np.log(xx))
    h,o=observe(xx,*Y)
    v=Y[0]/xx**2-o**2/(xx*h**3)
    a=o/h-Y[1]/(6*xx)+1/3
    assert min(v.min(),h.min(),Y[0].min())>0
    return v[-1],a[-1],v.min(),h.min(),Y[0].min()
from scipy.optimize import brentq
for pp,bb in ((1,2),(1,3),(1,4),(1,5),(1,6),(1,8),(1,10),(2,2),(2,8)):
    v,a,vmin,hmin,fmin=solve(pp,bb)
    print("p b v^2 a min(v^2) min(H) min(F)",pp,bb, "%.9g %.9g %.8g %.8g %.8g"%(v,a,vmin,hmin,fmin))
for lo,hi in ((3,4),(8,10)):
    sol=[]
    for R,e,tol in ((1e3,1e-4,2e-10),(1e4,1e-4,2e-11),(1e4,4e-5,4e-12),(3e4,4e-5,4e-12)):
        def fun(b):
            return solve(1,b,e,R,rtol=tol)[0]-0.02
        left,right=fun(lo),fun(hi)
        assert left*right<0
        root=brentq(fun,lo,hi,xtol=2e-7)
        v,a,*_=solve(1,root,e,R,rtol=tol)
        assert abs(v-0.02)<2e-6
        sol.append(root)
        print("R eps tol b2 bracket-edges v^2 a |3a-(1-v^2)|",R,e,tol,"%.8f %+.6g %+.6g %.9f %.9f %.3g"%(root,left,right,v,a,abs(3*a-1+v)))
    check=solve(1,sol[-1],4e-5,3e4,method="Radau",rtol=2e-11)
    print("Radau recheck at R=30000, v^2=%.9f a=%.9f"%check[:2])
    assert abs(check[0]-0.02)<2e-6
print("Finite cutoffs only. No assertion of existence at conformal infinity.")
