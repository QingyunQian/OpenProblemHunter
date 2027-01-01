"""Decompose the primary's lower-multiplet excitation by linearity.
Run in the directory containing tidal.py and tide.so.
"""
from tidal import *
from scipy.interpolate import CubicSpline
def orbit_rhs(x,Y):
    e=Y[0]
    return [-19/12*e*(1-e*e)/x*(1+121*e*e/304)/(1+73*e*e/24+37*e**4/96)]
ep=solve_ivp(orbit_rhs,(x0,.09),[e0],method='DOP853',rtol=1e-12,atol=1e-15,dense_output=True)
T2=basis(ex,ey,ez)[0]
def rhs_coeff(x,N,sz):
    e=ep.sol(x)[0];j=np.sqrt(1-e*e)
    xp=3.2*x**5/j**7*(1+73*e*e/24+37*e**4/96)
    dl,dp,nu=orbital(x,e)
    theta=N*dl+2*dp
    l=np.arange(sz)*2*np.pi/sz
    u=l.copy()
    for i in range(6):u=l+e*np.sin(u)
    r=(1-e*np.cos(u))/x
    z=((np.cos(u)-e-1j*j*np.sin(u))/(x*r))**2*np.exp(1j*N*l)
    E=.75*np.mean(z/r**3)*T2
    I=.125*np.mean(z*r**2)*T2
    Omega=3.5*x**3/j**3*(.25*j/np.sqrt(x)*ez+.015*spin)
    J=np.cross(Omega,np.eye(3)).T
    for _ in range(5):I=J@I-I@J-1j*theta*I
    return np.r_[xp,nu[0]-theta,.5j*h[0]*(T.conj()@(E-.4*I).ravel())]
for grid in [201,401]:
    for N in [3,2]:
        X=np.linspace(x0,.09,grid)
        sp=CubicSpline(X,[rhs_coeff(x,N,grid//5) for x in X])
        def fun(x,b):
            p=sp(x)
            return (p[6:]-(g[0]+1j*p[1:6])*b)/p[0]
        p=sp(x0)
        sol=solve_ivp(fun,(x0,.09),p[6:]/(g[0]+1j*p[1:6]),method='DOP853',
                      rtol=1.e-9,atol=1.e-15,dense_output=True)
        assert sol.success
        for k in range(5):
            x=brentq(lambda s:sp(s)[k+1].real,x0,.09)
            print('grid N m x contribution center endpoint',grid,N,m[k],
                  '%.8f %.8g %.8g'%(x,abs(sol.sol(x)[k]),abs(sol.y[k,-1])))
