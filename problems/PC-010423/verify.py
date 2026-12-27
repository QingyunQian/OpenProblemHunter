from math import pi, sqrt, exp, expm1
G,hbar,u,e=6.675e-11,1.055e-34,1.661e-27,1.602e-19
Omega=1.e-6
m=65*u
a,R=1.e-10,1.e-12
# Worst-case finite copper mass bound and hard-core packing
N=17/(62*u)
B=G*m*(1/(sqrt(pi)*R)+(7+6*N**(2/3))/a)
power=Omega*B
one_day=(Omega+2/86400)*B
# Independent short-time improvement uses Cauchy on noise-response
def finite_power(T):
    return B*((-expm1(-Omega*T))/T + Omega*(1+expm1(-Omega*T)/(Omega*T)))
Pwhite=G*hbar/(4*sqrt(pi)*R**3)
Eth=1e3*e
count=1.e4*3.16e7*Pwhite*(Omega*hbar/Eth)**2/Eth
force=(8.2e-14/R)**3
M=1.e6*u
contrast=G*M*M/(sqrt(pi)*hbar*R)*100
print('B/M, steady power per kg',B,power)
print('upper bounds at day and year',finite_power(86400),finite_power(3.16e7))
print('white W/kg, counts per 10 tonne yr, force ratio, visibility exponent',Pwhite,count,force,contrast)
if max(power,finite_power(86400),finite_power(3.16e7))>=2.e-13 or count>=1e-20 or force>=.001 or contrast>=.0002:
    raise ValueError('bound')
# Analytical e-fold loss and signal-to-noise exponent on a grid
for s in (0.1,1.,10.,100.,1000.):
    z=1-exp(-s)
    V=s-z
    out=s-2*z+(1-exp(-2*s))/2
    if abs(V-out-z*z/2)>1.e-10 or not (0<out<V<s):
        raise ValueError('memory balance')
    print('time/bandwidth_time, decoherence, output, memory',s,V,out,z*z/2)
