"""Reference-orbit kinematics and conditional spin leakage allowances, SI."""
from math import pi, sqrt, exp, acos
gamma = 20.
radius = 1100.
c = 299792458.
beta = sqrt(1.-gamma**-2)
hb = 6.582119569e-16
mass = 194.7
charge = 82
B = mass*gamma*beta/(.299792458*charge*radius)
tau = 2*pi*radius/(gamma*beta*c)
Erest = gamma*beta*c*B
Bre = gamma*B
photon = gamma*5.08503
muB = 5.7883818e-5
g = 1.73
# Nominal one-turn loss and conservative envelope (shorter 390 us lifetime).
decay = 1.-exp(-tau/.0003995)
ratio = Erest*(5.291772109e-11/83)/60000.
# Conditional non-axial residual, not a measured value.
residual = 1.e-11
variation = .001
amp = residual*tau/hb + 5*variation
# Hamiltonian perturbation bound plus trace-norm bound for one jump channel.
trace_error = 2*amp+2*tau/.000390
print("B_lab_T %.7f B_rest_T %.7f E_rest_Vm %.6g"%(B,Bre,Erest))
print("proper_us %.7f lab_us %.7f loss %.7f"%(tau*1.e6,gamma*tau*1.e6,decay))
print("electron_phase_rad %.6g energy_ratio %.6g"%(g*muB*Bre*tau/hb,g*muB*Bre/5.08503))
print("lab_pump_eV %.5f angle_rad %.7f dipole_ratio %.6g"%(photon,acos(beta),ratio))
print("conditional_spin_bounds %.7f %.7f"%(amp,1-trace_error))
if not (.99 < 1-2*decay < 1 and 1-trace_error > .94):
    raise ArithmeticError("insufficient retention")
