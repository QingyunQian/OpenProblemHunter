from math import sqrt,pi,exp
# Results transcribed from Table I of arXiv:1009.4303. Energies in eV.
# Name, PBE0, PBE0 with inverse PBE dielectric mixing, HSE06, experimental reference.
cases=[
 ('Si',1.78,.98,1.16,1.17),('C',6.06,5.48,5.33,5.48),
 ('SiC',2.95,2.28,2.24,2.40),('AlP',2.93,2.24,2.27,2.45),
 ('Ge',1.31,.32,.77,.74),('GaAs',2.09,1.04,1.47,1.52),
 ('MgO',7.27,8.06,6.53,7.83),('LiCl',8.50,9.28,7.80,9.40),
 ('LiF',12.26,15.27,11.53,14.20)]
alpha,mu=.25,.11
C=2*alpha*mu*27.211386/sqrt(pi)
print("leading loss (eV)",round(C,6))
print("system  screen  loss  range_residual  ref_residual  predicted  measured  required_budget")
for name,g0,gd,gh,ge in cases:
    s=g0-gd
    loss=g0-gh
    r=C-loss
    b=gd-ge
    pred=s-C
    obs=gh-ge
    if abs(pred+r+b-obs)>1e-12:raise ArithmeticError
    print(name,*[f"{x:+.3f}" for x in (s,loss,r,b,pred,obs,abs(pred-obs))])
# Independent reference sensitivity: Table II of arXiv:1901.00824.
# Material, experimental gap, magnitude of zero-point reduction.
refs={'Si':(1.17,.06),'C':(5.48,.37),'SiC':(2.39,.11),'AlP':(2.51,.02),'MgO':(7.83,.53)}
for name,_,_,gh,_ in cases:
    if name in refs:
        e,z=refs[name]
        print(name,"vs alternate reference and estimated static reference",round(gh-e,3),round(gh-e-z,3))
# Check the cubic integral estimate on a solvable two-site exchange kernel.
# Occupied projector onto the plus vector. Kernel off-diagonal is scaled by exp(-(u*d)^2).
for d in (.5,2.,8.):
    for n in (1000,2000):
        r=sum(1-exp(-((i+.5)*mu*d/n)**2) for i in range(n))/n
        if not 0<=r<=(mu*d)**2/3:raise ArithmeticError
print("accounting and Gaussian remainder checks passed")

# Use rational decimal table values for the two obstruction certificates.
from fractions import Fraction as Fr
budgets={}
pos=[]
neg=[]
for name,g0,gd,gh,ge in cases:
    g0,gd,gh,ge=[Fr(str(x)) for x in (g0,gd,gh,ge)]
    gap=g0-gd
    obs=gh-ge
    budgets[name]=gap-obs
    if obs>0:pos.append(gap)
    if obs<0:neg.append(gap)
if not min(pos)==Fr(99,100)<max(neg)==Fr(105,100):raise ArithmeticError
lo,hi=min(budgets.values()),max(budgets.values())
if lo!=budgets['LiF'] or hi!=budgets['GaAs']:raise ArithmeticError
mid=(lo+hi)/2
if mid!=Fr(38,100) or max(abs(mid-v) for v in budgets.values())!=Fr(72,100):raise ArithmeticError
print("no common sign correction, best common loss and worst error",float(mid),float((hi-lo)/2))

# Sensitivity to experimental ZPR from Table 1 of Miglio et al. (2020), arXiv:2011.12765:
# Ge: -52 meV, GaAs: -60 meV (E_static = E_exp - ZPR, so HSE06 - E_static = obs + ZPR).
zpr_miglio={'Ge':Fr(-52,1000),'GaAs':Fr(-60,1000)}
budgets_zpr={}
obs_zpr={}
for name,g0,gd,gh,ge in cases:
    g0,gd,gh,ge=[Fr(str(x)) for x in (g0,gd,gh,ge)]
    gap=g0-gd
    ez=gh-(ge-zpr_miglio.get(name,Fr(0)))
    obs_zpr[name]=ez
    budgets_zpr[name]=gap-ez
if obs_zpr['Ge']!=Fr(-22,1000) or obs_zpr['GaAs']!=Fr(-110,1000):raise ArithmeticError
if not all(v<0 for v in obs_zpr.values()):raise ArithmeticError
lo_z,hi_z=min(budgets_zpr.values()),max(budgets_zpr.values())
mid_z=(lo_z+hi_z)/2
if mid_z!=Fr(41,100) or (hi_z-lo_z)/2!=Fr(75,100):raise ArithmeticError
print("after Miglio 2020 ZPR (Ge -52 meV, GaAs -60 meV): Ge, GaAs static errors",float(obs_zpr['Ge']),float(obs_zpr['GaAs']),"all negative; minimax common loss, worst error",float(mid_z),float((hi_z-lo_z)/2))
