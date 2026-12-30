from verify_all import SMEFTPoint,solve_nucleation,compute_washout_exponent
p=SMEFTPoint(Lambda=1000.,c_H=-1.16,c_tH_R=3.20,order=6)
n=solve_nucleation(p)
w=compute_washout_exponent(p,n['Tn'])
print('xc, vn/Tn, Esph/Tn',n['xc_pot'],n['vn_over_Tn'],w['E_sph_over_T_n'])
assert n['xc_pot']>0 and n['vn_over_Tn']>1.03 and w['E_sph_over_T_n']>35.3
for mass,v,l in [(850,(1.677,.844,1.196),(6.6,15.8,11.1)),(950,(1.240,.686,.871),(11.,19.2,16.3))]:
    print(mass,'error reduction factors vs UV (order 6 absolute error / order 8 absolute error)')
    for a,b,y in (v,l):print(abs(a-y)/abs(b-y))
