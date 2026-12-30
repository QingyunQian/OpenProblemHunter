import tempfile,subprocess,os
from verify_all import QMC_CPP_SOURCE,calibrate_V_IB,exact_dimer_energy
mu=.5
g=calibrate_V_IB(.05)/mu
k,E=exact_dimer_energy(mu,g)
print('g, kd and reference mu E',g,k,mu*E)
with tempfile.TemporaryDirectory() as d:
    exe=d+'/solver'
    subprocess.run(['g++','-O2','-fopenmp','-std=c++17','-x','c++','-','-o',exe],input=QMC_CPP_SOURCE,text=True,check=True)
    for taper in (.25,1.):
        for mode,h,n,nt,ns,m in [('pol_dmc',.01,256,2000,4000,32),('pol_dmc',.005,256,4000,8000,32),('pigs',.08,24,400,800,32),('pigs',.04,24,400,800,64)]:
            a=[mode,1,1,g,0,0,h,n,nt,ns,32,taper,0,0,2.2,1,0,m]
            row=subprocess.check_output([exe]+list(map(str,a)),text=True,env={**os.environ,'OMP_NUM_THREADS':'1'}).split()
            v=dict(t.split('=') for t in row[1:3])
            print(mode,taper,h,'mu E',mu*float(v['E']),'nominal err',mu*float(v['err']),'deviation',mu*(float(v['E'])-E),flush=True)
