from concurrent.futures import ThreadPoolExecutor
import json,subprocess,math,statistics as st
from pathlib import Path
import tempfile
def experiment(item):
    i,k=item
    args=[exe,"--model","bent_tri","--M","100","--isobar","1","--rho","0.96","--P","30","--T","4.0","--kb","1000","--ktheta",str(k),"--dt","0.002","--eq_npt","30000","--eq_nvt","14000","--prod","24000","--is_samples","0","--seed",str(59629+i*227)]
    raw=subprocess.check_output(args,stderr=subprocess.STDOUT,text=True)
    s=json.loads(next(l for l in raw.splitlines() if l.startswith('{"model"')))
    return [i,k]+[s[h] for h in ['T_mean','P_mol','P_at','rho','tau_at','tau_cm','tau_h1','tau_h2','tau_2','rho_RT_tau','rho_disp_tau']]
with tempfile.TemporaryDirectory() as d:
 exe=str(Path(d)/"trial")
 subprocess.run(["g++","-O3","-std=c++17","molglass_sim.cpp","-o",exe],check=True)
 z=[]
 with ThreadPoolExecutor(4) as pool:
    for row in pool.map(experiment,[(i,k) for i in range(8) for k in (0,300)]):
        print(*row,flush=True)
        z.append(row)
 for j in (5,6,7,10,11,12):
    a,b=[v[j] for v in z[::2]],[v[j] for v in z[1::2]]
    d=[y-x for x,y in zip(a,b)]
    print("col",j,"means",st.mean(a),st.mean(b),"diff",st.mean(d),"paired t halfwidth",2.365*st.stdev(d)/math.sqrt(len(d)))
