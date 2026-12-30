import json
from pathlib import Path
def load(name):return json.load(open(Path("data")/(name+"_summary.json")))
for b in load("binary_harmonic").values():
 shells=list(b['shells'].values())[:4]
 for r in shells:
    a,d,c=[r['I'+str(i)+'nn'] for i in [1,2,3]]
    assert abs(a+d+c-r['Knn'])<1e-7*max(1,abs(r['Knn']))
    assert abs(abs(a+d+c)/(abs(a)+abs(d)+abs(c))-r['Cnn'])<1.e-8
 print("T*1e4",b['T_e4'],"shell K/k2",[round(r["Knn_k2"],5) for r in shells],"ratio",[round(r['Cnn'],7) for r in shells])
for b in load('mono_wca').values():
 r=b['shells']['0']
 d=sum(abs(r['I'+str(i)]) for i in [1,2,3])
 raw=r['Sum_Kom']
 assert abs(raw-sum(r['I'+str(i)] for i in [1,2,3]))<1.e-9
 print("T",b['T'],"L1",d,"method, K, abs(K)/L1, minimum relative L1 correction")
 for k in ['Sum_Kom','K_vol','K_gle']:
    z=r[k]
    print(k,z,abs(z)/d,abs(z-raw)/d)
