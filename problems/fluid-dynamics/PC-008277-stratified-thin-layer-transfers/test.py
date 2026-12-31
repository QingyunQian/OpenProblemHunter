import json, pathlib
for k in (4,8,12,16,24,"rk4_nb_8","res128_nb_12"):
 f="nb_"+str(k) if type(k)==int else k
 r=json.loads(pathlib.Path("data/"+f+"_summary.json").read_text())
 s=r["global"]
 e=s["eps_inj"]
 print(f,r["config"]["n_samples"],*(round(s[t]/e,6) for t in ["eps_alpha_2dv","C_tot","budget_residual"]),s["C_3dw"]/s["C_tot"])
