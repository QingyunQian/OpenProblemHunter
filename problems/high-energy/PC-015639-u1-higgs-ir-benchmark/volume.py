"""Unweighted pairwise volume sensitivity, no Monte Carlo rerun."""
import ast,itertools,math
from pathlib import Path
tree=ast.parse(Path("verify_all.py").read_text())
rows=next(ast.literal_eval(s.value) for s in tree.body if isinstance(s,ast.Assign) and getattr(s.targets[0],"id","")=="U1_LATTICE_DATASET")
for x in [.14,.18]:
    sel=[r for r in rows if r[0]==x and r[2]==r[3]==r[4]]
    for b in sorted(set(r[1] for r in sel)):
        subset=sorted([r for r in sel if r[1]==b])
        print('x beta',x,b)
        for r in subset:print('L physical y se jump se',r[2],r[2]/b,*r[7:11])
        for a,c in zip(subset,subset[1:]):
            def intercept(p,col):
                u,v=a[2]**p,c[2]**p
                return ((v*c[col]-u*a[col])/(v-u),math.hypot(v*c[col+1],u*a[col+1])/(v-u))
            print(a[2],c[2],'jump shift, in quadrature se',(c[9]-a[9]),(c[9]-a[9])/math.hypot(a[10],c[10]))
            for p in [2,3,4]:print('exponent',p,'jump,se,y,se',*intercept(p,9),*intercept(p,7))
