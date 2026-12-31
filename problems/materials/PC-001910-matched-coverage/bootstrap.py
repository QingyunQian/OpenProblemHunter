import ast
import numpy as np
from pathlib import Path
for line in Path("train.txt").read_text().splitlines():
 if " 11 [" in line or " 13 [" in line:
    s=line.index('[')
    a=np.array(ast.literal_eval(line[s:line.index("]")+1]))
    b=np.random.default_rng(728).choice(a,(50000,len(a))).mean(axis=1)
    lo=(a.sum()-a)/(len(a)-1)
    print(len(a),a.mean(),np.percentile(b,[2.5,97.5]),np.median(a),lo.min(),lo.max())
