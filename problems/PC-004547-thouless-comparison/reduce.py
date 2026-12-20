from pathlib import Path
import numpy as np
Path('blocks').mkdir(exist_ok=True)
for f in sorted(Path('data').glob('*.npz')):
    dest=Path('blocks')/f.name
    if dest.exists():continue
    x=dict(np.load(f))
    x['power']=abs(x['z'])**2
    out={k:v.reshape(20,-1,*v.shape[1:]).mean(1) for k,v in x.items()}
    np.savez_compressed(dest,**out)
    print(dest,len(x['delta']))
