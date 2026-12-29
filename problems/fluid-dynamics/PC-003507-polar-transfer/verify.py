"""Summarize reduced frames. Optional argument is a folder with regenerated *.bin.npz files."""
# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import sys
import numpy as np
path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
np.set_printoptions(precision=6,suppress=True)


def report(data,loss):
    b,e = data
    m = b.mean(axis=0)
    print("pairs Eg work visc diss residual Ebulk",m[:7])
    print("max instantaneous projection residual", round(abs(b[:,5]).max(),8))
    for j in (7,12):
        print("adv spin exchange relax energy", m[j:j+5])
        assert abs(m[j+2]+m[j+3]-m[j]-m[j+1])<.001
    assert abs(m[2]-m[3]-m[4]) < .001
    if loss:
        print("observed, budget net total energy rates",np.array([loss,m[2]-m[3]-m[4]-m[5]]))
    out=[]
    for i in range(3):
        rows=e[e[:,1]==i]
        s=np.average(rows[:,3:],axis=0,weights=rows[:,2]).reshape(2,2,2)
        print(("birth","death","ongoing")[i],int(sum(rows[:,2])),"full transfer (1/.65 1/1.2 2/.65 2/1.2)",s.sum(axis=1).ravel())
        print("  unit disk adv, spin",s[0].ravel())
        out.append(s.sum(axis=1))
    assert np.min(out[0]-out[2])>0 and np.min(out[2]-out[1])>0
    return np.stack(out)


def get(seed):
    with np.load(path/f"s{seed}.bin.npz") as d:
        b,e=d["base"],d["events"]
    assert b.shape == ((999 if seed<105 else 799),17) and e.shape[1]==11
    return b,e


def integrate(b):
    return (b[-1,[1,6]]-b[0,[1,6]]).sum()/((len(b)-1)*.1)


main=[get(i) for i in range(101,105)]
print("Pooled primary")
report(tuple(np.concatenate(x) for x in zip(*main)),np.mean([integrate(b) for b,e in main]))
values=[]
for i,run in enumerate(main,101):
    print("seed",i)
    values.append(report(run,integrate(run[0])))
    b,e=run
    blocks=[]
    for j in range(5):
        p=e[(e[:,0]>=j*200)&(e[:,0]<(j+1)*200)]
        vals=[np.average(p[p[:,1]==s,3]+p[p[:,1]==s,5],weights=p[p[:,1]==s,2]) for s in range(3)]
        blocks.append([vals[0]-vals[2],vals[1]-vals[2]])
    print("blockwise unit-disk excesses at .65",np.array(blocks))
values=np.asarray(values)
for i in (0,1):
    delta=values[:,i]-values[:,2]
    print("paired difference across independent runs and SE",delta.mean(axis=0).ravel(),delta.std(axis=0,ddof=1).ravel()/2)
print("Refined")
ref=get(105)
report(ref,integrate(ref[0]))
