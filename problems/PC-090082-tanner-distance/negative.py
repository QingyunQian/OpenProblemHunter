"""Negative tests for the deterministic search-transcript checker."""
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions")
base = Path(__file__).resolve().parent
v = runpy.run_path(str(base/"verify.py"))
for sec in "XZ":
    lines=(base/(sec+".txt")).read_text().splitlines()
    dims=[int(l.split()[3]) for l in lines]
    samples=[lines[:-1],lines+[lines[0]],lines[:-1]+[lines[0]],lines[::-1]]
    for i in (0,1,2,3,10,11,12,13,14,15,44,45):
        row=lines[0].split()
        row[i]="Q" if i==0 else str(int(row[i])+1)
        samples.append([" ".join(row)]+lines[1:])
    for sample in samples:
        try:
            v["check"]("\n".join(sample)+"\n",sec,dims,49162 if sec=="X" else None)
        except AssertionError:
            continue
        raise AssertionError("Corrupt transcript accepted")
    print(sec,len(samples),"malformed transcripts rejected")
