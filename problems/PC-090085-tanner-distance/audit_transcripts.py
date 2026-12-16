"""Negative tests of the saved-counter audit. Run from this directory."""
if not __debug__: raise RuntimeError('Assertions must be enabled.')
import runpy
from pathlib import Path
d=runpy.run_path('verify.py')
for stage,path in [('early','early.txt'),('middle','middle.txt'),('nine','nine.txt'),('high','high.txt')]:
    lines=Path(path).read_text().splitlines()
    bad=[lines[:-1],lines+[lines[-1]],lines[:-1]+[lines[1]]]
    for pos in (1,4,6,7,8):
        fields=lines[1].split()
        fields[pos]=str(int(fields[pos])+1)
        bad.append([lines[0],' '.join(fields)]+lines[2:])
    failures = 0
    for sample in bad:
        try:d['validate'](stage,'\n'.join(sample))
        except (AssertionError,KeyError):
            failures+=1
    assert failures==len(bad)
    print(stage,failures,'malformed transcript variants rejected')
