"""Negative tests for all thirty rows, extending the PC-90085 audit."""
import runpy
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
d = runpy.run_path(str(Path(__file__).with_name('verify.py')))
for stage in d['SIZES']:
    lines = (d['ROOT']/(stage+'.txt')).read_text().splitlines()
    d['validate'](stage,'\n'.join(lines))
    failures = 0
    for i in range(1,len(lines)):
        bad = [lines[:i]+lines[i+1:], lines+[lines[i]]]
        for j in (1,4,6,7,8,9):
            fields = lines[i].split()
            fields[j] = str(int(fields[j])+1)
            bad.append(lines[:i]+[' '.join(fields)]+lines[i+1:])
        for sample in bad:
            try:
                d['validate'](stage,'\n'.join(sample))
            except (AssertionError,KeyError):
                failures += 1
            else:
                raise RuntimeError(f'undetected change in {stage} row {i}')
    assert failures == 8*(len(lines)-1)
    print(stage,failures,'malformed transcript variants rejected')
