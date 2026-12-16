"""Structural regression tests, with the digest check switched off for these mutations."""
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
v=runpy.run_path(str(root/"verify.py"))
for case in (5,6):
    raw=v["cover"]["direct"](v["data"],case)
    for sec in "XZ":
        rows=(root/f"{case}{sec}.txt").read_text().splitlines()
        dims=[int(l.split()[3]) for l in rows]
        samples=[rows[:-1],rows+[rows[0]],rows[:-1]+[rows[0]],rows[::-1]]
        for idx in (0,1,2,3,10,11,12,13,14,15,44,45,46):
            fields=rows[0].split()
            fields[idx]="?" if idx==0 else str(int(fields[idx])+1)
            samples.append([" ".join(fields)]+rows[1:])
        if sec=="Z" or case==6:
            pos=next(i for i,s in enumerate(rows) if len(s.split())>47)
            fields=rows[pos].split()
            fields[-1]=fields[-2]
            samples.append(rows[:pos]+[" ".join(fields)]+rows[pos+1:])
            fields=rows[pos].split()
            # Keep the weight and order while replacing one physical site.
            support=list(map(int,fields[47:]))
            missing=next(i for i in range(864) if i not in support)
            changed=sorted(support[1:]+[missing])
            samples.append(rows[:pos]+[" ".join(fields[:47]+list(map(str,changed)))]+rows[pos+1:])
        for sample in samples:
            try:
                v["validate"]("\n".join(sample)+"\n",case,sec,dims,raw,check_digest=False)
            except AssertionError:
                continue
            raise AssertionError("Malformed transcript accepted")
        print(case,sec,len(samples),"malformed variants rejected")
