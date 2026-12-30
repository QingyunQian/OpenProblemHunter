from pathlib import Path
t=Path('verification_output.txt').read_text()
def rows(section):
    section=t.split('=== SUITE '+section+':')[1].split('=== SUITE')[0] if section!='6C' else t.split('[6C] 32x32 2D')[1].split('[PASS]')[0]
    return [l.split() for l in section.splitlines() if l.strip() and l.strip()[0].isdigit()]
A,B=rows('4A'),rows('4B')
assert len(A)==7 and len(B)==9
for subset in A,B:
    for l in subset:
        uniform,bare,physical,_,ratio,kir,cut=map(float,l[5:12] if subset is A else l[4:11])
        assert abs(physical/uniform-ratio)<.001 and cut>bare
    print('suppressed points',[(l[0],l[1] if subset is B else None) for l in subset if float(l[9 if subset is A else 8])<1])
print('4B range up to .13',min(float(l[8]) for l in B if float(l[1])<=.13),max(float(l[8]) for l in B if float(l[1])<=.13))
for r,z in [(20,2.0750),(100,2.1804)]:
    print('contrast, local excess vs disk',r,z/(2*r/(r+1))-1)
for l in rows('6C'):
    print('eta, relaxation, gain',l[1],1-float(l[5]),l[6])
