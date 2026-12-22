"""Independent computational-basis audit. Include Z characters and data X supports."""
from itertools import combinations
from pathlib import Path
import runpy
build=runpy.run_path(str(Path(__file__).with_name("verify.py")))['build']
for w in list(range(6,49))+[59,60,61,100]:
    c=build(w)
    P=(1<<w)-1
    labels={i:1<<i for i in range(w)}
    faults=[]
    masks=[]
    s=w
    cx=peak=r=0
    for g,*a in c['ops']:
        i=a[0]
        bad=[(0,0)]
        if g=='CX':
            j=a[1]
            cx+=1
            assert i in labels and j>=w and i!=s
            labels[j]^=labels[i]
            bad=[(z,x) for z in (0,labels[i],labels[j],labels[i]^labels[j])
                 for x in ((0,1<<i) if i<w else (0,))]
        if g=='RZ':
            assert i==s and i not in labels
            labels[i]=0
        if g=='RX':
            assert i>s and i not in labels
            labels[i]=1<<(w+r)
            r+=1
            bad.append((labels[i],0))
        if g=='MX':
            z=labels.pop(i)
            masks.append(z>>w)
            bad.append((z,0))
        if g=='MZ':
            assert i==s and labels.pop(i)==P
        faults.append(bad)
        peak=max(peak,len(labels)-w)
    assert labels=={i:1<<i for i in range(w)}
    assert sorted(masks)==[1<<i for i in range(r)]
    assert peak==(3 if w==6 else 4) and cx==w+2*((w+5)//6)+2
    def check(z,x,b):
        if z<=P:
            assert min((x|z).bit_count(),(x|(z^P)).bit_count())<=b
    for group in faults:
        for z,x in group:
            check(z,x,1)
    for g,h in combinations(faults,2):
        for z,x in g:
            for u,y in h:
                check(z^u,x^y,2)
print('Independent phase and data-X audit passed at 47 weights')
