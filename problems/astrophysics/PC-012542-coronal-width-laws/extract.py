"""Re-extract Figure 11 of Breu et al., arXiv:2501.16293v1. Requires pdftocairo."""
from pathlib import Path
import tempfile, hashlib, subprocess, xml.etree.ElementTree as ET, re, sys
import numpy as np

def counts(pdf):
    expected="616cc09554811514397ee7b9668dafbb5c9eb3f0fe45725bcbd8a826e96fa088"
    assert hashlib.sha256(Path(pdf).read_bytes()).hexdigest()==expected
    with tempfile.TemporaryDirectory() as t:
        name=Path(t)/'plot.svg'
        subprocess.run(['pdftocairo','-svg','-f','10','-l','10',str(pdf),str(name)],check=True)
        paths=[x for x in ET.parse(name).getroot().iter()
               if x.get('transform','').startswith('matrix(0.468041') and x.get('d')]
    assert len(paths)==229
    def points(i):
        a=np.array(list(map(float,re.findall(r'-?[0-9]+\.?[0-9]*',paths[i].get('d')))))
        return a.reshape(-1,2)
    lines=[]
    for wave,start,tick,ytick,step in ((171,0,60,65,20),(193,79,139,143,20),(211,153,213,217,10)):
        zero=points(tick)[0]
        unitx=points(tick+1)[0,0]-zero[0]
        unity=(points(ytick+5)[0,1]-zero[1])/(step*5)
        for j,lab in enumerate(('LR','HR','MR')):
            left=[]
            right=[]
            nums=[]
            for b in range(20):
                i=start+20*j+b
                assert paths[i].get('stroke-opacity')=='0.2'
                p=points(i)
                assert abs(p[:,1].min()-zero[1])<.01
                left.append((p[:,0].min()-zero[0])/unitx)
                right.append((p[:,0].max()-zero[0])/unitx)
                n=(p[:,1].max()-zero[1])/unity
                assert abs(n-round(n))<.02
                nums.append(round(n))
            edges=np.linspace(left[0],right[-1],21)
            assert np.max(abs(edges[:-1]-left))<.0004
            assert np.max(abs(edges[1:]-right))<.0004
            lines.append('%d %s %.6f %.6f '%(wave,lab,*edges[[0,-1]])+' '.join(map(str,nums)))
    return '\n'.join(lines)

if __name__=='__main__':
    print(counts(sys.argv[1]))
