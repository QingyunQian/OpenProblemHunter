"""Optional re-extraction of Ji et al. Fig. 15c from their arXiv v1 PDF."""
import numpy as np
from pathlib import Path
import sys,subprocess,tempfile,hashlib

def read(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='5917c8747e4ac686ae66e85f0298d7f879eecf0837150459bec9dd3620584df0'
    with tempfile.TemporaryDirectory() as d:
        base=Path(d)/'im'
        subprocess.run(['pdfimages','-f','24','-l','24',str(path),str(base)],check=True)
        pic=np.fromfile(str(base)+'-000.ppm',dtype=np.uint8)[-665*335*3:].reshape(335,665,3)[:,:,0]
    ticks=np.flatnonzero(pic[:252,96]<120)
    assert len(ticks)==21
    step,zero=np.polyfit(np.arange(100,-1,-5),ticks,1)
    rows=[]
    for i in range(6,39):
        x0=round(95+i*553/50)+1
        x1=round(95+(i+1)*553/50)
        sums=(pic[9:250,x0:x1]<140).sum(1)
        assert max(sums)>=9 and (sums==max(sums)).sum()==1
        rows.append(np.argmax(sums)+9)
    raw=(np.array(rows)-zero)/step
    print('tick fit, max rounding residual',step,zero,max(abs(raw-raw.round())))
    return raw.round().astype(int)
if __name__=='__main__':
    print(read(sys.argv[1]))
