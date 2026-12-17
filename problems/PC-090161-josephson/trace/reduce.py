from lp import *
from scipy.signal import find_peaks
from pathlib import Path
source=Path('lp.py').read_text().split('if __name__')[0].split('def solve(rows):')[1]
exec("def run(rows):"+source.replace('ind=m2-.7233*m1>-.004','ind=np.unique(np.r_[find_peaks(m2-.7234*m1)[0],np.where((a<9)&(m2-.7234*m1>-.0003))[0][::2]])').replace('method=\'highs\'','method="highs-ds"'))
run([z for z in rows() if z[5]<.77 and z[-1]<=.004 and z[0]==1])
