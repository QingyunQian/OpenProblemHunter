# SPDX-License-Identifier: Apache-2.0
"""Optional audit of Feldman et al. Figure 12 vector paths, arXiv:2508.14687."""
import sys, hashlib, subprocess, tempfile
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from scipy.optimize import least_squares

pdf=Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=="fb7fa8f2140308c6b35c42b6407704e7d721525364ce4a3335cab8f656b00224"
with tempfile.TemporaryDirectory() as d:
    svg=Path(d)/'p.svg'
    subprocess.run(['pdftocairo','-svg','-f','14','-l','14',str(pdf),str(svg)],check=True)
    paths=[p for p in ET.parse(svg).iter() if p.tag.endswith('path') and
           p.get('stroke-width')=='1.5' and p.get('d','').startswith('M 197.43')]
assert len(paths)==6
# Main-panel ticks in untransformed path coordinates, read with Poppler 24.02.0.
# x ticks at 1 micron and 10 mm, y ticks at 0 and 1.
print("T/K line half-visibility_um A_at_low_loss/m^-2 A_at_high_loss/m^-2 V_at_10mm")
coeff=[]
for i,p in enumerate(paths):
    a=np.fromstring(p.get('d').replace("M"," ").replace("L"," "),sep=" ").reshape(-1,2)
    x=10**(-6+4*(a[:,0]-267.845288)/(549.509952-267.845288))
    v=(a[:,1]-63.03024)/(333.517019-63.03024)
    assert (i%2==1)==('stroke-dasharray' in p.attrib)
    def fit(lo,hi):
        s=(v>lo)&(v<hi)
        assert s.sum()>=2
        return np.median(-np.log(v[s])/x[s]**2)
    A=fit(.9,.99)
    B=fit(.15,.45)
    coeff.append(A)
    print([4,10,300][i//2],['solid','dashed'][i%2],
          '%.3f %.6g %.6g %.5f'%(1e6*10**np.interp(.5,v[::-1],np.log10(x[::-1])),A,B,v[-1]))
    if i==1:
        def err(z):
            depth,scale=np.exp(z)
            return np.exp(depth*np.expm1(-(x/scale)**2))-v
        opt=least_squares(err,np.log([5,.002]))
        print('4 K dashed empirical Gaussian saturation fit, depth, length_m, max_abs_V_error',
              '%.6g %.6g %.6g'%(*np.exp(opt.x),abs(opt.fun).max()))
for i in (0,2,4):
    print('solid/dashed low loss A','%.6f'%(coeff[i]/coeff[i+1]))

# Fit just one scale per path. Dashed: RI Eq. (22), with NO fitted thermal length.
from scipy.special import erf
from scipy.constants import c,hbar,k as kb
for i,p in enumerate(paths):
    T=[4,10,300][i//2]
    a=np.fromstring(p.get('d').replace("M"," ").replace("L"," "),sep=" ").reshape(-1,2)
    x=10**(-6+4*(a[:,0]-267.845288)/(549.509952-267.845288))
    v=(a[:,1]-63.03024)/(333.517019-63.03024)
    L=np.pi**(2/3)*hbar*c/(kb*T)
    law=x*x if i%2==0 else 3*L**2*(1-np.sqrt(np.pi)*L/(2*x)*erf(x/L))
    fit=least_squares(lambda z:np.exp(-np.exp(z)*law)-v,np.log([coeff[i]]))
    print(T,["quadratic","RI22"][i%2],"slope %.9g max_residual %.5g"%(np.exp(fit.x[0]),abs(fit.fun).max()))

# Fix the two scale coefficients at 4 K only, then predict the remaining vertices.
for i,p in enumerate(paths):
    T=[4,10,300][i//2]
    a=np.fromstring(p.get('d').replace("M"," ").replace("L"," "),sep=" ").reshape(-1,2)
    x=10**(-6+4*(a[:,0]-267.845288)/(549.509952-267.845288))
    v=(a[:,1]-63.03024)/(333.517019-63.03024)
    L=np.pi**(2/3)*hbar*c/(kb*T)
    scale=(T/4)**6*(1.e-7 if T==300 else 1.)
    law=x*x if i%2==0 else 3*L**2*(1-np.sqrt(np.pi)*L/(2*x)*erf(x/L))
    pred=np.exp(-scale*[285070.958,1114644.67][i%2]*law)
    print("4K calibration",T,["solid","dashed"][i%2],len(v),"vertices max error %.5g"%abs(pred-v).max())
