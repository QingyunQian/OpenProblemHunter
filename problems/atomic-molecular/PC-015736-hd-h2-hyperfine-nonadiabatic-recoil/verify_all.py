"""Independent atomic tests and finite-basis audit. See rerun.py for direct solver runs."""
from pathlib import Path
import re,runpy
from decimal import Decimal as D
runpy.run_path("hydrogen.py",run_name="__main__")
def read(f):
    pairs=re.findall(r'dA_kin\s+\((\+cc|NO cc)\)\s+=\s+([+-]?\d+\.\d+) a.u.\s+=\s+([+-]?\d+\.\d+) Hz',f.read_text())
    labels=['HD-d','HD-p'] if f.name.startswith('hd') else [f.name.split('-')[0]]
    units=re.findall(r'Hz_unit =\s*(\d+\.\d+)',f.read_text())
    assert len(units)==len(labels) and len(pairs)==2*len(labels),f
    for i,name in enumerate(labels):
        assert [p[0] for p in pairs[2*i:2*i+2]]==['+cc','NO cc']
        for _,a,b in pairs[2*i:2*i+2]:
            assert abs(D(a)*D(units[i])-D(b))<D('0.0001'),f
        yield name,[D(p[2]) for p in pairs[2*i:2*i+2]]
data={}
for f in sorted(Path("raw").glob("*.txt")):
    for species,vals in read(f):
        data.setdefault(species,[]).extend(vals)
        print(f.name,species,*vals,'gap',abs(vals[1]-vals[0]))
def show(k,a):
    print(k,'Hz range',min(a),max(a),'centre',(min(a)+max(a))/2,'half-range',(max(a)-min(a))/2)
for k,a in data.items():show(k,a)
assert all(k in data for k in ('HD-d','HD-p','k1','k4'))
for k in ['HD-p','HD-d']:
    a=[v for f in sorted(Path('raw').glob('hd-*-*.txt')) if int(f.name.split('-')[1])>=360 for name,p in read(f) if name==k for v in p]
    assert len(a)==4
    show(k+' two largest',a)
# Separate the historical numbers from newly generated direct data.
a=[D(z)+D('7007.91') for z in ('-7004.17','-6992.42','-7010.92','-6997.13')]
show("historical H2 residual",a)
assert (max(a)-min(a))/2==D("9.25")
print("finite-run spreads only, no bound on omitted basis functions")
