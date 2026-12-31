"""Optional expensive regeneration. Run from this directory using GCC and libquadmath."""
import os,pathlib,sys,subprocess,tempfile,re
from decimal import Decimal as D
P=pathlib.Path
os.environ.setdefault("OMP_NUM_THREADS","4")
with tempfile.TemporaryDirectory() as tmp:
    p=P(tmp)
    hk=(P('src')/'solve_H2_gu.cpp').read_text()
    loop='for (int ik=0; ik<3; ++ik)'
    assert hk.count(loop)==1
    (p/'k.cpp').write_text(hk.replace(loop,loop.replace('ik=0','ik=2')))
    requested=sys.argv[1:] or [f.name for f in sorted(P('raw').glob('*.txt'))]
    for name in requested:
        assert re.fullmatch(r'(hd|k[14])-\d+-[56]\.txt',name)
        target=P('raw')/name
        tag,n,dec=target.stem.split('-')
        n=int(n)
        hd=tag=='hd'
        exe=p/('hd' if hd else 'h2')
        if not exe.exists():
            src='src/solve_L0_full.cpp' if hd else str(p/'k.cpp')
            subprocess.run(['g++','-O3','-fopenmp','-std=gnu++17','-Isrc',src,'-lquadmath','-o',exe],check=True)
        layer=(32 if n<=260 else 38) if hd else (30 if n==160 else 34)
        cmd=[exe,str(n),str(n//2),str(n//2),str(layer),dec,'1' if hd else tag[1]]
        print(name,*cmd[1:],flush=True)
        run=subprocess.check_output(cmd,text=True)
        def kin(s):return [D(z) for z in re.findall(r'dA_kin.*?=\s+([+-]?\d+\.\d+) Hz',s)]
        a,b=kin(run),kin(target.read_text())
        print('regenerated',*a)
        assert len(a)==len(b)==(4 if hd else 2)
        assert max(abs(x-y) for x,y in zip(a,b))<D('0.01')
