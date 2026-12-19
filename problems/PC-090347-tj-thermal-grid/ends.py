"""Generate half-filled endpoint block traces and check their data provenance."""
from sums import *
ENDS=('0.31684','0.316939')
E=tuple(F(s)*20 for s in ENDS)
def parent_samples():
    existing={tuple(l.split()[:11])+(F(l.split()[11]),):float(l.split()[-1])
      for l in Path("logs/p20").read_text().splitlines() if l.startswith("P ")}
    worst=0
    with open("logs/ep_parent","w") as out:
        for m in [10,9,8,7]:
            lines=iter(Path('logs/spectrum'+str(m)).read_text().splitlines())
            for r in lines:
                assert r.startswith('ZRES ')
                print(r,file=out)
                s=next(lines).split()
                assert s[0]=='SPEC' and s[5]==r.split()[1]
                f,kx,ky,mult,n=map(int,s[1:6])
                levels=list(map(float,s[6:]))
                assert len(levels)==n and all(math.isfinite(z) for z in levels)
                prefix=f"P 20 2 {f} 0 1 {kx} {ky} {mult} {n} 0"
                for j in [0.30,0.35,0.40]:
                    old=next(lines).split()
                    assert old[:11]==prefix.split() and float(old[11])==j
                    ref=existing[tuple(old[:11])+(F(old[11]),)]
                    val=math.fsum(math.exp(-5*j*z) for z in levels)
                    worst=max(worst,abs(val/ref-1),abs(val/float(old[-1])-1))
                for j in ENDS:
                    val=math.fsum(math.exp(-5*float(j)*z) for z in levels)
                    print(prefix,j,format(val,'.17e'),file=out)
    print('maximum duplicated parent block discrepancy',worst)
    assert worst<1e-10
def bracket():
    data=ingest(['ep_parent'],20,2,E)
    data.update(ingest(['ep04']+['ep'+str(f) for f in range(5,10)],20,0,E))
    ans=[]
    for j in E:
        x,e=mean(data,20,0,j)
        y,r=mean(data,20,2,j)
        delta=x-y-F(1,4)
        val=round(float(delta),12);err=math.ceil((e+r+F(1,10**11))*10**9)/1e9
        print('direct endpoint J=%s delta-.25=%+.12f error=%.9f'% (float(j/20),val,err))
        assert e+r+abs(F(val)-delta)<F(err)<F(1,10**6)
        ans.append([val,err])
    return [float(j/20) for j in E],ans
if __name__=='__main__':
    parent_samples()
    if Path('logs/ep5').exists():bracket()

