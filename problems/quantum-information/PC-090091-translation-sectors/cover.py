"""Supplementary quotient-label checks. Run on a remote Linux CPU."""
import hashlib
from pathlib import Path
import subprocess, sys
import period as p
def test(t,cap,data,regenerate=True):
    m,x,z,order,det,mind,transfer=data
    assert cap<mind and 4<=cap<=40
    mx,mz=[list(map(p.word,M)) for M in (x,z)]
    C=list(p.dual(mx,mz,2*m))
    assert len(C)==4
    det2=[sum(((q>>j)&1)<<i for i,q in enumerate(C)) for j in range(2*m)]
    def label(q):
        return sum(((q&v).bit_count()%2)<<i for i,v in enumerate(p.checks))
    J={0}
    for b in p.null(mz,2*m):
        k=label(transfer(b))
        J.update(j^k for j in list(J))
    print('transfer image',t,sorted(J))
    def payload(read):
        hdr=f"{m} {cap}" if read else f"1 {m} {cap}"
        rr=order if read else range(m)
        return ("\n".join([hdr]+[" ".join(map(str,z[i]+x[i])) for i in rr]+[" ".join(map(str,det2))])+"\n").encode()
    tree=f"{t}_{cap}.bin"
    if regenerate:
        r=subprocess.run(["./p40",tree,"0","1"],input=payload(False),capture_output=True,check=True)
        print("producer",t,cap,r.stdout.decode().splitlines()[-1],flush=True)
    r=subprocess.run(["./r40",tree,"0","1","preProof"],input=payload(True),capture_output=True)
    lines=r.stdout.decode().splitlines()
    print("replay",t,cap,lines[-2:],r.stderr.decode(),flush=True)
    assert r.returncode in [0,1]
    hits=[l for l in lines if l.startswith("LOGICAL ")]
    assert (len(hits)>0)==(r.returncode==1)
    found=[]
    for l in hits:
        v=p.word(map(int,l.split()[1:]))
        assert all((v&w).bit_count()%2==0 for w in mz)
        assert len(p.basis(mx+[v]))==len(p.basis(mx))+1
        u=transfer(v)
        assert all((u&w).bit_count()%2==0 for w in p.HZ)
        if label(u):found.append(u)
    print("quotient logical visits",len(hits),"nontrivial transfers",len(found),flush=True)
    if hits:print("example quotient",min(hits,key=lambda l:len(l.split())))
    if found:
        u=min(found,key=int.bit_count)
        assert len(p.basis(p.HX+[u]))==539
        print("witness",t,u.bit_count(),*(j for j in range(2*p.N) if u>>j&1))
    print("digest",t,cap,hashlib.sha256(Path(tree).read_bytes()).hexdigest(),flush=True)
    return J,bool(hits),bool(found)
def driver():
    shifts=sorted({min(nz) for t in range(1,p.N) if len(nz:=list(p.orbit(t))[1:]) in (1,2,4)})
    assert shifts==[6,10,15,180,190,200,270,285]
    print("prime generators",shifts)
    targets=[(10,0),(190,0),(200,0),(180,18),(180,20),(6,12),(270,28),(285,28),(15,28)]
    images=[]
    for t,w in targets:
        print('start',t,w,flush=True)
        data=p.setup(t)
        if w==0:
            assert data is None
            continue
        J,hit,found=test(t,w,data,regenerate='--existing' not in sys.argv)
        if len(p.HX)//data[0]==2:
            assert len(J)==4 and all(J&S=={0} for S in images)
            images.append(J)
        if (t,w)==(180,20):assert hit and found
        else:assert not hit and not found
    print("PASS translation-periodic distance = 60")
if __name__=='__main__':
    driver()
