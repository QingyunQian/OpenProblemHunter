"""Execute with python3 regression.py, from the directory containing verify.py."""
import json, tempfile
import verify as v
from pathlib import Path

def flag(code):
    ops=[]
    # XOR the AND of 11 literals into wire 31. The first nine ANDs are uncomputed.
    for g in range(606,648):
        mask=[['X',i] for i in range(11) if not ((code[g]>>i)&1)]
        chain=[['CCX',0,1,22]]+[['CCX',19+i+1,i,21+i] for i in range(2,10)]
        assert chain[-1][-1]==30
        ops+=mask+chain+[['CCX',30,10,31]]+chain[::-1]+mask
    return ops

if __name__=='__main__':
    g=v.build_sigma216x3()
    code=g['canonical_code']
    a,m,b,i=v.build_sigma216x3_circuits(True)
    assert a<=10
    extra=flag(code)
    def run(end,block):
        return v.verify_group_circuits(g,code,10,m+extra+end,b,i,block)
    bad=[['MX',31],['RZ',31]]
    cost=12*sum(x[0]=='CCX' for x in m+extra+bad)+6*sum(x[0]=='CCX' for x in i)
    assert cost==10812
    print('weighted cost',cost)
    for block in (131072,648**2):
        r=run(bad,block)
        assert not r['accepted'] and 'record 18' in r['failed_rule'],r
        print(block,r)
    r=run([['PZ',31,[],0]]+extra[::-1],131072)
    assert not r['accepted'] and 'p0' in r['failed_rule'],r
    print('constant term',r)
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)/'test.json'
        p.write_text(json.dumps(dict(group='sigma216x3',code=code,mul=dict(ancillas=a,ops=m),inv=dict(ancillas=b,ops=i))))
        assert not v.check_json_candidate(p,'sigma360x3')['accepted']
        assert v.check_json_candidate(p,'sigma216x3')['accepted']
    print('selectors, valid control and cross-block regressions passed')
