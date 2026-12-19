"""Offline check of the archived sums and retained bounds."""
from curve import *
import walks
def baseline():
    rows={}
    for n,m,top,js in p.jobs():
        if n==18:continue
        lines=Path('logs/b%d-%d'%(n,m)).read_text().splitlines()
        rows.update(p.collect('\n'.join(s for s in lines if s.startswith(('H ','P '))),n,m,top,js))
    b=p.baseline(rows)
    altered=rows.copy()
    key=(16,1,8)
    altered[key]=rows[key][:]
    altered[key][-1]*=2
    try:p.baseline(altered)
    except ValueError:print('Doubled-sector negative control rejected')
    else:raise AssertionError('negative control')
    print('baseline',b)
    return b
def run():
    errors.estimates()
    p.dimensions();p.audit_errors()
    old=p.read_data()
    p.validate(old)
    b=baseline()
    walks.verify()
    clusters={}
    for n in (18,20):
        d=solve(n)
        assert ('K_bracket' in d)==bool(d.get('K_sign_changes_on_grid',0))
        assert ('bracket' in d)==bool(d['sign_changes_on_grid'])
        clusters[str(n)]=d
    result={'baseline':b,'clusters':clusters}
    out=Path('submission.json')
    if '--write' in sys.argv:out.write_text(json.dumps(result,indent=2)+'\n')
    assert result==json.loads(out.read_text())
    print('PASS')
if __name__=='__main__':run()

