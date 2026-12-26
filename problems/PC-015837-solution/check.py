# SPDX-License-Identifier: Apache-2.0
"""PC-15837. Rebuild all reductions, verify invariants and replay small cases."""
import os,sys
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
import csv
import tempfile
import numpy as np
import reduce_data as r
import spot
import noise
import limit
import spread
import memory_check

def check_table(name,rows):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/name
        r.save(str(p),rows)
        with p.with_suffix('.csv').open() as f,(base/'tables'/(name+'.csv')).open() as g:
            new=list(csv.reader(f))
            old=list(csv.reader(g))
        assert new[0]==old[0] and len(old)==len(new)
        for a,b in zip(new,old):
            assert len(a)==len(b)
            for u,v in zip(a,b):
                if u!=v:assert np.isclose(float(u),float(v),atol=1e-12,rtol=2e-8)

def show(tab):
    print('Primary closed occupations and cumulative detection through 32768')
    print('K N Q C R simultaneous_ratio_interval hitClass detectQ coreQ')
    for a in tab['comparison']:
        q='   n/a  ' if a['detected'] is None else '%.6f'%a['detected']
        print('%d %4d %.6f %.6f %.6f [%.6f,%.6f] %.6f %s %.5f'%(a['K'],a['N'],
            a['Q'],a['C'],a['R'],a['R_lo'],a['R_hi'],a['hit'],q,a['coreQ']))
    print('Eight twists and longest window | K N minQ maxQ Rtwist Rlong Qlong Clong')
    for a in tab['twist']:
        b,=[row for row in tab['longtime'] if row['K']==a['K'] and row['N']==a['N'] and row['end']==262144]
        print('%d %d %.6f %.6f %.6f %.6f %.6f %.6f'%(a['K'],a['N'],a['minQ'],a['maxQ'],a['R'],b['R'],b['Q'],b['C']))
    print('Necessary sup errors | K minN model width observed interval-robust pair')
    for a in tab['models']:
        if a['nmin'] not in (0,90):continue
        if a['scale'] not in ('fit075','pr','none'):continue
        print('%d %d %-9s %-6s %.6f %.6f %d %d'%(a['K'],a['nmin'],a['model'],a['scale'],
            a['raw'],a['bound'],a['witness1'],a['witness2']))
    print('Finite-time cut errors | K m max error against intervals for fit075, N>=90')
    for k in r.Ks:
        for m in r.cuts:
            st=[a for a in tab['flux'] if a['K']==k and a['scale']=='fit075' and a['m']==m and a['N']>=90]
            print(k,m,'%.5f'%max(max(0,a['R_lo']-a['pred_hi'],a['pred_lo']-a['R_hi']) for a in st))
    print('Pair extension | N phase end C Q R exponential width')
    for a in tab['pair']:
        print('%3d %s %d %.6f %.6f %.6f %.6f'%(a['N'],a['phase'],a['end'],a['C'],a['Q'],a['R'],a['fit075']))
    bym=tab['all_depths']
    best=min(bym,key=lambda a:a['error_bound'])
    print('All m | lower bound for m<=128 %.6f at m=%d and m>128 %.6f'%(best['error_bound'],best['m'],bym[-1]['all_later_bound']))
    print('Precision and time controls | K max change in C, detection | max half-time change in Q,C')
    c=r.classical()
    for k in r.Ks:
        delta=[]
        for n in [70,126,250,350,630]:
            a,b=[c[k,n,s,90,0,32768] for s in (1,5)]
            assert a['M']==16384 and b['M']==4096
            for h in ('outer','hit'):
                assert a[h+'_lo']<=b[h+'_hi'] and a[h+'_hi']>=b[h+'_lo']
            delta.append([abs(a[j]-b[j]) for j in ['outer','hit']])
        d=[]
        for n in r.ns:
            a,b=[v for v in tab['timeline'] if v['K']==k and v['N']==n and v['end'] in (16384,32768)]
            d.append([abs(a[j]-b[j]) for j in ['Q','C']])
        print(k,*['%.6f'%x for x in [*np.max(delta,axis=0),*np.max(d,axis=0)]])
        j=c[k,0,4,0,0,262144]
        print('Classical cube at 262144 | K hits trials lateOccupancy',k,round(j['hit']*j['M']),j['M'],'%.7f'%j['outer'])
    for n in [98,198]:
        a,=[v for v in tab['comparison'] if v['K']==290 and v['N']==n]
        print('Worked case',n,'lambda %.7f R2 %.5f'%(a['fit075'],a['r2_075']))

def witness(tab):
    a,b=[next(v for v in tab['comparison'] if v['K']==290 and v['N']==n) for n in [98,198]]
    def required(x,key):
        t=x[key]
        return t/((1-t)*x['N']**2)
    ph,pl=required(a,'R_lo'),required(b,'R_hi')
    print('Required fluxes | lower98 upper198 ratio','%.10g %.10g %.7f'%(ph,pl,ph/pl))
    print('Widths | logSlope outer/inner error')
    for u,v in [(a['fit075'],b['fit075']),(max(a[w] for w in r.widths[:3]),min(b[w] for w in r.widths[:3]))]:
        t=u/v
        e=r.obstruction([dict(a,w=u),dict(b,w=v)],'w','linear')[0]
        print('%.8f %.8f | %.8f %.8f %.8f'%(u,v,np.log(ph/pl)/np.log(t),(ph/pl-1)/(t-1),e))
    c=np.loadtxt('cert2.dat',dtype=object,skiprows=1)
    dev=[]
    for row in c:
        n,k=map(int,row[:2])
        emp,=[v['Q'] for v in tab['comparison'] if v['N']==n and v['K']==k]
        dev.append(max(abs(emp-int(x)/1e10) for x in row[7:9]))
    print("Largest finite versus certified mean deviation (upper) %.9g"%max(dev))
    for k in [280,290]:
        v=[j for j in tab['comparison'] if j['K']==k]
        print('K',k,'below classical',sum(j['R_hi']<1 for j in v),
              'above',sum(j['R_lo']>1 for j in v),'detection above classical',sum(j['detected']>j['hit_hi'] for j in v),
              'below',sum(j['detected']<j['hit_lo'] for j in v))
        print('largest twist change %.7f'%max(abs(q[p]-j['Q']) for q in tab['twist'] if q['K']==k for j in v if j['N']==q['N'] for p in ('minQ','maxQ')))
        for j in (0,1):
            a=np.loadtxt('noise%d.dat'%k)
            clean,=[t['Q'] for t in tab['timeline'] if t['K']==k and t['N']==126 and t['end']==8192]
            delta=a[:,7+j]-clean-(a[:,5+j]-a[:,4])/(noise.M*(noise.end//2))
            assert np.log1p(.9*delta/(1+clean)).sum()>np.log(400)

def main():
    tab=r.all_tables()
    tab['limits']=limit.all_limits()
    tab['spreading']=spread.table(tab['timeline'])
    tab['memory']=memory_check.verify()
    for name,rows in tab.items():
        check_table(name,rows)
        print(name,'rows',len(rows))
    show(tab)
    witness(tab)
    limit.show(tab['limits'])
    spread.show(tab['spreading'])
    memory_check.show(tab['memory'])
    noise.test(r.read_q())
    spot.validate()
    print('All checks passed.')

if __name__=='__main__':main()
