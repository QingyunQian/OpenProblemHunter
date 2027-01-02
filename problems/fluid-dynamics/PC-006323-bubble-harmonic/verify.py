import csv, math
def rows(name):
    with open(name+'.txt') as f:
        return [{k:float(v) for k,v in a.items()} for a in csv.DictReader(f, delimiter=' ')]
def crossing(data, field, threshold=0):
    for a,b in zip(data,data[1:]):
        if (a[field]-threshold)*(b[field]-threshold)<=0:
            print(field,threshold,a['P'],b['P'],a[field],b[field])
            return a['P'],b['P']
    print('no crossing',field,threshold)
for key in ['hard','soft','cut']:
    data=rows(key)
    b=.068 if key=='hard' else .0625
    assert len(data)==73
    for x in data:
        assert all(math.isfinite(v) for v in x.values())
        assert abs(x['marg']-(x['I1']-12*b*abs(x['J2'])))<2e-7
        assert max(x['RMS'],b*x['forced'])-2e-5<=x['combined']<=math.hypot(x['RMS'],b*x['forced'])+2e-5
    print(key)
    print('maximum',*(max(x[f] for x in data) for f in ['orbit_error','floquet','Mach','combined','near']))
    crossing(data,'marg')
    for level in [.025,.05,.1]:
        crossing(data,'combined',level)
    if key=='soft':
        for x in data:
            if x['P'] in (1.263,1.28,1.283,1.29,1.297,1.302):
                print(*(x[f] for f in 'P min_um max_um Mach I1 J2 marg combined RMS forced lead phase minimumPhase near'.split()))
for tag in ('fine','modes'):
    for label,f,q in [('pos','marg',0),('shape','combined',.05),('ten','combined',.10),('other','marg',0)]:
        data=rows(tag+'_'+label)
        print(tag,label)
        crossing(data,f,q)
for tag in ['soft','hard']:
    data=rows(tag)
    for c in [.5,1,2]:
        # Sufficient first-hit bracket for a changed noise amplitude, no simultaneity assumption
        for x in data:
            x['upper']=math.hypot(c*x['RMS'],(.068 if tag=='hard' else .0625)*x['forced'])
            x['lower']=max(c*x['RMS'],(.068 if tag=='hard' else .0625)*x['forced'])
        print(tag,c)
        crossing(data,'upper',.05)
        crossing(data,'lower',.05)
for d,q in [('first',.05),('second',.10)]:
    a,b=rows(d)
    assert a['combined']<q<b['combined']
    print(d, a['P'],a['combined'], b['P'],b['combined'])
s={x['P']:x for x in rows('soft')}
for f in ['combined','RMS','marg']:
    print('factor delta',f,max(abs(x[f]-s[x['P']][f]) for x in rows('factor')))
for name in ['control','stress']:
    x=rows(name)[0]
    print(name, x['R0'],x['combined'],x['floquet'])
