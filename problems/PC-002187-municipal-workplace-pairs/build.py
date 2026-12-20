"""From four Census files in current directory, build one row per municipality."""
import pandas as pd
pop = pd.read_csv('population.csv', dtype=str, encoding='latin1')
pop = pop[pop.SUMLEV == '061'].copy()
pop.index = pop.STATE + pop.COUNTY + pop.COUSUB
pop.index.name = 'id'
assert len(pop) == 351 and pop.index.is_unique
out = pop[['NAME']].copy()
out['N'] = pop.POPESTIMATE2022.astype(int)
geo = pd.read_csv('ma_xwalk.csv.gz',usecols=['tabblk2020','ctycsub'], dtype=str).set_index('tabblk2020').ctycsub
assert geo.index.is_unique
geo = geo.replace(dict(zip('2500901185 2500940675 2501519365 2501773405'.split(),
                           '2500901260 2500940710 2501519370 2501773440'.split())))
for year in (2021,2022):
    t = pd.read_csv('ma_od_main_JT01_%d.csv.gz'%year, usecols=['w_geocode','h_geocode','S000'],
                    dtype={'w_geocode':str,'h_geocode':str})
    t['h'] = t.h_geocode.map(geo)
    t['w'] = t.w_geocode.map(geo)
    assert t.h.isin(out.index).all() and t.w.isin(out.index).all()
    same = t.h == t.w
    if year == 2021:
        out['H'] = t.groupby('h').S000.sum()
        out['O'] = t[~same].groupby('h').S000.sum()
        out['I'] = t[~same].groupby('w').S000.sum()
        t = t[same]
    counts = t.groupby(['w','w_geocode']).S000.sum()
    out['P' if year==2021 else 'Y'] = (counts*(counts-1)//2).groupby(level=0).sum()
out.fillna(0).astype({key:int for key in out.columns if key!='NAME'}).sort_index().to_csv('cities.csv')
