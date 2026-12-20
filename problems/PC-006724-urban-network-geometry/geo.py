import pandas as pd
import numpy as np
from scipy.spatial import cKDTree, Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
import csv,re,math
ma={}
def key(s):
    return re.sub('[^A-Z]','',s.upper()).replace('MOUNT','MT').replace('MANCHESTERBYTHESEA','MANCHESTER')
for row in list(csv.reader(open('ma.csv',encoding='utf-8-sig')))[1:]:
    ma[key(row[0])]=[row[0],int(row[1])]+[float(x.replace(',','').strip())for x in row[2:5]]
assert len(ma)==351
geo=pd.read_csv('ma_xwalk.csv.gz',usecols=['tabblk2020','ctycsubname','blklatdd','blklondd'],dtype={'tabblk2020':str}).set_index('tabblk2020')
od=pd.read_csv('ma_od_main_JT01_2021.csv.gz',usecols=['h_geocode','w_geocode'],dtype=str)
assert not od.duplicated().any()
h=od.groupby('h_geocode').size()

geo['town']=geo.ctycsubname.fillna('').str.replace(' (?:[Tt]own |[Cc]ity )?(?:city|town) \\(.*$','',regex=True).map(key)
od['work']=od.w_geocode.map(geo.town)
assert od.work.isin(ma).all()
edges=od.groupby('work').size()
sites=od.groupby('work').w_geocode.nunique()
geo=geo.loc[h.index].copy()
geo['jobs']=h
assert set(ma)==set(geo.town)
def project(t):
    y=t.blklatdd.values
    x=t.blklondd.values
    return np.stack([(x-x.mean())*np.cos(np.deg2rad(y.mean())),y-y.mean()],axis=1)*111.195
def model(t):
    r=project(t)
    u=t.jobs.to_numpy(dtype=float)
    D=Delaunay(r)
    m=len(u)
    p,ix=D.vertex_neighbor_vertices
    j=np.repeat(np.arange(m),np.diff(p))
    l=np.linalg.norm(r[j]-r[ix],axis=1)
    tree=minimum_spanning_tree(coo_matrix((l,(j,ix)),shape=(m,m)))
    assert tree.nnz==m-1
    a=cKDTree(r)
    def potential(radius):
        M=a.sparse_distance_matrix(a,radius,output_type='coo_matrix')
        return len(M.row)/m**2
    return [m,tree.sum(),*[potential(r) for r in (.25,1,2)]]
with open('joint.csv','w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('city district miles N Y blocks mst c250 c1000 c2000 edges sites'.split())
    for k,t in geo.groupby('town'):
        if k in ma:
            w.writerow(ma[k]+model(t)+[edges[k],sites[k]])
