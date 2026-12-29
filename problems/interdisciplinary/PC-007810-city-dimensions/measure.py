import csv,hashlib,subprocess,zipfile,warnings,sys
from pathlib import Path
import numpy as np
import pyogrio,pyproj,rasterio,rasterio.features
from rasterio.windows import Window
import shapely as sh
from scipy.stats import linregress
warnings.filterwarnings("ignore",message=".*GPKG application_id.*")
def fetch(n,h):
    p=Path(str(n))
    if not p.exists():
        subprocess.run(['curl','-fSsL','--retry','3','--max-time','300','https://dataverse.harvard.edu/api/access/datafile/'+str(n),'-o',str(p)],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return p
ind=fetch(11058506,'7ec636c8722b54586067bfd7f71032804fa1743daaacd12ad08fc449e399d9c7')
morocco=fetch(10962149,'aa24b38bea88866c02c9a1eb6e4851239f04955582f406a5fbcade30b6fee9ad')
spain=fetch(10962235,'ca2f06fd7531b404a9fbf91eec97e532e128a6fb03010a7f68733379f0f25e3e')
indicators={int(r['uc_id']):r for r in csv.DictReader(ind.open(encoding="utf8"),delimiter='\t')}
sources=['ghs-pop/r2023a/54009/100m/2020/GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0.tif','ghs-built-h-anbh/r2023a/54009/100m/2018/GHS_BUILT_H_ANBH_E2018_GLOBE_R2023A_54009_100_V1_0.tif']
def data():
    for f in [morocco,spain]:
        z=zipfile.ZipFile(f)
        for key in sorted(z.namelist()):
            if not key.endswith('.gpkg'): continue
            cid=int(key.split('-')[-1][:-5])
            row=indicators[cid]
            if int(row["resident_pop"])<130000: continue
            yield cid,row,z,key
def polygons():
    p=Path('inputs.zip')
    if not p.exists():
        subprocess.run(['curl','-fsSL','--retry','3','--max-time','450','https://drive.usercontent.google.com/download?export=download&id=1UrHub0mX0LwybpEOKmwHgEvUgrMj0C7y&confirm=t','-o',str(p)],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='b44bc63e83be38b04f94cbf34824f47516fc356f1c7f37a7eda9f1847f57f1cf'
    name=Path('ucdb.gpkg')
    with zipfile.ZipFile(p) as z:
        name.write_bytes(z.read(next(e for e in z.namelist() if e.endswith('.gpkg'))))
    _,_,geo,vals=pyogrio.raw.read(name,layer='GHS_UCDB_THEME_CLIMATE_GLOBE_R2024A',columns=['ID_UC_G0'])
    return {int(cid):sh.from_wkb(g) for cid,g in zip(vals[0],geo) if int(cid) in indicators}
bounds=polygons()

def getcache():
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='60',GDAL_HTTP_MAX_RETRY='3',GDAL_NUM_THREADS='1'):
        for j,src in enumerate(sources):
            with rasterio.open('/vsicurl/https://jrc-ghsl.s3.eu-central-1.amazonaws.com/'+src) as ds:
                assert ds.transform.a==100 and ds.transform.e==-100
                for cid,row,z,key in data():
                    p=Path(f'uc{cid}_{j}.npy')
                    if p.exists(): continue
                    x1,y1,x2,y2=bounds[cid].bounds
                    r,c=ds.index(x1,y2)
                    win=Window(c,r,int((x2-x1)/100),int((y2-y1)/100))
                    a=ds.read(1,window=win)
                    t=ds.window_transform(win)
                    assert t.c==x1 and t.f==y2
                    np.save(p,a)
                    print(cid,j,a.shape,flush=True)
getcache()

def boxes(x,y,k,i,j):
    a=np.floor_divide(x+i,k).astype('int64')
    b=np.floor_divide(y+j,k).astype('int64')
    return np.unique((a<<32)+b).size

def line_boxes(c0,c1,k,i,j):
    # Each straight segment starts in a box. At each crossing add the
    # newly entered box. Grid-aligned vertices are avoided by a common
    # deterministic infinitesimal shift in the measuring grid.
    a=np.floor((c0+[i,j])/k).astype('int64')
    b=np.floor((c1+[i,j])/k).astype('int64')
    parts=[a]
    for ax in [0,1]:
        g=b[:,ax]-a[:,ax]
        for u in range(int(max(abs(g)))):
            cut=np.abs(g)>u
            direction=g[cut]>0
            h=a[cut,ax]+np.where(direction,u+1,-u)
            delta=c1[cut]-c0[cut]
            tau=(k*h-c0[cut,ax]-(i if ax==0 else j))/delta[:,ax]
            coord=c0[cut]+tau[:,None]*delta
            tag=np.floor((coord+[i,j])/k).astype('int64')
            tag[:,ax]=h-np.logical_not(direction)
            parts.append(tag)
    arr=np.concatenate(parts)
    return np.unique((arr[:,0]<<32)+arr[:,1]).size

def analyze():
    project=pyproj.Transformer.from_crs("EPSG:4326","ESRI:54009",always_xy=True)
    with open('boxes.csv','w',encoding='utf8',newline='') as out:
        write=csv.writer(out)
        write.writerow(['country','city','id','population','street_m','raster_population','mean_levels','max_levels','height_coverage']+[f'{name}{k}' for name in ['street','pop','pop1'] for k in [1,2,4,8,16]])
        for cid,row,z,key in data():
            poly=bounds[cid]
            x1,y1,x2,y2=poly.bounds
            P,B=[np.load(f'uc{cid}_{j}.npy') for j in [0,1]]
            y,x=np.indices(P.shape)+.5
            mask=sh.contains_xy(poly,x1+x*100,y2-y*100)
            assert mask.sum()==100*int(row['area_km2'])
            pop=mask&(P>0)
            h=np.maximum(1,B[pop&(B>0)].astype(float)/3)
            coverage=len(h)/pop.sum()
            assert h.max()>1
            _,_,wkb,_=pyogrio.raw.read(z.read(key),layer='edges',columns=[])
            lines=sh.transform(sh.from_wkb(wkb),project.transform,interleaved=False)
            sh.prepare(poly)
            inside=sh.covers(poly,lines)
            lines[~inside]=sh.intersection(lines[~inside],poly)
            pieces=sh.get_parts(lines)
            pieces=pieces[sh.get_type_id(pieces)==1]
            coords,ids=sh.get_coordinates(pieces,return_index=True)
            coords=(coords-[x1,y2])/[100.,-100.]
            same=ids[1:]==ids[:-1]
            c0,c1=coords[:-1][same],coords[1:][same]
            values=[[],[],[]]
            for k in [1,2,4,8,16]:
                cc=[]
                for i in sorted({0,k//2}):
                    for j in sorted({0,k//2}):
                        i+=1.387e-7
                        j+=2.111e-7
                        at1=pop&(P>=1)
                        cc.append([line_boxes(c0,c1,k,i,j),boxes(x[pop],y[pop],k,i,j),boxes(x[at1],y[at1],k,i,j)])
                for col,val in zip(values,np.mean(cc,axis=0)):
                    col.append(val)
            write.writerow([row['country_iso'],row['core_city'],cid,row['resident_pop'],row['length_total'],P[pop].astype(float).sum(),h.mean(),h.max(),coverage,*sum(values,[])])
            print(cid,row['core_city'],values[0],flush=True)
analyze()
