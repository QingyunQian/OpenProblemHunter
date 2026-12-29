import os, subprocess, urllib.request, hashlib, io, tarfile, tempfile
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.stats import chi2
archive='classy-3.3.4.0.tar.gz'
url='https://files.pythonhosted.org/packages/7e/fb/1a26610ef00768d10f814331d456d5a6f075786743b4a9a9ecb8f3990123/'+archive
def build(tmp):
    if 'CLASS_DATA_DIR' in os.environ:
        blob=(Path(os.environ['CLASS_DATA_DIR'])/archive).read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=1500) as u:
            blob=u.read()
    assert hashlib.sha256(blob).hexdigest()=='9696ae51ac759315cee62ba1fe223f2a6bc0c89eff8ee542c02fbb6597a37fff'
    with tarfile.open(fileobj=io.BytesIO(blob)) as t:
        t.extractall(tmp,filter='data')
    d=Path(tmp)/'classy-3.3.4.0'
    for name,changes in [
            ('background',[
                ('pba->Omega0_cdm * pow(pba->H0,2) / pow(a,3);','pba->Omega0_cdm * pow(pba->H0,2) / pow(a,3*(1+GDM_W));'),
                ('rho_tot += pvecback[pba->index_bg_rho_cdm];',
                 'rho_tot += pvecback[pba->index_bg_rho_cdm]; p_tot+=GDM_W*pvecback[pba->index_bg_rho_cdm]; dp_dloga-=3*GDM_W*(1+GDM_W)*pvecback[pba->index_bg_rho_cdm];')]),
            ('perturbations',[
                ('3./4.*ppw->pv->y[ppw->pv->index_pt_delta_g]; /* cdm density */','3./4.*(1+GDM_W)/(1-1.5*GDM_W)*ppw->pv->y[ppw->pv->index_pt_delta_g]; /* cdm density */'),
                ('dy[pv->index_pt_delta_cdm] = -metric_continuity;', 'dy[pv->index_pt_delta_cdm] = -(1+GDM_W)*metric_continuity+3*GDM_W*a_prime_over_a*y[pv->index_pt_delta_cdm];'),
                ('rho_plus_p_tot += ppw->pvecback[pba->index_bg_rho_cdm];','rho_plus_p_tot += (1+GDM_W)*ppw->pvecback[pba->index_bg_rho_cdm];'),
                ('rho_plus_p_m += ppw->pvecback[pba->index_bg_rho_cdm];','rho_plus_p_m += (1+GDM_W)*ppw->pvecback[pba->index_bg_rho_cdm];')])]:
        p=d/'source'/(name+'.c')
        code=p.read_text()
        for a,b in changes:
            assert code.count(a)==1,(a,code.count(a))
            code=code.replace(a,b)
        p.write_text('#include <stdlib.h>\n#define GDM_W (atof(getenv("PC_DM_W")))\n'+code)
    subprocess.run(['make','-s','-j1','class','OPTFLAG=-O1'],cwd=d,stdout=subprocess.DEVNULL,check=True)
    return d
def model(d,tag,h,b,c,As,ns,w,w0,wa,redshifts):
    par=f"""h = {h}
Omega_b = {b}
Omega_cdm = {c}
N_ur = 2.0328
N_ncdm = 1
m_ncdm = 0.06
A_s = {np.exp(As)*1.e-10}
n_s = {ns}
gauge = synchronous
output = mTk
z_pk = {','.join(map(str,redshifts))}
P_k_max_h/Mpc = 8.
k_per_decade_for_pk = 45
root = {tag}_
overwrite_root = yes
"""
    if w0!=-1:
        par+=f"""Omega_Lambda = 0
w0_fld = {w0}
wa_fld = {wa}
cs2_fld = 1
use_ppf = no
"""
    (d/'trial.ini').write_text(par)
    output=subprocess.run(['./class','trial.ini'],cwd=d,text=True,env=dict(os.environ,PC_DM_W=str(w),OMP_NUM_THREADS='1'),capture_output=True)
    assert output.returncode==0,(output.stdout[-1800:],output.stderr[-1000:])
    return sorted(d.glob(tag+'*tk.dat'))
data=np.array([.4974,.459,.4730038921505922,.462])
cov=np.diag([.00203355,.00142289,.0019616235334774944,.00201957])
cov[0,1]=cov[1,0]=.000811829
zs=np.array([.38,.51,.698,1.48])
rows=[('Lambda',.6827,.04807,.2515,3.032,.9714,0.,-1.,0),
      ('ww',.6773,.04838,.2524,3.035,.9700,.000913,-.9481,0),
      ('nCPL',.6734,.04889,.2559,3.023,.9669,.001054,-.9109,-.089)]
def tests(d):
    np.set_printoptions(precision=6)
    print('z',zs,'f_sigma8',data,'std',np.sqrt(cov.diagonal()))
    for row in rows:
        tag,h,b,c,As,ns,w,w0,wa=row
        step=.004
        red=[(1+z)*np.exp(-r*step)-1 for z in zs for r in (-2,-1,1,2)]+[0.]
        paths=model(d,*row,red)
        assert len(paths)==len(red),paths
        arr=[np.loadtxt(d/f'{tag}__z{j+1}_tk.dat') for j in range(len(red))]
        k=arr[0][:,0]
        assert all(np.allclose(k,a[:,0]) for a in arr)
        x=8*k
        wt=np.exp(As-10*np.log(10))*(k*h/.05)**(ns-1)*(3*(np.sin(x)-x*np.cos(x))/x**3)**2
        def sig(t,mask=slice(None)):
            return np.sqrt(simpson((wt*t*t)[...,mask],x=np.log(k[mask]),axis=-1))
        db=np.array([a[:,2] for a in arr[:-1]]).reshape(len(zs),4,-1)
        D=(db[:,2]-db[:,1])/(2*step)
        D2=(db[:,3]-db[:,0])/(4*step)
        s=sig(D)
        diff=s-data
        X=diff@np.linalg.solve(cov,diff)
        print(tag, 'velocity sigma8',s,'X2',round(X,5),'chi2_4_sf',round(chi2.sf(X,4),5),
              'max pull',round(max(abs(diff)/np.sqrt(cov.diagonal())),5))
        print('max abs change: twice step, 0.003<k<3, half grid',
              *(round(max(abs(sig(t,sl)-s)),7) for t,sl in [
                  (D2,slice(None)),(D,(k>.003)&(k<3)),(D,slice(None,None,2))]))
        assert X<chi2.ppf(.95,4) and max(abs(diff)/np.sqrt(cov.diagonal()))<2
        assert np.max(abs(sig(D2)-s))<.002
        assert np.max(abs(sig(D,(k>.003)&(k<3))-s))<.002
        db0,dc0=arr[-1][:,2],arr[-1][:,3]
        print('linear cb sigma8 at z=0',round(sig((b*db0+c*dc0)/(b+c)),6))

with tempfile.TemporaryDirectory() as tmp:
    tests(build(tmp))
