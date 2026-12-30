# SPDX-License-Identifier: Apache-2.0
"""Numerical observables transcribed from Hong (2010), Table 4.1, rows by index."""
import numpy as np
# index, T_g, alpha_l, alpha_g (10^-4 /K), xi (nm), activation volume, molecular volume (nm^3)
a=np.array([
[1,520,3.3,.7,2,.203,.0642],
[2,455,3.3,.74,1.78,.172,.129],
[3,191,4.8,1,1.42,.056,.115],
[4,223,0,0,1.35,.051,.107],
[5,305,3.54,1.29,1.84,.256,.0307],
[6,168,3.8,0,1.38,.0623,.115],
[7,195,6.1,0,1.77,.163,.206],
[8,193,5.8,0,1.8,.246,.298],
[9,220,7.3,2.7,2.48,.441,.280],
[10,179,7.5,0,1.47,.155,.424],
[11,246,7,3,2.5,.669,.341],
[12,126,6.2,1.2,2.19,.246,.199],
[13,343,3.5,1.2,1.7,.177,.476],
[14,267,4.6,1.2,1.5,.127,.202],
[15,195,6.18,1.9,2.31,.351,.0931],
[16,293,6.4,3.8,2.25,.363,.225],
[17,200,6.16,1.5,2.23,.351,.114],
[18,269,0,0,1.92,.20,.107],
[19,245,6.9,2,2.61,.595,.166],
[20,306,0,0,2.35,.32,.160],
[21,373,5.5,2.4,3.34,1.47,.168],
[22,198,7,0,2.06,.506,.096],
[23,311,7.13,2.8,2.88,.709,.121],
[24,146,8.62,0,2.53,.445,.112],
[25,243,4.7,0,3.36,.890,.195],
[26,320,0,0,3.08,.56,.186],
[27,367,5.2,2.1,2.54,.605,.142],
[28,413,5.8,0,3.18,1.34,.352]])
index,t,al,ag,x,v,vm=a.T
amb=al>0
both=ag>0
lo=index<15
al=al*1.e-4
ag=ag*1.e-4
d=v/x**3
def rms(x):return np.sqrt(np.mean(x*x))
def gm(x):return np.exp(np.mean(np.log(x)))
def report(g):
    print("n free slope, coefficient, RMS(log), span",g.sum(),np.polyfit(np.log(x[g]),np.log(v[g]),1)[0],gm(d[g]),rms(np.log(d[g]/gm(d[g]))),d[g].min(),d[g].max())
np.set_printoptions(precision=5,suppress=True)
for g in (amb,amb&lo,amb&~lo,both):report(g)
for g in (amb&lo,amb&~lo):
    line=[]
    for p in [x**2,x**3,x**4,vm,t*al*x**3]:
        line.append(round(rms(np.log(v[amb&~g]/p[amb&~g]/gm(v[g]/p[g]))),4))
    print(*line)
for l,h in [(3,4),(17,18),(19,20),(25,26)]:
    print(l,h,v[h-1]/v[l-1],(x[h-1]/x[l-1])**3)
for p,g in [(t*al/4,amb),(t*(al-ag)/4,both),(t*al/4,both)]:
    print("gm correction",g.sum(),gm(d[g]/p[g]),"log RMS",rms(np.log(d[g]/p[g])))
c=d[both]/(t*(al-ag))[both]
print("excess ratios",c,gm(c),sum(c>1/np.e))
for c0 in [1/4,8/27,1/np.e,4/9]:
    residual=v[both]-c0*x[both]**3*t[both]*(al[both]-ag[both])
    print("saddle fraction",c0,"log RMS",rms(np.log(c/c0)),
          "above",index[both][c>c0].astype(int),"max excess nm^3",residual.max())
print("geometric mean of width and thermal factors",gm(t[both]*(al[both]-ag[both])),gm(c)**(1/3))
print("log scatter in length volume, expansion factor and ratio",
      *[np.std(np.log(arr)) for arr in (x[both]**3,t[both]*(al[both]-ag[both]),d[both])])
print("Se minimum linear correction",(c[3]*np.e)**(1/3))
print("pressure log RMS",rms(np.diff(np.log(d[[2,3,16,17,18,19,24,25]]).reshape(4,2),axis=1)))
# Independent envelope test with a pressure-dependent mismatch prefactor.
for power in [.35,.5,.66,.80]:
    def barrier(p):
        y=3*np.exp(.2*p)
        s=1-.1*p
        saddle=(power*y/s)**(1/(1-power))
        return y*saddle**power-s*saddle
    n=(power*3)**(1/(1-power))
    expected=.6*n**power+.1*n
    actual=(barrier(1.e-5)-barrier(-1.e-5))/2.e-5
    assert np.isclose(actual,expected,rtol=1.e-7)
assert np.max(c)>4/9 and len(c)==16

for dlog in (-1.,0.,1.):
    scale=1.380649e-23*246*1.e18
    print('entry 11 dlog(sigma), W term, prefactor for equal log derivative, W term over observed',
          dlog,110*scale*dlog,scale*dlog,110*scale*dlog/.669)
