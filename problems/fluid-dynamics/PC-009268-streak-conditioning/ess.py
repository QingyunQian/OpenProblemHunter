"""Measure conditional ESS curves, preserving event probabilities.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
import sys
file=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('longsums.npz')
data=np.load(file)
def fit(A):
    x=np.log(A[:,0])
    return ((x-x.mean())@np.log(A))/np.sum((x-x.mean())**2)
def report(mode,k,B,w,verbose):
    T=B.sum(0)[w]
    k=k[w]
    U=T[:,0]
    Y=U[:,1:]/U[:,0,None]
    print(mode,'range',np.round(k[[0,-1]],4),'ESS all p=2..8',np.round(fit(Y),3))
    for j in ([1,2,3,4,5,6] if verbose else [1,4]):
        a=T[:,j]
        b=U-a
        ratio=a/U
        assert (a>0).all() and (b>0).all()
        ss=a[:,1:]/a[:,0,None]
        other=b[:,1:]/b[:,0,None]
        print('mask',j,'coverage and shares p5,p8, means',np.round(np.mean(ratio[:,[0,4,7]],0),3))
        if verbose:
            print('   p5..8 share min max across lags',np.round([ratio[:,4:].min(),ratio[:,4:].max()],4))
        if verbose or j==1:
            print('   ESS hit, miss p5..8',np.round(fit(ss)[3:],3),np.round(fit(other)[3:],3))
        print('   ESS weighted hit, miss p5..8 using all S2',np.round(fit(np.column_stack([Y[:,0],a[:,4:]/U[:,0,None]]))[1:],3),np.round(fit(np.column_stack([Y[:,0],b[:,4:]/U[:,0,None]]))[1:],3))
        if verbose and j in [1,4]:
            print('   rows lag, coverage, p5..8 shares')
            print(np.round(np.column_stack([k,ratio[:,0],ratio[:,4:]]),4))
            groups=[]
            for h in range(len(B)):
                C=(B.sum(0)-B[h])[w]
                M=C[:,0]
                Ns=C[:,j]
                q=M-Ns
                groups.append(np.r_[np.mean(Ns[:,4]/M[:,4]),np.mean(Ns[:,7]/M[:,7]),
                                   fit(M[:,1:]/M[:,0,None])[[3,6]],fit(q[:,1:]/q[:,0,None])[[3,6]]])
            print('   leave-one-out range mean hit p5,p8,all ESS p5,p8,miss ESS p5,p8')
            print(np.round([np.min(groups,0),np.max(groups,0)],3))
print('restarts',len(data['diagnostic']),'mean u^2 omega^2 mask fractions')
print(np.round(data['diagnostic'].mean(axis=(0,1)),5))
for mode,tag,scale,pair,alt,control in [('E','r',.04,(50,160),(22,60),(6,22)),('L','lag',.008,(24,125),(24,45),(12,32))]:
    q=data[tag]
    a=data[mode]
    assert (a[:,:,2]>=a[:,:,1]-1.e-7).all() and (a[:,:,5]>=a[:,:,4]-1.e-7).all()
    assert (a[:,:,3]>=a[:,:,1]-1.e-7).all() and (a[:,:,6]>=a[:,:,4]-1.e-7).all()
    assert np.all(a[:,:,0,0]>0)
    assert np.allclose(a[:,:,0,0],(2*4*320**2 if mode=='E' else 2*4096*(201-q)))
    assert (a[:,:,4:]>=a[:,:,1:4]-1.e-7).all()
    assert (a[:,:,0,None,:]>=a[:,:,1:]-1.e-7).all()
    print('four-lag scan, limits and all ESS p5..8')
    for i in range(len(q)-3):
        t=a.sum(0)[i:i+4,0]
        print(np.round(np.r_[q[[i,i+3]]*scale,fit(t[:,1:]/t[:,0,None])[3:]],3))
    for x,y in (pair,alt,control):
        report(mode,q*scale,a,(q>=x)&(q<=y),x==pair[0])
print('PASS')
