"""Finite-frequency slope budget in the alpha+beta compliance fit for squalane.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
T,a,b,c,J,B=np.loadtxt(Path(__file__).with_name('fit.csv'),delimiter=',',skiprows=1).T
def slope(x,t=T):
    u=np.log(t)-np.log(t).mean()
    return -np.sum(u*np.log(x),axis=-1)/np.dot(u,u)
def model(f,aa=a,bb=b,j=J,h=B,exponent=.36):
    s=2j*np.pi*f
    v=j*(1/(s*aa)+7.9/(1+4.8*np.sqrt(s*aa)))
    w=h/(1+(s*bb)**exponent)
    return [(1/x) for x in (j+v+w,j+v,j+w,j)]
E=T*np.log(a/1.e-14)
P=1/J
print('T,E/k,plateau,Re G30k,Re G100k,loss tangent 30k,100k')
print(np.round(np.array([T,E,P,*[model(f)[0].real for f in [3e4,1e5]],
                         *[model(f)[0].imag/model(f)[0].real for f in [3e4,1e5]]]).T,5))
print('slopes E,plateau,intermediate',np.round(slope([E,P,1/(J+B)]),6))
print('E/P relative to geometric mean',np.round(E/P/np.exp(np.mean(np.log(E/P))),5))
print('frequency storage slope, signed mismatch, dispersion offset, alpha, beta, offset/mismatch')
for f in [1.e4,25526.7327,3.e4,1.e5,1.e6,1.e9]:
    tot,al,be,p=slope(np.real(model(f)))
    A=.5*(tot-be+al-p)
    D=.5*(tot-al+be-p)
    assert abs(A+D-(tot-p))<1.e-12
    print(f,np.round([tot,tot-slope(E),tot-p,A,D,(tot-p)/(tot-slope(E))],6))
print('T interval slopes E,plateau,30k,100k and residual')
for i,j in [(0,8),(0,5),(2,8),(1,7),(0,2),(6,8)]:
    z=slope(np.array([E,P,model(3e4)[0].real,model(1e5)[0].real])[:,i:j],T[i:j])
    print(T[i],T[j-1],np.round([*z,z[1]-z[0]],6))
print('attempt time, E slope and residual')
for t0 in [1.e-15,1.e-14,1.e-13]:
    s=slope(T*np.log(a/t0))
    print(t0,np.round([s,slope(P)-s],6))
print('beta exponent conditional sensitivity without refitting')
for x in [.32,.36,.4]:
    print(x,np.round([slope(model(f,exponent=x)[0].real)-slope(P) for f in [3e4,1e5]],6))
print('leave-one-out ranges for residual,30k offset,100k offset')
arr=[]
for i in range(len(T)):
    q=np.arange(len(T))!=i
    l,m,n,o=slope(np.array([E,P,model(3e4)[0].real,model(1e5)[0].real])[:,q],T[q])
    arr.append([m-l,n-m,o-m])
print(np.round([np.min(arr,axis=0),np.max(arr,axis=0)],6))
print('sensitivity to plotted coordinates, independent bounded +/- 0.25 PDF pt')
rng=np.random.default_rng(2035)
def delta(scale):return rng.uniform(-.25,.25,(4000,len(T)))*scale
aq,bq=[h*10**delta(8/127.43) for h in [a,b]]
jq,hq=[h+delta(1.2/117.627) for h in [J,B]]
m=slope(1/jq)
l=slope(T*np.log(aq/1.e-14))
z=[m-l,*[slope(model(f,aq,bq,jq,hq)[0].real)-m for f in (3e4,1e5)]]
print('5,50,95 percentiles residual,30k offset,100k offset')
print(np.round(np.quantile(z,[.05,.5,.95],axis=1),6))
assert np.allclose(slope(np.real(model(1.e21)[0])),slope(P),rtol=.0001)
direct=np.loadtxt(Path(__file__).with_name('direct.csv'),delimiter=',',skiprows=1)
print('direct f, slope, mismatch, plateau offset, model slope, max |error| in GPa')
for row in direct:
    f=row[0]
    y=row[1:]
    yp=model(f)[0].real
    print(np.round([f,slope(y),slope(y)-slope(E),slope(y)-slope(P),slope(yp),max(abs(y-yp))],5))
assert np.max(abs(y-yp))<.02
# Using only the top data points for the storage term, retaining fitted times and secondary compliance
s=2j*np.pi*f
h=1+1/(s*a)+7.9/(1+4.8*np.sqrt(s*a))
b0=B/(1+(s*b)**.36)
r=y*abs(h)**2
q=2*y*np.real(h*b0.conj())-h.real
p=y*abs(b0)**2-b0.real
Jtop=(-q+np.sqrt(q*q-4*r*p))/(2*r)
assert np.allclose(model(f,j=Jtop)[0].real,y)
print('top-point inferred plateau slope; residual',np.round([slope(1/Jtop),slope(1/Jtop)-slope(E)],6))
z=np.log(T)-np.log(T).mean()
print('direct slope range under +/- 0.003 GPa',np.round([slope(y+.003*np.sign(z)),slope(y-.003*np.sign(z))],5))
print('PASS')
