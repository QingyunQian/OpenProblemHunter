cat > audit.py <<'PY'
"""Extra diagnostics using floating point geometry. The proof uses check.py."""
import numpy as np, gzip, json
import check as c
with gzip.open('boxes.json.gz','rt') as f: records=json.load(f)
rng=np.random.default_rng(3542)
count=0
for key,(n,rows) in zip(c.cases(),records):
    L,i,j,aa,bb=key
    a,b=aa/100,bb/100
    cells=list(c.boxes(key,n))
    I,J,K,M,_,lo,hi=np.array(cells).T
    Z=min(4,5/b)/n
    Y=min(i+1,5)/n
    t=rng.random()
    h=a+(b-a)*t
    for sign in [0,1]:
        v=[]
        for end,H in enumerate([aa,bb]):
            temp=rows[sign+2*end].copy()
            c.fix(key,n,H,cells,temp)
            v.append(np.array(temp,dtype=float)/c.W)
        z=v[0]*(1-t)+v[1]*t
        assert np.max(abs(np.array([sum(z),sum(z*(I+.5)*Z),sum(z*(J+.5)*Y)])-np.array([h,1,h])/L))<1e-12
        weight=z*(1-2*sign)
        assert np.minimum(lo*weight,hi*weight).sum()>0
    for k in sorted(set([i,j or 1200])):
        for l in [max(k,L),max(k,{12:15,15:20,20:30,30:10000}[L])]:
            if L<30 and l>{12:15,15:20,20:30}[L]:continue
            p=l/(l+k)
            d=h*h/l
            x=h*Z*(I+rng.random(len(I)))
            y=Y*(J+rng.random(len(I)))
            theta=(K+rng.random(len(I)))*np.pi/n
            overlap=abs(np.sqrt((1-d)*(p+(1-p)*x/(k+1)))+np.exp(1j*theta)*np.sqrt(d*(1-p)*y/(k+1)))**2
            assert np.max(overlap)<p
            density=k*(k-1)/(k+1)**2*(1-(x+y)/(k+1))**(k-2)
            assert np.all(M/c.W<=density*Z*Y/n+1e-14)
            # average directly by antiderivatives
            m=k/(k+1)
            ax=1+h*Z*I*m/l
            bx=1+h*Z*(I+1)*m/l
            meanx=(2/3)*(ax+bx+np.sqrt(ax*bx))/(np.sqrt(ax)+np.sqrt(bx))
            meany=(2/3)*np.sqrt(Y)*((J+1)**1.5-J**1.5)
            meanc=n/np.pi*(np.sin(K*np.pi/n)-np.sin((K+1)*np.pi/n))
            value=meanx*meany*meanc
            assert (lo/c.Q-1e-13<=value).all() and (value<=hi/c.Q+1e-13).all()
            count+=len(I)
print("Numerical overlap, density and integrated cross checks:",count)
print("Interior sign rows:",len(records)*2)

PY
python3 -B audit.py
