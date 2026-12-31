# PC-1645 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001645/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The proof separates the azimuthal components before passing to the scaling limit. The additional normalization in §6 was introduced during review to distinguish fixed rms force bounds from an assumption of nonvanishing mean input.

## Session events

### 01 · 2026-12-31T05:48:44.970Z · github.search_issues

~~~text
{"query":"\"PC-1645\" OR \"PC-001645\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T05:49:34.836Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1707.00778","pattern":"anisotropic"}
~~~

### 03 · 2026-12-31T05:49:35.879Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/nlin/0203013","pattern":"universality"}
~~~

### 04 · 2026-12-31T05:50:20.094Z · Manuscript input

[1645_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. What is being tested
The angular example in challenge #4550 showed why an invariant norm and fixed projections are different tests. The missing step is to obtain distinct powers from a velocity field obeying the dynamics. Here is one such construction with $n=j=2$. Take arbitrary $0<a<b<2$. The powers in the same laboratory frame are
~~~

~~~text
## 2. Random forcing and exact solution
Work on $\mathbb R^3$ with laboratory vertical $e_3$. Let $\theta$ be uniform on the circle. Use the orthonormal frame
~~~

~~~text
## 3. The resolvent and the joint limit
Use normalized circle measure and put $\delta=\nu^{1/4}$. The inviscid solution at $w>0$ is $R_0=i/q$ with Fourier coefficients $i e^{-|k|w}/\sinh w$, by the geometric series. Consequently
~~~

~~~text
## 4. The inertial interval and its qualification
The total mean input equals total dissipation by the stationary energy balance. From (2), integration of $\nu w^{a+2}(w+\delta)^{-5}$ is $O(\nu\delta^{a-2})$. The same order bounds dissipation below, by (3) and the $R_0$ estimate on $B\delta<w<2B\delta$ for fixed sufficiently large $B$. The base shear contributes $O(\nu)$. Thus
~~~

~~~text
## 5. Projections in a fixed laboratory frame
Let $\mu=\hat r\cdot e_3$, and $\varphi$ be laboratory azimuth measured from $\theta=0$. Write $p=\hat r\cdot e_x$ and $s=\sqrt{1-\mu^2}\cos(\varphi-\theta)$. The shear contributes $O(r^2)$ to $S_2$ and its cross term vanishes by conditional centering. Gaussian isometry and uniform translation give the remaining contribution exactly as
~~~

~~~text
## 6. Variant with unit mean power input
There is a separate normalization that keeps the mean flux nonvanishing if one allows increasingly intermittent forcing amplitudes. For each member of §2 with mean dissipation $\varepsilon_\nu$, put $\lambda=1/\varepsilon_\nu$. It exceeds one eventually. At viscosity $\widehat\nu=\lambda\nu$, choose the following mixture once for the entire sample path. With probability $\lambda^{-2}$ take
~~~

### 05 · 2026-12-31T05:50:20.161Z · File input

[1645_verify.py](../trajectory/verify.py)

~~~python
"""Cross-check the resolvent, asymptotic constants and SO(3) coefficients."""
from math import pi,sinh,cosh,sin,cos,sqrt,log,exp,fsum,gamma

def solve(nu,w,M):
    # elimination in the even tridiagonal Fourier system
    diagonal=[nu*(1+n*n)-1j*cosh(w) for n in range(M+1)]
    T=diagonal[:]
    for n in range(M,0,-1):
        T[n-1]+=(.5 if n==1 else .25)/T[n]
    r=[1/T[0]]
    for n in range(1,M+1):
        r.append(-.5j*r[-1]/T[n])
    err=max(abs(z*diagonal[n]+.5j*(r[abs(n-1)]+(r[n+1] if n<M else 0))-(n==0))
            for n,z in enumerate(r))
    assert err<5e-8
    H1=fsum(abs(z)**2*(1+n*n)*(2 if n else 1) for n,z in enumerate(r))
    assert abs(nu*H1-r[0].real)<1e-7*max(1,abs(r[0].real))
    return r,H1

for d in (1/8,1/32,1/128):
    for w in (d/4,d,4*d):
        R,H1=solve(d**4,w,round(9/d))
        print('delta, w, w^5 norm_H1^2, w^3 norm^2:',d,w,'%.6g'%(w**5*H1),'%.6g'%(w**3*(2*sum(abs(z)**2 for z in R)-abs(R[0])**2)))
R,_=solve(1e-15,.17,250)
assert max(abs(x-1j*exp(-.17*k)/sinh(.17)) for k,x in enumerate(R))<1e-8

def kernel(w,h):
    # 2*(autocorrelation(0)-autocorrelation(h)), stable near zero
    return 2*cosh(w)/sinh(w)**3 * sin(h/2)**2/(sinh(w)**2+sin(h/2)**2)
def quadrature(a,h):
    # integrate in log w
    s=.002
    return s*fsum(w**(a+3)*kernel(w,h) for j in range(30000) for w in (exp(-s*(j+.5)),))
for a in (.5,1.,1.5):
    c=pi*2**(-a)/sin(pi*a/2)
    errors=[]
    for h in (1e-3,1e-6,1e-9):
        errors.append(abs(quadrature(a,h)/(c*h**a)-1))
    assert errors[-1]<1e-4 and errors[-1]<errors[0]
    print('exponent',a,'relative small-r errors',*('%.4g'%x for x in errors))
    n=50000
    angles=[(i+.5)*2*pi/n for i in range(n)]
    F=fsum(abs(cos(x))**a for x in angles)/n
    D=fsum(abs(cos(x))**a*cos(2*x) for x in angles)/n
    J=lambda j:fsum(z**j*(1-z*z)**(a/2) for i in range(n) for z in ((i+.5)/n,))/n
    assert abs(D/F-a/(a+2))<2e-6
    assert abs(3*J(4)/J(2)-1-(4-a)/(5+a))<2e-6
    print('azimuthal ratio, polar ratio',round(D/F,7),round(3*J(4)/J(2)-1,7))
~~~

### 06 · 2026-12-31T05:50:29.883Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.125 0.03125 0.000435609 0.0224041
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.125 0.125 0.145812 0.600038
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.125 0.5 0.706962 0.995935
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.03125 0.0078125 0.0004281 0.0228829
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.03125 0.03125 0.139481 0.604228
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.03125 0.125 0.512397 0.999774
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.0078125 0.001953125 0.000427613 0.0229132
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.0078125 0.0078125 0.139081 0.604488
delta, w, w^5 norm_H1^2, w^3 norm^2: 0.0078125 0.03125 0.500191 0.999791
exponent 0.5 relative small-r errors 6.6e-06 3.304e-10 3.768e-09
azimuthal ratio, polar ratio 0.1999999 0.6363641
exponent 1.0 relative small-r errors 0.0004228 4.229e-07 4.229e-10
azimuthal ratio, polar ratio 0.3333333 0.5000001
exponent 1.5 relative small-r errors 0.02232 0.000706 2.232e-05
azimuthal ratio, polar ratio 0.4285714 0.3846154
~~~

### 07 · 2026-12-31T05:50:52.261Z · Remote command

~~~text
python3 pack.py 1645
~~~

Output

~~~text
1645 problems/fluid-dynamics/PC-001645-anisotropic-shear-resolvent full solution 2026-12-31T05:50:50Z
~~~
