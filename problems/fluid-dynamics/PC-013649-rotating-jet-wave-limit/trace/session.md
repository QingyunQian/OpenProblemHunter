# PC-13649 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/ae714becfe3a21eb1970bd3345fb0b6c653f5ff4/problems/fluid-dynamics/PC-013649-rotating-jet-wave-limit)

## Revision following review

I withdraw the full-solution claim. The revised submission and archive state the fixed leading jet and the deterministic weak-packet hypotheses. In §5 I bound both interactions of the evolving mean correction with the waves. They vanish in the normalized wave equation even though the stress contributes at leading order to the mean correction. Coupled evolution of the leading fields remains open.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T09:13:52Z to 2026-12-31T09:13:54Z UTC. Earlier claims, code and output below document the original submission. The revised statement above supersedes any earlier wording. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the carrier, projected pressure term and the distinction between the small mean amplitude and the comparable energy transfer. Repeated the wave computations.

## Session events

### 01 · 2026-12-31T08:28:05.528Z · github.search_issues

~~~text
{"query":"\"PC-13649\" OR \"PC-013649\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:28:12.590Z · Web search

~~~text
{"type":"search","query":"rotating shear jet quasi-linear asymptotics exact energy Reynolds stress WKB inertial waves","queries":null}
~~~

### 03 · 2026-12-31T08:31:14.930Z · Manuscript input

[13649_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Scales and what converges
Use the $2\pi$ torus in $(x,y,z)$ with vertical rotation. Write $Jv=e_z\times v$ and use Coriolis term $R Ju$ on the left. For integers $N\to\infty$ put
~~~

~~~text
## 2. A prescribed short-wave packet
Define
~~~

~~~text
## 3. Bounds on the full and quasilinear equations
In either system the perturbation satisfies
~~~

~~~text
## 4. The averaged stress is nonzero
In the frame from §2, $P_q J$ is a planar rotation generator times $1/\sqrt D$. Remove its fast rotation by angle $-R\int_0^t D^{-1/2}ds$. In this rotating frame the remaining coefficients are uniformly bounded, including the frame derivative. Thus the amplitude coordinates and their time derivatives there are bounded uniformly. The traceless symmetric part of $aa^T$ within the plane oscillates at twice the fast phase. Integration by parts in time, using $D^{-1/2}$ bounded below, gives
~~~

### 04 · 2026-12-31T08:31:14.991Z · File input

[13649_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/ae714becfe3a21eb1970bd3345fb0b6c653f5ff4/problems/fluid-dynamics/PC-013649-rotating-jet-wave-limit/trajectory/verify.py)

~~~python
"""Amplitude diagnostics in the two moving orthonormal directions."""
from math import cos,pi,sqrt,exp

def check(R,ny=24,T=.2):
    total,asym,err=0.,0.,0.
    for j in range(ny):
        c=cos(2*pi*j/ny)
        A=1-.5*c
        # e1=(1,0,-1)/sqrt(2), e2=(-b,2,-b)/sqrt(2D).
        def rhs(t,Z):
            x,y,s=Z
            b=1-c*t
            d=2+b*b
            vx=x/sqrt(2)-b*y/sqrt(2*d)
            vy=2*y/sqrt(2*d)
            return (x+R*y/sqrt(d)-c*vy/sqrt(2),
                    y-R*x/sqrt(d)+c*vy*b/sqrt(2*d),c*vx*vy/2)
        Z=(A,0.,0.)
        n=R*4
        dt=T/n
        add=lambda X,Y,h:tuple(x+h*y for x,y in zip(X,Y))
        for k in range(n):
            t=k*dt
            a=rhs(t,Z)
            b=rhs(t+dt/2,add(Z,a,dt/2))
            d=rhs(t+dt/2,add(Z,b,dt/2))
            f=rhs(t+dt,add(Z,d,dt))
            Z=add(Z,[x+2*y+2*z+w for x,y,z,w in zip(a,b,d,f)],dt/6)
            h=t+dt/2
            B=1-c*h
            D=2+B*B
            asym-=dt*c*B*A*A*exp(2*h)*sqrt(3/D)/(4*D*ny)
        total+=Z[2]/ny
        err=max(err,abs(Z[0]**2+Z[1]**2-A*A*exp(2*T)*sqrt(3/(2+(1-c*T)**2))))
    print(R,*("%.8g"%x for x in (total,asym,err)))
    return abs(total-asym),asym
print("R, integrated work, averaged work, max energy error")
for R in (16,64,256,1024):
    diff,work=check(R)
assert diff<.0005 and work>.2/48
print("initial averaged work 1/24, viscous loss 1/48")
~~~

### 05 · 2026-12-31T08:31:24.520Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
R, integrated work, averaged work, max energy error
16 0.019704392 0.010181653 0.20402575
64 0.010471148 0.010181664 0.015284278
256 0.0098967312 0.010181665 0.001887097
1024 0.010290614 0.010181665 0.0026558074
initial averaged work 1/24, viscous loss 1/48
~~~

### 06 · 2026-12-31T08:31:48.813Z · Remote command

~~~text
python3 pack.py 13649
~~~

Output

~~~text
13649 problems/fluid-dynamics/PC-013649-rotating-jet-wave-limit full solution 2026-12-31T08:31:48Z
~~~
