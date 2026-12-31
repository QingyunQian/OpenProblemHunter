# PC-91548 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Read the proposed low-activity and low-rotation regimes and compared to the high-rotation joint scaling. Checked the two-wall identities and reran the independent transfer calculation.

## Session events

### 01 · 2026-12-31T07:26:29.889Z · github.search_issues

~~~text
{"query":"\"PC-91548\" OR \"PC-091548\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T07:29:14.720Z · Web search

~~~text
{"type":"search","query":"biased active Brownian mean exit time uphill downhill first passage conditional infinite interval active diffusion high noise symmetry","queries":null}
~~~

### 03 · 2026-12-31T07:31:19.194Z · Manuscript input

[91548_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Result
Fix any finite positive $F,A$. Put
~~~

~~~text
## 2. Interior solutions
Write $C=a\cos\theta$, $L=-\partial_\theta^2$, $\langle g\rangle$ for normalized circular mean and $P g=g-\langle g\rangle$. Products in angular averages below are bilinear. For exit at sign $\sigma$ use $F_\sigma(q)=\mathbb E[e^{-qT}{\bf1}_{X_T=\sigma}]$. As in the supplied note, $F_\sigma$ is the mean at $x=0$ of the solution of
~~~

~~~text
## 3. Decaying wall solutions with a free mean
On the half-cylinder $z\ge0$ consider
~~~

~~~text
## 4. Removing the wall constants
For $d=0$ abbreviate $\mu_b=\mu_{b,0}$. The extension $u_b(g)$ with full trace $g$ obtained by adding the constant $\mu_b(g)$ to the decaying solution tends to $\mu_b(g)$ at infinity. Define $K_b g=-\partial_z u_b(g)|_{0}$, and let $J_\pi$ shift angle by $\pi$. Write
~~~

~~~text
## 5. Matching the two walls
At the right wall take $z=(1-x)/\epsilon$. At the left take $z=(1+x)/\epsilon$ and shift the angular coordinate by $\pi$. The respective equations are the half-cylinder equations with $b=\sigma\epsilon f$ and $d=\epsilon^2 q$. In these coordinates the scalar boundary response of each interior solution at $\sigma=\pm1$ is
~~~

~~~text
## 6. Independent checks and scope
The script solves an eight-mode cosine truncation using 44-digit decimal arithmetic. It transfers the ODE over a small interval by a Taylor series. If $L_0,R_0$ map left and right endpoint data to the center, the maps for a doubled interval are obtained by solving with matrix $I-L_0R_0-R_0L_0$ and right sides $L_0^2,R_0^2$. This follows by imposing the same relation at each half-interval center. The script evaluates a symmetric transform difference quotient, independently of the half-cylinder identities. At $\nu=1048576$ the scaled excesses for $(f,a)=(1,0.5),(2,2),(6,5)$ agree with the respective limiting predictions to relative errors below $0.0014$. Truncation, differentiation and rounding errors in this check are not certified. The analytic result uses none of its output.
~~~

### 04 · 2026-12-31T07:31:19.262Z · File input

[91548_verify.py](../trajectory/verify.py)

~~~python
"""Independent angular Galerkin computation. Numerical diagnostics, not a proof."""
from decimal import Decimal as D, getcontext
getcontext().prec=44
N=8
ZERO=D(0)
ONE=D(1)


def eye(n):
    return [[D(i==j) for j in range(n)] for i in range(n)]


def mul(A,B):
    col=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,c)) for c in col] for row in A]


def add(A,B,fac=ONE):
    return [[x+fac*y for x,y in zip(a,b)] for a,b in zip(A,B)]


def solve(A,B):
    w=[x+y for x,y in zip(A,B)]
    n=len(A)
    for j in range(n):
        k=max(range(j,n),key=lambda i: abs(w[i][j]))
        w[k],w[j]=w[j],w[k]
        d=w[j][j]
        w[j]=[x/d for x in w[j]]
        for i in range(n):
            if i!=j:
                d=w[i][j]
                w[i]=[x-d*y for x,y in zip(w[i],w[j])]
    return [r[n:] for r in w]


def calc(f,a,t,q):
    # State = Fourier coefficients of h, then h_x/t, where t=sqrt(nu).
    j=t.bit_length()+6
    H=D(t)/2**j
    B=[[ZERO]*(2*N) for _ in range(2*N)]
    for i in range(N):
        B[i][i+N]=H
        B[N+i][i]=H*(i*i+q/t**2)
        B[N+i][N+i]=-H*f/t
        if i:
            B[N+i-1][N+i]=H*a/2
        if i+1<N:
            B[N+i+1][N+i]=H*a/(2 if i else 1)
    # Taylor series for exact transfer over one tiny subinterval.
    L=eye(2*N)
    R=eye(2*N)
    Z=eye(2*N)
    for k in range(1,42):
        Z=[[x/k for x in r] for r in mul(B,Z)]
        R=add(R,Z)
        L=add(L,Z,(-1)**k)
    M=solve(L[:N]+R[:N],eye(2*N))[:N]
    for _ in range(j):
        L,R=[r[:N] for r in M],[r[N:] for r in M]
        A=add(eye(N),add(mul(L,R),mul(R,L)),-1)
        M=solve(A,[x+y for x,y in zip(mul(L,L),mul(R,R))])
    return (M[0][N]/M[0][0]).ln()


def asymptote(f,a):
    r=a*a/2
    d=1+r
    x=f/(2*d)
    sh=(x.exp()-(-x).exp())/2
    ch=(x.exp()+(-x).exp())/2
    ap=(ch/sh-x/sh**2)/(2*x)
    return f*r/d**2*(ap+7*r/(4*d)*(1-ap))


if __name__=="__main__":
    q=D('1e-10')
    for F,A in [(1,'0.5'),(2,'2'),(6,'5')]:
        f,a=D(F),D(A)
        lead=asymptote(f,a)
        print("f",f,"a",a,"predicted scaled limit",round(lead,10))
        errs=[]
        for t in (64,256,1024):
            num=(calc(f,a,t,q)-calc(f,a,t,-q))*t*t/(2*q)
            err=abs(num/lead-1)
            errs.append(err)
            print("  nu",t*t,"scaled value",round(num,10),"relative error",round(err,8))
        assert errs[0]>errs[1]>errs[2] and errs[-1]<D('.02')
~~~

### 05 · 2026-12-31T07:31:33.315Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
f 1 a 0.5 predicted scaled limit 0.0450454625
  nu 4096 scaled value 0.0451687909 relative error 0.00273787
  nu 65536 scaled value 0.0450787173 relative error 0.00073825
  nu 1048576 scaled value 0.0450539275 relative error 0.00018792
f 2 a 2 predicted scaled limit 0.4941872369
  nu 4096 scaled value 0.4845212069 relative error 0.01955945
  nu 65536 scaled value 0.4917652956 relative error 0.00490086
  nu 1048576 scaled value 0.4935814091 relative error 0.00122591
f 6 a 5 predicted scaled limit 0.5822766606
  nu 4096 scaled value 0.5706922429 relative error 0.01989504
  nu 65536 scaled value 0.5791664309 relative error 0.00534150
  nu 1048576 scaled value 0.5814847982 relative error 0.00135994
~~~

### 06 · 2026-12-31T07:32:15.432Z · Remote command

~~~text
python3 pack.py 91548
~~~

Output

~~~text
91548 problems/statistical/PC-091548-fast-rotation-exit-time partial result 2026-12-31T07:32:13Z
~~~
