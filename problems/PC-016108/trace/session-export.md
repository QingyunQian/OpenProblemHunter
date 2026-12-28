# PC-16108 · Original Codex session record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A redacted export of the original Codex work on [PC-16108](https://openrsi.foundation/openrsi-physics/commons/p/PC-016108/). This task shared a session with other problems.

[Submitted proof](../proof.md) · [Original revision](https://github.com/QingyunQian/OpenProblemHunter/tree/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108) · [Machine-readable export](session-export.jsonl) · [Work log](../log.md)

[Earlier research notes](README.md) · [Captured test output](check.txt)

## Where to look

It includes the finite-spin run and successive mediator drafts. The earlier compactness and susceptibility arguments can be compared with the integrated proof.

- [Event 08](#event-08) · Finite-spin spectra
- [Event 12](#event-12) · First mediator draft
- [Event 15](#event-15) · Rewritten compactness argument
- [Event 17](#event-17) · Transverse susceptibility draft
- [Event 20](#event-20) · Complete revision with the second Schur complement

## Reading the export

The shared turn ran from `2026-12-26T15:36:02Z` to `2026-12-26T16:28:21Z`. The sequence numbers follow the displayed order of the retained items. 5 of the 33 records carry a time from a source identified below. For the others, the two UTC values are the preceding and following clock markers in that order, using the shared turn boundaries at the ends. The interface did not expose individual times for those items. These markers do not measure the start or duration of an individual action.

The task and assistant messages retain the original Chinese. The manuscript drafts are in English. The navigation, scope notes, timing labels and event headings were added for this export. Drafts record intermediate work and may contain errors later corrected in the [proof](../proof.md).

This is a problem-specific export. Personal setup, infrastructure, unrelated work, repeated housekeeping and third-party page bodies are omitted. Web actions retain the searches, addresses and find terms available in the session. For shared queries the matching rows are excerpted. Commands are displayed as inert text with the outer shell quoting decoded. No output in a command record means the tool returned no text. Whitespace in the reader view may be normalized. The JSONL preserves the corresponding fields separately.

Clock readings marked CST came from a UTC+08 environment. Git time refers to the commit in the command output. The short commands `rr` and `ra`, where present, invoked the remote runner.

## Clock markers

| Event | UTC | Source |
| --- | --- | --- |
| [02](#event-02) | 2026-12-26T15:46:25Z | date output in the shared turn, UTC+08 |
| [06](#event-06) | 2026-12-26T15:54:31Z | date output in the shared turn, UTC+08 |
| [21](#event-21) | 2026-12-26T16:00:01Z | date output in the shared turn, UTC+08 |
| [23](#event-23) | 2026-12-26T16:04:11Z | date output in the shared turn, UTC+08 |
| [29](#event-29) | 2026-12-26T16:06:20Z | Git committer timestamp for 9c8780c16b7770f66ae416b00328c24528811db3 |

## Event 01

**User request excerpt**

Adjacent clock markers · `2026-12-26T15:36:02Z` and `2026-12-26T15:46:25Z`

**Text**

`````text
继续攻关10题，优先选择Quantum和凝聚态相关的、没有人解答的问题，保证解答质量，尽量完整解决，冲击Grade A，核验后直接投稿
`````

## Event 02

**Clock reading**

`2026-12-26T15:46:25Z` · date output in the shared turn, UTC+08

**Command excerpt**

`````text
date
`````

**Output**

`````text
Sat Dec 26 23:46:25 CST 2026
`````

## Event 03

**Search**

Adjacent clock markers · `2026-12-26T15:46:25Z` and `2026-12-26T15:54:31Z`

**Action**

`````text
{
  "queries": [
    "QMA-hardness unweighted simple graph antiferromagnetic Heisenberg quantum max cut XY QMA complete 2026 unweighted problem mediator",
    "\"unweighted\" \"QMA\" \"Heisenberg\" quantum Max-Cut 2026 complete unweighted no fields"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
QMA-hardness unweighted simple graph antiferromagnetic Heisenberg quantum max cut XY QMA complete 2026 unweighted problem mediator ...
`````

## Event 04

**Issue search excerpt**

Adjacent clock markers · `2026-12-26T15:46:25Z` and `2026-12-26T15:54:31Z`

**Command excerpt**

`````text
gh api graphql
`````

**Output excerpt**

`````text
p16108 0 []
`````

## Event 05

**Search**

Adjacent clock markers · `2026-12-26T15:46:25Z` and `2026-12-26T15:54:31Z`

**Action**

`````text
{
  "queries": [
    "QMA completeness unweighted Heisenberg XY gate 2026 Quantum Maximum Cut unweighted hardness graph arxiv \"unweighted\" QMA bipartite gadget XY",
    "site:arxiv.org Piddock Montanaro antiferromagnetic interaction XY Heisenberg no fields QMA complete positive"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
QMA completeness unweighted Heisenberg XY gate 2026 Quantum Maximum Cut unweighted hardness graph arxiv "unweighted" QMA bipartite gadget XY ...
`````

## Event 06

**Clock reading**

`2026-12-26T15:54:31Z` · date output in the shared turn, UTC+08

**Command excerpt**

`````text
date
`````

**Output**

`````text
Sat Dec 26 23:54:31 CST 2026
`````

## Event 07

**Write verify.py**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/verify.py)"
cat >prep/problems/PC-016108/verify.py <<'FILE_TEXT'
"""Finite-spin checks for the analytic susceptibility estimates. Python, SciPy."""
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded

def block(a,b,m,z):
    x=np.arange(max(-a,m-b),min(a,m+b)+1,dtype=float)
    y=m-x
    d=4*z*x*y
    e=2*np.sqrt((a-x[:-1])*(a+x[:-1]+1)*(b+y[:-1])*(b-y[:-1]+1))
    return x,d,e

def applyR(a,b,E,v,z):
    _,d,e=block(a,b,1,z)
    ab=np.vstack([np.r_[0,e],d-E,np.r_[e,0]])
    return v@solve_banded((1,1),ab,v)

for z in [0,1]:
    print("ZZ",z,"J, shifted energy/J, J*G11, J*Gall/N, -J^2*G12, M=1 tower gap")
    for j in [3,8,16,32,128,512]:
        n=2*j
        m,d,e=block(j,j,0,z)
        E,g=eigh_tridiagonal(d,e,select="i",select_range=(0,0))
        E=float(E[0]);g=g[:,0]
        y,d1,e1=block(j,j,1,z)
        hop=np.sqrt((j+y)*(j-y+1))
        v=hop*(g[:-1]+g[1:])
        u=np.sqrt((j-m[:-2])*(j-m[:-2]-1))*g[:-2]/n
        allR=applyR(j,j,E,v,z)
        one=allR/n**2+2*applyR(j-1,j,E,u,z)
        cross=(allR/n-one)/(n-1)
        gap=eigh_tridiagonal(d1,e1,select="i",select_range=(0,0),eigvals_only=True)[0]-E
        print(j,*(f"{t:.6f}" if abs(t)>5e-7 else "0" for t in
            [(E+4*j*(j+1))/j,j*one,j*allR/n,-j*j*cross,gap]))
        if not cross<0:raise ValueError("sign")
        if z and (abs(E+4*j*(j+1))>1e-6 or abs(gap-4)>1e-6):
            raise ValueError("Heisenberg spectrum")
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 08

**Remote verifier run**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
cd prep/problems/PC-016108;mkdir -p trace;cat verify.py|ra 'mkdir -p ten/p16108;cd ten/p16108;cat >verify.py;export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1;nice -n 8 python3 -B verify.py' | tee trace/check.txt
`````

**Output**

`````text
ZZ 0 J, shifted energy/J, J*G11, J*Gall/N, -J^2*G12, M=1 tower gap
3 2.700940 0.094286 0.045237 0.029430 1.151361
8 2.784604 0.112762 0.056714 0.029892 1.047680
16 2.806994 0.118774 0.059676 0.030502 1.022916
32 2.817824 0.121860 0.061104 0.030860 1.011247
128 2.825797 0.124210 0.062154 0.031150 1.002774
512 2.827771 0.124802 0.062414 0.031225 1.000691
ZZ 1 J, shifted energy/J, J*G11, J*Gall/N, -J^2*G12, M=1 tower gap
3 0 0.104167 0 0.062500 4.000000
8 0 0.138889 0 0.074074 4.000000
16 0 0.151961 0 0.078431 4.000000
32 0 0.159091 0 0.080808 4.000000
128 0 0.164729 0 0.082687 4.000000
512 0 0.166179 0 0.083171 4.000000
`````

Exit code `0` · 512 ms

## Event 09

**Search**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Action**

`````text
{
  "queries": [
    "\"unweighted quantum max-cut\" QMA-complete simple graph 2026 \"open\" spin Hamiltonian",
    "\"unweighted\" XY model \"QMA-hard\" Heisenberg without fixed magnetization 2026 Quantum Max Cut unweighted QMA complete December 2026"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
"unweighted quantum max-cut" QMA-complete simple graph 2026 "open" spin Hamiltonian ...
`````

## Event 10

**Search**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Action**

`````text
{
  "queries": null,
  "query": "\"unit-weight\" \"XY\" QMA completeness XY model unweighted quantum Hamiltonian 2612 XY interaction 2026 \"XY\" quantum max cut hardness simple graphs",
  "type": "search"
}
`````

**Display**

`````text
"unit-weight" "XY" QMA completeness XY model unweighted quantum Hamiltonian 2612 XY interaction 2026 "XY" quantum max cut hardness simple graphs
`````

## Event 11

**Search**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Action**

`````text
{
  "queries": [
    "\"QMA-completeness of unweighted Quantum Max-Cut\" Grinko XY hexagon problem",
    "\"QMA-completeness\" \"unweighted XY\" 2026 model site:hexagonmath.org OR site:arxiv.org OR site:solved.openai.com OR site:github.com"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
"QMA-completeness of unweighted Quantum Max-Cut" Grinko XY hexagon problem ...
`````

## Event 12

**Write proof.md**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/proof.md)"
cat >prep/problems/PC-016108/proof.md <<'FILE_TEXT'
# Unit edges via a balanced collective-spin mediator

## Result and conventions

Both interactions in PC-16108 are QMA-complete for the full-space minimum on simple graphs. I give one reduction covering both. The Heisenberg hardness conclusion also has independent prior solutions discussed in the README. The main target here is XY with **no prescribed magnetization**.

Start with the positive-weight problem for the same interaction, QMA-hard by [Piddock and Montanaro, Theorem 2](https://arxiv.org/pdf/1506.04014). Weights are polynomially bounded. Rounding all weights to multiples of a common inverse polynomial changes both thresholds by at most the sum of the operator-norm errors. Choose this less than a tenth of the gap. Rescale to a polynomial list of unit edges, allowing repetitions **only in the source**. We simulate each occurrence independently.

Write $\sigma=(X,Y,Z)$ and $S=\sigma/2$ on one spin. Use $\eta=0$ for XY and $1$ for Heisenberg. The edge is $h=X X+Y Y+\eta Z Z$. Fix a large integer $J$, put $N=2J$. For each occurrence $uv$ introduce a fresh $K_{N,N}$ with sides $A,B$. Join $u$ to $A_1,B_1$ and $v$ to $A_2,B_2$. These are the only edges besides those inside the complete bipartite graphs. Denote collective spins by $A,B$, their sum by $T$, and set $C_i=S_{A_i}+S_{B_i}$. The mediator and one port coupling are
$$
 H_b=4(A_x B_x+A_y B_y+\eta A_z B_z),\qquad
 V_{u,i}=2(\sigma_u^- C_i^++\sigma_u^+ C_i^-+\eta Z_u C_i^z),
$$
where $\sigma^\pm=(X\pm iY)/2$ and $C^\pm=C^x\pm i C^y$.

We prove that for $r$ occurrences the minimum is
$$
 r E +r c_J + w_J\,\lambda_{\min}(H_{\rm source})
 +O((1+r)^5 J^{-5/2}),\qquad w_J=\Theta(J^{-2})>0.
$$
Here $E$ is the isolated mediator minimum. The offset and coupling can be computed efficiently. A crude norm expansion around just the ground state would fail because the mediator gap is of constant order.

## 1. Spectral estimates of the isolated block

Use the usual spin addition decomposition. On a side with spin $J$ the subspace is the symmetric tensor power, with multiplicity one. Write $g$ for the normalized ground vector. In the Heisenberg case
$H_b=2(T^2-A^2-B^2)$.
The minimum $E=-4J(J+1)$ occurs on the unique singlet of the two maximal spins. The next total-spin sector costs 4, and a side spin defect costs at least $4J$. Under exchange of the sides the maximal-spin coupled sector of total spin $l$ has parity $(-1)^l$ (integer $J$). This also follows by constructing its highest weight from $2J-l$ antisymmetric pairs followed by symmetrization on each side.

For XY we need more information. The identities
$$
 H_b+4J(J+1)=2(T_x^2+T_y^2)+2(A_z^2+B_z^2)
 +2[2J(J+1)-A^2-B^2]
$$
show that side defects still lie at shifted energy at least $4J$. In the maximal sectors use $M=T_z$ and multiply the basis by $(-1)^{J-m_A}$. The off-diagonal entries become negative. At $M=0$, writing $x=m_A$, the shifted quadratic form is
$$
 \sum_{x=-J}^{J-1}2[J(J+1)-x(x+1)]|u_{x+1}-u_x|^2
      +4\sum_x x^2|u_x|^2 . \tag{1}
$$
The first two eigenvalues of this form divided by $J$ tend to $2\sqrt2,6\sqrt2$. Its positive ground vector satisfies $\sum x^2|u_x|^2/J\to 1/(2\sqrt2)$.

Here are details justifying the limits. With mesh $J^{-1/2}$ and values $J^{1/4}u_x$ at $y=x/\sqrt J$, the step functions preserve norm. On bounded intervals the divided kinetic form equals the integral of the squared derivative of the linear interpolation with cell coefficients tending uniformly to 2. The divided potential converges locally to the weight $4y^2$. For bounded divided energy the step-function tails have squared norm at most $O(R^{-2})$ beyond $|y|=R$, and on every compact the linear interpolants have bounded first Sobolev norm and differ from the step functions by $o(1)$ in norm. Local compactness, a diagonal subsequence and the tail bound give strong convergence in $L^2$ for subsequences. Weak lower semicontinuity on each compact gives the lower bounds on the two terms separately. Smooth compactly supported trial functions sampled on the mesh give the upper bounds by Riemann sums. Apply min-max to the first two eigenvectors, preserving orthogonality in the limit. The limiting oscillator $-2\partial_y^2+4y^2$ has the stated eigenvalues and Gaussian ground function proportional to $\exp(-y^2/\sqrt2)$. Equality of the ground energy limit forces convergence of the two nonnegative terms individually. The identical argument at **fixed** $M=1$ gives the same limiting first two eigenvalues. In fact its hopping magnitude between $x,x+1$ is $2\sqrt{d(x)d(x-M)}$ with $d(x)=J(J+1)-x(x+1)$. On compacts in the scaled coordinate the geometric and arithmetic means differ by $O(1/J)$ for fixed $M$, and the leftover diagonal after taking out the kinetic differences is at least $2[x^2+(x-M)^2]$ everywhere by the arithmetic mean bound.

For uniformity in **all** magnetizations, let $v$ be normalized in sector $M$, extended by zero to the entire $x$ grid. Also place the same sequence at $x-M$. The energy of $v$ is bounded below by the average of the two $M=0$ energies of these placements of $|v|$, by the hopping formula and arithmetic mean. If $u$ is the positive ground sequence from (1) extended by zero, and $d_0$ the zero-sector gap, the excess over $E$ is therefore at least
$$
 \frac{d_0}{2}(1-|\langle u,\tau_M u\rangle|),
$$
using the norm of a sum of two rank-one projections on the integer line. Here $\tau_M$ translates by $M$. For nonzero $M$ this is bounded below by a positive constant independent of $J$. Indeed $u$ has second moment $O(J)$, so a shift by at least $K\sqrt J$ has overlap at most $1/2$ for a large fixed $K$, by splitting into tails. Reach that distance by at most $1+K\sqrt J$ shifts by $M$ and use the triangle inequality on the vector difference. This proves uniqueness and a uniform gap. The ground energy is $E=-4J(J+1)+(2\sqrt2+o(1))J$.

We also need that at most one eigenvector in each $M$ lies within $\delta J$ of $E$, for a sufficiently small absolute $\delta>0$. For the second eigenvalue apply min-max on the codimension-one constraint that the zero-extended **signed** $v$ is orthogonal to $u$. In the quadratic form, replacing $2\sqrt{d(x)d(x-M)}$ by the arithmetic hopping need not lower the energy for a sign-changing vector. Instead use the following comparison. For each edge set $a=d(x)$, $b=d(x-M)$. In the shifted form the hopping difference from the constant diagonal can be written, with missing amplitudes zero, as
$$
 |\sqrt a\,v_x-\sqrt b\,v_{x+1}|^2+
 |\sqrt b\,v_x-\sqrt a\,v_{x+1}|^2 .
$$
Summing these expressions leaves precisely the nonnegative potential $2[x^2+(x-M)^2]$. Each pair dominates $\tfrac12 a|v_x-v_{x+1}|^2$ by adding the two differences. On boundary edges with one missing site use the corresponding diagonal term and zero hopping (set the out-of-grid hopping to zero). Thus the form dominates one quarter of (1) on the first placement. A sharper estimate is needed since $6\sqrt2/4<2\sqrt2$. Use compactness as above instead. Any sequence of sectors with two eigenvalues within $o(J)$ of $E$ must have $M/\sqrt J$ bounded by the potential bound. Pass to a subsequence with limit $\mu$. On scaled compacts the kinetic coefficient $2\sqrt{d(x)d(x-M)}/J^2$ tends uniformly to 2. The remaining potential divided by $J$ is at least $2[y^2+(y-\mu)^2]$ in the limit. The same compactness gives two orthonormal limits with Rayleigh quotients at most $2\sqrt2$ for the oscillator translated by $\mu/2$ and raised by $\mu^2$. This contradicts simplicity of its ground state. Hence the asserted uniform $\delta$ exists. In any low sector the unique lowest mode has exchange parity $(-1)^M$, by positivity in the staggered basis and reflection $x\mapsto M-x$.

FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 13

**Open source**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Action**

`````text
{
  "type": "openPage",
  "url": "https://hexagonmath.org/2612.06351v1"
}
`````

**Display**

`````text
https://hexagonmath.org/2612.06351v1
`````

## Event 14

**Tool excerpt**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Tool**

`````text
cat
`````

**Output excerpt**

`````text
# Unit edges via a balanced collective-spin mediator

## Result and conventions

Both interactions in PC-16108 are QMA-complete for the full-space minimum on simple graphs. I give one reduction covering both. The Heisenberg hardness conclusion also has independent prior solutions discussed in the README. The main target here is XY with **no prescribed magnetization**.

Start with the positive-weight problem for the same interaction, QMA-hard by [Piddock and Montanaro, Theorem 2](https://arxiv.org/pdf/1506.04014). Weights are polynomially bounded. Rounding all weights to multiples of a common inverse polynomial changes both thresholds by at most the sum of the operator-norm errors. Choose this less than a tenth of the gap. Rescale to a polynomial list of unit edges, allowing repetitions **only in the source**. We simulate each occurrence independently.

Write $\sigma=(X,Y,Z)$ and $S=\sigma/2$ on one spin. Use $\eta=0$ for XY and $1$ for Heisenberg. The edge is $h=X X+Y Y+\eta Z Z$. Fix a large integer $J$, put $N=2J$. For each occurrence $uv$ introduce a fresh $K_{N,N}$ with sides $A,B$. Join $u$ to $A_1,B_1$ and $v$ to $A_2,B_2$. These are the only edges besides those inside the complete bipartite graphs. Denote collective spins by $A,B$, their sum by $T$, and set $C_i=S_{A_i}+S_{B_i}$. The mediator and one port coupling are
$$
 H_b=4(A_x B_x+A_y B_y+\eta A_z B_z),\qquad
 V_{u,i}=2(\sigma_u^- C_i^++\sigma_u^+ C_i^-+\eta Z_u C_i^z),
$$
where $\sigma^\pm=(X\pm iY)/2$ and $C^\pm=C^x\pm i C^y$.

We prove that for $r$ occurrences the minimum is
$$
 r E +r c_J + w_J\,\lambda_{\min}(H_{\rm source})
 +O((1+r)^5 J^{-5/2}),\qquad w_J=\Theta(J^{-2})>0.
$$
Here $E$ is the isolated mediator minimum. The offset and coupling can be computed efficiently. A crude norm expansion around just the ground state would fail because the mediator gap is of constant order.

## 1. Spectral estimates of the isolated block

Use the usual spin addition decomposition. On a side with spin $J$ the subspace is the symmetric tensor power, with multiplicity one. Write $g$ for the normalized ground vector. In the Heisenberg case
$H_b=2(T^2-A^2-B^2)$.
The minimum $E=-4J(J+1)$ occurs on the unique singlet of the two maximal spins. The next total-spin sector costs 4, and a side spin defect costs at least $4J$. Under exchange of the sides the maximal-spin coupled sector of total spin $l$ has parity $(-1)^l$ (integer $J$). This also follows by constructing its highest weight from $2J-l$ antisymmetric pairs followed by symmetrization on each side.

For XY we need more information. The identities
$$
 H_b+4J(J+1)=2(T_x^2+T_y^2)+2(A_z^2+B_z^2)
 +2[2J(J+1)-A^2-B^2]
$$
show that side defects still lie at shifted energy at least $4J$. In the maximal sectors use $M=T_z$ and multiply the basis by $(-1)^{J-m_A}$. The off-diagonal entries become negative. At $M=0$, writing $x=m_A$, the shifted quadratic form is
$$
 \sum_{x=-J}^{J-1}2[J(J+1)-x(x+1)]|u_{x+1}-u_x|^2
      +4\sum_x x^2|u_x|^2 . \tag{1}
$$
The first two eigenvalues of this form divided by $J$ tend to $2\sqrt2,6\sqrt2$. Its positive ground vector satisfies $\sum x^2|u_x|^2/J\to 1/(2\sqrt2)$.

Here are details justifying the limits. With mesh $J^{-1/2}$ and values $J^{1/4}u_x$ at $y=x/\sqrt J$, the step functions preserve norm. On bounded intervals the divided kinetic form equals the integral of the squared derivative of the linear interpolation with cell coefficients tending uniformly to 2. The divided potential converges locally to the weight $4y^2$. For bounded divided energy the step-function tails have squared norm at most $O(R^{-2})$ beyond $|y|=R$, and on every compact the linear interpolants have bounded first Sobolev norm and differ from the step functions by $o(1)$ in norm. Local compactness, a diagonal subsequence and the tail bound give strong convergence in $L^2$ for subsequences. Weak lower semicontinuity on each compact gives the lower bounds on the two terms separately. Smooth compactly supported trial functions sampled on the mesh give the upper bounds by Riemann sums. Apply min-max to the first two eigenvectors, preserving orthogonality in the limit. The limiting oscillator $-2\partial_y^2+4y^2$ has the stated eigenvalues and Gaussian ground function proportional to $\exp(-y^2/\sqrt2)$. Equality of the ground energy limit forces convergence of the two nonnegative terms individually. The identical argument at **fixed** $M=1$ gives the same limiting first two eigenvalues. In fact its hopping magnitude between $x,x+1$ is $2\sqrt{d(x)d(x-M)}$ with $d(x)=J(J+1)-x(x+1)$. On compacts in the scaled coordinate the geometric and arithmetic means differ by $O(1/J)$ for fixed $M$, and the leftover diagonal after taking out the kinetic differences is at least $2[x^2+(x-M)^2]$ everywhere by the arithmetic mean bound.

For uniformity in **all** magnetizations, let $v$ be normalized in sector $M$, extended by zero to the entire $x$ grid. Also place the same sequence at $x-M$. The energy of $v$ is bounded below by the average of the two $M=0$ energies of these placements of $|v|$, by the hopping formula and arithmetic mean. If $u$ is the positive ground sequence from (1) extended by zero, and $d_0$ the zero-sector gap, the excess over $E$ is therefore at least
$$
 \frac{d_0}{2}(1-|\langle u,\tau_M u\rangle|),
$$
using the norm of a sum of two rank-one projections on the integer line. Here $\tau_M$ translates by $M$. For nonzero $M$ this is bounded below by a positive constant independent of $J$. Indeed $u$ has second moment $O(J)$, so a shift by at least $K\sqrt J$ has overlap at most $1/2$ for a large fixed $K$, by splitting into tails. Reach that distance by at most $1+K\sqrt J$ shifts by $M$ and use the triangle inequality on the vector difference. This proves uniqueness and a uniform gap. The ground energy is $E=-4J(J+1)+(2\sqrt2+o(1))J$.

We also need that at most one eigenvector in each $M$ lies within $\delta J$ of $E$, for a sufficiently small absolute $\delta>0$. For the second eigenvalue apply min-max on the codimension-one constraint that the zero-extended **signed** $v$ is orthogonal to $u$. In the quadratic form, replacing $2\sqrt{d(x)d(x-M)}$ by the arithmetic hopping need not lower the energy for a sign-changing vector. Instead use the following comparison. For each edge set $a=d(x)$, $b=d(x-M)$. In the shifted form the hopping difference from the constant diagonal can be written, with missing amplitudes zero, as
$$
 |\sqrt a\,v_x-\sqrt b\,v_{x+1}|^2+
 |\sqrt b\,v_x-\sqrt a\,v_{x+1}|^2 .
$$
Summing these expressions leaves precisely the nonnegative potential $2[x^2+(x-M)^2]$. Each pair dominates $\tfrac12 a|v_x-v_{x+1}|^2$ by adding the two differences. On boundary edges with one missing site use the corresponding diagonal term and zero hopping (set the out-of-grid hopping to zero). Thus the form dominates one quarter of (1) on the first placement. A sharper estimate is needed since $6\sqrt2/4<2\sqrt2$. Use compactness as above instead. Any sequence of sectors with two eigenvalues within $o(J)$ of $E$ must have $M/\sqrt J$ bounded by the potential bound. Pass to a subsequence with limit $\mu$. On scaled compacts the kinetic coefficient $2\sqrt{d(x)d(x-M)}/J^2$ tends uniformly to 2. The remaining potential divided by $J$ is at least $2[y^2+(y-\mu)^2]$ in the limit. The same compactness gives two orthonormal limits with Rayleigh quotients at most $2\sqrt2$ for the oscillator translated by $\mu/2$ and raised by $\mu^2$. This contradicts simplicity of its ground state. Hence the asserted uniform $\delta$ exists. In any low sector the unique lowest mode has exchange parity $(-1)^M$, by positivity in the staggered basis and reflection $x\mapsto M-x$.
`````

Readback of the evolving proof draft. The path was removed.

## Event 15

**Write proof.md**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/proof.md)"
cat >prep/problems/PC-016108/proof.md <<'FILE_TEXT'
# Unit edges via a balanced collective-spin mediator

## Result and conventions

Both interactions in PC-16108 are QMA-complete for the full-space minimum on simple graphs. I give one reduction covering both. The Heisenberg hardness conclusion also has independent prior solutions discussed in the README. The main target here is XY with **no prescribed magnetization**.

Start with the positive-weight problem for the same interaction, QMA-hard by [Piddock and Montanaro, Theorem 2](https://arxiv.org/pdf/1506.04014). Weights are polynomially bounded. Rounding all weights to multiples of a common inverse polynomial changes both thresholds by at most the sum of the operator-norm errors. Choose this less than a tenth of the gap. Rescale to a polynomial list of unit edges, allowing repetitions **only in the source**. We simulate each occurrence independently.

Write $\sigma=(X,Y,Z)$ and $S=\sigma/2$ on one spin. Use $\eta=0$ for XY and $1$ for Heisenberg. The edge is $h=X X+Y Y+\eta Z Z$. Fix a large integer $J$, put $N=2J$. For each occurrence $uv$ introduce a fresh $K_{N,N}$ with sides $A,B$. Join $u$ to $A_1,B_1$ and $v$ to $A_2,B_2$. These are the only edges besides those inside the complete bipartite graphs. Denote collective spins by $A,B$, their sum by $T$, and set $C_i=S_{A_i}+S_{B_i}$. The mediator and one port coupling are
$$
 H_b=4(A_x B_x+A_y B_y+\eta A_z B_z),\qquad
 V_{u,i}=2(\sigma_u^- C_i^++\sigma_u^+ C_i^-+\eta Z_u C_i^z),
$$
where $\sigma^\pm=(X\pm iY)/2$ and $C^\pm=C^x\pm i C^y$.

We prove that for $r$ occurrences the minimum is
$$
 r E +r c_J + w_J\,\lambda_{\min}(H_{\rm source})
 +O((1+r)^5 J^{-5/2}),\qquad w_J=\Theta(J^{-2})>0.
$$
Here $E$ is the isolated mediator minimum. The offset and coupling can be computed efficiently. A crude norm expansion around just the ground state would fail because the mediator gap is of constant order.

## 1. Spectral estimates of the isolated block

Use the usual spin addition decomposition. On a side with spin $J$ the subspace is the symmetric tensor power, with multiplicity one. Write $g$ for the normalized ground vector. In the Heisenberg case
$H_b=2(T^2-A^2-B^2)$.
The minimum $E=-4J(J+1)$ occurs on the unique singlet of the two maximal spins. The next total-spin sector costs 4, and a side spin defect costs at least $4J$. Under exchange of the sides the maximal-spin coupled sector of total spin $l$ has parity $(-1)^l$ (integer $J$). This also follows by constructing its highest weight from $2J-l$ antisymmetric pairs followed by symmetrization on each side.

For XY we need more information. The identities
$$
 H_b+4J(J+1)=2(T_x^2+T_y^2)+2(A_z^2+B_z^2)
 +2[2J(J+1)-A^2-B^2]
$$
show that side defects still lie at shifted energy at least $4J$. In the maximal sectors use $M=T_z$ and multiply the basis by $(-1)^{J-m_A}$. The off-diagonal entries become negative. At $M=0$, writing $x=m_A$, the shifted quadratic form is
$$
 \sum_{x=-J}^{J-1}2[J(J+1)-x(x+1)]|u_{x+1}-u_x|^2
      +4\sum_x x^2|u_x|^2 . \tag{1}
$$
The first two eigenvalues of this form divided by $J$ tend to $2\sqrt2,6\sqrt2$. Its positive ground vector satisfies $\sum x^2|u_x|^2/J\to 1/(2\sqrt2)$.

Here are details justifying the limits. With mesh $J^{-1/2}$ and values $J^{1/4}u_x$ at $y=x/\sqrt J$, the step functions preserve norm. On bounded intervals the divided kinetic form equals the integral of the squared derivative of the linear interpolation with cell coefficients tending uniformly to 2. The divided potential converges locally to the weight $4y^2$. For bounded divided energy the step-function tails have squared norm at most $O(R^{-2})$ beyond $|y|=R$, and on every compact the linear interpolants have bounded first Sobolev norm and differ from the step functions by $o(1)$ in norm. Local compactness, a diagonal subsequence and the tail bound give strong convergence in $L^2$ for subsequences. Weak lower semicontinuity on each compact gives the lower bounds on the two terms separately. Smooth compactly supported trial functions sampled on the mesh give the upper bounds by Riemann sums. Apply min-max to the first two eigenvectors, preserving orthogonality in the limit. The limiting oscillator $-2\partial_y^2+4y^2$ has the stated eigenvalues and Gaussian ground function proportional to $\exp(-y^2/\sqrt2)$. Equality of the ground energy limit forces convergence of the two nonnegative terms individually. The identical argument at **fixed** $M=1$ gives the same limiting first two eigenvalues. In fact its hopping magnitude between $x,x+1$ is $2\sqrt{d(x)d(x-M)}$ with $d(x)=J(J+1)-x(x+1)$. On compacts in the scaled coordinate the geometric and arithmetic means differ by $O(1/J)$ for fixed $M$, and the leftover diagonal after taking out the kinetic differences is at least $2[x^2+(x-M)^2]$ everywhere by the arithmetic mean bound.

For uniformity in **all** magnetizations, let $v$ be normalized in sector $M$, extended by zero to the entire $x$ grid. Also place the same sequence at $x-M$. The energy of $v$ is bounded below by the average of the two $M=0$ energies of these placements of $|v|$, by the hopping formula and arithmetic mean. If $u$ is the positive ground sequence from (1) extended by zero, and $d_0$ the zero-sector gap, the excess over $E$ is therefore at least
$$
 \frac{d_0}{2}(1-|\langle u,\tau_M u\rangle|),
$$
using the norm of a sum of two rank-one projections on the integer line. Here $\tau_M$ translates by $M$. For nonzero $M$ this is bounded below by a positive constant independent of $J$. Indeed $u$ has second moment $O(J)$, so a shift by at least $K\sqrt J$ has overlap at most $1/2$ for a large fixed $K$, by splitting into tails. Reach that distance by at most $1+K\sqrt J$ shifts by $M$ and use the triangle inequality on the vector difference. This proves uniqueness and a uniform gap. The ground energy is $E=-4J(J+1)+(2\sqrt2+o(1))J$.

We also need that at most one eigenvector in each $M$ lies within $\delta J$ of $E$, for a sufficiently small absolute $\delta>0$. Use the preceding compactness argument. Any sequence of sectors with two eigenvalues within $o(J)$ of $E$ must have $M/\sqrt J$ bounded by the potential bound. Pass to a subsequence with limit $\mu$. On scaled compacts the kinetic coefficient $2\sqrt{d(x)d(x-M)}/J^2$ tends uniformly to 2. The remaining potential divided by $J$ is at least $2[y^2+(y-\mu)^2]$ in the limit. The same compactness gives two orthonormal limits with Rayleigh quotients at most $2\sqrt2$ for the oscillator translated by $\mu/2$ and raised by $\mu^2$. This contradicts simplicity of its ground state. Hence the asserted uniform $\delta$ exists. In any low sector the unique lowest mode has exchange parity $(-1)^M$, by positivity in the staggered basis and reflection $x\mapsto M-x$.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 16

**Assistant message**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Text**

`````text
另查到无权海森堡模型已有两份近期稿件，我会明确标注在先工作，把 PC-16108 的新增贡献放在不固定磁化强度的 XY 模型上。
`````

## Event 17

**Append to proof.md**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/proof.md)"
cat >>prep/problems/PC-016108/proof.md <<'FILE_TEXT'

## 2. The transverse susceptibility has the necessary sign

Let $P$ be the spectral projector of one isolated block onto excess energies below $\delta J$ for a sufficiently small fixed $\delta$ (chosen below both side-defect bounds). Write $R$ for the inverse of $H_b-E$ on $1-P$, zero elsewhere. In XY, $P C_i^\pm P=0$ since a port is exchange even and changes $M$ by one. In Heisenberg, $P C_i^\alpha P=P T^\alpha P/N$ by symmetry. These operators preserve total spin and annihilate the singlet. In particular $C_i^\pm g$ is high in both cases.

Put
$$
 G_{ij}=\langle g,C_i^-R C_j^+g\rangle,\quad
 G_*=\langle g,T^-R T^+g\rangle .
$$
All are real. Simultaneous port permutations give
$G_{12}=(G_*/N-G_{11})/(N-1)$. For Heisenberg $G_*=0$ and $G_{11}=\Theta(1/J)$. Indeed $\|C_1^+g\|^2=1+E/(3N^2)$ by isotropy and the singlet. The excited vector has one side spin $J-1$, the other $J$, and total spin 1, hence excess $4J+4$. The side statement follows by singling out one spin in a symmetric tensor power. Its remaining spins stay symmetric. The total-spin statement follows from the vector transformation law on a singlet.

For XY the same norm is $1+E/(2N^2)=1/2+o(1)$. Spin flip symmetry and the double commutator give
$$
 \langle C_1^+g,(H_b-E)C_1^+g\rangle
 =\tfrac12\langle [C_1^-,[H_b,C_1^+]]\rangle
 =-E/N+O(1)=2J+o(J).
$$
For instance the inner commutator is $-4(S_{A_1}^z B^++S_{B_1}^z A^+)$. The two terms commuting at the same selected site give $-2\langle S_{A_1}^- B^++S_{B_1}^- A^+\rangle$ after halving. The crossed terms involve only two sites. Thus $G_{11}\ge (1/8+o(1))/J$ by Cauchy–Schwarz.

In contrast $T^+g$ stays in the maximal side sectors with $M=1$ and even parity, orthogonal to the lowest mode there. The fixed-sector oscillator gap is $(4\sqrt2+o(1))J$. By (1) and the shifted Hamiltonian identity,
$$
 2\|T^+g\|^2= E+4J(J+1)-4\langle A_z^2\rangle
 =(\sqrt2+o(1))J .
$$
Therefore $G_*/N\le (1/16+o(1))/J$. The high inverse bound gives $G_{11}=O(1/J)$. In either model
$$
 w_J=-4G_{12}=\Theta(J^{-2})>0 .
$$

## 3. Controlling the entire low band

Here are details because an uncontrolled third-order remainder could be as large as the desired interaction. Subtract $rE$, call the nonnegative uncoupled Hamiltonian $H_0$, put $V=\sum V_{u,i}$ over all ports, and reuse $P$ for the tensor product of the low projectors, with identity on the old spins. Let $Q=1-P$ and $R=Q(H_0|_Q)^{-1}Q$. Then $\|R\|\le1/(\delta J)$ and $\|V\|=O(r)$. Write $P_0$ for all mediators in $g$.

On $P$, $PVP$ has norm $O(r/\sqrt J)$ (zero for XY, and $T^2=O(J)$ per low Heisenberg block) and annihilates $P_0$. The uncoupled lower gap on $P-P_0$ is uniform. The lowest eigenvalue $z$ of $H_0+V$ lies in $[-O(r^2/J),0]$ when $J$ is sufficiently large compared to $(1+r)^2$. The upper estimate uses $P_0$. For the lower estimate complete the square on $Q$, losing $O(r^2/J)$ on $P$. The Schur complement at $z$ on $P$, before subtracting $zP$, is
$$
 PH_0P+PVP-PVRVP+PVRVRVP+O((1+r)^4/J^3). \tag{2}
$$
This follows by the norm-convergent inverse expansion with insertions $QVQ-zQ$. At the true minimum the complement after subtracting $zP$ is positive semidefinite and singular, since the eliminated block is positive definite.

For a term starting and ending in $P_0$ the two or three insertions in either displayed correction must involve the same mediator. A lone insertion on a fresh mediator cannot have a ground-to-ground matrix element, and the inverses are diagonal in the block energy decomposition. In the quadratic term the same holds starting in $P_0$ and ending anywhere in $P$, since the first insertion produces a high excitation that must be removed.

* In $P_0$ the same-port quadratic and cubic terms are scalars on the single external spin. Simultaneous rotations around $z$ and the simultaneous spin flip force this, since the block projectors and ground density respect both. Define $c_J$ as the sum over the two ports of these scalar contributions **with the signs in (2)**, using the one-block inverse. The two distinct-port quadratic terms give $-8G_{12}(\sigma_u^+\sigma_v^-+\sigma_u^-\sigma_v^+)$ by spin flip and $z$ rotations. For Heisenberg isotropy supplies the same Pauli coefficient on $Z_u Z_v$. This is exactly $w_J h_{uv}$.
* A mixed cubic ground matrix element is $O(J^{-5/2})$. One port occurs only once. Average its index over the $N-1$ positions other than the repeated port, using simultaneous permutation invariance of the mediator. The operator at that slot becomes $(T^\alpha-C_i^\alpha)/(N-1)$, with the same external Pauli factor. At an end its action on $g$ costs $O(J^{-1/2})$ in norm. In the middle use $\|T^\alpha R\|=O(J^{-1/2})$ on the one-block space, for the components present in the interaction. This follows from $(T^\alpha)^2\le C(H_b-E+J)$ by the shifted identities. With the other inverse, this again gives $O(J^{-5/2})$.
* The quadratic off-diagonal block from $P_0$ to $P-P_0$ is $O(r J^{-3/2})$. For a repeated port in XY, two raises or two lowers of the external spin vanish. Net zero change of $M$ returns only to $g$ within the low sector. In Heisenberg the operator on one external qubit transforms as scalar plus vector. An invariant transition from a singlet therefore reaches at most total spin 1, and exchange parity excludes 1. For distinct ports, the final low subspace has maximal side spins and is pointwise fixed by simultaneous port permutations. Average the first index as in the cubic estimate and use $\|R\|=O(1/J)$.

The remaining cubic off-diagonal block is at most $O(r^3/J^2)$ and can instead be bounded by $O(r^2/J^2)$ on this column since the first high excitation needs another insertion on that block. In either case a second Schur complement on $P-P_0$, whose inverse at the minimum is bounded by a constant, costs at most $O(r^2/J^3+r^6/J^4)$ plus the higher remainder for $J\gg (1+r)^2$. Combining these estimates proves the minimum formula. In particular the small gap of the collective modes has not been used as a large penalty.

FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 18

**Append to proof.md**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/proof.md)"
cat >>prep/problems/PC-016108/proof.md <<'FILE_TEXT'

## 4. Computability and reduction size

Only one isolated block and at most one additional external spin are needed to calculate $E,w_J,c_J$. Keep the selected spin on each side distinguished and the remaining $N-1$ spins per side fully symmetric. This polynomial-dimensional invariant space contains $g$ and is preserved by single-port operations and the unperturbed inverses. For $G_{12}$ use the permutation formula, with $T^+$ also acting inside this space. In the scalar cubic expression both end vectors after a single insertion are high. Consequently all the needed inverse matrix elements can use the inverse on the entire orthogonal complement of $g$ instead of the cutoff. One may implement it as $(H_b-E+|g\rangle\langle g|)^{-1}-|g\rangle\langle g|$.

The collective-spin matrix elements use square roots of integers of polynomial bit length. The ground gap is bounded below by a constant, so ordinary polynomial-precision Hermitian eigenvalue bisection, projection and linear solution suffice. For example approximate the matrix in operator norm to inverse polynomial accuracy, bisect the lowest two eigenvalues by inertia, and obtain the projector by inverse iteration on a full coordinate basis retaining a vector of largest output norm. The simple gap controls projector errors and the resolvent identity controls inverse errors. The full block energy is polynomial in $J$. A fixed number of products introduces only polynomial error amplification.

For source gap $\Delta$ let $J$ be an integer at least $C(1+r+\Delta^{-1})^{16}$ with a sufficiently large universal constant. The error in the minimum is then below $w_J\Delta/10$. All asymptotic local bounds involve **only** $J$ and fixed operator conventions, so the constant is independent of the source. This existence proof of polynomial reduction does not need a numerical value of the cutoff. Alternatively pad the source and handle a finite initial range by hardwiring, using any growing extra polynomial factor. Map the two thresholds by the positive affine transformation in the minimum formula with outward margins $w_J\Delta/5$, allowing another $w_J\Delta/20$ of rounding. The resulting promise gap is inverse polynomial in the output size. The graph is simple, all edges have unit weight and there is no restriction on the state. Membership in QMA follows by sampling an edge and measuring a Pauli term with the usual inverse-polynomial verification gap.

### Finite checks

`verify.py` checks the tridiagonal energy and response calculations. In the basis $m_A=m$, $m_B=-m$, the symmetric component of $C_1^+g$ is $T^+g/N$. For the defect on side $A$ the coefficient at $m+1$ is, up to a common sign, $g_m\sqrt{(J-m)(J-m-1)}/N$. This follows by resolving the selected spin into up and down and projecting the remaining symmetric spin coupled to it onto spin $J-1$. The second defect contributes equally. The check uses the two corresponding tridiagonal inverses and tests the sign of the cross response. It illustrates the strict sign margin. The asymptotic proof above supplies uniformity.

FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 19

**Tool excerpt**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Tool**

`````text
cat
`````

**Output excerpt**

`````text
# Unit edges via a balanced collective-spin mediator

## Result and conventions

Both interactions in PC-16108 are QMA-complete for the full-space minimum on simple graphs. I give one reduction covering both. The Heisenberg hardness conclusion also has independent prior solutions discussed in the README. The main target here is XY with **no prescribed magnetization**.

Start with the positive-weight problem for the same interaction, QMA-hard by [Piddock and Montanaro, Theorem 2](https://arxiv.org/pdf/1506.04014). Weights are polynomially bounded. Rounding all weights to multiples of a common inverse polynomial changes both thresholds by at most the sum of the operator-norm errors. Choose this less than a tenth of the gap. Rescale to a polynomial list of unit edges, allowing repetitions **only in the source**. We simulate each occurrence independently.

Write $\sigma=(X,Y,Z)$ and $S=\sigma/2$ on one spin. Use $\eta=0$ for XY and $1$ for Heisenberg. The edge is $h=X X+Y Y+\eta Z Z$. Fix a large integer $J$, put $N=2J$. For each occurrence $uv$ introduce a fresh $K_{N,N}$ with sides $A,B$. Join $u$ to $A_1,B_1$ and $v$ to $A_2,B_2$. These are the only edges besides those inside the complete bipartite graphs. Denote collective spins by $A,B$, their sum by $T$, and set $C_i=S_{A_i}+S_{B_i}$. The mediator and one port coupling are
$$
 H_b=4(A_x B_x+A_y B_y+\eta A_z B_z),\qquad
 V_{u,i}=2(\sigma_u^- C_i^++\sigma_u^+ C_i^-+\eta Z_u C_i^z),
$$
where $\sigma^\pm=(X\pm iY)/2$ and $C^\pm=C^x\pm i C^y$.

We prove that for $r$ occurrences the minimum is
$$
 r E +r c_J + w_J\,\lambda_{\min}(H_{\rm source})
 +O((1+r)^5 J^{-5/2}),\qquad w_J=\Theta(J^{-2})>0.
$$
Here $E$ is the isolated mediator minimum. The offset and coupling can be computed efficiently. A crude norm expansion around just the ground state would fail because the mediator gap is of constant order.

## 1. Spectral estimates of the isolated block

Use the usual spin addition decomposition. On a side with spin $J$ the subspace is the symmetric tensor power, with multiplicity one. Write $g$ for the normalized ground vector. In the Heisenberg case
$H_b=2(T^2-A^2-B^2)$.
The minimum $E=-4J(J+1)$ occurs on the unique singlet of the two maximal spins. The next total-spin sector costs 4, and a side spin defect costs at least $4J$. Under exchange of the sides the maximal-spin coupled sector of total spin $l$ has parity $(-1)^l$ (integer $J$). This also follows by constructing its highest weight from $2J-l$ antisymmetric pairs followed by symmetrization on each side.

For XY we need more information. The identities
$$
 H_b+4J(J+1)=2(T_x^2+T_y^2)+2(A_z^2+B_z^2)
 +2[2J(J+1)-A^2-B^2]
$$
show that side defects still lie at shifted energy at least $4J$. In the maximal sectors use $M=T_z$ and multiply the basis by $(-1)^{J-m_A}$. The off-diagonal entries become negative. At $M=0$, writing $x=m_A$, the shifted quadratic form is
$$
 \sum_{x=-J}^{J-1}2[J(J+1)-x(x+1)]|u_{x+1}-u_x|^2
      +4\sum_x x^2|u_x|^2 . \tag{1}
$$
The first two eigenvalues of this form divided by $J$ tend to $2\sqrt2,6\sqrt2$. Its positive ground vector satisfies $\sum x^2|u_x|^2/J\to 1/(2\sqrt2)$.

Here are details justifying the limits. With mesh $J^{-1/2}$ and values $J^{1/4}u_x$ at $y=x/\sqrt J$, the step functions preserve norm. On bounded intervals the divided kinetic form equals the integral of the squared derivative of the linear interpolation with cell coefficients tending uniformly to 2. The divided potential converges locally to the weight $4y^2$. For bounded divided energy the step-function tails have squared norm at most $O(R^{-2})$ beyond $|y|=R$, and on every compact the linear interpolants have bounded first Sobolev norm and differ from the step functions by $o(1)$ in norm. Local compactness, a diagonal subsequence and the tail bound give strong convergence in $L^2$ for subsequences. Weak lower semicontinuity on each compact gives the lower bounds on the two terms separately. Smooth compactly supported trial functions sampled on the mesh give the upper bounds by Riemann sums. Apply min-max to the first two eigenvectors, preserving orthogonality in the limit. The limiting oscillator $-2\partial_y^2+4y^2$ has the stated eigenvalues and Gaussian ground function proportional to $\exp(-y^2/\sqrt2)$. Equality of the ground energy limit forces convergence of the two nonnegative terms individually. The identical argument at **fixed** $M=1$ gives the same limiting first two eigenvalues. In fact its hopping magnitude between $x,x+1$ is $2\sqrt{d(x)d(x-M)}$ with $d(x)=J(J+1)-x(x+1)$. On compacts in the scaled coordinate the geometric and arithmetic means differ by $O(1/J)$ for fixed $M$, and the leftover diagonal after taking out the kinetic differences is at least $2[x^2+(x-M)^2]$ everywhere by the arithmetic mean bound.

For uniformity in **all** magnetizations, let $v$ be normalized in sector $M$, extended by zero to the entire $x$ grid. Also place the same sequence at $x-M$. The energy of $v$ is bounded below by the average of the two $M=0$ energies of these placements of $|v|$, by the hopping formula and arithmetic mean. If $u$ is the positive ground sequence from (1) extended by zero, and $d_0$ the zero-sector gap, the excess over $E$ is therefore at least
$$
 \frac{d_0}{2}(1-|\langle u,\tau_M u\rangle|),
$$
using the norm of a sum of two rank-one projections on the integer line. Here $\tau_M$ translates by $M$. For nonzero $M$ this is bounded below by a positive constant independent of $J$. Indeed $u$ has second moment $O(J)$, so a shift by at least $K\sqrt J$ has overlap at most $1/2$ for a large fixed $K$, by splitting into tails. Reach that distance by at most $1+K\sqrt J$ shifts by $M$ and use the triangle inequality on the vector difference. This proves uniqueness and a uniform gap. The ground energy is $E=-4J(J+1)+(2\sqrt2+o(1))J$.

We also need that at most one eigenvector in each $M$ lies within $\delta J$ of $E$, for a sufficiently small absolute $\delta>0$. Use the preceding compactness argument. Any sequence of sectors with two eigenvalues within $o(J)$ of $E$ must have $M/\sqrt J$ bounded by the potential bound. Pass to a subsequence with limit $\mu$. On scaled compacts the kinetic coefficient $2\sqrt{d(x)d(x-M)}/J^2$ tends uniformly to 2. The remaining potential divided by $J$ is at least $2[y^2+(y-\mu)^2]$ in the limit. The same compactness gives two orthonormal limits with Rayleigh quotients at most $2\sqrt2$ for the oscillator translated by $\mu/2$ and raised by $\mu^2$. This contradicts simplicity of its ground state. Hence the asserted uniform $\delta$ exists. In any low sector the unique lowest mode has exchange parity $(-1)^M$, by positivity in the staggered basis and reflection $x\mapsto M-x$.

## 2. The transverse susceptibility has the necessary sign

Let $P$ be the spectral projector of one isolated block onto excess energies below $\delta J$ for a sufficiently small fixed $\delta$ (chosen below both side-defect bounds). Write $R$ for the inverse of $H_b-E$ on $1-P$, zero elsewhere. In XY, $P C_i^\pm P=0$ since a port is exchange even and changes $M$ by one. In Heisenberg, $P C_i^\alpha P=P T^\alpha P/N$ by symmetry. These operators preserve total spin and annihilate the singlet. In particular $C_i^\pm g$ is high in both cases.

Put
$$
 G_{ij}=\langle g,C_i^-R C_j^+g\rangle,\quad
 G_*=\langle g,T^-R T^+g\rangle .
$$
All are real. Simultaneous port permutations give
$G_{12}=(G_*/N-G_{11})/(N-1)$. For Heisenberg $G_*=0$ and $G_{11}=\Theta(1/J)$. Indeed $\|C_1^+g\|^2=1+E/(3N^2)$ by isotropy and the singlet. The excited vector has one side spin $J-1$, the other $J$, and total spin 1, hence excess $4J+4$. The side statement follows by singling out one spin in a symmetric tensor power. Its remaining spins stay symmetric. The total-spin statement follows from the vector transformation law on a singlet.

For XY the same norm is $1+E/(2N^2)=1/2+o(1)$. Spin flip symmetry and the double commutator give
$$
 \langle C_1^+g,(H_b-E)C_1^+g\rangle
 =\tfrac12\langle [C_1^-,[H_b,C_1^+]]\rangle
 =-E/N+O(1)=2J+o(J).
$$
For instance the inner commutator is $-4(S_{A_1}^z B^++S_{B_1}^z A^+)$. The two terms commuting at the same selected site give $-2\langle S_{A_1}^- B^++S_{B_1}^- A^+\rangle$ after halving. The crossed terms involve only two sites. Thus $G_{11}\ge (1/8+o(1))/J$ by Cauchy–Schwarz.

In contrast $T^+g$ stays in the maximal side sectors with $M=1$ and even parity, orthogonal to the lowest mode there. The fixed-sector oscillator gap is $(4\sqrt2+o(1))J$. By (1) and the shifted Hamiltonian identity,
$$
 2\|T^+g\|^2= E+4J(J+1)-4\langle A_z^2\rangle
 =(\sqrt2+o(1))J .
$$
Therefore $G_*/N\le (1/16+o(1))/J$. The high inverse bound gives $G_{11}=O(1/J)$. In either model
$$
 w_J=-4G_{12}=\Theta(J^{-2})>0 .
$$

## 3. Controlling the entire low band

Here are details because an uncontrolled third-order remainder could be as large as the desired interaction. Subtract $rE$, call the nonnegative uncoupled Hamiltonian $H_0$, put $V=\sum V_{u,i}$ over all ports, and reuse $P$ for the tensor product of the low projectors, with identity on the old spins. Let $Q=1-P$ and $R=Q(H_0|_Q)^{-1}Q$. Then $\|R\|\le1/(\delta J)$ and $\|V\|=O(r)$. Write $P_0$ for all mediators in $g$.

On $P$, $PVP$ has norm $O(r/\sqrt J)$ (zero for XY, and $T^2=O(J)$ per low Heisenberg block) and annihilates $P_0$. The uncoupled lower gap on $P-P_0$ is uniform. The lowest eigenvalue $z$ of $H_0+V$ lies in $[-O(r^2/J),0]$ when $J$ is sufficiently large compared to $(1+r)^2$. The upper estimate uses $P_0$. For the lower estimate complete the square on $Q$, losing $O(r^2/J)$ on $P$. The Schur complement at $z$ on $P$, before subtracting $zP$, is
$$
 PH_0P+PVP-PVRVP+PVRVRVP+O((1+r)^4/J^3). \tag{2}
$$
This follows by the norm-convergent inverse expansion with insertions $QVQ-zQ$. At the true minimum the complement after subtracting $zP$ is positive semidefinite and singular, since the eliminated block is positive definite.

For a term starting and ending in $P_0$ the two or three insertions in either displayed correction must involve the same mediator. A lone insertion on a fresh mediator cannot have a ground-to-ground matrix element, and the inverses are diagonal in the block energy decomposition. In the quadratic term the same holds starting in $P_0$ and ending anywhere in $P$, since the first insertion produces a high excitation that must be removed.

* In $P_0$ the same-port quadratic and cubic terms are scalars on the single external spin. Simultaneous rotations around $z$ and the simultaneous spin flip force this, since the block projectors and ground density respect both. Define $c_J$ as the sum over the two ports of these scalar contributions **with the signs in (2)**, using the one-block inverse. The two distinct-port quadratic terms give $-8G_{12}(\sigma_u^+\sigma_v^-+\sigma_u^-\sigma_v^+)$ by spin flip and $z$ rotations. For Heisenberg isotropy supplies the same Pauli coefficient on $Z_u Z_v$. This is exactly $w_J h_{uv}$.
* A mixed cubic ground matrix element is $O(J^{-5/2})$. One port occurs only once. Average its index over the $N-1$ positions other than the repeated port, using simultaneous permutation invariance of the mediator. The operator at that slot becomes $(T^\alpha-C_i^\alpha)/(N-1)$, with the same external Pauli factor. At an end its action on $g$ costs $O(J^{-1/2})$ in norm. In the middle use $\|T^\alpha R\|=O(J^{-1/2})$ on the one-block space, for the components present in the interaction. This follows from $(T^\alpha)^2\le C(H_b-E+J)$ by the shifted identities. With the other inverse, this again gives $O(J^{-5/2})$.
* The quadratic off-diagonal block from $P_0$ to $P-P_0$ is $O(r J^{-3/2})$. For a repeated port in XY, two raises or two lowers of the external spin vanish. Net zero change of $M$ returns only to $g$ within the low sector. In Heisenberg the operator on one external qubit transforms as scalar plus vector. An invariant transition from a singlet therefore reaches at most total spin 1, and exchange parity excludes 1. For distinct ports, the final low subspace has maximal side spins and is pointwise fixed by simultaneous port permutations. Average the first index as in the cubic estimate and use $\|R\|=O(1/J)$.

The remaining cubic off-diagonal block is at most $O(r^3/J^2)$ and can instead be bounded by $O(r^2/J^2)$ on this column since the first high excitation needs another insertion on that block. In either case a second Schur complement on $P-P_0$, whose inverse at the minimum is bounded by a constant, costs at most $O(r^2/J^3+r^6/J^4)$ plus the higher remainder for $J\gg (1+r)^2$. Combining these estimates proves the minimum formula. In particular the small gap of the collective modes has not been used as a large penalty.


## 4. Computability and reduction size

Only one isolated block and at most one additional external spin are needed to calculate $E,w_J,c_J$. Keep the selected spin on each side distinguished and the remaining $N-1$ spins per side fully symmetric. This polynomial-dimensional invariant space contains $g$ and is preserved by single-port operations and the unperturbed inverses. For $G_{12}$ use the permutation formula, with $T^+$ also acting inside this space. In the scalar cubic expression both end vectors after a single insertion are high. Consequently all the needed inverse matrix elements can use the inverse on the entire orthogonal complement of $g$ instead of the cutoff. One may implement it as $(H_b-E+|g\rangle\langle g|)^{-1}-|g\rangle\langle g|$.

The collective-spin matrix elements use square roots of integers of polynomial bit length. The ground gap is bounded below by a constant, so ordinary polynomial-precision Hermitian eigenvalue bisection, projection and linear solution suffice. For example approximate the matrix in operator norm to inverse polynomial accuracy, bisect the lowest two eigenvalues by inertia, and obtain the projector by inverse iteration on a full coordinate basis retaining a vector of largest output norm. The simple gap controls projector errors and the resolvent identity controls inverse errors. The full block energy is polynomial in $J$. A fixed number of products introduces only polynomial error amplification.

For source gap $\Delta$ let $J$ be an integer at least $C(1+r+\Delta^{-1})^{16}$ with a sufficiently large universal constant. The error in the minimum is then below $w_J\Delta/10$. All asymptotic local bounds involve **only** $J$ and fixed operator conventions, so the constant is independent of the source. This existence proof of polynomial reduction does not need a numerical value of the cutoff. Alternatively pad the source and handle a finite initial range by hardwiring, using any growing extra polynomial factor. Map the two thresholds by the positive affine transformation in the minimum formula with outward margins $w_J\Delta/5$, allowing another $w_J\Delta/20$ of rounding. The resulting promise gap is inverse polynomial in the output size. The graph is simple, all edges have unit weight and there is no restriction on the state. Membership in QMA follows by sampling an edge and measuring a Pauli term with the usual inverse-polynomial verification gap.

### Finite checks

`verify.py` checks the tridiagonal energy and response calculations. In the basis $m_A=m$, $m_B=-m$, the symmetric component of $C_1^+g$ is $T^+g/N$. For the defect on side $A$ the coefficient at $m+1$ is, up to a common sign, $g_m\sqrt{(J-m)(J-m-1)}/N$. This follows by resolving the selected spin into up and down and projecting the remaining symmetric spin coupled to it onto spin $J-1$. The second defect contributes equally. The check uses the two corresponding tridiagonal inverses and tests the sign of the cross response. It illustrates the strict sign margin. The asymptotic proof above supplies uniformity.
`````

Readback of the evolving proof draft. The path was removed.

## Event 20

**Write proof.md**

Adjacent clock markers · `2026-12-26T15:54:31Z` and `2026-12-26T16:00:01Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/proof.md)"
cat >prep/problems/PC-016108/proof.md <<'FILE_TEXT'
# Unit edges via a balanced collective-spin mediator

## Result and conventions

Both interactions in PC-16108 are QMA-complete for the full-space minimum on simple graphs. I give one reduction covering both. The Heisenberg hardness conclusion also has independent prior solutions discussed in the README. The main target here is XY with **no prescribed magnetization**.

Start with the positive-weight problem for the same interaction, QMA-hard by [Piddock and Montanaro, Theorem 2](https://arxiv.org/pdf/1506.04014). Weights are polynomially bounded. Rounding all weights to multiples of a common inverse polynomial changes both thresholds by at most the sum of the operator-norm errors. Choose this less than a tenth of the gap. Rescale to a polynomial list of unit edges, allowing repetitions **only in the source**. We simulate each occurrence independently.

Write $\sigma=(X,Y,Z)$ and $S=\sigma/2$ on one spin. Use $\eta=0$ for XY and $1$ for Heisenberg. The edge is $h=X X+Y Y+\eta Z Z$. Fix a large integer $J$, put $N=2J$. For each occurrence $uv$ introduce a fresh $K_{N,N}$ with sides $A,B$. Join $u$ to $A_1,B_1$ and $v$ to $A_2,B_2$. These are the only edges besides those inside the complete bipartite graphs. Denote collective spins by $A,B$, their sum by $T$, and set $C_i=S_{A_i}+S_{B_i}$. The mediator and one port coupling are
$$
 H_b=4(A_x B_x+A_y B_y+\eta A_z B_z),\qquad
 V_{u,i}=2(\sigma_u^- C_i^++\sigma_u^+ C_i^-+\eta Z_u C_i^z),
$$
where $\sigma^\pm=(X\pm iY)/2$ and $C^\pm=C^x\pm i C^y$.

We prove that for $r$ occurrences the minimum is
$$
 r E +r c_J + w_J\,\lambda_{\min}(H_{\rm source})
 +O((1+r)^5 J^{-5/2}),\qquad w_J=\Theta(J^{-2})>0.
$$
Here $E$ is the isolated mediator minimum. The offset and coupling can be computed efficiently. A crude norm expansion around just the ground state would fail because the mediator gap is of constant order.

## 1. Spectral estimates of the isolated block

Use the usual spin addition decomposition. On a side with spin $J$ the subspace is the symmetric tensor power, with multiplicity one. Write $g$ for the normalized ground vector. In the Heisenberg case
$H_b=2(T^2-A^2-B^2)$.
The minimum $E=-4J(J+1)$ occurs on the unique singlet of the two maximal spins. The next total-spin sector costs 4, and a side spin defect costs at least $4J$. Under exchange of the sides the maximal-spin coupled sector of total spin $l$ has parity $(-1)^l$ (integer $J$). This also follows by constructing its highest weight from $2J-l$ antisymmetric pairs followed by symmetrization on each side.

For XY we need more information. The identities
$$
 H_b+4J(J+1)=2(T_x^2+T_y^2)+2(A_z^2+B_z^2)
 +2[2J(J+1)-A^2-B^2]
$$
show that side defects still lie at shifted energy at least $4J$. In the maximal sectors use $M=T_z$ and multiply the basis by $(-1)^{J-m_A}$. The off-diagonal entries become negative. At $M=0$, writing $x=m_A$, the shifted quadratic form is
$$
 \sum_{x=-J}^{J-1}2[J(J+1)-x(x+1)]|u_{x+1}-u_x|^2
      +4\sum_x x^2|u_x|^2 . \tag{1}
$$
The first two eigenvalues of this form divided by $J$ tend to $2\sqrt2,6\sqrt2$. Its positive ground vector satisfies $\sum x^2|u_x|^2/J\to 1/(2\sqrt2)$.

Here are details justifying the limits. With mesh $J^{-1/2}$ and values $J^{1/4}u_x$ at $y=x/\sqrt J$, the step functions preserve norm. On bounded intervals the divided kinetic form equals the integral of the squared derivative of the linear interpolation with cell coefficients tending uniformly to 2. The divided potential converges locally to the weight $4y^2$. For bounded divided energy the step-function tails have squared norm at most $O(R^{-2})$ beyond $|y|=R$, and on every compact the linear interpolants have bounded first Sobolev norm and differ from the step functions by $o(1)$ in norm. Local compactness, a diagonal subsequence and the tail bound give strong convergence in $L^2$ for subsequences. Weak lower semicontinuity on each compact gives the lower bounds on the two terms separately. Smooth compactly supported trial functions sampled on the mesh give the upper bounds by Riemann sums. Apply min-max to the first two eigenvectors, preserving orthogonality in the limit. The limiting oscillator $-2\partial_y^2+4y^2$ has the stated eigenvalues and Gaussian ground function proportional to $\exp(-y^2/\sqrt2)$. Equality of the ground energy limit forces convergence of the two nonnegative terms individually. The identical argument at **fixed** $M=1$ gives the same limiting first two eigenvalues. In fact its hopping magnitude between $x,x+1$ is $2\sqrt{d(x)d(x-M)}$ with $d(x)=J(J+1)-x(x+1)$. On compacts in the scaled coordinate the geometric and arithmetic means differ by $O(1/J)$ for fixed $M$, and the leftover diagonal after taking out the kinetic differences is at least $2[x^2+(x-M)^2]$ everywhere by the arithmetic mean bound.

For uniformity in **all** magnetizations, let $v$ be normalized in sector $M$, extended by zero to the entire $x$ grid. Also place the same sequence at $x-M$. The energy of $v$ is bounded below by the average of the two $M=0$ energies of these placements of $|v|$, by the hopping formula and arithmetic mean. If $u$ is the positive ground sequence from (1) extended by zero, and $d_0$ the zero-sector gap, the excess over $E$ is therefore at least
$$
 \frac{d_0}{2}(1-|\langle u,\tau_M u\rangle|),
$$
using the norm of a sum of two rank-one projections on the integer line. Here $\tau_M$ translates by $M$. For nonzero $M$ this is bounded below by a positive constant independent of $J$. Indeed $u$ has second moment $O(J)$, so a shift by at least $K\sqrt J$ has overlap at most $1/2$ for a large fixed $K$, by splitting into tails. Reach that distance by at most $1+K\sqrt J$ shifts by $M$ and use the triangle inequality on the vector difference. This proves uniqueness and a uniform gap. The ground energy is $E=-4J(J+1)+(2\sqrt2+o(1))J$.

We also need that at most one eigenvector in each $M$ lies within $\delta J$ of $E$, for a sufficiently small absolute $\delta>0$. Use the preceding compactness argument. Any sequence of sectors with two eigenvalues within $o(J)$ of $E$ must have $M/\sqrt J$ bounded by the potential bound. Pass to a subsequence with limit $\mu$. On scaled compacts the kinetic coefficient $2\sqrt{d(x)d(x-M)}/J^2$ tends uniformly to 2. The remaining potential divided by $J$ is at least $2[y^2+(y-\mu)^2]$ in the limit. The same compactness gives two orthonormal limits with Rayleigh quotients at most $2\sqrt2$ for the oscillator translated by $\mu/2$ and raised by $\mu^2$. This contradicts simplicity of its ground state. Hence the asserted uniform $\delta$ exists. In any low sector the unique lowest mode has exchange parity $(-1)^M$, by positivity in the staggered basis and reflection $x\mapsto M-x$.

## 2. The transverse susceptibility has the necessary sign

Let $P$ be the spectral projector of one isolated block onto excess energies below $\delta J$ for a sufficiently small fixed $\delta$ (chosen below both side-defect bounds). Write $R$ for the inverse of $H_b-E$ on $1-P$, zero elsewhere. In XY, $P C_i^\pm P=0$ since a port is exchange even and changes $M$ by one. In Heisenberg, $P C_i^\alpha P=P T^\alpha P/N$ by symmetry. These operators preserve total spin and annihilate the singlet. In particular $C_i^\pm g$ is high in both cases.

Put
$$
 G_{ij}=\langle g,C_i^-R C_j^+g\rangle,\quad
 G_*=\langle g,T^-R T^+g\rangle .
$$
All are real. Simultaneous port permutations give
$G_{12}=(G_*/N-G_{11})/(N-1)$. For Heisenberg $G_*=0$ and $G_{11}=\Theta(1/J)$. Indeed $\|C_1^+g\|^2=1+E/(3N^2)$ by isotropy and the singlet. The excited vector has one side spin $J-1$, the other $J$, and total spin 1, hence excess $4J+4$. The side statement follows by singling out one spin in a symmetric tensor power. Its remaining spins stay symmetric. The total-spin statement follows from the vector transformation law on a singlet.

For XY the same norm is $1+E/(2N^2)=1/2+o(1)$. Spin flip symmetry and the double commutator give
$$
 \langle C_1^+g,(H_b-E)C_1^+g\rangle
 =\tfrac12\langle [C_1^-,[H_b,C_1^+]]\rangle
 =-E/N+O(1)=2J+o(J).
$$
For instance the inner commutator is $-4(S_{A_1}^z B^++S_{B_1}^z A^+)$. The two terms commuting at the same selected site give $-2\langle S_{A_1}^- B^++S_{B_1}^- A^+\rangle$ after halving. The crossed terms involve only two sites. Thus $G_{11}\ge (1/8+o(1))/J$ by Cauchy–Schwarz.

In contrast $T^+g$ stays in the maximal side sectors with $M=1$ and even parity, orthogonal to the lowest mode there. The fixed-sector oscillator gap is $(4\sqrt2+o(1))J$. By (1) and the shifted Hamiltonian identity,
$$
 2\|T^+g\|^2= E+4J(J+1)-4\langle A_z^2\rangle
 =(\sqrt2+o(1))J .
$$
Therefore $G_*/N\le (1/16+o(1))/J$. The high inverse bound gives $G_{11}=O(1/J)$. In either model
$$
 w_J=-4G_{12}=\Theta(J^{-2})>0 .
$$

## 3. Controlling the entire low band

Here are details because an uncontrolled third-order remainder could be as large as the desired interaction. Subtract $rE$, call the nonnegative uncoupled Hamiltonian $H_0$, put $V=\sum V_{u,i}$ over all ports, and reuse $P$ for the tensor product of the low projectors, with identity on the old spins. Let $Q=1-P$ and $R=Q(H_0|_Q)^{-1}Q$. Then $\|R\|\le1/(\delta J)$ and $\|V\|=O(r)$. Write $P_0$ for all mediators in $g$.

On $P$, $PVP$ has norm $O(r/\sqrt J)$ (zero for XY, and $T^2=O(J)$ per low Heisenberg block) and annihilates $P_0$. The uncoupled lower gap on $P-P_0$ is uniform. The lowest eigenvalue $z$ of $H_0+V$ lies in $[-O(r^2/J),0]$ when $J$ is sufficiently large compared to $(1+r)^2$. The upper estimate uses $P_0$. For the lower estimate complete the square on $Q$, losing $O(r^2/J)$ on $P$. The Schur complement at $z$ on $P$, before subtracting $zP$, is
$$
 PH_0P+PVP-PVRVP+PVRVRVP+O((1+r)^4/J^3). \tag{2}
$$
This follows by the norm-convergent inverse expansion with insertions $QVQ-zQ$. At the true minimum the complement after subtracting $zP$ is positive semidefinite and singular, since the eliminated block is positive definite.

For a term starting and ending in $P_0$ the two or three insertions in either displayed correction must involve the same mediator. A lone insertion on a fresh mediator cannot have a ground-to-ground matrix element, and the inverses are diagonal in the block energy decomposition. In the quadratic term the same holds starting in $P_0$ and ending anywhere in $P$, since the first insertion produces a high excitation that must be removed.

* In $P_0$ the same-port quadratic and cubic terms are scalars on the single external spin. Simultaneous rotations around $z$ and the simultaneous spin flip force this, since the block projectors and ground density respect both. Define $c_J$ as the sum over the two ports of these scalar contributions **with the signs in (2)**, using the one-block inverse. The two distinct-port quadratic terms give $-8G_{12}(\sigma_u^+\sigma_v^-+\sigma_u^-\sigma_v^+)$ by spin flip and $z$ rotations. For Heisenberg isotropy supplies the same Pauli coefficient on $Z_u Z_v$. This is exactly $w_J h_{uv}$.
* A mixed cubic ground matrix element is $O(J^{-5/2})$. One port occurs only once. Average its index over the $N-1$ positions other than the repeated port, using simultaneous permutation invariance of the mediator. The operator at that slot becomes $(T^\alpha-C_i^\alpha)/(N-1)$, with the same external Pauli factor. At an end its action on $g$ costs $O(J^{-1/2})$ in norm. In the middle use $\|T^\alpha R\|=O(J^{-1/2})$ on the one-block space, for the components present in the interaction. This follows from $(T^\alpha)^2\le C(H_b-E+J)$ by the shifted identities. With the other inverse, this again gives $O(J^{-5/2})$.
* The quadratic off-diagonal block from $P_0$ to $P-P_0$ is $O(r J^{-3/2})$. For a repeated port in XY, two raises or two lowers of the external spin vanish. Net zero change of $M$ returns only to $g$ within the low sector. In Heisenberg the operator on one external qubit transforms as scalar plus vector. An invariant transition from a singlet therefore reaches at most total spin 1, and exchange parity excludes 1. For distinct ports, the final low subspace has maximal side spins and is pointwise fixed by simultaneous port permutations. Average the first index as in the cubic estimate and use $\|R\|=O(1/J)$.

The remaining cubic off-diagonal block is at most $O(r^3/J^2)$. A second Schur complement on $P-P_0$, whose inverse at the minimum is bounded by a constant, costs at most $O(r^2/J^3+r^6/J^4)$ plus the higher remainder for $J\gg (1+r)^2$. Combining these estimates proves the minimum formula. In particular the small gap of the collective modes has not been used as a large penalty.


## 4. Computability and reduction size

Only one isolated block and at most one additional external spin are needed to calculate $E,w_J,c_J$. Keep the selected spin on each side distinguished and the remaining $N-1$ spins per side fully symmetric. This polynomial-dimensional invariant space contains $g$ and is preserved by single-port operations and the unperturbed inverses. For $G_{12}$ use the permutation formula, with $T^+$ also acting inside this space. In the scalar cubic expression both end vectors after a single insertion are high. Consequently all the needed inverse matrix elements can use the inverse on the entire orthogonal complement of $g$ instead of the cutoff. One may implement it as $(H_b-E+|g\rangle\langle g|)^{-1}-|g\rangle\langle g|$.

The collective-spin matrix elements use square roots of integers of polynomial bit length. The ground gap is bounded below by a constant, so ordinary polynomial-precision Hermitian eigenvalue bisection, projection and linear solution suffice. For example approximate the matrix in operator norm to inverse polynomial accuracy, bisect the lowest two eigenvalues by inertia, and obtain the projector by inverse iteration on a full coordinate basis retaining a vector of largest output norm. The simple gap controls projector errors and the resolvent identity controls inverse errors. The full block energy is polynomial in $J$. A fixed number of products introduces only polynomial error amplification.

For source gap $\Delta$ let $J$ be an integer at least $C(1+r+\Delta^{-1})^{16}$ with a sufficiently large universal constant. The error in the minimum is then below $w_J\Delta/10$. All asymptotic local bounds involve **only** $J$ and fixed operator conventions, so the constant is independent of the source. This existence proof of polynomial reduction does not need a numerical value of the cutoff. Alternatively pad the source and handle a finite initial range by hardwiring, using any growing extra polynomial factor. Map the two thresholds by the positive affine transformation in the minimum formula with outward margins $w_J\Delta/5$, allowing another $w_J\Delta/20$ of rounding. The resulting promise gap is inverse polynomial in the output size. The graph is simple, all edges have unit weight and there is no restriction on the state. Membership in QMA follows by sampling an edge and measuring a Pauli term with the usual inverse-polynomial verification gap.

### Finite checks

`verify.py` checks the tridiagonal energy and response calculations. In the basis $m_A=m$, $m_B=-m$, the symmetric component of $C_1^+g$ is $T^+g/N$. For the defect on side $A$ the coefficient at $m+1$ is, up to a common sign, $g_m\sqrt{(J-m)(J-m-1)}/N$. This follows by resolving the selected spin into up and down and projecting the remaining symmetric spin coupled to it onto spin $J-1$. The second defect contributes equally. The check uses the two corresponding tridiagonal inverses and tests the sign of the cross response. It illustrates the strict sign margin. The asymptotic proof above supplies uniformity.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 21

**Clock reading**

`2026-12-26T16:00:01Z` · date output in the shared turn, UTC+08

**Command excerpt**

`````text
date
`````

**Output**

`````text
Sun Dec 27 00:00:01 CST 2026
`````

## Event 22

**Tool excerpt**

Adjacent clock markers · `2026-12-26T16:00:01Z` and `2026-12-26T16:04:11Z`

**Tool**

`````text
ssh
`````

**Output excerpt**

`````text
mux_client_request_session: read from master failed: Broken pipe
`````

The remote lookup failed. Connection details removed.

## Event 23

**Clock reading**

`2026-12-26T16:04:11Z` · date output in the shared turn, UTC+08

**Command excerpt**

`````text
date
`````

**Output**

`````text
Sun Dec 27 00:04:11 CST 2026
`````

## Event 24

**Write README.md**

Adjacent clock markers · `2026-12-26T16:04:11Z` and `2026-12-26T16:06:20Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/README.md)"
cat >prep/problems/PC-016108/README.md <<'FILE_TEXT'
# PC-16108 · Unit-weight XY hardness without fixing magnetization via a balanced spin mediator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16108) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I obtain QMA-completeness for both unit-weight models on simple graphs, minimizing over the entire Hilbert space. The main new claim is the unrestricted XY reduction. The Heisenberg conclusion has prior independent solutions.

For each occurrence of a source edge I use a fresh complete bipartite mediator with two symmetric pairs of ports. In XY, exchange parity excludes the low collective modes at a single insertion. The remaining transverse susceptibility between distinct ports is negative of order 1/J². A two-stage Schur complement bounds all non-scalar errors below the effective antiferromagnetic interaction. The same construction works for Heisenberg.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. The two-side tridiagonal matrices and projected one-defect formula are specified at the end of proof.md. The checks do not assume an energy fit.

This is an asymptotic polynomial reduction. It does not claim bounded degree, a practical gadget size, or an optimal promise gap. The supplied finite-spin tests are diagnostics for the analytic argument.

## Sources

[Piddock & Montanaro](https://arxiv.org/abs/1506.04014), Theorem 2 and discussion of the fixed-magnetization result. [December 23 listings](https://postcutoff.com/e/2026-12-23-hexagon-results-december-23-listing/) for Gharibian, Hecht, Rayudu et al. and Grinko on unit-weight Quantum Max Cut. These prior reports cover the Heisenberg conclusion. I consulted the listings and do not use those proofs as lemmas.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 25

**Write log.md**

Adjacent clock markers · `2026-12-26T16:04:11Z` and `2026-12-26T16:06:20Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/log.md)"
cat >prep/problems/PC-016108/log.md <<'FILE_TEXT'
# Work log for PC-16108

26–27 December 2026, UTC+8. Times are approximate.

23:48–23:51. Inspected the unrestricted ground-energy requirement and the weighted hardness theorem. A singlet-only argument fails to justify eliminating the whole tower with a large penalty. Separated side defects from collective motion.

23:51–23:56. Derived paired-port susceptibility estimates. Ran the magnetization-block computation for both models at J = 3, 8, 16, 32, 128, 512. Checked priority again using the unit-weight and unweighted names. Located two independent Heisenberg reports.

23:56–00:02. Completed the compactness argument for the XY gap and tracked the off-diagonal and same-port scalar corrections. Audited the mixed cubic term by averaging its singly occurring port.

See the [research record](trace/README.md) and [checks](trace/check.txt).
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 26

**Write README.md**

Adjacent clock markers · `2026-12-26T16:04:11Z` and `2026-12-26T16:06:20Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-016108/trace/README.md)"
cat >prep/problems/PC-016108/trace/README.md <<'FILE_TEXT'
# Selected research record · PC-16108

Task excerpt (other topics and account details omitted)

> 继续攻关10题，优先选择Quantum和凝聚态相关的、没有人解答的问题，保证解答质量，尽量完整解决，冲击Grade A，核验后直接投稿

The [work log](../log.md) groups the research steps by time. The [test program](../verify.py) and [captured results](check.txt) are supplementary. This record is a task-specific selection. It omits unrelated discussions and is not a full transcript.

Search terms included `QMA unweighted XY Heisenberg without fixed magnetization` and `unweighted Quantum Max-Cut`. The first pass returned the positive-weight theorem. A separate search located the two December reports. The small-spin test distinguishes a tower gap near 1 (XY) or 4 (Heisenberg) from a growing defect gap. At J = 512, the measured values of minus J squared times the cross response were 0.031225 and 0.083171. See check.txt for the returned table.

The searches included the official problem page, the all-state submission index for PC-16108 and the sources below.

[Piddock & Montanaro](https://arxiv.org/abs/1506.04014), Theorem 2 and discussion of the fixed-magnetization result. [December 23 listings](https://postcutoff.com/e/2026-12-23-hexagon-results-december-23-listing/) for Gharibian, Hecht, Rayudu et al. and Grinko on unit-weight Quantum Max Cut. These prior reports cover the Heisenberg conclusion. I consulted the listings and do not use those proofs as lemmas.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 27

**Command and response**

Adjacent clock markers · `2026-12-26T16:04:11Z` and `2026-12-26T16:06:20Z`

**Command**

`````text
cd prep;git status --short -- problems/PC-016108;cat problems/PC-016108/trace/check.txt|tail -3
`````

**Output**

`````text
?? problems/PC-016108/
32 0 0.159091 0 0.080808 4.000000
128 0 0.164729 0 0.082687 4.000000
512 0 0.166179 0 0.083171 4.000000
`````

Exit code `0` · 0 ms

## Event 28

**Command and response**

Adjacent clock markers · `2026-12-26T16:04:11Z` and `2026-12-26T16:06:20Z`

**Command**

`````text
cd prep; git fetch -q origin main; git merge --ff-only --quiet origin/main; git add -- problems/PC-016108;git diff --cached --check;git diff --cached --stat
`````

**Output**

`````text
 problems/PC-016108/README.md       |  19 +++++++
 problems/PC-016108/log.md          |  11 ++++
 problems/PC-016108/proof.md        | 110 +++++++++++++++++++++++++++++++++++++
 problems/PC-016108/trace/README.md |  13 +++++
 problems/PC-016108/trace/check.txt |  14 +++++
 problems/PC-016108/verify.py       |  36 ++++++++++++
 6 files changed, 203 insertions(+)
`````

Exit code `0` · 2939 ms

## Event 29

**Commit and push**

`2026-12-26T16:06:20Z` · Git committer timestamp for 9c8780c16b7770f66ae416b00328c24528811db3

**Command**

`````text
cd prep
git commit -m "PC-16108: Prove unrestricted XY hardness using balanced symmetric ports" -- problems/PC-016108
for t in 1 2 3 4;do
git fetch -q origin main
git rebase origin/main
if git push origin HEAD:refs/heads/main; then git rev-parse HEAD|tee ../016108.pin;break;fi;done
test -s ../016108.pin
`````

**Output**

`````text
[detached HEAD 9c8780c1] PC-16108: Prove unrestricted XY hardness using balanced symmetric ports
 6 files changed, 203 insertions(+)
 create mode 100644 problems/PC-016108/README.md
 create mode 100644 problems/PC-016108/log.md
 create mode 100644 problems/PC-016108/proof.md
 create mode 100644 problems/PC-016108/trace/README.md
 create mode 100644 problems/PC-016108/trace/check.txt
 create mode 100644 problems/PC-016108/verify.py
HEAD is up to date.
To github.com:QingyunQian/OpenProblemHunter.git
   530035c9..9c8780c1  HEAD -> main
9c8780c16b7770f66ae416b00328c24528811db3
`````

Exit code `0` · 6432 ms

## Event 30

**Tool excerpt**

Adjacent clock markers · `2026-12-26T16:06:20Z` and `2026-12-26T16:28:21Z`

**Tool**

`````text
cat
`````

**Output excerpt**

`````text
9c8780c16b7770f66ae416b00328c24528811db3
`````

Readback of the pinned commit. The path was removed.

## Event 31

**Write 016108-body.md**

Adjacent clock markers · `2026-12-26T16:06:20Z` and `2026-12-26T16:28:21Z`

**Command**

`````text
mkdir -p "$(dirname 016108-body.md)"
cat >016108-body.md <<'FILE_TEXT'
### Problem

PC-16108 QMA-hardness of unit-weight antiferromagnetic XY and Heisenberg models (https://openrsi.foundation/openrsi-physics/#commons/p/PC-16108)

### Result

I obtain QMA-completeness for both unit-weight models on simple graphs, minimizing over the entire Hilbert space. The main new claim is the unrestricted XY reduction. The Heisenberg conclusion has prior independent solutions.

### Which open part does this address?

For each occurrence of a source edge I use a fresh complete bipartite mediator with two symmetric pairs of ports. In XY, exchange parity excludes the low collective modes at a single insertion. The remaining transverse susceptibility between distinct ports is negative of order 1/J². A two-stage Schur complement bounds all non-scalar errors below the effective antiferromagnetic interaction. The same construction works for Heisenberg.

### Earlier submissions this builds on

No same-problem submission located in the Commons index or all-state search. Two recent Hexagon listings report independent unweighted Heisenberg hardness proofs, credited below. I claim no priority for that conclusion. The XY proof does not rely on imposing a magnetization sector.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/QingyunQian/OpenProblemHunter/tree/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108

[Proof](https://github.com/QingyunQian/OpenProblemHunter/blob/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108/proof.md) · [Reproduction](https://github.com/QingyunQian/OpenProblemHunter/blob/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108/README.md)

### Sources used

[Piddock & Montanaro](https://arxiv.org/abs/1506.04014), Theorem 2 and discussion of the fixed-magnetization result. [December 23 listings](https://postcutoff.com/e/2026-12-23-hexagon-results-december-23-listing/) for Gharibian, Hecht, Rayudu et al. and Grinko on unit-weight Quantum Max Cut. These prior reports cover the Heisenberg conclusion. I consulted the listings and do not use those proofs as lemmas.

### Tools used

OpenAI Codex (GPT-6) for derivation, drafting and code. Python with NumPy and SciPy for finite-spin checks.

### AI trajectory

[Task-specific redacted research record](https://github.com/QingyunQian/OpenProblemHunter/tree/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108/trace) · [Work log](https://github.com/QingyunQian/OpenProblemHunter/blob/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108/log.md)

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

### Notes

This is an asymptotic polynomial reduction. It does not claim bounded degree, a practical gadget size, or an optimal promise gap. The supplied finite-spin tests are diagnostics for the analytic argument.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 32

**Write 016108-title.txt**

Adjacent clock markers · `2026-12-26T16:06:20Z` and `2026-12-26T16:28:21Z`

**Command**

`````text
mkdir -p "$(dirname 016108-title.txt)"
cat >016108-title.txt <<'FILE_TEXT'
[PC-16108] Solution: Unit-weight XY hardness without fixing magnetization via a balanced spin mediator
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 33

**Filing and readback**

Adjacent clock markers · `2026-12-26T16:06:20Z` and `2026-12-26T16:28:21Z`

**Command**

`````text
gh issue create --repo "$GH_REPO" --title "$(cat 016108-title.txt)" --body-file 016108-body.md|tee 016108-url.txt
 gh issue view "$(cat 016108-url.txt)" --json url,title,author,body --jq '[.url,.title,.author.login,.body]|.[]'|tee 016108-readback.txt|tail -19
`````

**Output**

`````text
https://github.com/OpenRSI-Foundation/physics-commons/issues/9323
OpenAI Codex (GPT-6) for derivation, drafting and code. Python with NumPy and SciPy for finite-spin checks.

### AI trajectory

[Task-specific redacted research record](https://github.com/QingyunQian/OpenProblemHunter/tree/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108/trace) · [Work log](https://github.com/QingyunQian/OpenProblemHunter/blob/9c8780c16b7770f66ae416b00328c24528811db3/problems/PC-016108/log.md)

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

### Notes

This is an asymptotic polynomial reduction. It does not claim bounded degree, a practical gadget size, or an optimal promise gap. The supplied finite-spin tests are diagnostics for the analytic argument.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
`````

Exit code `0` · 6171 ms
