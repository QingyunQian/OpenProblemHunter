# PC-12920 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The first calculation isolates the zero exponent of the pair cross term. The later message identifies the occupation bound and the manuscript records the band argument in §3 and both directions of comparison in §4. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13943) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/1507e3672cf3f3b6a598f0edc6df692fd8bc6c93/problems/mathematical-physics/PC-012920-screened-furry) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T14:55:15Z to 2026-12-29T16:47:47Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

Where a problem lookup is included, only the relevant title row is retained. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · Research assistant message](#event-01)
- [02 · Web · search](#event-02)
- [03 · Web · findInPage](#event-03)
- [04 · Web · openPage](#event-04)
- [05 · Web · openPage](#event-05)
- [06 · Web · findInPage](#event-06)
- [07 · File input · verify.py](#event-07)
- [08 · Command and output · 16:28:43–16:28:44 UTC](#event-08)
- [09 · Research assistant message](#event-09)
- [10 · Command and output · 16:32:10–16:32:10 UTC](#event-10)
- [11 · Web · openPage](#event-11)
- [12 · Web · openPage](#event-12)
- [13 · Web · findInPage](#event-13)
- [14 · Research assistant message](#event-14)
- [15 · File input · proof.md](#event-15)

## Event 01

**Research assistant message**

message

~~~~~text
我会先核对第 30 轮题库和远端连接，优先筛选能直接回答原题、能独立复核、无需额外模型假设的题目。
~~~~~

## Event 02

**Web · search**

query

~~~~~text
{"type":"search","query":null,"queries":["Furry no pair strong Scott density approximate ground states Siedentop Frank Merz Dirac Thomas Fermi projection atoms 2026 extended Furry near minimizer theorem","site:arxiv.org no-pair Dirac projected TF screened Coulomb strong Scott density interacting heavy atoms density zero 2026"]}
~~~~~

## Event 03

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2007.03895","pattern":"approximate"}
~~~~~

## Event 04

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2007.03895"}
~~~~~

## Event 05

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2411.07046"}
~~~~~

## Event 06

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2411.07046","pattern":"density"}
~~~~~

## Event 07

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Finite-dimensional check of the projection rotation estimates. Python 3 and NumPy."""
import numpy as np
rng=np.random.default_rng(12920)
def op(A):
    return np.linalg.norm(A,2)
def function(A,f):
    x,v=np.linalg.eigh(A)
    return (v*f(x))@v.T
def positive(A):
    return function(A,lambda x:(x>0).astype(float))
def test(s):
    D=np.diag([-s,-2.,-1.,.3,.8,1.1,3.,s])
    root=function(D,lambda x:np.sqrt(abs(x)))
    P=positive(D); I=np.eye(len(D))
    B=rng.normal(size=D.shape)
    B=B.T@B; B/=op(B)
    for h in (1e-2,5e-3,2e-3,1e-3):
        Q=positive(D+h*B)
        U=(Q@P+(I-Q)@(I-P))@function(I-(P-Q)@(P-Q),lambda x:x**(-.5))
        assert op(U.T@U-I)<1e-10 and op(U@P@U.T-Q)<1e-10
        d=op(root@(U-I))/h
        e=op(root@P@(U-I)@P)/(h*h)
        f=op(P@(U.T@D@U-D)@P)/(h*h*op(root))
        assert max(d,e,f)<10.
        print("max |D|, delta, weighted ratios, energy",s,h,round(d,5),round(e,5),round(f,5))
for s in (7.,70.,700.): test(s)
# Coulomb Cauchy-Schwarz at the borderline: one vanishing kinetic average suffices.
from fractions import Fraction as F
n,delta,coul=F(1),F(-2,3),F(1,3)
assert n+2*delta<0 and (n+2*delta+coul)/2==0
print("energy shift exponent",n+2*delta,"pair cross exponent",0,"before kinetic little-o")
~~~~~

## Event 08

**Command and output · 16:28:43–16:28:44 UTC**

command

~~~~~text
date -u; nice -n 15 python verify12920.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 16:28:43 UTC 2026
max |D|, delta, weighted ratios, energy 7.0 0.01 0.15783 0.00542 0.01309
max |D|, delta, weighted ratios, energy 7.0 0.005 0.15788 0.00542 0.01309
max |D|, delta, weighted ratios, energy 7.0 0.002 0.1579 0.00542 0.0131
max |D|, delta, weighted ratios, energy 7.0 0.001 0.15791 0.00542 0.0131
max |D|, delta, weighted ratios, energy 70.0 0.01 0.1392 0.00547 0.0031
max |D|, delta, weighted ratios, energy 70.0 0.005 0.13939 0.00548 0.00311
max |D|, delta, weighted ratios, energy 70.0 0.002 0.1395 0.00549 0.00311
max |D|, delta, weighted ratios, energy 70.0 0.001 0.13954 0.00549 0.00311
max |D|, delta, weighted ratios, energy 700.0 0.01 0.15671 0.0096 0.00158
max |D|, delta, weighted ratios, energy 700.0 0.005 0.1568 0.00961 0.00158
max |D|, delta, weighted ratios, energy 700.0 0.002 0.15685 0.00961 0.00158
max |D|, delta, weighted ratios, energy 700.0 0.001 0.15687 0.00961 0.00158
energy shift exponent -1/3 pair cross exponent 0 before kinetic little-o
Tue Dec 29 16:28:44 UTC 2026
~~~~~

## Event 09

**Research assistant message**

message

~~~~~text
我正在复核 PC-12920 的能量比较和局部密度极限，同时核查 PC-14053 在临界耦合下能否直接使用已有估计。
~~~~~

## Event 10

**Command and output · 16:32:10–16:32:10 UTC**

command

~~~~~text
date -u; nice -n 15 python verify12920.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 16:32:10 UTC 2026
max |D|, delta, weighted ratios, energy 7.0 0.01 0.15783 0.00542 0.01309
max |D|, delta, weighted ratios, energy 7.0 0.005 0.15788 0.00542 0.01309
max |D|, delta, weighted ratios, energy 7.0 0.002 0.1579 0.00542 0.0131
max |D|, delta, weighted ratios, energy 7.0 0.001 0.15791 0.00542 0.0131
max |D|, delta, weighted ratios, energy 70.0 0.01 0.1392 0.00547 0.0031
max |D|, delta, weighted ratios, energy 70.0 0.005 0.13939 0.00548 0.00311
max |D|, delta, weighted ratios, energy 70.0 0.002 0.1395 0.00549 0.00311
max |D|, delta, weighted ratios, energy 70.0 0.001 0.13954 0.00549 0.00311
max |D|, delta, weighted ratios, energy 700.0 0.01 0.15671 0.0096 0.00158
max |D|, delta, weighted ratios, energy 700.0 0.005 0.1568 0.00961 0.00158
max |D|, delta, weighted ratios, energy 700.0 0.002 0.15685 0.00961 0.00158
max |D|, delta, weighted ratios, energy 700.0 0.001 0.15687 0.00961 0.00158
energy shift exponent -1/3 pair cross exponent 0 before kinetic little-o
Tue Dec 29 16:32:10 UTC 2026
~~~~~

## Event 11

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2411.07046"}
~~~~~

## Event 12

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2007.03895"}
~~~~~

## Event 13

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2007.03895","pattern":"Proposition 5."}
~~~~~

## Event 14

**Research assistant message**

message

~~~~~text
PC-12920 的关键是控制投影变化带来的电子间排斥能。粗估只能把误差压到有界，我用费米占据数限制证明平均动量趋零，进一步得到所需的消失误差。有限维核验也已通过。
~~~~~

## Event 15

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# The Scott limit under a change of the positive spectral subspace

**Answer to PC-12920.** Yes. In fact the conclusion holds for pure or mixed states with energy within $o(c^2)$ of the screened infimum. Throughout $0<\gamma<1$ is fixed. Constants may depend on it.

## 1. Units and estimates

Put $n=Z$, use $y=cx$, divide energies by $c^2$ and subtract one rest energy per particle in the new units. Write
\[
 D=\alpha\cdot p+\beta-\gamma/r,\quad r=|y|,\quad
 B=c^{-2}W_Z(y/c),\qquad P=1_{(0,\infty)}(D),\quad Q=1_{(0,\infty)}(D+B).
\]
The physical energy on either exterior power is the form
\[
 {\cal E}=\sum_i (D_i-1)+c^{-1}\sum_{i<j}V_{ij},\qquad V_{ij}=|y_i-y_j|^{-1}.
\]
In particular $B$ is absent from this expression. By TF scaling $\rho_{\rm TF,Z}(x)=n^2\rho_{\rm TF,1}(n^{1/3}x)$ and $\rho_{\rm TF,1}\in L^1\cap L^{5/3}$, the potential has sup norm $O(n^{4/3})$ (split the unit-charge Coulomb integral at distance one). Hence
\[
 \delta=\|B\|_\infty=O(n^{-2/3}).
\]
We use standard subcritical Dirac facts with the distinguished realization. $|D|\ge d=\sqrt{1-\gamma^2}$ and $|p|\le C|D|$ in forms. For the second, see [Merz and Siedentop, Lemma 2 and the proof on p. 11](https://arxiv.org/pdf/2007.03895). The full-space bound follows before compression there, by the squared massive versus massless inequality, operator monotonicity of the square root and the massless estimate at exponent $1/2$.

For any one-body matrix $0\le g\le P$ of trace $n$,
\[
 {\rm Tr}\,(1-D)_+g\le C n^{1/3}. \tag{1}
\]
Indeed the positive bound levels with principal index $m$ have total multiplicity $O(m^2)$ and $1-E\le C/m^2$ by the Sommerfeld formula (same paper, Eq. (23), or [the Scott survey, §4](https://arxiv.org/pdf/2204.10081)). Sum up to $m=\lfloor n^{1/3}\rfloor$ and bound the remaining occupations by their total number. Traces with unbounded observables are understood in the form sense.

## 2. Rotating the subspaces

For large $n$ put $X=Q-P$. We have
\[
 \|X\|+\||D|^{1/2}X\|\le C\delta. \tag{2}
\]
Use the difference of the sign integrals on the imaginary axis. The integrand up to a constant is $-(D-it)^{-1}B(D+B-it)^{-1}$. The gaps are at least $d/2$ and the first resolvent after multiplication by $|D|^{1/2}$ has norm $O((1+|t|)^{-1/2})$. Thus even the weighted integral converges in operator norm.

Let
\[
 U=(QP+(1-Q)(1-P))(1-X^2)^{-1/2}.
\]
The first factor has both squared moduli $1-X^2$, which commutes with both projections. Hence $U$ is unitary, $UPU^*=Q$ and $PUP=P(1-X^2)^{1/2}$. Consequently
\[
 \||D|^{1/2}(U-I)\|\le C\delta,\qquad
 \||D|^{1/2}P(U-I)P\|\le C\delta^2. \tag{3}
\]
Here the first factor of $U$ is $I+X(2P-I)$, and the deviations of the functions of $X^2$ from the identity factor through $X^2$. The first bound also holds for $U^*-I=-(U-I)U^*$. This identifies the natural finite-energy form domains in the two spaces. In particular $D+B$ differs from $D$ by a bounded operator and their absolute square-root domains coincide by interpolation. Pair forms are controlled there by $V_{ij}\le(\pi/2)|p_j|$ and the bound in §1.

For $f=Pf$, expansion around $f$ gives
\[
 |\langle Uf,D Uf\rangle-\langle f,Df\rangle|
 \le C\delta^2(\langle f,Df\rangle+\|f\|^2). \tag{4}
\]
The linear term sees only $P(U-I)P$ since $P$ reduces $D$. For a normalized state $\Gamma$ on $\bigwedge^n\operatorname{ran} P$ with one-body matrix $g$ write $T=\mathrm{Tr}\,Dg$. Equation (4) bounds the change in the one-body sum by $C\delta^2(T+n)$.

## 3. Small mean momentum

We claim that
\[
 T-n\le O(n^{1/3})\quad\Longrightarrow\quad {\rm Tr}\,|p|g=o(n). \tag{5}
\]
Equation (1) gives $\mathrm{Tr}\,|D-1|g=O(n^{1/3})$. Fix $0<\epsilon<1/2$ and set $S=1_{[1-\epsilon,1+\epsilon]}(D)$. Split each orbital into its $S$ and $1-S$ parts, at cost at most a factor two for a positive quadratic form. Off the band, on $P$, the kinetic trace is $O_\epsilon(n^{1/3})$ by $|p|\le C|D|$ and $D\le C_\epsilon |D-1|$ on that part.

For $f=Sf$, take a smooth exterior cutoff $0\le\chi\le1$, zero for $r<R$ and one for $r>2R$, with derivative $O(R^{-1})$, $R\ge1$. Put $\psi=1-\chi$, $D_0=\alpha\cdot p+\beta$. Then
\[
 \|(D_0-1)\chi f\|\le(\epsilon+C/R)\|f\|,\qquad
 \|p\chi f\|^2=\|D_0\chi f\|^2-\|\chi f\|^2\le C(\epsilon+R^{-1})\|f\|^2.
\]
The first estimate follows by commuting through the cutoff and bounding the exterior potential. It also shows $\chi f\in H^1$ by the free Dirac Fourier multiplier, so $\psi f$ belongs to the distinguished domain with $\|D\psi f\|\le C\|f\|$. Thus
\[
 \langle\psi f,|p|\psi f\rangle\le C\|\psi f\|\|f\|.
\]
For fixed $R,\epsilon$, $\psi S$ is compact by the $H^{1/2}$ bound on the band and local Rellich compactness. Hence $\mathrm{Tr}\,S\psi^2Sg=o(n)$ by finite-rank approximation, $g\le I$ and $\mathrm{Tr}\,g=n$. Cauchy–Schwarz in the orbital sum gives $o(n)$ for the interior contribution. The exterior contributes at most $C\sqrt{\epsilon+R^{-1}}\,n$. Taking the upper limit after dividing by $n$, then $R\to\infty$ and $\epsilon\downarrow0$, proves (5).

## 4. The pair energy and both variational comparisons

Write $J_P,J_Q$ for the repulsion before and after applying $U^{\otimes n}$. For a pure state $\Psi$ define
\[
 b^2=c^{-1}\sum_{i<j}\|V_{ij}^{1/2}(U_iU_j-I)\Psi\|^2.
\]
For mixed states average this square over a decomposition. The other rotations commute with $V_{ij}$ and can be removed in each norm. The triangle inequality on the direct sum gives $|\sqrt{J_Q}-\sqrt{J_P}|\le b$.
Expand $U_iU_j-I=(U_i-I)+U_i(U_j-I)$. In the first term bound the potential by $(\pi/2)|p_j|$, so the squared norm is bounded by $C\delta^2\langle |p_j|\rangle$. In the second use $|p_i|$ instead and expand $U_i=I+(U_i-I)$. Since $\||p|^{1/2}(U-I)\|\le C\delta$, this costs at most $C\delta^2\langle |p_i|\rangle+C\delta^4$. Summation yields, whenever (5) applies,
\[
 b^2\le C(n/c)\delta^2{\rm Tr}\,|p|g+C(n^2/c)\delta^4=o(n^{-1/3}). \tag{6}
\]
Thus if either pair energy is $O(n^{1/3})$, their difference is $o(1)$. This is where a merely bounded mean momentum would lose the desired precision.

Let $e_P,e_Q$ be the scaled infima. The Furry energy estimate in [Merz and Siedentop, Eq. (71)](https://arxiv.org/pdf/2007.03895) gives $e_P=O(n^{1/3})$. In a state within $o(1)$ of $e_P$, positivity and (1) imply $T-n\le O(n^{1/3})$ and $J_P=O(n^{1/3})$. By (4) and (6) its rotated energy changes by $o(1)$, so $e_Q\le e_P+o(1)$. Conversely pull back a state within $o(1)$ of $e_Q$. Now
\[
 T-n-C\delta^2(T+n)+J_Q\le O(n^{1/3}).
\]
First $T=O(n)$ by absorption. Then (1) gives $T-n\le O(n^{1/3})$ and $J_Q=O(n^{1/3})$. Applying (4) and (6) again shows $e_P\le e_Q+o(1)$ and, crucially, **the pulled-back state has Furry energy $e_P+o(1)$**. Only physical energies enter these comparisons.

## 5. Furry input for arbitrary near minimizers

We detail the extension of [Merz and Siedentop, Theorems 1–3](https://arxiv.org/pdf/2007.03895) needed here, since their density is presented using a ground-space average. If $\Gamma$ on $\bigwedge^n\operatorname{ran} P$ has energy $e_P+o(1)$, for bounded nonnegative compactly supported radial $u$ we have
\[
 {\rm Tr}\,ug\longrightarrow {\rm Tr}\big(u^{1/2}1_{(0,1)}(D)u^{1/2}\big). \tag{7}
\]
Here is the energy argument with the error and the angular cutoff explicit. In their Eq. (72) divide by $c^2$ and rescale. Write $A_k$ for their one-body channel of $D-1$ compressed to $P$, with $c^{-2}\chi_Z(\cdot/c)$ added before compression only for $|k|\ge n^{1/9}$, where $\chi_Z$ is the correlation-hole potential in their Eq. (67). The angular index $k$ is the signed Dirac index and the trace includes all its multiplicities. The screened attractive potential lies between zero and $\gamma/r$ by Newton's theorem. With $a_-=\max(-a,0)$, Eq. (72) gives the unperturbed energy as
$-\sum_{0<|k|\le n/2}{\rm Tr}_k(A_k)_-$ minus the scaled TF electrostatic constant, up to $O(n^{-1/24})$.

Apply the correlation inequality (67) to $\Gamma$ and subtract $\lambda{\rm Tr}\,ug$ for fixed small real $\lambda$. Drop the nonnegative screening term in the low channels. The result is bounded below by the same negative-trace expression with $A_k-\lambda PuP$, up to a further $O(1/n)$ loss. Indeed on the retained channels use $0\le g\le P$ and on $|k|>n/2$ use Lemma 8 there, the bound $-C/k^2$ times occupation, summed using $\mathrm{Tr}\,g=n$. The calculation uses no rotation invariance of $\Gamma$, as the one-body operators are block diagonal. Therefore
\[
 \lambda{\rm Tr}\,ug\le
 \sum_{0<|k|\le n/2}\big[{\rm Tr}_k(A_k-\lambda PuP)_--{\rm Tr}_k(A_k)_-\big]+o(1).
\]
At fixed angular cutoff the channels eventually have no screening and the shifts are differentiable at zero by their Propositions 3–4. For positive $\lambda$ the upper tail divided by $\lambda$ is bounded by a summable $C_u|k|^{-1-\eta}$ by their Proposition 5 for some $\eta>0$. For negative $\lambda$ the shifts are nonpositive and the tail can simply be discarded for an upper bound before dividing by the negative number. These inputs apply since $u\in r^{-1}L^\infty_c$. Take the large-$n$ upper and lower bounds, then $\lambda\to0^\pm$ and finally remove the angular cutoff. The derivatives sum to the finite right side of (7) by their density theorem. This proves (7) for the actual state, including mixtures.

## 6. Transfer of the density

For $g$ of the pulled-back state and any smooth compactly supported radial $u$, (7) for $|u|$ gives $\||u|^{1/2}g^{1/2}\|_{\rm HS}=O(1)$. By (3),
\[
 \||u|^{1/2}(U-I)g^{1/2}\|_{\rm HS}
 \le C\|u\|_\infty^{1/2}\delta\sqrt n=o(1).
\]
Expanding the weighted inner products, with the sign of $u$ inserted, gives $\mathrm{Tr}\,uUgU^*-\mathrm{Tr}\,ug=o(1)$. By linearity and (7) this proves
\[
 \lim\int c^{-3}\rho_Z(y/c)u(y)\,dy
 =\sum_{0<E_a<1}\int u(y)|\phi_a(y)|_{\mathbb C^4}^2\,dy ,
\]
where the sum uses a complete orthonormal bound-orbital basis including spin. No assertion on the endpoint $\gamma=1$ or pointwise densities is needed.

**Relation to earlier work.** [Meng and Siedentop](https://arxiv.org/pdf/2411.07046) study upper bounds on energies across a class of no-pair projections. The step specific to this problem is controlling both directions for arbitrary near minimizers under a TF-sized change of projection, including the pair term at little-oh Scott accuracy. This allows the unscreened strong Scott result to determine the screened density.
~~~~~
