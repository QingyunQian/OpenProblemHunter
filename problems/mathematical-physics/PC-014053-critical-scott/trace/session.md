# PC-14053 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The shared screening observation precedes the signed perturbation tests and the draft. Two subsequent patches address the critical semigroup and a separate energy comparison. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13955) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/59772e2f5f983df494531b46e8041211a9960fc6/problems/mathematical-physics/PC-014053-critical-scott) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T14:55:15Z to 2026-12-29T16:47:47Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

Where a problem lookup is included, only the relevant title row is retained. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · Research assistant message](#event-01)
- [02 · Web · findInPage](#event-02)
- [03 · Web · openPage](#event-03)
- [04 · Research assistant message](#event-04)
- [05 · Web · search](#event-05)
- [06 · Web · openPage](#event-06)
- [07 · Web · openPage](#event-07)
- [08 · Research assistant message](#event-08)
- [09 · Web · openPage](#event-09)
- [10 · Web · findInPage](#event-10)
- [11 · Web · search](#event-11)
- [12 · File input · verify.py](#event-12)
- [13 · Command and output · 16:40:31–16:40:31 UTC](#event-13)
- [14 · Web · openPage](#event-14)
- [15 · Research assistant message](#event-15)
- [16 · File input · proof.md](#event-16)
- [17 · Web · openPage](#event-17)
- [18 · Web · findInPage](#event-18)
- [19 · Web · openPage](#event-19)
- [20 · Web · openPage](#event-20)
- [21 · File update · proof.md](#event-21)
- [22 · Web · search](#event-22)
- [23 · Web · openPage](#event-23)
- [24 · File update · proof.md](#event-24)

## Event 01

**Research assistant message**

message

~~~~~text
我会先核对第 30 轮题库和远端连接，优先筛选能直接回答原题、能独立复核、无需额外模型假设的题目。
~~~~~

## Event 02

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1907.04894","pattern":"critical"}
~~~~~

## Event 03

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/1907.04894"}
~~~~~

## Event 04

**Research assistant message**

message

~~~~~text
我正在复核 PC-12920 的能量比较和局部密度极限，同时核查 PC-14053 在临界耦合下能否直接使用已有估计。
~~~~~

## Event 05

**Web · search**

query

~~~~~text
{"type":"search","query":null,"queries":["Fractional laplacian Hardy potential heat kernel critical Bogdan arxiv","Chandrasekhar Frank Siedentop Warzel Scott energy arxiv 2007 spectral shift angular momentum"]}
~~~~~

## Event 06

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/1907.04894"}
~~~~~

## Event 07

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/math-ph/0702056"}
~~~~~

## Event 08

**Research assistant message**

message

~~~~~text
PC-14053 可以在所有角动量通道保留同一个屏蔽势，再用临界热核估计控制局部投影。这样无需把次临界密度定理直接外推到端点。我还会核清有限角动量截断和零能阈值这两处。
~~~~~

## Event 09

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/math-ph/0702056"}
~~~~~

## Event 10

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/math-ph/0702056","pattern":"Theorem 2.1."}
~~~~~

## Event 11

**Web · search**

query

~~~~~text
{"type":"search","query":"\"strong Scott\" \"critical\" Chandrasekhar conjecture 2026 pointwise density Frank Merz critical threshold proof","queries":null}
~~~~~

## Event 12

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Diagnostics for PC-14053. Python 3 and NumPy, no external data."""
import numpy as np
from math import sqrt
# Virial identity with homogeneous term already eliminated.
for t in [1/32,1/4,1,4,128]:
    def g(r):
        return sqrt(1+r*r)-1-r
    # central difference in dilation parameter
    h=1e-5
    lhs=-g(t)+(g(t*np.exp(h))-g(t*np.exp(-h)))/(2*h)
    rhs=1-1/sqrt(1+t*t)
    assert abs(lhs-rhs)<3e-9 and rhs>0
# Tail bound from the centrifugal term.
for l in [4,8,16,32,64,128]:
    a=1.7/sqrt(l*(l+1))
    assert sqrt(1-a*a)-1 >= -a*a
    p=a/sqrt(1-a*a)
    assert abs(sqrt(1+p*p)-1-a*p-(sqrt(1-a*a)-1))<1e-13

def fun(A,f):
    w,v=np.linalg.eigh(A)
    return (v*f(w))@v.T

def trace_minus(A):
    return -np.minimum(np.linalg.eigvalsh(A),0).sum()

def proj(A):
    return fun(A,lambda w:(w<0).astype(float))

def heat(A):
    return fun(A,lambda w:np.exp(-w))

# A positive-kernel radial matrix surrogate. Exercise both signs of a
# discontinuous signed test. No spectral approximation to the atom is assumed.
d=38
r=np.arange(1,d+1)*.3
lap=(2*np.eye(d)-np.eye(d,k=1)-np.eye(d,k=-1))/.09
C=fun(lap,lambda x:np.sqrt(1+x)-1)-np.diag((2/np.pi)/r)
u=np.diag((r<3.7)*np.where(r>1.2,1.,-.7))
assert 0 < np.trace(proj(C)) < d and np.min(abs(np.linalg.eigvalsh(C)))>1e-6
K=heat(C)
assert K.min()>0
for k in [2,5,8,11,14]:
    h=2.**(-k)
    b0=np.diag(h*h/(1+r))
    A=C+b0
    assert trace_minus(A)<=trace_minus(C)+1e-12
    for lam in [h,-h]:
        B=A-lam*u
        P=proj(B)
        E=np.max(abs(np.diag(B-C)))
        diff=trace_minus(B)-trace_minus(A)
        assert lam*np.trace(u@proj(A))<=diff+1e-12
        assert diff<=lam*np.trace(u@P)+1e-12
        assert np.max(abs(heat(B)-K)-np.expm1(E)*K)<1e-12
        F=fun(B,lambda w:np.exp(w)*(w<0))
        assert np.linalg.norm(heat(B)@F-P)<1e-12
        print("lambda, rank, trace change, support bound, local projector error",
              "%.7g"%lam, round(np.trace(P)), "%.8g"%diff,
              "%.8g"%(lam*np.trace(u@P)), "%.8g"%np.linalg.norm(u@(P-proj(C))))
print("virial, tail, trace inequalities, kernel domination, projector factorization passed")
~~~~~

## Event 13

**Command and output · 16:40:31–16:40:31 UTC**

command

~~~~~text
date -u; nice -n 15 python verify14053.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 16:40:31 UTC 2026
lambda, rank, trace change, support bound, local projector error 0.25 2 0.09103289 0.15257643 0.41334072
lambda, rank, trace change, support bound, local projector error -0.25 2 0.036562721 0.083838793 0.34288445
lambda, rank, trace change, support bound, local projector error 0.03125 2 0.0033833982 0.0044685172 0.053780157
lambda, rank, trace change, support bound, local projector error -0.03125 2 -0.0012510905 -0.00021000635 0.052469234
lambda, rank, trace change, support bound, local projector error 0.00390625 2 0.00030393752 0.00032065793 0.0066648139
lambda, rank, trace change, support bound, local projector error -0.00390625 2 -0.00027058179 -0.00025394797 0.0066443003
lambda, rank, trace change, support bound, local projector error 0.0004882812 2 3.6163365e-05 3.6424046e-05 0.00083200731
lambda, rank, trace change, support bound, local projector error -0.0004882812 2 -3.5642173e-05 -3.5381661e-05 0.00083168678
lambda, rank, trace change, support bound, local projector error 6.103516e-05 2 4.4919088e-06 4.4959808e-06 0.00010398344
lambda, rank, trace change, support bound, local projector error -6.103516e-05 2 -4.4837652e-06 -4.4796935e-06 0.00010397843
virial, tail, trace inequalities, kernel domination, projector factorization passed
Tue Dec 29 16:40:31 UTC 2026
~~~~~

## Event 14

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2604.04010"}
~~~~~

## Event 15

**Research assistant message**

message

~~~~~text
PC-14053 的核验器已通过正负两组扰动，检查了迹不等式、热核支配和投影分解。证明中会单独给出零能无本征态的论证，避免假设临界算子有谱隙。
~~~~~

## Event 16

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# Critical Chandrasekhar atoms and local convergence of spectral projections

**PC-14053. Yes**, for every sequence in the question, including arbitrary mixtures. Use the spinless normalization and fix $\kappa=2/\pi$. We retain the same screening potential in every partial wave of the one-body comparison. Its sup norm on the Scott scale tends to zero. Heat kernel domination then gives local trace convergence even when the perturbation of the critical operator changes the negative spectrum very close to zero.

## 1. A local spectral lemma at criticality

On $L^2(\mathbb R^3)$ put
\[
 H=|p|-\kappa/r,\qquad C=\sqrt{1+p^2}-1-\kappa/r=H+g(|p|),
 \qquad g(s)=\sqrt{1+s^2}-1-s .
\]
Use Friedrichs extensions. The last equality holds on the operator domain of $H$ since $g$ is bounded and the equality holds on the common form core.

**Zero is not an eigenvalue of $C$.** Let $U_t f(x)=e^{3t/2}f(e^t x)$. Homogeneity on the form core passes to the closure and implies $HU_t=e^t U_tH$ on the invariant operator domain. If $Cf=0$, then
\[
 0=\langle f,(C U_t-U_t C)f\rangle
  =\langle f,U_t[(e^t-1)H+g(e^t|p|)-g(|p|)]f\rangle .
\]
Divide by $t$ and take $t\to0$. The derivative $s g'(s)$ is bounded, so dominated convergence in Fourier space suffices. Using $Hf=-g(|p|)f$ yields
\[
 0=\langle f,[1-(1+p^2)^{-1/2}]f\rangle,
\]
forcing $f=0$. This calculation never splits the potentially divergent expectations of $|p|$ and $1/r$ in a critical state.

**Local Hilbert–Schmidt convergence.** Let $B_j=C+b_j$ for real bounded multiplication operators with $\epsilon_j=\|b_j\|_\infty\to0$. Let $\Pi_j$ be orthogonal projections commuting with $B_j$, converging strongly to $I$. Set
\[
 P_j=\Pi_j1_{(-\infty,0)}(B_j),\qquad P=1_{(-\infty,0)}(C).
\]
For any ball indicator $M$,
\[
 \|M(P_j-P)\|_{\rm HS}\longrightarrow0. \tag{1}
\]

Indeed, for fixed $t>0$ the positive heat kernels satisfy
\[
 0\le K_C(t;x,y)\le e^t K_H(t;x,y),\qquad
 K_H(t;x,y)\le A(1+t/|x|)(1+t/|y|)
 \min\{t^{-3},t|x-y|^{-4}\}. \tag{2}
\]
The second bound is [Bogdan, Grzywny, Jakubowski and Pilarczyk, Theorem 1.1](https://arxiv.org/pdf/1710.08378) with $d=3,\alpha=1,\delta=1$, including equality in the critical constant. For the first see [Sharp upper bounds for the density of relativistic atoms, §2.2, Steps 2–3](https://arxiv.org/pdf/2604.04010). Subordination of the free heat kernel introduces an additional factor $e^{-s}\le1$ at Brownian time $s$, besides the rest-energy factor $e^t$. Trotter products with truncated Coulomb attraction preserve the comparison. One may take the increasing attraction limit since the decreasing forms on $H^{1/2}$ converge to the closable critical form there and its closure is the Friedrichs form. Indeed the free form core is dense on $H^{1/2}$ also for the weaker critical form norm by Kato's inequality.

In particular $M e^{-tC}$ is Hilbert–Schmidt. The integral of the squared kernel is bounded by $e^{2t}\int_{\operatorname{supp} M}K_H(2t;x,x)\,dx$, finite because the local singularity is at most $O(r^{-2})$. By positivity and the bounded perturbation product formula
\[
 e^{-t\epsilon_j}K_C(t;x,y)\le K_{B_j}(t;x,y)
 \le e^{t\epsilon_j} K_C(t;x,y)
\]
almost everywhere. These inequalities in the cone of nonnegative functions imply the kernel bounds by testing on indicators, or directly by the convergent bounded-potential perturbation series. Hence
\[
 \|M(e^{-tB_j}-e^{-tC})\|_{\rm HS}
 \le (e^{t\epsilon_j}-1)\|M e^{-tC}\|_{\rm HS}.
\]
Finally the bounded operators $F_j=e^{tB_j}P_j$ converge strongly to $F=e^{tC}P$ by norm resolvent convergence and the spectral theorem. The bounded scalar function $e^{ts}1_{s<0}$ has only the discontinuity at zero, which has zero spectral mass for $C$. The additional factors $\Pi_j$ converge strongly as well. The $F_j$ are self-adjoint contractions, so right multiplication of the fixed Hilbert–Schmidt operator $M e^{-tC}$ by $F_j-F$ tends to zero in Hilbert–Schmidt norm by finite-rank approximation. Factor $M P_j=M e^{-tB_j}F_j$ to obtain (1). In particular
\[
 \mathrm{Tr}(P_j u P_j)\to\mathrm{Tr}(P u P) \tag{3}
\]
for every bounded measurable $u$ supported in the ball, by writing the left side as the trace of $(M P_j)^*u(M P_j)$.

## 2. Energy comparison with a finite angular cutoff

Use coordinates $y=cx$ and divide the many-particle energies by $c^2$. Denote the scaled ground energy by $e_Z$. Let $\rho^{\rm TF}_Z$ be the spinless neutral TF density, $\chi_Z$ its correlation-hole potential in physical coordinates and $d_Z=c^{-2}D[\rho^{\rm TF}_Z]$, where $D$ includes the factor $1/2$. Thus $\chi_Z(x)$ is the Coulomb potential of the TF charge outside the ball centered at $x$ containing TF mass $1/2$. Set
\[
 V_Z(y)=c^{-2}\chi_Z(y/c),\quad A_Z=C+V_Z,\quad
 \Pi_Z=\sum_{\ell=0}^Z\mathcal P_\ell,\quad
 T_Z(A)=\sum_{\ell=0}^Z\mathrm{Tr}_\ell(A)_-,
\]
where $\mathcal P_\ell$ projects onto angular momentum $\ell$, the channel traces include $2\ell+1$ and $a_-=\max(-a,0)$. Here and below $\Pi_Z$ in a formula with the full cutoff denotes the **sum** of the angular projections. $V_Z$ is nonnegative and radial. By comparison with the full TF potential, Newton's theorem and TF scaling,
\[
 0\le V_Z(y)\le\kappa/|y|,\qquad \|V_Z\|_\infty=O(Z^{-2/3}).
\]
Indeed the physical potential is of order $Z^{4/3}$ in sup norm by the unit minimizer's $L^1\cap L^{5/3}$ bounds.

We need only the unperturbed upper estimate
\[
 e_Z\le -T_Z(A_Z)-d_Z+o(1). \tag{4}
\]
Here are details checking its endpoint validity. We use [Frank, Merz, Siedentop and Simon](https://arxiv.org/pdf/1907.04894), abbreviated FMSS, and [Frank, Siedentop and Warzel](https://arxiv.org/pdf/math-ph/0702056), abbreviated FSW. Write $S=p^2/2-\kappa/r$ and $L=\lfloor Z^{1/9}\rfloor$. For $X=C,S$ set
\[
 T_Z^{\rm split}(X)=\sum_{\ell<L}\mathrm{Tr}_\ell X_-+
 \sum_{L\le\ell\le Z}\mathrm{Tr}_\ell(X+V_Z)_-.
\]
For the nonrelativistic many-electron ground energy $E^S(Z)$ in physical units the Schrödinger estimate $\Delta^S(Z)=O(Z^{47/24})$ in the proof of FMSS Lemma 10 (p. 11, following Eq. (14)) reads
\[
 c^{-2} E^S(Z)= -T_Z^{\rm split}(S)-d_Z+o(1).
\]
This input is independent of relativistic coupling before rescaling. We keep the finite upper cutoff of FMSS. FSW Theorem 2.1 bounds the channel trace difference for relativistic and Schrödinger kinetic energies at the same attractive potential $0\le v\le (2/\pi)/r$ by $M_0(\ell+1)^{-2}$ in absolute value. It implies finiteness per channel by comparison with the Schrödinger Coulomb levels. Thus
\[
 T_Z^{\rm split}(C)-T_Z^{\rm split}(S)
 =\sum_{\ell\ge0}\big(\mathrm{Tr}_\ell C_--\mathrm{Tr}_\ell S_-\big)+O(L^{-1})
 =\kappa^2 s(\kappa)+O(L^{-1}).
\]
Only channels $\ell\ge L$ change in this comparison. By FSW Theorem 1.1 with $q=1$, explicitly valid at $2/\pi$,
$e_Z=c^{-2} E^S(Z)-\kappa^2 s(\kappa)+o(1)$.
Consequently $e_Z=-T_Z^{\rm split}(C)-d_Z+o(1)$. Putting the nonnegative $V_Z$ back also in the low channels can only decrease the negative trace. This proves (4). No uniformity of a subcritical strong Scott theorem is used.

## 3. Perturbed lower estimate and density limit

Fix a real bounded measurable radial $u$ supported in a ball and denote the one-body density matrix of the scaled many-body state by $g_Z$. It is a positive contraction of trace $Z$. Set $m_Z=\mathrm{Tr}(u g_Z)$, the integral in the question. For $|\lambda|\le1$ let
\[
 B_{Z,\lambda}=A_Z-\lambda u,\quad P_{Z,\lambda}=\Pi_Z1_{(-\infty,0)}(B_{Z,\lambda}).
\]
The projection commutes with the angular cutoff because all potentials are radial. The scaled correlation inequality (FMSS Eq. (11)) gives
\[
 e_Z-\lambda m_Z\ge\mathrm{Tr}(B_{Z,\lambda}g_Z)-d_Z
 \ge -T_Z(B_{Z,\lambda})-d_Z-O_u(1/Z). \tag{5}
\]
For the first inequality apply the scalar correlation bound first on the many-body core. It passes to the Friedrichs form by closure since the right side is bounded below and closed as a form in the many-body variables. Expectations then extend to mixtures. For the second inequality use the Pauli bound on channels $\ell\le Z$. On channels $\ell>Z$ put $a=\kappa+\|ru\|_\infty$. The centrifugal inequality $p^2\ge\ell(\ell+1)r^{-2}$ and operator monotonicity give
\[
 B_{Z,\lambda}\ge\sqrt{1+p^2}-1-\frac{a}{\sqrt{\ell(\ell+1)}}|p|
 \ge \sqrt{1-\frac{a^2}{\ell(\ell+1)}}-1\ge -O_u(Z^{-2})
\]
for all large $Z$. The total occupation is $Z$, proving the tail estimate. No assumption on the angular symmetries of the state is needed.

The perturbed traces in (5) are finite, and
\[
 T_Z(B_{Z,\lambda})-T_Z(A_Z)\le
 \lambda\,\mathrm{Tr}(P_{Z,\lambda}u P_{Z,\lambda}). \tag{6}
\]
Indeed, for any finite-rank orthogonal subprojection $F$ of $P_{Z,\lambda}$ the variational principle gives
$-\mathrm{Tr}(F B_{Z,\lambda}F)\le T_Z(A_Z)+\lambda\mathrm{Tr}(F u F)$.
The local Hilbert–Schmidt bound in §1 applies to each bounded perturbation, so the last trace is bounded in absolute value uniformly over such $F$. Taking an increasing sequence to $P_{Z,\lambda}$ proves finiteness and (6), including for negative $\lambda$.

Combining (4)–(6) gives a sequence $r_Z\ge0$, $r_Z\to0$, independent of $|\lambda|\le1$, with
\[
 \lambda m_Z\le \lambda\,\mathrm{Tr}(P_{Z,\lambda}u P_{Z,\lambda})+r_Z.
\]
Take $\lambda=\pm(\sqrt{r_Z}+Z^{-1/2})$, which lies in the allowed range eventually. Then $r_Z/|\lambda|\to0$ and $\|V_Z-\lambda u\|_\infty\to0$. The angular cutoffs converge strongly to the identity. Equation (3) therefore gives the same limit on the positive and negative sides after division, bounding both the limsup and the liminf of $m_Z$. We obtain
\[
 \lim_{Z\to\infty}\int_{\mathbb R^3} c^{-3}\rho_Z(y/c)u(y)\,dy
 =\mathrm{Tr}(P u P)=\int_{\mathbb R^3}u(y)1_{(-\infty,0)}(C)(y,y)\,dy .
\]
The last identity uses the locally square-integrable projection kernel, equivalently the sum over the occupied negative eigenfunctions. Complex tests follow by linearity.

**Scope.** This argument uses the known critical energy asymptotics and one-body heat bounds. The extra step is convergence in a localized Hilbert–Schmidt norm for the perturbed negative projections, used at a vanishing perturbation strength with a finite angular cutoff. It handles bounded compactly supported radial tests, without requiring a quantitative remainder or unbounded tests at the nucleus.
~~~~~

## Event 17

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2604.04010"}
~~~~~

## Event 18

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1710.08378","pattern":"closure"}
~~~~~

## Event 19

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/1710.08378"}
~~~~~

## Event 20

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/1710.08378"}
~~~~~

## Event 21

**File update · proof.md**

patch

~~~~~text
@@ -39,3 +39,7 @@
 \]
-The second bound is [Bogdan, Grzywny, Jakubowski and Pilarczyk, Theorem 1.1](https://arxiv.org/pdf/1710.08378) with $d=3,\alpha=1,\delta=1$, including equality in the critical constant. For the first see [Sharp upper bounds for the density of relativistic atoms, §2.2, Steps 2–3](https://arxiv.org/pdf/2604.04010). Subordination of the free heat kernel introduces an additional factor $e^{-s}\le1$ at Brownian time $s$, besides the rest-energy factor $e^t$. Trotter products with truncated Coulomb attraction preserve the comparison. One may take the increasing attraction limit since the decreasing forms on $H^{1/2}$ converge to the closable critical form there and its closure is the Friedrichs form. Indeed the free form core is dense on $H^{1/2}$ also for the weaker critical form norm by Kato's inequality.
+The second bound is [Bogdan, Grzywny, Jakubowski and Pilarczyk, Theorem 1.1](https://arxiv.org/pdf/1710.08378) with $d=3,\alpha=1,\delta=1$, including equality in the critical constant $2\Gamma(1)^2/\Gamma(1/2)^2=2/\pi$. For the first see [Frank and Merz, §2.2, Steps 2–3, Eqs. (2.9)–(2.11)](https://arxiv.org/pdf/2604.04010).
+
+To check the choice of extension in (2), replace the attraction by $W_m=\min\{m,\kappa/r\}$. The kernel for $|p|-W_m$ is given by the nonnegative Duhamel series with free kernel for $|p|$ and insertions of $W_m$. By monotone convergence termwise and over the sum, its increasing limit is exactly the kernel in Eqs. (2.7)–(2.9) of Bogdan et al. For the massive free kernel subordination gives the additional factor $e^{-s}\le1$ at Brownian time $s$, besides the rest-energy factor $e^t$. Thus each massive Duhamel term is bounded by $e^t$ times its massless counterpart, as the time intervals sum to $t$. This carries over to the limiting kernels.
+
+For both operators the truncated forms on $H^{1/2}$ decrease to the critical form on that space, uniformly bounded below by $-1$. The limit is closable there. Indeed, on the smooth compactly supported core the semibounded symmetric operator has a Friedrichs form. Every $H^{1/2}$ function is approximated from that core in the critical form norm and with the correct quadratic value, by the free form approximation and Kato's inequality. The form on $H^{1/2}$ thus lies inside that Friedrichs form and has the same closure. The decreasing-form convergence theorem gives strong convergence of the truncated semigroups to the Friedrichs semigroups. Testing on nonnegative functions now identifies the above monotone kernel limits with those semigroups. This argument does not require that the critical form domain equal $H^{1/2}$.
 
@@ -46,3 +50,3 @@
 \]
-almost everywhere. These inequalities in the cone of nonnegative functions imply the kernel bounds by testing on indicators, or directly by the convergent bounded-potential perturbation series. Hence
+almost everywhere. For example, expand about $C+\epsilon_j$ with nonnegative insertion $\epsilon_j-b_j\le2\epsilon_j$. The zeroth term gives the lower bound. Replacing every insertion by $2\epsilon_j$ and summing gives the upper bound by the kernel semigroup identity. This works for essentially bounded measurable potentials. Hence
 \[
~~~~~

## Event 22

**Web · search**

query

~~~~~text
{"type":"search","query":"arxiv Frank Siedentop Warzel energy heavy atoms Chandrasekhar Scott correction error correction problem correlation hole angular cutoff Sommerfeld","queries":null}
~~~~~

## Event 23

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/math-ph/0702056"}
~~~~~

## Event 24

**File update · proof.md**

patch

~~~~~text
@@ -98,2 +98,8 @@
 
+As an independent endpoint check, even just the **subcritical** energy upper bound suffices here. Denote physical ground energies at coupling $\eta$ by $E^\eta(Z)$. For $0<\eta<\kappa$, $E^\kappa(Z)\le E^\eta(Z)$ on the common test core because the kinetic multiplier $p^2/(1+\sqrt{1+p^2/c^2})$ decreases when $c$ decreases. FMSS Lemma 10 at fixed $\eta$, with the same finite-cutoff subtraction above at speed $Z/\eta$, yields
+\[
+ \limsup_{Z\to\infty} Z^{-2}(E^\kappa(Z)-E^S(Z))\le -s(\eta).
+\]
+For each fixed $\ell$ the Coulomb negative trace of $C(\eta)=\sqrt{1+p^2}-1-\eta/r$ increases to the critical trace as $\eta\uparrow\kappa$. Monotonicity gives the upper bound. For the reverse bound test against arbitrary finite orthonormal families from the channel form core and then take the supremum, which gives the full negative trace by form approximation. The Schrödinger channel traces are continuous by their explicit $\eta^2$ scaling. FSW Theorem 2.1 supplies summable domination for the channel differences, hence $s(\eta)\to s(\kappa)$. This recovers precisely the direction needed for (4), keeping $Z\to\infty$ before $\eta\uparrow\kappa$.
+
 ## 3. Perturbed lower estimate and density limit
~~~~~
