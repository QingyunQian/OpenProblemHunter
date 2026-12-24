# A fixed spectral cut gives the exact saturation test and a gap for unavoidable odd cycles

Partial result: the general condition below (zero diagonal production, every mobile edge crossing the fixed rank cut, constant affinity $`q`$, and reaching $`\rho_B`$) is the equality case of the defect identity in the detailed-balance jump model with finite entropy production and mobility; it leaves the existence of a constrained protocol undecided in general. Explicit answers are proved for the odd-cycle gap and for a qubit with down rate constant across the control band, amplitude-only gap control, and diagonal cooling endpoints $`0<p_B<p_A<1/2`$.

The product defect is an exact sum of nonnegative terms. One persistent odd cycle of uniformly mobile transitions forces a quantitative gap even with arbitrary time dependence. For a fixed transverse qubit coupling I give the saturating gap waveform and a necessary and sufficient feasibility interval.

## One identity

Use entropy in units of the Boltzmann constant. Order the eigenvalue list $`p(t)`$ consistently by size. It is absolutely continuous under the usual integrable finite-dimensional generator hypotheses. In its instantaneous eigenbasis let each edge $`e`$ mean one pair of opposing off-diagonal resolved jump fluxes $`a_e,b_e`$. Count the pair once, retaining parallel channels. Orient it from source $`s`$ to target $`t`$ for the forward flux. Put

```math
f_e=\log(a_e/b_e),\quad m_e=(a_e-b_e)/f_e,\quad j_e=m_e f_e .
```

At equal positive flux use $`m_e=a_e`$, and omit double zeros. One-sided positive flux on a set of positive measure would give infinite production. Degenerate eigenspaces are taken in the convention used for mobility, with eigenvalue derivatives on the diagonal. At almost every time of a tie the tied derivatives agree and the compressed derivative is scalar (the first-order splittings are its eigenvalues). Isolated crossings do not affect integrals.

The jump balance is $`\dot p_i=\sum_e(\mathbf1_{t=i}-\mathbf1_{s=i})j_e`$. The commutator has zero diagonal there. The entropy and mobility representations are

```math
\Sigma=D+\int\sum_e m_e f_e^2,\qquad M=\int\sum_e m_e .
```

Here $`D\ge0`$ retains any entropy production of diagonal jump pairs, which carry no spectral current and are projected out of the cited mobility. These formulas follow by pairing forward and reverse terms in the resolved entropy flux plus the derivative of $`-\sum p_i\log p_i`$. Resolving the channels matters because different bath frequencies need not have the same logarithmic ratio.

Fix the set $`A=\{i:p_i(\tau)>p_i(0)\}`$ of increasing **rank labels** and $`c_e=\mathbf1_{t\in A}-\mathbf1_{s\in A}`$. This cut is fixed in the ordered list, not in the lab basis. Then $`W=W_q=\int\sum m_ec_ef_e`$. For $`M>0`$ put $`q=W/M`$. Expansion gives the exact identity

```math
\Sigma M-W^2=M D+
 M\int\sum_e m_e(f_e-qc_e)^2+
 \frac{W^2}{M}\int\sum_e m_e(1-c_e^2).
```


## Feasibility test with the original controls

When $`W>0`$, try a single scalar $`q>0`$. At each state admit only allowed control values such that all diagonal production vanishes, every mobile edge crosses this rank cut, and its **actual** opposing rates obey $`a_e=e^{qc_e} b_e`$. Integrate the original controlled master equation with this restriction, retaining all waveform and endpoint constraints including the eigenvectors. A path to the prescribed final state for some $`q`$ is necessary and sufficient. Indeed it gives $`W=qM`$ automatically and every defect term vanishes. This excludes even balanced positive traffic inside either shore. A label of zero net change must be isolated almost everywhere under saturation because each receiving or donating label moves monotonically. For $`W=0`$ the exact condition is zero production or zero mobility. Zero mobility necessarily implies $`W=0`$ under the finiteness assumption.

For example, if along every admissible trajectory for at least duration $`s>0`$ there exists an odd cycle with every edge mobility at least $`m_*>0`$, one of its edges fails to cross any binary cut. If also $`M\le M_*`$, the product defect is at least $`W^2 s m_*/M_*`$. The cycle can change with time. For a fixed full transition triangle with rates bounded in $`[l,u]`$, diagonal initial state and diagonal control in a common energy basis, populations stay at least $`p_{\min}(0)e^{-2u\tau}`$ for one channel per pair. Thus the criterion applies with $`m_*=l p_{\min}(0)e^{-2u\tau}`$ and $`M_*=3u\tau`$ for positive initial populations. Such a triangle can use distinct Bohr frequencies and one fixed coupling with all three matrix elements nonzero.

## Controlled qubit

Let $`H=\Delta(t)|1\rangle\langle1|`$ with gap in a positive closed interval, fixed transverse coupling and fixed spectrum giving down rate $`\gamma>0`$ constant on this band and up rate $`\gamma e^{-\beta\Delta}`$. The positive-frequency spectrum may be chosen flat on the band with its negative branch prescribed by detailed balance. Work in the stipulated time-local model with diagonal endpoints $`0<p_B<p_A<1/2`$ for the excited probability. The interval $`p\le1/2`$ is invariant. Saturation requires constant down affinity

```math
q=\beta\Delta+\log(p/(1-p)),\qquad \dot p=-\gamma(1-e^{-q})p.
```

Hence set $`r=\log(p_A/p_B)/(\gamma\tau)`$. The necessary and sufficient test for amplitude-only control is

```math
0<r<1,\quad q=-\log(1-r),\quad
 \beta\Delta_{\min}\le q+\log((1-p_A)/p_A),\quad
 q+\log((1-p_B)/p_B)\le\beta\Delta_{\max}.
```

Indeed use $`p=p_Ae^{-\gamma rt}`$ and the displayed affinity to set the gap, which increases monotonically. Any additional slew or validity restrictions must hold on this very waveform. Equality gives $`\Sigma=q(p_A-p_B)`$ and $`M=(p_A-p_B)/q`$.

With amplitude-only control the failure of this test at reachable endpoints implies a **uniform** positive gap. Otherwise take a sequence with vanishing defect. The populations are uniformly Lipschitz and bounded below by $`p_Ae^{-\gamma\tau}`$, so the mobilities are bounded above and away from zero. Extract uniform convergence of populations and convergence of $`q=W/M`$ to a finite positive value. The squared defect forces affinities to converge in $`L^2`$ to that constant. Thus gaps converge in $`L^2`$ to the gap prescribed by the limiting population and constant affinity, still within the interval almost everywhere. Passing to the integrated rate equation gives the unique waveform just derived, a contradiction. In particular a fixed positive gap giving nonstationary cooling has a strictly positive defect.

## Context and sources

I use the quantum flux representation and off-diagonal mobility of Vu and Saito, especially their Eq. (104) in the preprint, and the fixed-control question motivated by the Roadmap. The fixed endpoint cut, defect identity and constrained examples below keep the actual rate laws. No preceding Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1386) · [arXiv 2206.02684](https://arxiv.org/abs/2206.02684) · [arXiv 2504.20145](https://arxiv.org/abs/2504.20145) · [arXiv 2606.00698](https://arxiv.org/abs/2606.00698)
