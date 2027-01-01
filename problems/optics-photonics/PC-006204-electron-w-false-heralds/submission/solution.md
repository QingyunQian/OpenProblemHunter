# PC-6204 · False-ground tolerance and rate cost for free-electron W-state heralding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Heralded generation of energy-sideband-entangled multipartite free-electron W states from localized atomic two-level systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-006204/)

**Partial result**

At the ideal rate optimum, false-ground to true-ground readout probability must scale as $N^{-2}$ or smaller for the W witness, with asymptotic threshold constant one for perfect coherence. Reoptimizing for tolerance permits $N^{-3/2}$ with threshold constant $1/2$, at a true yield $\exp[-(1+o(1))\sqrt N]$. I give an exact joint criterion for phase and amplitude disorder and a witness that includes false heralds.

The exact expression assumes iid arms and the specified diagonal readout. Additional interactions enter a sufficient trace-norm budget. Synchronization, readout and the electron witness have not been demonstrated here.

## An error budget for the all-ground herald

Ran et al. [1] derive the lossless transfer probability and fidelity, including weighted and detuned examples. Here I compute the **conditional** fidelity when arms fluctuate, the initial excitation may remain behind, and the all-ground readout can be wrong. Optimizing robustness alone has a very different cost from optimizing the true herald yield. I also give a way of estimating the witness without conditioning on the one-excitation electron subspace. This is an analytic result. There are no measured electron data.

Use one propagating packet per resolved arm and denote its sideband changes by $-,0,+$. In the local number-conserving resonant model take the isometry on the two relevant inputs as
$$
 |e,0\rangle\longmapsto a|g,+\rangle+c|e,0\rangle,\qquad
 |g,0\rangle\longmapsto b|g,0\rangle+d|e,-\rangle.
$$
Amplitudes include timing and detuning phases. Use the equal-weight atomic resource with its known phases as the target electron phases. Assume iid arm parameters within a shot, redrawn across shots, and $p=\mathbb E|a|^2=\mathbb E|d|^2\in(0,1)$. The equal probability assumption holds for symmetric two-level rotations in the two sectors. Define
$$
\nu=\frac{|\mathbb E(a\bar b)|^2}{p(1-p)}\in[0,1].
$$
For branch $j$ the desired electron amplitude apart from its input coefficient is $a_j\prod_{k\ne j}b_k$. Thus a true all-ground herald has probability $P_0=p(1-p)^{N-1}$. Its normalized electron state has diagonal $1/N$ and off-diagonal magnitude $\nu/N$ in the single-excitation basis with precisely the target phases. This follows by averaging the **unnormalized** matrix, with two cross factors for two distinct arms. It remains valid for arbitrary within-arm correlations between phase and transition probability.

Let each ground emitter be reported ground with probability $t>0$ and each excited emitter be reported ground with probability $tf$, independently, using a diagonal readout. Take $0\le f\le1$. If $k$ emitters remain excited, the electron total sideband change is $1-k$. For each fixed emitter pattern, different initially excited sites produce distinct electron strings since the electron change vector is the difference between the initial and final atomic excitation vectors. Consequently the generating function for $k$ is
$$
 G(s)=[p+(1-p)s][1-p+ps]^{N-1}.
$$
Only the $k=0$ block overlaps the target. The measured herald probability is $t^N G(f)$, and the target fidelity is exactly
$$
 F=\frac{1+(N-1)\nu}{N D},\qquad
 D=\frac{G(f)}{G(0)}=(1+f/y)(1+fy)^{N-1},\qquad y=\frac{p}{1-p}.
$$
The largest squared Schmidt coefficient of $W_N$ across a cut of size $r$ is $\max(r,N-r)/N$. By convexity the requested violation is **equivalent** in this model to
$$
 D<\nu+\frac1{N-1}.
$$
In particular for fixed transition magnitudes and iid Gaussian phase errors of variance $\sigma^2$ in the relative amplitude $a\bar b$, $\nu=e^{-\sigma^2}$. With no false positives, the exact threshold is $\sigma^2<\log((N-1)/(N-2))$. Common phase jitter cancels for identical arms per shot. Across-arm correlations otherwise require averaging the original products.

## Robustness versus rate

At the source optimum $p=1/N$ and $\nu=1$, one must have $f<1/(N-1)^2$. This scale is sharp since $f=c/N^2$ gives $D=1+c/N+O(N^{-2})$ for fixed $c$, so $c<1$ works for large $N$. Optimizing $p$ instead at fixed $f>0$ to minimize $D$, the log derivative with respect to $\log y$ is
$$
 -\frac{f}{y+f}+\frac{(N-1)fy}{1+fy}.
$$
It increases strictly from $-1$ to $N-1$ and vanishes at the positive root of
$$
 (N-1)y^2+(N-2)fy=1.
$$
For $f=cN^{-3/2}$ this gives $y\sim N^{-1/2}$ and $\log D\sim 2c/N$. The critical constant for $\nu=1$ is $1/2$ in this scaling, with success below and failure above it. The true all-ground probability then has $\log P_0\sim-\sqrt N$. Thus the improved tolerance costs a stretched exponential even before detector inefficiency.

Inter-arm interactions can also be budgeted without dividing a state error by hand. If the actual unnormalized accepted electron state $\tilde R$ obeys $\|\tilde R-R\|_1\le e$ relative to the prediction, it is enough that
$$
 e< t^N G(f)\big(F-(N-1)/N\big)\frac N{N-1}.
$$
This is trace duality with $\Pi_W-(N-1)I/N$. A sufficient bound on $e$ is twice the time integral of the operator norm of omitted Hamiltonian terms in units $\hbar=1$, by Duhamel, trace distance and contractivity of the accepted instrument on Hermitian differences. This requires a norm bound on the actual evolution space.

## Direct data test

Do not discard false-herald electrons by silently renormalizing one-excitation counts. Denote the electron basis strings by $|j\rangle$, and their target phases by $\phi_j$. In a heralded trial choose with probability $1/2$ to measure all energies and report $2/N$ if exactly one electron is up by one bin and all others unchanged, zero otherwise. In the other half choose an unordered pair $i,j$ uniformly. Require all other arms unchanged, assigning zero on failure. Measure on $i,j$ both $X$ or both $Y$ uniformly, in local bases $|0\rangle,e^{i\phi_j}|+\rangle$ at arm $j$, and similarly for $i$. Extend each Pauli by zero outside its two bins. Report $(N-1)$ times the product. The mean is $F$ for **any** accepted state because $(XX+YY)/2$ exchanges the two single excitations and annihilates the other two strings. This requires calibrated sideband-selective rotations or equivalent calibrated observables.

With $M$ independent accepted trials, subtract $(N-1)\sqrt{2\log(1/\alpha)/M}$ and any upward calibration bias from the mean for a one-sided $1-\alpha$ lower confidence bound by Hoeffding. Uncontrolled missing data require a worst-case assignment to bound the mean, or an efficiency model. Reporting the all-ground rate alongside this bound tests both the rate and fidelity predictions. The feasible detuning, cross-arm norm, timing jitter and false-ground parameters in an actual microscope remain to be established.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006204/)

[1] Ran et al., [Heralded Generation of Multipartite Free-Electron W-State Entanglement](https://arxiv.org/abs/2605.17802), especially the local arm dynamics, weighted resources and detuning analysis.

## Prior work on this problem

Ran et al. [1] give the ideal herald law, including weighted and detuned examples. The added calculation includes fluctuating amplitudes and misclassified residual emitters and optimizes the resulting tolerance. No earlier Commons solution was located.
