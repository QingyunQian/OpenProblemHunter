# PC-10452 · Finite-size readout maps and a first-yield consistency identity in a trained solid

**Partial result.** Finite-size QMEP readout description only. Blocking every possible first event restores the unextended return from any initial condition and does not locate memory storage.

I withdraw the causal storage interpretation of freezing. The revised inference concerns the signed set difference of measured maps and an overlap bound.

## Question and diagnostic

I use the quenched mesoscopic elastoplastic model (QMEP) of [Kumar et al., Sec. II and Appendix A](https://blog.espci.fr/spatinet/files/2026/02/Kumar_PRE_2025.pdf). The test below separates three notions often conflated in a map of rearrangements.

* A cell can keep slipping during *training* and return to its old branch at the end of every cycle.
* A cell near threshold at a turning point can *initiate* a response to a previously unvisited strain.
* A cell can *report* the amplitude by returning on one side of a readout contrast and failing to return on the other.

These sets can overlap. The global readout is the mean of the local nonreturn indicators, giving a cell-resolved accounting of the memory signal with no fit and no clustering threshold.

## An endpoint consistency identity

Write $e$ for the training amplitude, $h>0$ for the probe increment, $T$ for the trained zero-strain configuration and $R(a)$ for its clone after $0\to a\to-a\to0$. Let $D(a)$ be the sites where $R(a)$ and $T$ have different branch indices. The Hamming curve is $H(a)=|D(a)|/n$ on $n=L^2$ cells. The two-sided test uses $a=e-h,e,e+h$. Even if the readout at $e$ is imperfect, the exact positive contribution to $H(e+h)-H(e)$ is $|D(e+h)\setminus D(e)|/n$. The negative term is $-|D(e)\setminus D(e+h)|/n$. I call the positive set the outer reporters. The inner reporters use $e-h$ in place of $e+h$.

At $+e$ on the ordinary $R(e)$ path mark the sites of forward strength $\sigma_i^+-\sigma_i\le 2h$. At $-e$ mark those of reverse strength $\sigma_i^-+\sigma_i\le 2h$. Call the union $G_h$. This is determined **before** the extended readout. In particular one can measure it with one ordinary cycle on a copy and no excursion beyond the training range.

**Intervention.** In a new copy undergoing readout at $e+h$, while outside the training interval on each side, immobilize the sites marked at the corresponding endpoint. Restore their original thresholds on reentry. Then the entire final configuration equals $R(e)$ exactly.

Indeed, up to $+e$ the paths coincide. Until the first slip, local stresses change uniformly with slope 2. No unmarked site can yield on the extension and no marked site is allowed to. The return to $+e$ therefore retraces an elastic segment exactly. There is no stored plastic stress change to release when the constraints are removed. The same argument now applies at $-e$ because the entire intervening trajectory is identical. This argument works for every starting state, including untrained states. Because the mask blocks every possible first event, the identity cannot diagnose where training information is stored. Shuffling destroys this first-event coverage even without memory. It does not imply every site on it is necessary or that it is the full set of reporters. Elastic redistribution can make the latter much more extensive.

As a control, repeat this operation using uniformly shuffled cell labels at each endpoint, preserving the respective counts. In that control the two trajectories may separate, so on reentry restore all ordinary thresholds and finish any resulting avalanche before proceeding. An additional replica with empty masks verifies that subdividing the readout at $\pm e$ does not change the final state.

## Model and experiment

The shear modulus is one. Branch $\ell$ at site $i$ has independent positive thresholds on both sides with CDF $1-\exp[-(\sigma/0.1)^2]$. The slip from $\ell$ to $\ell+1$ is uniform from zero to $(\sigma^+_{i,\ell}+\sigma^-_{i,\ell+1})/2$. The return uses its exact negative. A slip of size $z$ adds $zK_{j-i}$ to the stress at site $j$. My periodic lattice discretization of the quadrupolar Eshelby response is

$$
\widehat K(q)=-8\,\frac{p_x^2p_y^2}{(p_x^2+p_y^2)^2},\qquad
p_\alpha=\sin(q_\alpha/2),\qquad
\widehat K(0)=-2.
$$

The mean stress change is $-2z/n$. The code checks the kernel sum, advances to the next instability exactly along elastic branches, then updates the most unstable cell until stable at fixed strain.

I use the two-step preparation in [Kumar et al., Sec. II B and the disorder prescription on p. 18](https://blog.espci.fr/spatinet/files/2022/11/Kumar_JCP_2022.pdf). Six random forced slips per cell on average are followed by 0.8 extremal forced slips per cell, each followed by avalanche relaxation. Extremal means the smallest remaining strength over both signs and all cells. Thresholds are renewed on every transition during preparation. Store the final stresses and thresholds on branch zero and quench the landscape for all subsequent steps.

Each prepared solid and its quenched stacks are shared among three training trajectories. One uses 20 deterministic cycles $0\to e\to-e\to0$. Two others use independent reflected random walks with step 0.004. A walk cycle runs until hitting $+e$, subsequently hitting $-e$, then first returning to zero. Reflection applies at both walls throughout. The specified order ensures a common last approach to the origin. I retain all steps, including purely elastic ones. This is a bounded walk of the type studied by [Mungan et al.](https://arxiv.org/pdf/2409.17096), with fixed target order and no acceleration through elastic intervals. Count a site as persistent if it slips at least once in each of the final four training cycles. Readout is on separate copies, so no earlier probe modifies the next one.

The ensemble uses 72 independent landscapes per size and amplitude, two sizes and three amplitudes. All samples enter the averages, including imperfect returns. The first walk is used for readout statistics and the second for a within-protocol comparison. The primary increment is $h=0.002$. The cyclic test also uses $0.001$.


## Cell maps and measurements

For each realization the program writes row-major binary masks. Each line starts with $L,e/0.004,$ and a seed index. For each of cyclic, walk 1, walk 2 it then gives the persistent mask followed by a probe block (two blocks in order of decreasing $h$ for cyclic). A block contains the shuffled nonreturn count followed by $G_h,D(e-h),D(e),D(e+h)$. Thus both spatial coordinates and signed differences can be recovered. The two exact intervention checks in the program compare all cell indices, cell by cell, before any averaging.

The following are the cyclic means. $H_-,H_0,H_+$ denote the three unmodified readouts. The last column gives the mean shuffled readout minus $H_0$, with its paired standard error across the 72 landscapes. The corresponding difference under the endpoint intervention is zero in **every** trial, including the narrower probe and both walks.

| $L$ | $e$ | $H_-$ | $H_0$ | $H_+$ | $\lvert G_h\rvert/n$ | shuffled excess |
|---:|---:|---:|---:|---:|---:|---:|
|16|.032|.0157|.0003|.0520|.0402|.0517 ± .0040|
|16|.040|.0264|.0039|.0763|.0396|.0754 ± .0067|
|16|.048|.0446|.0092|.0888|.0374|.0805 ± .0074|
|24|.032|.0140|.0005|.0602|.0407|.0577 ± .0026|
|24|.040|.0294|.0009|.0549|.0367|.0557 ± .0032|
|24|.048|.0584|.0435|.0953|.0338|.0498 ± .0056|

At $L=24,e=.040$ the persistent fraction is 32.71%. It accounts for 93.90% of inner reporters and 53.73% of outer reporters. Only 18.61% of outer reporters belong to the endpoint set. For $h=.001$ the latter set shrinks to 1.42% of the sample, contains 11.64% of the outer reporters and remains sufficient. At the low and high amplitudes the corresponding persistent shares of inner reporters are 99.65% and 83.32% for the standard probe. A readout stopping short typically misses some reversals of a persistently active cell. Extending the cycle can instead recruit new cells by redistribution from an initially small set of weak sites. The inner attribution is a count of where the signal is read. Both sets mark readout locations. The intervention does not prove that these locations store the amplitude.

For any mask of size $k$ define the directional pair statistic by counting pairs at each nonzero periodic displacement, dividing the pooled count by the sum of $k(k-1)/(n-1)$ over realizations. The denominator is exact for label shuffling within each realization. Average over the two positive axes, or the two diagonals at $(1,\pm1)$. Here are the values for outer reporters, plus one comparison for persistent activity.

| $L$ | $e$ | axial 1 | diagonal | axial 4 | persistent axial 1 |
|---:|---:|---:|---:|---:|---:|
|16|.032|2.62|1.27|1.69|1.51|
|16|.040|2.34|1.36|1.60|1.25|
|16|.048|2.14|1.21|1.48|1.16|
|24|.032|3.01|1.56|1.89|1.43|
|24|.040|2.96|1.66|1.92|1.24|
|24|.048|2.55|1.55|1.71|1.15|

The axial correlations at distance four exceed even those along the much shorter diagonal. This is inconsistent with a simple monotonically decreasing isotropic profile. The persistent map has positive nearest axial correlations and a deficit along the diagonal in all six cases. These directions coincide with the axes selected by quadrupolar stress transfer. The measurements establish an anisotropic pattern in the lattice model. They do not determine an asymptotic decay law.

## Do the two protocols activate the same soft spots?

Use shared disorder including branch sequences. For two persistent sets $U,V$, compute a pooled Jaccard coefficient $\sum |U\cap V|/\sum |U\cup V|$ and intersection enrichment $\sum|U\cap V|/\sum(|U||V|/n)$. The same comparison between two walks measures the reproducibility naturally available even with the same protocol.

| $L$ | $e$ | cyclic/walk Jaccard | walk/walk Jaccard | cyclic/walk enrichment | cyclic/walk endpoint Jaccard |
|---:|---:|---:|---:|---:|---:|
|16|.032|.520|.433|3.97|.167|
|16|.040|.439|.409|1.85|.049|
|16|.048|.445|.441|1.37|.035|
|24|.032|.453|.457|3.64|.080|
|24|.040|.427|.440|1.86|.031|
|24|.048|.447|.438|1.41|.024|

Thus a common propensity to rearrange is detectable, strongest relative to chance at weak drive. The literal identity of persistently active cells fails. For the larger samples, overlap with a cycle is comparable to overlap with a second walk. Endpoint fragility is much less reproducible in absolute terms. A common global readout does not require common triggering cells. For example at $L=24,e=.040$ walk 1 gives $H_-,H_0,H_+=(.0283,.0124,.0522)$ with only 3.1% Jaccard overlap of its gate with the cyclic one. Its outer pair factors are 3.25, 1.70, 2.04.

The result concerns memory detectable by the specified finite probes in a trained QMEP solid. At high amplitude the walk often has an imperfect return, so the outer contrast there is superposed on a nonzero background. No infinite-time equivalence of protocols, unique minimal support, structural predictor before training, or universal microscopic identity across different materials is assumed.

## A finite-sample bound independent of the intervention

The positive and negative sets in the signed difference obey $|D(e+h)\setminus D(e)|/n\ge H_+-H_0$. In particular at $L=24,e=.040$ the positive set occupies at least 0.0540 of the lattice on average to tabulation precision. The mean endpoint coverage is 0.0367. Even allowing maximal overlap, at least approximately 0.0173 of all cells must be positive reporters outside that mask. This uses only means over the same configurations. The observed overlap gives stronger evidence of separation between maps, without attributing information storage to either one.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010452/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14226#issuecomment-8210514241) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/38a3d796bf7737e18cb5ddf9c599553bb747efd8/problems/soft-matter/PC-010452-memory-cells) · [Sources and checks](README.md)
