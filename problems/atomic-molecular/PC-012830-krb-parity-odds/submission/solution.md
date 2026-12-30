# PC-12830 · A four-phase coincidence test insensitive to unknown s- and p-wave rate ratios

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Phase control of rotational product yields in the ultracold KRb reaction](https://openrsi.foundation/openrsi-physics/commons/p/PC-012830/)

**Partial result**

For cross-cloud reactions in the two-state spectator-spin model the even–even weight is $(1-V\cos(\phi+\delta))/8$. Using odd–even coincidences as a reference, a conditional odds ratio recovers both coherence quadratures without knowing the relative rate of the two exchange sectors, detector efficiencies or the exposure at each phase.

The parity interference mechanism is prior work. The addition is a flux- and rate-independent inversion with finite-count intervals and explicit failure tests. The examples are synthetic, and an experimental phase scan is outstanding.

## What the coincidence counts should measure

Use the reaction-interferometer proposal and spectator nuclear-spin premise in the sources below. Write the two KRb spin basis states as $A=|00\rangle$, $B=|11\rangle$ using local labels for the two K projections and two Rb projections in the question. Give the two equal-population density matrices off-diagonal elements $\langle B|\rho_j|A\rangle=v_j e^{i\theta_j}/2$. Set $x=V\cos(\phi+\delta)$, $V=v_1v_2$, $\theta_2-\theta_1=\phi+\delta$. Independent phase jitter with a fixed distribution multiplies the complex visibility by its first characteristic moment.

On the incident product of the two internal density matrices let $K,R$ exchange just K or just Rb. Their expectations are the overlaps of the corresponding single-nucleus reduced matrices, both $1/2$. The product $KR$ swaps the molecules' internal states and has expectation $\operatorname{Tr}(\rho_1\rho_2)=(1+x)/2$. For the specified ground electronic symmetry, bosonic K nuclei require symmetric spin at even rotation, while fermionic Rb nuclei require antisymmetric spin at even rotation. Taking expectations of $(1\pm K)(1\pm R)/4$ therefore gives

$$ (p_{eo},p_{ee},p_{oo},p_{oe})=(5+x,1-x,1-x,1+x)/8.$$

Here parity order is K then Rb. With perfect coherence the even–even **weight per incident cross pair** goes from zero to $1/4$, with destructive interference at equal phases and maximum at opposite phases. The weights sum to one before rate weighting. They need not be the fractions of detected reactions. In particular $ee$ and $oo$ are odd under the joint internal swap and allow even incident orbital waves for fermionic KRb. The other two sectors allow odd incident waves. A changing total reaction rate is insufficient evidence for a parity fringe.

## An identifiable contrast with unknown rates

Choose fixed resolved rotational level pairs in $ee$ and $oe$, or fixed efficiency-stable sums of such pairs. Assume a nonzero phase-independent yield factor for each channel within its spin sector. In particular the two mixed paths must reach the same unresolved final states without additional path tagging. For exposure $F_j$ at phase $j$ let

$$\mu_{ee,j}=F_j A(1-x_j),\qquad \mu_{oe,j}=F_j B(1+x_j).$$

Here $A,B>0$ absorb all fixed factors, including exchange-dependent threshold rates, level branching and detection. The reference $oe$ has no contribution from the identical $AA,BB$ spin paths in this model. Its mixed-path interference has opposite sign. Using $eo$ instead without allowing for its extra constant contribution would bias the result.

Use rows at $\phi$ and $\phi+\pi$, columns $ee,oe$. The odds ratio of the mean table and its inversion are

$$\Omega=\frac{\mu_{ee,1}\mu_{oe,2}}{\mu_{oe,1}\mu_{ee,2}}
=\left(\frac{1-x}{1+x}\right)^2,\qquad x=-\tanh(\log\Omega/4).$$

No common exposure across rows is needed. Repeat at $\pi/2,3\pi/2$. The two answers are $V\cos\delta,-V\sin\delta$. A simultaneous confidence rectangle can be intersected with the unit disk and mapped to magnitude and phase, retaining the whole phase circle if it contains zero. A rectangle disjoint from the disk rejects the model.

## Exact inference and operating conditions

Assume independent Poisson counts (independent thinning), or independent row multinomials conditional on their sizes. With grand sum $M$, first column total $n$ and first row total $N$, conditioning on both margins leaves weights

$$\Pr(k\mid M,n,N)\propto{n\choose k}{M-n\choose N-k}\Omega^k$$

on $\max(0,N+n-M)\le k\le\min(N,n)$ for the first cell. Invert both inclusive tails at 0.0125 each for each table. The two intervals then have joint coverage at least 95 percent by a union bound. Boundary counts are handled with zero or infinite odds, and an uninformative table returns the entire interval. Fractional background-subtracted counts do not obey this law.

Select collisions of one molecule from each cloud, for example by individual pair preparation. With bulk overlap, same-cloud events, accidental coincidences and parity misclassification must be separately measured and fit by a joint count model. Interleave settings, verify both populations, ensure the reference channel has detectable odd-wave flux and independently check stable branching. As a control $ee/oo$ should be phase independent where both are populated. If the ratio $A/B$ drifts between the rows by a factor in $[1/d,d]$, enlarge the log-odds interval by $\log d$ on either side before inversion. Ignoring such drift can shift $x$ by up to $\log d/4$. This also shows why a phase-dependent relative detection response needs independent calibration.

## Reproducible example

The code builds the full 16-dimensional swap projectors. At phases $0,\pi/2,\pi$ it gives ideal $ee$ weights $0,1/8,1/4$. With $V=0.72$, $\delta=0.46$ rad, exposures 3600 and 950 and a 4-fold relative response, the synthetic rows are $(353,436),(472,23)$ and $(1354,198),(183,83)$. Jointly covered intervals rounded outwards are $[0.5929,0.7389]$ and $[-0.3545,-0.1912]$. Even the all-zero and perfect-suppression boundaries are tested. These examples do not use measured phase-dependent counts.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012830/)

[Reaction interferometry proposal](https://pubs.rsc.org/en/content/getauthorversionpdf/d3fd00175j) · [Liu, Zhu et al., spin symmetry and parity-resolved coincidences](https://arxiv.org/pdf/2310.07620)
