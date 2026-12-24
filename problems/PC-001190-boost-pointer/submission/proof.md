# Weak sequential readout of a bounded local one-point function along a boost orbit

Operational accessibility of a bounded local vacuum one-point function along a fixed finite-acceleration orbit where the apparatus fits.

Assume a unique translation-invariant ray per vacuum sector and a bounded local observable with distinct vacuum means. A single pointer with a sequence of weak kicks reads those means with vanishing state disturbance in the stated limit. This gives no general conclusion about transition rates of detectors sensitive to two-point functions.

## Operational content and hypotheses

Work in units $c=1$. In each vacuum representation assume strongly continuous Poincare covariance, an invariant vacuum vector $\Omega$ and a one-dimensional translation-invariant subspace. Use the same bounded self-adjoint local observable $A$ in both sectors with different expectations $a$. The observable must fit inside the wedge. Internal symmetry breaking detected by a smeared condensate may be tested with a bounded spectral function when its expectation differs between phases, since different probability laws differ on some bounded test. In a gauge theory only physical observables qualify. No gauge-variant expectation is assumed measurable.

Fix any proper acceleration $\alpha>0$ and proper sampling interval $\tau>0$. Boost a small apparatus about the wedge edge, centered on the orbit of radius $1/\alpha$. Write $U$ for one boost by rapidity $\alpha\tau$. Take the local observable within the apparatus, with stroboscopic translates $A_j=U^j A U^{-j}$. For an extended tube the central clock fixes the interval. The claim is for any finite orbit on which the chosen measurement fits. Local scalar one-point differences that persist under arbitrarily small normalized smearings allow this at every acceleration.

## Why discrete boosts suffice

A vector fixed by $U$ has a finite translation spectral measure invariant under the discrete boost. In light-cone momentum coordinates the action dilates one component by $e^{\alpha\tau}$ and contracts the other by its inverse. Disjoint dilated copies of every fundamental annulus force zero measure away from each component's zero set. In particular the measure is supported at zero energy and zero longitudinal momentum. With the usual relativistic positive-energy spectrum condition (support in the closed forward cone, assumed here), this is the origin. Uniqueness gives $\ker(U-I)=\mathbb C\Omega$. Consequently

$$\epsilon_l=\left\|l^{-1}\sum_{j=1}^l(A_j-a)\Omega\right\|\longrightarrow0.$$

This follows directly by integrating the squared geometric average over the spectral measure of $U$ on $(A-a)\Omega$. Every consecutive block has the same norm.

## Time-ordered readout, including noncommutativity

Use one coherent control qubit initialized along X. On its one branch apply the kicks $e^{-i\lambda A_j/N}$ in increasing time order. This is an ideal sequential localized coupling model. On the other branch do nothing. Compare the ordered product on the vacuum with $e^{-i\lambda a}\Omega$. Partition into blocks of length $l$ plus a remainder. On one block the first-order error on $\Omega$ is at most $|\lambda|l\epsilon_l/N$. The sum of higher-order errors of the two expansions is bounded by $2x^2e^x$ for $x=|\lambda|l\|A\|/N$, by the product series. Telescope against the scalar block products so that every comparison acts on the undisturbed vacuum and subsequent operators preserve norms. The total error is bounded by

$$|\lambda|\epsilon_l+2(N/l)x^2e^x+2|\lambda|l\|A\|/N.$$

Taking $l=\lfloor\sqrt N\rfloor$ proves norm convergence. For two calibrated means choose $\lambda=\pi/|a_1-a_2|$ to make the limiting pointer states orthogonal. No commuting assumption on timelike probes, gap, quasiparticle model or loop expansion enters.

Thus the vacuum phases remain distinguishable even by a single ordered readout. Subtracting an acceleration-dependent multiple of the identity merely rotates both pointer phases equally. A change of operator beyond that is a change of probe requiring its own calibration. This conclusion does not identify every proposed composite operator or make a statement about a different thermal state. It assumes access to coherent weak kicks for arbitrarily long time. The finite model below illustrates the ordered estimate, not the QFT spectrum hypothesis.

## Sources

[Physics Commons PC-1190](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1190) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/59.json)

Background abstract — Symmetry Restoration and Uniformly Accelerated Observers in Minkowski Spacetime (https://arxiv.org/abs/2401.16483)

## Which question this protocol tests

[Unruh and Weiss (1984)](https://doi.org/10.1103/PhysRevD.29.1656) and [Hill (1985)](https://inspirehep.net/literature/213117) already motivate the absence of melting of a vacuum order parameter simply by changing the observer. Covariance fixes the expectation of the transported observable. The local scalar analysis in [arXiv:2401.16483](https://arxiv.org/abs/2401.16483) distinguishes the Rindler-vacuum reference from frame-independent subtraction. Its conclusion for the latter agrees with the fixed-observable premise. [arXiv:2511.03230, Eqs. (23), (24) and Sec. VI](https://arxiv.org/abs/2511.03230) reports scheme-dependent chiral behavior, including restoration at the Unruh relation in one treatment and enhancement in another. An acceleration-dependent subtraction or a different equilibrated state need not represent the same observable in the same vacuum. The argument here does not resolve their gap equations.

The additional statement concerns a **sequence of noncommuting interactions on a single copy**. Equality of the mean of each kick alone gives no bound on the accumulated pointer noise or the disturbance of the field. The discrete boost averaging and ordered-product estimate control both in the weak, long-duration protocol for a bounded one-point observable. No convergence rate uniform in acceleration is assumed.

A stationary transition probe at gap $\omega$ instead samples a switched version of $\int e^{-i\omega s}\langle A(s)A(0)\rangle_c\,ds$. Removing the mean leaves this connected contribution intact. An ergodic limit for the mean does not determine its spectral density at nonzero frequency, its regularity as acceleration varies, or the existence of a threshold for another probe. No such threshold is ruled out by this calculation.
