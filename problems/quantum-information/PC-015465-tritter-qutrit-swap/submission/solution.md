# PC-15465 · A one-ancilla qutrit swap with a sharp pair-visibility bound and a remote Schmidt-number test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental entanglement swapping that heralds remote photon pairs with Schmidt number at least three](https://openrsi.foundation/openrsi-physics/commons/p/PC-015465/)

**Partial result**

A single ancillary photon suffices in a three-tritter model. The herald probability is $2/9$ per delivered resource set and the corrected target fidelity is exactly $8/9$ times the internal symmetric weight. The sharp pair-visibility guarantee gives Schmidt number three above a mean visibility of $3/4$. A separate remote test counts losses.

No laboratory data. The pair bound requires internal labels uncorrelated with rails. The remote test relies on calibrated local analysis. The heralding probability is conditional on resource delivery.

## Target and assumptions

The operational target [1,2] only requires a heralded state of Schmidt number at least three. This permits a nonmaximal pure output. I obtain probability $2/9$ conditional on ideal delivery of two maximally entangled qutrit pairs and **one** ancillary photon. I give a distinguishability budget, including the three-photon phase, and a separate witness measured on the remote outputs. These are theoretical predictions, without laboratory data.

Assume independent pairs $AB,CD$, each in $\sum_{i=0}^2 |ii\rangle/\sqrt3$ in three rails per photon. The central photons $B,C$ and an independent auxiliary photon $H$ have additional spectral or other labels that are neither processed nor resolved. Their joint internal state $\tau$ factors from all rail variables. The estimates below even allow correlations within $\tau$. Mode-dependent internal labels correlated with the encoded rail require the direct remote test instead.

## All accepted outcomes

Split $H$ equally and coherently into three rails. For each rail $k$, mix $B_k,C_k,H_k$ in a three-port Fourier transform. The amplitude to port $r$ from input $b=0,1,2$ in that order is $\omega^{rb}/\sqrt3$, with $\omega=e^{2\pi i/3}$. Count photons. Accept one photon per rail, retaining the three port indices $r_k$. No remote result enters the herald.

The only assignments are $B$ at $i$, $C$ at $j\ne i$, $H$ at the remaining $k$. With indistinguishable photons their amplitudes on $|ij\rangle_{AD}$ are
$$
\frac{1}{27}\omega^{r_j+2r_k}.
$$
The scale includes two pair amplitudes, one split and three single-photon Fourier amplitudes. Since $r_k=\sum_l r_l-r_i-r_j$, diagonal corrections on $A,D$ with phases $\omega^{2r_i}$ and $\omega^{r_j}$ remove all relative phases. The norm squared is $6/27^2$ per pattern and there are $27$ patterns. Distinguishability leaves this probability unchanged because the assignments have orthogonal remote labels. In the ideal case the corrected coefficient matrix is $(J-I)/\sqrt6$, with $J$ the all-ones matrix. Its singular values are $(2,1,1)/\sqrt6$.

This uses the minimum number of extra photons for passive optics and destructive counting with no initially shared auxiliary entanglement between $B$ and $C$. With only those two photons, every refined two-click amplitude is a sum of the two outer products obtained by assigning the inputs to the clicks. It has rank at most two, including repeated clicks. Vacuum extensions, refining discarded outputs and mixing outcomes preserve the Schmidt-number ceiling. This familiar obstruction is part of the problem background.

## A sharp pair-test bound for the chosen fidelity

Let $U=2J/3-I$, a real orthogonal reflection, and target the state with matrix $U/\sqrt3$. Let $P_\pi$ permute the three internal factors into rail order. After the port corrections the six-by-six remote density matrix in assignment labels has entries
$$
\rho_{\pi,\sigma}=\frac16\operatorname{Tr}(P_\pi\tau P_\sigma^\dagger).
$$
Indeed each ordered assignment routes the internal factors without changing them and tracing the detectors takes the overlap. Every occupied position of the target has amplitude $2/(3\sqrt3)$. Since $\sum_\pi P_\pi=6\Pi_+$, where $\Pi_+$ projects onto totally symmetric labels, the fidelity is
$$
F=\frac89\operatorname{Tr}(\Pi_+\tau)
=\frac4{27}\big(1+S+2\operatorname{Re} z\big).
$$
Here $S$ sums the three swap expectations and $z$ is the expectation of either oriented three-cycle. The latter is sensitive to the triad phase [4]. The alternating projector $\Pi_-$ gives the useful cancellation
$$
\Pi_+-\Pi_-=\frac13\sum_{a<b} P_{(ab)},\qquad F\ge \frac{8S}{27}.
$$
The inequality is exact if internal labels span two dimensions. For independent pure photons, two identical and one with squared overlap $v$ against them, $S=1+2v$, so the guarantee is sharp throughout $1\le S\le3$. Each swap expectation equals one minus twice the coincidence probability in a matched balanced two-input interference control, by resolving the two permutation symmetries. Thus mean pair visibility above $3/4$ suffices, provided the controls transfer to the heralding experiment. This is a sufficient threshold for this fidelity witness. Neither pairwise distinguishability alone nor a source model certifies the actual remote data.

## Direct test on the heralded pairs

Every normalized coefficient matrix of rank at most two has overlap squared at most $2/3$ with $U/\sqrt3$ by the singular-value bound. Convexity gives the mixed-state test. Undo $U$ on $A$. Choose uniformly among the computational basis and the three bases
$$
b_{ms}(j)=3^{-1/2}\omega^{mj^2+sj},\quad m,s,j\in\mathbb Z_3,
$$
using a basis on $A$ and its conjugate on $D$. For a qutrit pair the equal-label probability is $(1+3F)/4$. To see this, the four bases are mutually unbiased by summing the squared modulus of a quadratic Gauss sum over index differences. Their traceless diagonal operator spaces are mutually orthogonal and fill the eight-dimensional traceless space. Under vectorization each equal-label sum projects onto one full diagonal space. Summing therefore counts the identity direction four times and each traceless direction once.

Require a trusted, basis-independent local filter into the specified single-photon qutrit spaces before ideal analysis. Count failures as zero against **all** heralds. The null equal-label probability is then at most $3/4$, since local filters preserve Schmidt number. Equivalently a basis-dependent real analyzer needs a calibration bounding its average success effect above the ideal filtered effect by at most $\epsilon I$ on the entire allowed space, including multipair events. With $M$ independent heralds, observed equal-label fraction $\hat p$ and independent uniform setting choices, reject the null at one-sided level $\alpha$ if
$$
\hat p-\sqrt{\log(1/\alpha)/(2M)}>3/4+\epsilon
$$
by Hoeffding's inequality. The ideal prediction is $11/12$ so a state-independent remote joint efficiency above $9/11$ suffices asymptotically at zero calibration error. Real pair generation, higher emissions, central and remote loss, calibration and measured confidence intervals remain experimental requirements.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015465/)

[1] Erhard, Krenn and Zeilinger, [Advances in high-dimensional quantum entanglement](https://arxiv.org/abs/1911.10006).

[2] [Entanglement swapping in high dimensions with only linear optics](https://arxiv.org/abs/2509.02817).

[3] Luo et al., [Quantum Teleportation in High Dimensions](https://arxiv.org/abs/1906.09697).

[4] Menssen et al., [Distinguishability and many-particle interference](https://arxiv.org/abs/1609.09804).

## Prior work on this problem

The review [1] and proposal [2] motivate the remote-state requirement. The two-photon rank obstruction and ancillary qutrit teleportation [3] are prior art. I target a nonmaximal swap output, derive its dependence on three-particle interference [4] and give a tight lower bound on this protocol's fidelity from pair controls. No earlier Commons solution was located.
