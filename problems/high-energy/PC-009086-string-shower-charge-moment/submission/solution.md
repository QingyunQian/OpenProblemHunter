# PC-9086 · An endpoint subtraction and shower handoff for parity-odd identified-hadron energy moments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Matching a quantum-simulated string-breaking process to a parton shower](https://openrsi.foundation/openrsi-physics/commons/p/PC-009086/)

**Full solution**

For a color-singlet current preparing moving light-quark endpoints, I construct a signed inclusive interface from a real-time string calculation to a virtuality shower. Charge-odd hadron moments eliminate the gluon channel. A real-minus-virtual inverse evolution removes the simulated endpoint cascade above the cutoff. I give the generator weight, the explicit energy-squared exponent, cancellation to all leading collinear logarithms and a two-preparation validation test.

The interface predicts specified one-particle inclusive observables at leading power and leading timelike collinear logarithmic accuracy. It requires a continuum QCD current preparation or its matched equivalent and a perturbative cutoff. It does not claim an exclusive probability distribution, a numerical real-time QCD result or a matching of arbitrary classical external endpoint sources.

## Preparation and observable

I give a QCD matching prescription for one class of inclusive shower observables. Consider a current with nonzero vector and axial couplings to a specified light flavor $a$, produced by a source with nonzero parity analyzing power. One can prepare the two current insertions separately and take their interference. This creates the singlet $a\bar a$ channel with moving dynamical endpoints. A beam direction is specified by the source polarization tensor. In a real-time calculation prepare a narrow timelike packet at rest with invariant mass $Q_s$, evolve including radiation and string breaking, and measure the asymptotic moment of identified color-singlet hadrons. Take the infinite-volume and continuum limits with a renormalized current and the same decay convention as the target observable. The packet spread can tend to zero. An uncalibrated prescribed classical trajectory is not equivalent to this preparation.

Let $c$ be the cosine of the hadron angle to the beam, $x=2E_h/Q_s$ and $h$ a non-self-conjugate species, for example $\pi^+$. Normalize by the inclusive Born rate $\sigma_B$. In the Born quark angular law define
$$b_a=\frac1{\sigma_B}\int_{-1}^1 c\,\frac{d\sigma_B^a}{dc}\,dc\ne0.$$
The antiquark has the opposite first moment. Measure
$$M_N(Q_s)=\frac{1}{2 b_a\sigma_B}\int dc\,dx\, c\,x^{N-1}
\left(\frac{d^2\sigma^h}{dc\,dx}-\frac{d^2\sigma^{\bar h}}{dc\,dx}\right),\quad N=3,4,\ldots$$
by summing over **all** identified particles per event. If events are normalized to the actual total rate, multiply by $\sigma_{\rm tot}/\sigma_B$. An independently normalized calibration using that total rate differs only beyond leading logarithms. Fix $N$ small, principally $N=3$. The extra powers suppress the region of very small energy fraction. We do not use an unweighted multiplicity sum rule or require assignment of a hadron to one end of the string.

## Why one input suffices

Use leading-power single-inclusive timelike collinear factorization at fixed Mellin index. Its hypotheses here are a hard color-singlet point source, inclusion over the rest of the event, no small transverse-momentum cut, and a relativistic identified hadron in the fragmentation contribution. Inclusiveness cancels unresolved final-state soft exchanges in the hard coefficient and collects the collinear attachment into the future Wilson line of the ordinary fragmentation correlator. In the convolution $x=yz$ the Mellin moment factors into the parton energy moment and the fragmentation moment. Hadron mass and low-energy power corrections are outside this leading-power description. One can bound contributions from $x<\xi$ to the energy-weighted sum by $2\xi^{N-2}$ per event before normalization, using energy conservation. Taking $N$ large with $Q_s$ would require a separate endpoint analysis.

Write
$$D_N(\mu)=\int_0^1 z^{N-1}[D_a^h(z,\mu)-D_a^{\bar h}(z,\mu)]\,dz.$$
At tree hard order the quark contribution to the numerator is $b_a\sigma_B D_N$ and the antiquark contributes the same by charge conjugation. A gluon has zero odd fragmentation combination. Pair production off gluons also cancels in this projection at leading collinear logarithmic accuracy. Thus in a massless, fixed-flavor theory the only evolving line needed at this accuracy is the net valence line. The hard coefficient at scale $Q_s$ is one at tree level. Finite hard terms, including hard large-angle radiation, require an additional matching coefficient beyond the accuracy claimed. The physical simulation remains inclusive over them.

## Derive the overlap in shower variables

Choose a timelike virtuality-ordered shower, stopping at virtuality $Q_0^2$, with $Q,Q_s\gg Q_0\gg\Lambda_{\rm QCD}$. Use energy fractions in the collinear limit. In a layer $d\log t$ the tagged quark retains fraction $z$ with real probability
$$d\mathcal P=\frac{\alpha_s(t)}{2\pi}C_F\frac{1+z^2}{1-z}\,dz\,d\log t,$$
where $\alpha_s(t)$ denotes the coupling at squared scale $t$. Use the same soft resolution on both sides, for instance $1-z>\rho$, and the unitary no-branching probability. For the moment the real term multiplies by $z^{N-1}$, the no-emission term subtracts one. Consequently
$$p_N=C_F\int_0^1\frac{1+z^2}{1-z}(z^{N-1}-1)\,dz
=C_F\left(\frac32-2H_N+\frac1{N(N+1)}\right).$$
Here $H_N$ is the harmonic sum. The omitted interval has effect $O((N-1)\rho)$ and can alternatively be kept in both evolutions. In particular $p_3=-25 C_F/12$, and continuing the kernel to $N=1$ gives zero for the conserved tagged line. The latter check does not make the physical unweighted hadron count a conserved charge.

The strongly ordered independent collinear layers exponentiate. In the stated convention
$$U_N(A,B)=\exp\left[p_N\int_{B^2}^{A^2}\frac{dt}{t}\frac{\alpha_s(t)}{2\pi}\right]
=\left(\frac{\alpha_s(B^2)}{\alpha_s(A^2)}\right)^{2p_N/\beta_0},\quad
\beta_0=11-2n_f/3.$$
The last form uses one-loop running in SU(3). The leading timelike nonsinglet kernel is precisely the real-minus-virtual generator just derived. Thus factorization of the simulated current gives $M_N(Q_s)=U_N(Q_s,Q_0)D_N(Q_0)$ at this order. The valence projection is what permits the scalar inverse. In an unprojected measurement the gluon and flavor columns cannot in general be inferred from a single singlet sample.

## Handoff and cutoff cancellation

Hand to the shower the signed number
$$d_N(Q_0)=U_N(Q_s,Q_0)^{-1}M_N(Q_s)$$
for each moment, species, flavor and decay convention, together with its statistical covariance, obtained by applying the same diagonal inverse on both sides of the covariance. This input includes unresolved perturbative evolution below $Q_0$ and hadronization. It is stripped of resolved collinear evolution above $Q_0$. At target energy $Q$, for an event generated with the Born angular law, record the surviving valence quark and antiquark at the cutoff. If their energy fractions relative to $Q/2$ and angle cosines are $y_\pm,c_\pm$, fill the normalized histogram with
$$w_N=d_N(Q_0)\frac{c_+ y_+^{N-1}-c_-y_-^{N-1}}{2b_a}.$$
Use the parent collinear direction in a leading-log implementation. Gluon branches carry no such signed weight. Shower averaging yields
$$\langle w_N\rangle=U_N(Q,Q_0)d_N(Q_0)=U_N(Q,Q_s)M_N(Q_s).$$
This predicts a different hard scale from the simulation. Differentiation with respect to $\log Q_0^2$ gives factors $-\alpha_s p_N/(2\pi)$ and $+\alpha_s p_N/(2\pi)$ on the shower and the input respectively, so their derivatives cancel. The same holds with a common finite resolution in the scalar evolution. At one emission the subtraction is explicitly $-p_N\alpha_s\log(Q_s^2/Q_0^2)/(2\pi)$ times the simulation moment. Attaching the raw moment would leave the duplicated interval and an uncancelled derivative. At all leading logarithms the semigroup proves the cancellation even for a vanishing or negative moment.

A separate validation uses two independently prepared string energies $Q_s,Q_s'$. The residual
$$M_N(Q_s')-U_N(Q_s',Q_s)M_N(Q_s)$$
must vanish at this accuracy, with finite hard coefficients, subleading evolution, power effects and simulation errors allowed. This test of the endpoint preparation is independent of varying the nominal handoff scale. A simulation with a lower ultraviolet cutoff, unmatched external Wilson-line source or a reduced-dimensional collinear kernel needs its own preparation coefficient before this QCD inverse can be used. The weights above give an inclusive generator interface for the specified class of observables. An exclusive hadron sampler would need substantially more information than these moments.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009086/)

- [PC-009086, expert prompt in shard 454](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/454.json) and [quantum simulation of hadronization white paper](https://arxiv.org/abs/2611.00214).
- [Cutoff matching in cluster hadronization](https://arxiv.org/abs/2404.09856) for the distinction between changing the shower cutoff and changing the input.
- [PDG fragmentation review, Sec. 19](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-frag-functions.pdf#page=1) and [asymmetric fragmentation coefficients](https://arxiv.org/abs/hep-ph/9609379) for the physical angular projection and the existence of finite hard corrections.

## Prior work on this problem

No matching issue or posted solution was found. The workshop white paper and cutoff studies motivate the separation. I use ordinary nonsinglet single-inclusive factorization to specify an observable for which the subtraction and a signed generator interface can both be given analytically.
