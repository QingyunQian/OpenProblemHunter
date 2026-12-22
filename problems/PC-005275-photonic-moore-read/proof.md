# Finite rotating-frame Moore–Read model and an ideal exchange-order discriminator

Partial solution in the specified ideal finite rotating-frame model. Realization of the hopping and selective losses together with preparation, nondestructive tests and readout in one circuit remains open.

## Revision and scope

### What the commutator trace measures

Use the two-dimensional pinned subspace and a two-dimensional noiseless reference. In the mathematical model prepare the maximally entangled vector $|\Phi\rangle$ in a known initial frame. Apply either $AD$ or $DA$ to the first factor, where $A,D$ are the two polar-unitary exchange products of Section 4. The output overlap in modulus is
$$c=|\mathrm{Tr}[(AD)^\dagger DA]|/2=|\mathrm{Tr}(ADA^\dagger D^\dagger)|/2.$$
Project onto the first predicted output and guess that order on success. Its error is zero for the first order and $c^2$ for the second. Thus the equal-prior success is $1-c^2/2$, above 0.925 for the reported 320-step value $c=0.386556$. Even an upper bound $c\le0.4$ would give 0.92. If each prepared output differs in trace distance by at most $e$ and the implemented binary effect differs in operator norm by at most $d$, the success decreases by at most $e+d$ by the variational definition of trace distance.

This calculation separates a gauge-invariant logical prediction from physical feasibility. It presumes coherent reference preparation and a joint output projection. The polar products do not automatically describe a sequence of lossy projections with state-dependent success, and the reported numerical refinement is not a hardware error bound. We have not implemented these logical operations, a coherence-preserving occupation filter, or a compatible selective-loss circuit.

This answers the theoretical construction in [PC-5275](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5275). The array is a programmable two-dimensional spherical graph of resonators with complex links, including non-nearest links. It requires synthetic hopping, tunable nonlinearities and monitored loss or equivalent number filtering. We give the target rotating-frame model, a route to it, a heralded preparation, explicit errors to control and a noncommuting exchange diagnostic. This is a finite-device design and simulation, not an experimental claim or a thermodynamic gap claim.

## 1. Physical occupation ladder

Use a linear oscillator shunted by two oppositely biased Josephson contributions with different participations. In bare oscillator units the single-mode model is

$$ h=n+E\cos(xX)-F\cos(yX),\qquad X=a+a^\dagger,\quad x=0.35,\quad y=0.70. $$

A half-flux bias reverses the first sign relative to an ordinary Josephson potential. A linear inductance supplies confinement. The assumption is independently selectable phase drops (e.g. transformer participation) and elimination of the coupler modes. For ordered eigenenergies define $W(n)=e_n-e_0-n(e_1-e_0)$. In first order the diagonal of a cosine is $e^{-x^2/2}L_n(x^2)$. Choosing $Fe^{-y^2/2}y^4=Ee^{-x^2/2}x^4$ cancels $W(2)$ and leaves

$$ U_3=W(3)=Ee^{-x^2/2}x^4(y^2-x^2)/6>0. $$

The derivative of $W(2)$ with respect to $F$ at zero is nonzero, so an exact cancellation curve exists near the linear oscillator by analytic perturbation theory. The signs for occupations 4 through 6 are also positive there by the same Laguerre expansion. The two-body-free tuning needs only be exact in the ideal construction.

For a finite design point, diagonalization at $E=0.3$ gives $F\simeq0.0226430444463$ and $U_3\simeq0.00027994647$ in bare units, about 1.40 MHz in ordinary frequency if the bare frequency is 5 GHz. Cutoffs 24, 40 and 60 agree at the displayed energy precision in [the run](check_output.txt). The ratios $W(n)/[\binom n3 U_3]$ for $n=3,4,5,6$ are 1, 0.95983, 0.92120 and 0.88412. Positivity through six is sufficient by total-number conservation. Higher local terms need not vanish.

Use the dressed levels as an occupation ladder. An uncorrected linear port gives adjacent matrix elements divided by $\sqrt n$ ranging from 1.013377 to 1.012145. For a calibrated port take a linear combination of six odd quadratures $\sin(s_jX)$ with $s_j=0.15,0.6,1,1.4,1.85,2.4$. The six adjacent transition constraints have a nonsingular coefficient matrix. [lattice.py](lattice.py) solves for the coefficients, about $(7.4522,-0.3152,0.08038,-0.01987,0.003482,-0.000347)$. The condition number is about 2438. This is a demanding multitone or multibranch coupler specification. In the weak-nonlinearity limit nonsingularity follows from the different degrees 0 through 5 of the adjacent Laguerre polynomials in $s_j^2$ after removing a nonzero column factor.

A coupler between such ports can be expanded into sums of cosines of phase sums and differences. Modulate at the difference of distinct site carrier frequencies with the desired phase. Choose carriers with no other integer resonances through the retained levels. In the rotating-wave limit this selects the adjacent raising and lowering product. Include all small $W(n)$ as rotating-frame energies instead of resolving individual nonlinear splittings. On the finite truncation the omitted oscillatory terms have vanishing integrated effect over any fixed interval in slow units as all couplings and nonlinearities scale down at fixed nonzero unwanted detunings (integrate each oscillatory interaction-picture term by parts). Carriers may be chosen first and the local nonlinear scales matched by the bias parameters. This specifies the model limit. Actual use requires calibration and suppression of out-of-manifold leakage.

## 2. A finite lattice with an exact clustered kernel

Let the flux be $d$, with $d+1$ degenerate band orbitals. Use $d+1$ Gauss–Legendre nodes $x_i$ on $[-1,1]$ and $d+1$ equally spaced azimuths $\phi_j$. A site $s=(i,j)$ has area fraction $w_s$ equal to its quadrature weight divided by $2(d+1)$. Define

$$ f_k(x,\phi)=\sqrt{\binom dk}\left(\frac{1+x}{2}\right)^{(d-k)/2}
 \left(\frac{1-x}{2}\right)^{k/2}e^{ik\phi},
\qquad V_{sk}=\sqrt{(d+1)w_s} f_k(x_i,\phi_j). $$

Azimuthal orthogonality and the beta integral give $V^\dagger V=I$. Use static one-photon matrix $\Delta Q$, $Q=I-VV^\dagger$, and onsite energies $W(n_s)$. The link phases come from spin-coherent overlaps; the loop phase is the monopole flux up to the charge-orientation convention. The hopping magnitude decays as $\cos^d(\theta/2)$ with angular separation $\theta$ apart from weights. The site matrices in [lattice.py](lattice.py) specify every link.

In the six-photon sector both terms are positive. A zero state must be in the band with no triple occupancy. A band wavefunction is a symmetric spinor polynomial of degree $d$ per particle. Holding three coordinates equal, its degree there is $3d$. More than $3d$ distinct sample points force an identically zero coincident polynomial if all site triples vanish. The other coordinates are resolved by the isometry. Conversely any such polynomial has zero energy. This is exact even at finite band splitting.

For the explicit spectral test put

$$
 A_{r,k}=\sum_{i_1+\cdots+i_r=k}
 \sqrt{\frac{\prod_\nu\binom d{i_\nu}}{\binom{rd}k}}\,
 b_{i_1}\cdots b_{i_r},
 \qquad H_r=\sum_k A_{r,k}^\dagger A_{r,k}/r!
$$

with $b_i$ canonical band annihilators. The matrix $T_{sk}=((d+1)w_s)^{3/2} f_k^{(3d)}(s)$ relates $A_{3,k}$ to site triplets. Thus on the band $\sum_s\binom{n_s}3\ge\lambda_{\min}(T^\dagger T)H_3$. Superscript $3d$ means substitute that flux in $f$. Direct diagonalization in angular-momentum blocks gives

| flux | band dimension at six photons | zero modes | first positive $H_3$ eigenvalue |
|---:|---:|---:|---:|
|3|84|0|1.928571|
|4|210|1|0.950649|
|5|462|10|0.807721|
|6|924|50|0.767783|

At $d=N-2=4$ the unique zero is the bosonic Moore–Read polynomial. Indeed symmetrize the product of two squared Vandermondes, one on each group of three, in spinor brackets. It has degree four per coordinate and every triple forces a repeated coordinate in one group. It is nonzero, for instance at three separated double clusters. The measured pair contact in the normalized zero state is $\langle H_2\rangle=3.92012$ while triple contact vanishes. Two photons really can coincide. This distinguishes the state from a pair-avoiding Laughlin state. In the 25-site array $\lambda_{\min}(T^\dagger T)>0.00620$.

For a conservative gap estimate write $P$ for the many-photon band projector, $B=\sum_s\binom{n_s}3\le20I$ and $N_{\rm out}=d\Gamma(Q)$. For $\psi=p+q$ split by $P$,

$$
 \|B^{1/2}p\|^2\le(1/a+20/b)
 [a\|B^{1/2}\psi\|^2+b\|q\|^2]
$$

by weighted Cauchy–Schwarz. The Hamiltonian with $\Delta=10U_3$ dominates $U_3(10N_{\rm out}+0.88 B)$. Reserve $5N_{\rm out}$ and use $a=0.88,b=5$. Orthogonal to the target the resulting lower estimate is $0.00114 U_3$, using the numerical frame and parent gaps above. It is deliberately conservative.

## 3. Preparation with an error budget

Inject two photons into each of band orbitals 0, 2 and 4 by a passive interferometer from three two-photon inputs. The overlap probability with the target is 0.167930. Monitor one-photon removal from an orthonormal set of out-of-band modes with rate $20\gamma$, and three-photon removal at each site with jump $\sqrt{\gamma/6}\,a_s^3$. These are frequency-selective losses into auxiliary ports, with a three-to-one converter for the triplets. Alternatively postselect final photon number six if all failures are losses. The no-jump generator has anti-Hermitian part $-i\gamma F_0/2$ where $F_0=20N_{\rm out}+B$. The target is dark for both the Hamiltonian and all jumps.

The same estimate with $a=1,b=10$ gives a gap above 0.00196 for $F_0$. The orthogonal component stays orthogonal and its squared norm decays at least as fast as $\exp(-0.00196\gamma t)$. Thus $\gamma t=4450$ suffices for conditional infidelity below $10^{-3}$ with success probability at least 0.167 in the ideal model. Commutativity of the filtering and coherent terms is unnecessary. For uniform unwanted one-photon loss at rate $\kappa$ multiply the success probability by $e^{-6\kappa t}$. Retaining half the ideal yield at that conservative time requires $\kappa/\gamma<2.59\times10^{-5}$. This is a specification, not an achieved lifetime.

The tolerances are important. A relative bias error $10^{-4}$ at the stated point induces $W(2)/U_3\simeq-0.000797$. A residual pure pair term can cost as much as $15|W(2)|$ in norm. For a perturbation below one tenth of the conservative Hamiltonian gap, a pair-only error budget would require $|W(2)|/U_3<7.6\times10^{-6}$. Other errors must be charged separately. If the filter is accurate, one can turn off coherent terms during the dissipative projection in the ideal model. For a residual bounded generator error $\delta$ between two contractive no-jump evolutions the unnormalized state error is at most $\delta t$ by Duhamel. The design does not assert current hardware meets these conservative bounds.

## 4. Resolving a non-Abelian degree of freedom

In the 49-site version use $d=6$. In the 50-dimensional triple-free space impose the four pair-zero conditions

$$
 \left(\sum_{j=0}^6 \sqrt{\binom6j}\,z^j b_j/(1+|z|^2)^3\right)^2\psi=0,
 \qquad z=1,i,-1,-i .
$$

Each condition depletes a pair at a position, as appropriate for one elementary hole. The surviving dimension is two. The two-dimensional projector, including its dependence on these positions, can be tested by rotating the corresponding single-particle mode to a readout port and testing for occupation below two. Interleave those tests with the band and triple tests. For each fixed point configuration the repeated product of these orthogonal projections converges to the intersection projector: in finite dimension its restriction away from the intersection contracts strictly in norm, since equality would require membership in every range. This supplies a projective route without assuming an ideal moving multi-site potential.

For neighboring starting positions $a,b$, move them along $(a+b)/2\pm (a-b)e^{i\pi u}/2$ for $0\le u\le1$. Do this separately for pairs (1,2) and (2,3). If $U_j$ has orthonormal columns spanning the pinned space at step $j$, take the ordered product of the polar unitaries of $U_j^\dagger U_{j-1}$ with identical initial and final frame. Call the two products $A,D$. Changes of frames cancel, leaving a common conjugation. A scalar commutator would require $|\operatorname{Tr}(ADA^\dagger D^\dagger)|/2=1$.

| steps per exchange | normalized absolute trace | minimum sampled positive projected pair energy | worst input survival for raw projections |
|---:|---:|---:|---:|
|40|0.384161|0.215152|0.6741|
|80|0.385987|0.215142|0.8211|
|160|0.386442|0.215098|0.9061|
|320|0.386556|0.215098|0.9519|

The last column uses actual overlaps without polar normalization, taking the smaller squared least singular value of the two products. The energy is for the sum of four squared pair annihilators divided by two, restricted to the zero manifold. The exchange matrices change by at most 0.000202 in Frobenius norm at the last refinement. This is a finite noncommuting geometric response. No quantization of macroscopic braid matrices is inferred from six photons. Both the clustered state and its four-hole projector are specified independently of any thermodynamic extrapolation.

## Prior work and incremental content

[Hafezi, Adhikari and Taylor](https://arxiv.org/abs/1308.0225) already proposed three-body circuit interactions and Pfaffian physics. [The photonic experiment](https://arxiv.org/abs/2401.17022), [lattice parents](https://arxiv.org/abs/2609.25585), [thin-torus digital preparation](https://arxiv.org/abs/2608.05140), [pinned Moore–Read transport](https://arxiv.org/abs/1001.1930) and [lattice quasiholes](https://arxiv.org/abs/1807.11222) are relevant precedents. Our contribution is the combined finite analog design: explicit two-cosine and port calibration, exact sampled spherical kernel with positive higher terms retained, a quantitative heralding filter, and a numerical projective four-hole test in the same lattice family.
