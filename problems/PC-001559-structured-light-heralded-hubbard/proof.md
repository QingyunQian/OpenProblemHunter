# Exact reflection-even dimer pulses with two alternative heralded filters

## Revised result

The dimer pulse sequence requires one nonlinear phase operation in the reflection-even sector. The phased resource is a specialization of VanMeter et al. At the quoted quench the one-auxiliary-photon implementation from Sparrow et al. has ideal success 0.16, better than 0.09511585 with our parallel preparation. No optical efficiency record is claimed.

### Which parts survive comparison?

[VanMeter et al., Section II, Eqs. 1–2](https://arxiv.org/abs/quant-ph/0612154) already obtain the product of creation polynomials on Fock inputs and use singular-value normalization and vacuum extension. Taking one photon per column of the binary root factorization gives precisely the parallel preparation below. In our convention the squared largest singular value is the largest Gram eigenvalue. We claim neither a new synthesis principle nor a new general rate theorem. The calculation supplies explicit phases and a resource budget for this pulse sequence.

[Sparrow et al., Appendix F, Eqs. F1–F3](https://doi.org/10.1038/s41586-018-0152-9) already provide a one-auxiliary-photon filter. For the same benchmark put $f=e^{-4i\beta},a=1-\sqrt{1-f},d=0.4,b=\sqrt{d(1-a)}$. The symmetric transfer matrix with diagonal a,d and off-diagonal b has largest singular value about 0.9813 and admits a passive vacuum dilation. The one-count amplitudes for 0,1,2 signal photons are $d,ad+b^2,a^2d+2ab^2=d f$ in the last slot, since $2a-a^2=f$. Hence the success is 0.16 with one auxiliary photon. The 0.2 conditional figure below excludes resource preparation and is not the comparable rate. Including preparation the two-resource-photon scheme loses at 0.09511585.

The model-specific point is the exact XZX compilation in the reflection-even subspace, where the occupation quadratic is a Pauli axis up to a scalar. For a generic pulse with nontrivial relative phase this restricted action is not produced by hopping alone, whose generator there is X. Either implementation supplies the same middle operation with the indicated linear phase. The structured-mode design specifies an ideal encoding and event witness only. It does not establish a lower bound on arbitrary passive networks, a new elementary filter, or equality of devices with loss.

Partial theoretical result for ideal mode conversion, identical photons and ideal number detection. No measured rate or conditional fidelity versus structured-mode count is inferred.

## Revision and scope

### Which operation is new?

The unphased inverse-binomial resource and projection are present in Fiurášek, Massar and Cerf, Fig. 4 and (12–14). Fiurášek (30–31) already gives arbitrary finite-sector number transformations. Combining the earlier scissors and resource preparation of quant-ph/0110138, (4),(20), with the root bound below also gives the coarse probability interval. We do not claim that interval, programmability in general or number truncation as new.

Here the phases enter the coefficients of a creation polynomial. The selected input columns are normalized together by the largest eigenvalue of a two-row Gram operator. This permits all resource photons to enter one passive dilation in parallel. Vacuum postselection on the extra ports prepares the phased resource without assuming the entangled input. More specifically, in the reflection-even two-boson sector the middle $Z$ rotation uses only one site because $(n_1-1)^2$ is one on both bunched states and zero on $|11\rangle$. This compiles an exact continuous dimer time evolution into a single nonlinear herald and passive pulses. No optimality among preparation circuits follows.

### What rate would have to be measured?

If the calibrated true-herald fraction per trial is $p$, the false-accept probability per trial is $f$ on disjoint events, and the true-herald state error in trace distance is $e$, the conditional error is bounded by $(pe+f)/(p+f)$ by convexity. At trial rate $R$ the useful rate is $Rp$. Even if $e=0$, a worst-case guarantee of error at most $\epsilon$ by this estimate requires $f\le p\epsilon/(1-\epsilon)$. The ideal probability below supplies neither $p$ nor $f$ under loss, imperfect overlap or spurious counts. These require a separate mode-resolved characterization.

Qingyun Qian and Huai-Ming Yu

## What is realized

This is an optical circuit design and a numerical demonstration. The primitives are passive interferometers and spatial-mode converters, single photons, vacuum, number-resolving detectors and conditional phase shifts. The outputs are the original structured modes. A successful shot implements a quantum operation on their entire fixed-number Hilbert space. No many-body amplitudes are used to program the general circuit.

Use orthonormal paraxial modes with angular factors $\exp(i\ell_j\phi)$ of distinct integer charges in one beam, for instance $-1,0,1$ for the trimer. Encode site occupation by the photon number of that spatial mode. A unitary sorter sends each charge to a tagged port where a compensating phase plate and radial converter bring the profile to a common interferometer profile. Reverse the conversion on exit, including on a teleported output. Concretely a Fourier splitter into M arms, arm rotations $2\pi k/M$, and inverse Fourier recombination sort consecutive charges by residue. Assume ideal matching of radial, polarization and temporal profiles. Operations below can each be sandwiched between the sorter and its inverse. This implements inter-charge scattering on the single-beam Fock space. The optics supply angular momentum. No conservation of the sum of charges is required.

Let $N\ge2$ denote total signal photons, $M$ the site count, and set $\hbar=1$. Program
$$K=\sum h_{ij} a_i^\dagger a_j,\qquad V=\sum_j U_j n_j(n_j-1)/2.$$
Any Hermitian $h$ works. Triangular elimination by two-mode rotations and phases implements $\exp(-i s h)$, hence $\exp(-i s K)$. This controls local potentials and each bond independently.

## One nonlinear filter, including preparation

For one site take $f(k)=\exp[-i\theta k(k-1)/2]$, $0\le k\le N$. Define
$$S=\sum_{k=0}^N {N\choose k}^{-1},\quad
|R\rangle=\frac1{\sqrt S}\sum_k\frac{f(k)}{\sqrt{\binom Nk}}|N-k,k\rangle_{ab}.$$
Mix the signal and $a$ on a balanced splitter and require all $N$ counts at either one output, zero at the other. For input $|n\rangle$ only $k=n$ contributes. The amplitude for a specified port is $2^{-N/2}\sqrt{\binom Nn}$ up to a known parity factor correctable by a phase shifter. Thus each corrected Kraus operator into $b$ is exactly the desired gate times a constant, even with a reference. The combined success given a resource is $2^{1-N}/S$.

There is no free entangled input assumption. Factor
$$\sum_{k=0}^N f(k) z^k=\prod_{\ell=1}^N(1+r_\ell z).$$
Use the columns $(1,r_\ell)^T/\sqrt{\lambda}$, with $\lambda$ the largest eigenvalue of the unscaled two-row matrix times its adjoint. Append rows given by the positive square root of the missing column Gram matrix and complete the orthonormal columns to a unitary. Inject one photon per selected column. Condition on vacuum in all but the two retained outputs. The creation polynomial is $\lambda^{-N/2}\sum f(k)(a^\dagger)^{N-k}(b^\dagger)^k$. Hence preparation succeeds with $N! S/\lambda^N$. Including both stages, the per-filter probability is
$$p_N(\theta)=2N!/(2\lambda)^N,\qquad
\frac{2N!}{(10N)^N}\le p_N(\theta)\le\frac{2N!}{(2N)^N}.$$
Indeed $\lambda\ge N$ from row one. The $r_\ell$ solve a monic polynomial with all lower coefficients of unit modulus, hence have modulus at most two by the geometric sum bound. The trace then gives $\lambda\le5N$. These are construction bounds, with no optimality claim. They hold for any unit-modulus table with $f(0)=1$. Bypass linear gates.

## A quench worth compiling exactly

Take $h_{12}=h_{21}=-1$, zero diagonal, $U_1=U_2=U$. In the ordered basis $((|20\rangle+|02\rangle)/\sqrt2,|11\rangle)$ the Hamiltonian, less $UI/2$, is $-2X+UZ/2$. Put $d=\sqrt{16+U^2}$ and $x=td/2$. Then
$$\beta=\arcsin(U\sin x/d),\quad
2\alpha=\operatorname{atan2}(4\sin x/d,\cos x),$$
$$e^{i\alpha X}e^{-i\beta Z}e^{i\alpha X}
=\cos x\,I+i(4X-UZ)\sin x/d.$$
Use hopping pulses of duration $\alpha/2$ with the sign implemented by a bond phase. The middle operation up to global phase is $\exp[-2i\beta(n_1-1)^2]$. Use **one** filter with $\theta=4\beta$ and a linear phase $2\beta n_1$. This works for every state in the even sector. The odd doublon phase is not specified by this reduction.

Starting in $|11\rangle$,
$$P_{11}=1-\frac{16}{16+U^2}\sin^2 x,\qquad C_{12}=\langle n_1 n_2\rangle-\langle n_1\rangle\langle n_2\rangle=P_{11}-1.$$
At $t=\pi/4$ varying $U$ from 0 to 8 changes $P_{11}$ from 0 to 0.97373689. The latter uses $\alpha=-1.48471842$, $\beta=-0.33007920$ and has success 0.09511585 from single photons, 0.2 with the resource supplied. A one-step product formula instead gives zero coincidence because $Ut=2\pi$ erases the interaction. Thus the benchmark detects a genuinely bad approximation.

## General accuracy and accepted events

Use $r$ steps of $e^{-isK/2}e^{-isV}e^{-isK/2}$, $s=t/r$, with $\theta_j=sU_j$. Write
$$B=N\|h\|+\max_j|U_j|N(N-1)/2.$$
Both product and target have the same Taylor coefficients through order two. Each third derivative on the real axis has norm at most $B^3$ by unitarity, Leibniz and the number-sector norms. Telescoping gives an operator error at most $B^3 |t|^3/(3r^2)$. This also bounds count total variation by pure-state trace distance and convexity. For a chain with bounded bonds and potentials the row-sum bound on $\|h\|$ is independent of M. For a dense bounded hopping matrix it can grow as M. For target error $\epsilon$ one sufficient step count is the ceiling of $(B|t|)^{3/2}/\sqrt{3\epsilon}$, at least one.

With $m$ active sites, no resource buffering, and a pulse-train attempt rate $F$, the ideal event rate is $F\prod_{j=1}^m p_N(sU_j)^r$. Thus at fixed pulse rate the cost is exponential in $Nmr$ up to the stated explicit bounds. With stocked ideal resources the online factor becomes $(2^{1-N}/S)^{mr}$, requiring replenishment. Each unbuffered attempt budgets $N(1+mr)$ photons. With independent single-photon availability $q$ for each input photon including signal preparation, equal detection efficiency $\eta$, no extra photons, dark counts or internal loss, multiply the ideal rate by $(q\eta)^{N(1+mr)}$. All successful patterns including the final signal count account for every photon. Uniform pure-loss layers traversed by a fixed $n_l$ photons on success give further factors $\prod_l T_l^{n_l}$ for intensity transmissions $T_l$. An extra input preparation overhead can be included in $F$. For nonsymmetric loss these formulas need not hold.

For a conservative calibration diagnostic let the unnormalized accepted channel differ by diamond norm at most $\xi$ from its ideal counterpart with ideal probability $p$. Then success is within $\xi$ of $p$ and for $\xi<p$ conditional count variation gains at most $\xi/(p-\xi)$ by normalization and the triangle inequality. For a circuit of trace-nonincreasing instruments with classical flags, per-element diamond errors add by telescoping. Very small $p$ makes uncharacterized false accepts especially problematic.

## Independent benchmarks

Use
$$h=\begin{pmatrix}.3&-1&0\\-1&0&-.6\\0&-.6&-.4\end{pmatrix},\quad U=(7,5,9),\qquad t=.63.$$
Inputs for the two trimer rows are $|110\rangle,|111\rangle$. The optical calculation expands the transformed creation polynomial for every input and uses the filter amplitudes reconstructed from its single-photon columns. The reference exponentiates the interacting Hamiltonian in number space. At 16 steps the comparison is

|N|M|exact C12|optical C12|count TV|log10 success from singles|
|---|---|---|---|---|---|
|2|2 (dimer above)|−.026263|−.025061|.001202|−30.769|
|2|3|−.179616|−.179114|.000798|−45.987|
|3|3|−.167047|−.166555|.001384|−78.861|

The replay prints $N,M,r$, reference and simulated correlations, count variation and the two log probabilities (including preparation, then supplied resources). It also tests the exact dimer rotation separately. These are floating-point cross-checks. The gate identities and resource bounds are analytic. The very low general rates limit the practical significance of the multi-step examples. No hardware performance is inferred.

## Sources

- [PC-1559](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1559)
- [Structured-mode photonics roadmap](https://arxiv.org/abs/2604.06528)
- [Interacting waveguide photons and number-selective gates](https://arxiv.org/abs/2504.15441)
- [Conditional N-photon resources](https://arxiv.org/abs/quant-ph/0110138)
- [Optical truncation and teleportation](https://arxiv.org/abs/quant-ph/0512257)
- [Resource-state implementation of gates](https://arxiv.org/abs/0908.1476)
- [Related success scaling for nonlinear sign shifts](https://arxiv.org/abs/quant-ph/0410014)

### Additional sources for the revision

[Inverse-binomial scissors](https://arxiv.org/pdf/quant-ph/0304005) · [Finite-number operations](https://arxiv.org/pdf/0910.4104) · [Resource preparation](https://arxiv.org/pdf/quant-ph/0110138)
