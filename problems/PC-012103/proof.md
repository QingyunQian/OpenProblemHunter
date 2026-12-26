# A terminating resource bound for preparing a boosted lattice proton

The construction is deliberately expensive. It replaces a vacuum and overlap oracle by a classical spectral calculation with a stopping certificate. It bounds **logical** resources for a specified finite spatial lattice, with untruncated electric fields as the reference. It does not infer a continuum error from the proton's de Broglie wavelength.

## Target

Use natural units, a periodic $N^3=V$ box of side $L=Na$, and Wilson quarks (two massive flavors suffice), at zero theta angle. Take the proton to be the isolated lowest particle in its charge sector at the chosen momenta. More precisely, in the gauge singlet sector of net flavors $uud$, momentum $p_j=(0,0,2\pi j/L)$ and axial quarter-turn eigenvalue $e^{-i\pi/4}$, assume a simple lowest level on the proton branch. The rotation selects the spin-up row, including the lattice orbital action. This spectral identification is physical input. Stability at rest alone would not identify a level at arbitrary lattice momentum. No magnitude for its isolation gap is supplied.

Choose $P=1000$ GeV, $\sigma=10$ GeV, $PL/(2\pi)=j_0$ integral and $\Delta p=2\pi/L\le\sigma/10$. Use $|p_j^z-P|\le 5\sigma$ and $a(P+5\sigma)\le 1/10$. For example take $L=2\pi$ inverse GeV and round $N$ up to meet the second inequality. Write
$$
 \Psi=Z^{-1/2}\sum_j e^{-(p_j^z-P)^2/(4s^2)-ip_j^z z_0}\psi_j,\quad
 Z=\sum_j e^{-(p_j^z-P)^2/(2s^2)} .
$$
This packet has a definite transverse momentum. Set $s=\sigma$ for nominal Gaussian width or solve for exact rms $\sigma$ by bisection. The second central moment increases strictly from zero to the uniform second moment (differentiate with respect to minus the inverse width squared), which exceeds $\sigma^2$. Symmetry fixes the mean exactly. The position $z_0$ is relative to the following phase convention.

Choose a finite collection of trial vectors from the spin, momentum and Gauss projected electric basis, ordered in advance and normalized. Enlarge it if necessary. Select the first in this finite list **certified** by the test below, with deterministic ordering and threshold, separately in each sector. Define $\psi_j$ to have positive overlap with that reported reference. These references are part of the state specification, fixed before compiling. One can instead prescribe specific references with nonzero overlaps, for instance the translates and Fourier projections of a localized baryon seed. The guarantee is on the momentum packet in the specified convention, with no claim that arbitrary reference phases optimize spatial localization.

## Regulator and computable certificate

Write $H=\kappa\sum_{\ell} C_2(\ell)+W$, $\kappa=g^2/(2a)>0$. Use $\sum_\square(3-\operatorname{ReTr}U_\square)/(g^2 a)$ for the magnetic convention. A safe $B\ge\|W\|$ is $18V/(g^2a)$ plus the sum over absolute scalar coefficients of all fermion monomials including color and spin indices and both hopping directions. Each link entry has norm at most one as a multiplication operator, and each fermion creation or annihilation has norm one. In the usual Wilson convention this sum is $O(V\sum_f(|m_f|+1/a))$ at fixed Wilson parameter. Keep any additive constants in the bound. Take specified computable, e.g. rational, couplings. No vacuum subtraction is needed.

Keep whole link irreps $(u,v)$ with $u+v\le J$ and both matrix indices. This projector $P_J$ commutes with the gauge groups, translations and axial rotations (including link reversal). On the complement the energy is bounded below by
$$
 t=\kappa(J+1)^2/4-B
$$
since $C_2=(u^2+uv+v^2+3u+3v)/3$. Off-diagonal coupling has norm at most $B$. In each sector find the two lowest eigenvalues $e_1,e_2$ of the compression. Take $J$ large enough for both to exist and for $E_*=e_2<t$. Define $\delta=B^2/(t-E_*)$.

**Claim.** The exact levels obey $e_i-\delta\le E_i\le e_i$ for $i=1,2$. Indeed the kinetic operator has compact resolvent on this finite graph, preserved by a bounded perturbation. The upper bounds follow from the trial subspace. At any $\lambda<E_*$ the high block of $H-\lambda$ is positive. Completing its square leaves the low Schur complement bounded below by $P_JHP_J-(\lambda+\delta)I$ on the low space. Thus for $\lambda<e_i-\delta$ fewer than $i$ levels lie below $\lambda$. This proof also permits outward-rounded upper bounds for $E_*$.

For a normalized lowest Ritz vector $v$ let $G=e_2-\delta-e_1>0$. Resolving $v$ in exact eigenstates gives
$$
 1-|\langle v,\psi\rangle|^2\le (e_1-E_1)/(E_2-E_1)\le\delta/G .
$$
Thus the phase-aligned norm error is at most $d=\sqrt{2\delta/G}$. If a normalized trial $b$ has $c=|\langle b,v\rangle|>2d$, making both reference overlaps positive costs at most $2d/c$ extra in norm. This follows by normalizing two complex numbers differing by at most $d$, one of modulus $c$. Require $d+2d/c<\sqrt\epsilon/3$ in every sector, e.g. $\epsilon=10^{-3}$. Orthogonality makes this a norm bound for the entire superposition without a factor equal to the number of momenta.

Double $J$ and increase the trial list, using certified strict tests (accept a test only on a positive lower enclosure, refine enclosures to absolute width $2^{-J}$ at that stage). One can use rational lattice parameters and exact algebraic arithmetic for the finite spin and group blocks, including equality tests for degeneracy. The Haar matrix elements are integrals of finite polynomials of fundamental entries, obtained by projecting tensor products onto their invariant spaces. Normalizations can be taken algebraic. By the variational principle $e_2$ stays bounded once defined, so $\delta=O(J^{-2})$ at fixed lattice. Hence $G$ tends to the positive exact gap and at least one fixed trial has a nonvanishing limiting overlap in each sector by density. This proves termination. More explicitly, for a gap lower bound $\Delta$, overlap lower bound $c_0\le1$ and common trial upper bound $U$ for $e_2$, it suffices after including the trials to require
$$
 \kappa(J+1)^2/4>B+U+2000 B^2/(\epsilon c_0^2\Delta).
$$
Indeed then $G\ge\Delta-2\delta$, $d<c_0\sqrt{\epsilon}/30$ and $c>c_0/2$ for $0<\epsilon<1$. The stopping test avoids estimating these three parameters in advance.

## Qubits and gates

With the largest accepted common cutoff, take
$$
 D_J=\sum_{u+v\le J}[(u+1)(v+1)(u+v+2)/2]^2,\qquad
 q=3V\lceil\log_2 D_J\rceil+12N_f V .
$$
Here $N_f$ counts Dirac flavors. Use a computational basis enumeration on each link and occupation bits for the fermions. Zero-pad unused codes. Solve the symmetry constraints classically, expand all coefficients in these bits and classically form the normalized sum. Dense diagonalization can already involve matrices of order $2^q$ and cubic work in that order at fixed arithmetic precision. Exact algebraic isolation or interval refinement adds classical cost. This algorithm does not hide an efficient classical state oracle.

Starting from zeros, condition a one-qubit rotation on each binary prefix to realize the two child norms divided by the parent norm. Skip zero parents. Apply leaf phases with equality flags. There are fewer than $2^{q+1}$ nodes. A reversible AND chain uses at most $q+1$ clean flags and $O(q)$ Toffolis per node, all uncomputed. Controlled rotations reduce to a constant number of single-qubit rotations and Clifford gates. Reduce angles modulo their periods and approximate each elementary rotation to operator error $\sqrt\epsilon/(C2^q)$, with $C$ chosen larger than six times the maximum elementary rotation count per node, budgeting the same for classical angle rounding. Compute angles to this accuracy from the finite amplitudes, treating exact zero subtrees separately. Unitary telescoping then bounds each of the classical and gate contributions by $\sqrt\epsilon/3$. Global phases of single-qubit synthesis can be dropped **after** controlled gates have been decomposed. With inverse-closed Clifford+T synthesis by Solovay–Kitaev a sufficient bound is
$$
 2q+1\ \text{logical qubits},\qquad
 O\big(2^q[q+(q+\log(1/\epsilon))^4]\big)\ \text{logical gates}.
$$
Total norm error below $\sqrt\epsilon$ gives squared fidelity at least $1-\epsilon$. The ideal compiled vector obeys Gauss exactly before synthesis error. If exact physical support is required even with discrete rotation approximations, encode the finite **singlet basis itself** by bit indices, assigning unused indices to additional orthogonal physical states in higher link sectors. Compile in this encoding with the same upper bound (or use a Clifford+T prefix circuit with the padded space decoded into the full singlet space). The encoding and decoder as a basis dictionary are fixed classically. No efficient subsequent dynamics in this compressed encoding is assumed.

One run, no postselection, zero calls for vacuum preparation. The omitted vacuum work in a creation-operator protocol is replaced here by computing the interacting baryon vector itself. Writing $\Delta p=\alpha\sigma$ and $a(P+5\sigma)=\beta$, the volume in sites scales as $[2\pi(P+5\sigma)/(\alpha\beta\sigma)]^3$ up to rounding. $D_J=\Theta((J+1)^8)$ gives the additional logarithmic qubit factor. The threshold above makes the possible gap and overlap penalties explicit. No uniform lower bound on the boosted gap or cheap continuum extrapolation is implicit in this estimate.

## Context

[Gauge theory lectures](https://arxiv.org/abs/2507.15840) motivate the resource question. [Creation of Wave Packets](https://arxiv.org/abs/2501.13069) uses a different, postselected approach. The last step uses standard [state synthesis](https://arxiv.org/abs/quant-ph/0407010) and [Solovay–Kitaev compilation](https://arxiv.org/abs/quant-ph/0505030). The problem-specific component is the symmetry-resolved stopping and phase certificate linking the unbounded lattice Hamiltonian to a finite executable circuit.
