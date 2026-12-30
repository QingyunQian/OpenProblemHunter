# A deterministic preparation bound for an incoming deuteron in Hamiltonian QCD

## Target and scope

Choose the deuteron, $A=2,\ Z=1$, in the strongly bound isoscalar spin-parity $1^+$ ground multiplet. Turn off electromagnetism and use two mass-degenerate light Wilson flavors in Hamiltonian lattice QCD. Choose input bare parameters on a line describing the bound deuteron, and use a periodic cube of side $L=80$ fm, for example with $a=0.10$ fm. Keep the bare parameters as inputs to the resource formula. The physical assumption needed is that the isolated lowest branch in the specified channels is the bound deuteron. Binding and identification of this branch along a line of constant physics are spectroscopy inputs. Nothing below infers a lattice gap from the measured physical binding energy.

Use four positive longitudinal momenta $p_j=2\pi j/L$, $j=1,2,3,4$, in units $\hbar=c=1$. Use the longitudinal spin polarization, projecting to the little-group representation of an axial vector along $z$ ($A_2$ of $C_{4v}$), total isospin zero, and each indicated translation character. At rest this polarization belongs to the positive-parity cubic spin-one representation. Cubic symmetry allows admixtures of higher spins. Let $\psi_j$ denote the normalized lowest state in that finite-volume moving channel. Fix phases by positive overlap with the corresponding Fourier component of a specified local or short-range deuteron interpolator. For example use nearest-neighbor transverse proton and neutron color singlets, coupled to isosinglet, spin triplet with zero spin projection, and sum symmetrically over the four transverse separations. For specificity take the reference vacuum to have trivial links and a filled lower Dirac doublet for each flavor and color in the Dirac basis, with a fixed lexicographic Fock order. Form the baryons from upper components with the antisymmetric color tensor and symmetric spin-flavor nucleon tensor (first nonzero entry real positive), using proton then neutron order in the isosinglet combination. Project with the character convention of the target sector using the origin at site zero, then normalize. Denote this fixed reference by $w_j$. Assume it exists and has nonzero overlap in each sector. If another reference is chosen it must be declared before the packet is defined. The certificate below checks the assumption a posteriori. Prepare
$$
 |\Psi\rangle=\mathcal N\sum_{j=1}^4
 \exp[-(j-2.5)^2/4-i p_j L/4]\,|\psi_j\rangle ,
$$
where $\mathcal N$ normalizes the four amplitudes. This is a longitudinal incoming packet for low-energy scattering from a target downstream, uniform transversely, with momenta about 15.5 through 62 MeV. Its internal vectors include the full gauge and sea degrees of freedom. The requested fidelity here is to this correlated state at the stated spatial regulator and volume, including removal of an auxiliary electric cutoff if desired. Continuum and infinite-volume errors require separate physical extrapolation.

## A fixed, gauge-invariant encoding

Put $V=(L/a)^3$. On each of the $3V$ directed positive links use the Peter–Weyl basis of $L^2(SU(3))$, retaining whole irreducible blocks $p,q\ge0,\ p+q\le R$ with both matrix indices. A link then has
$$
 d_R=\sum_{p+q\le R}\left[\frac{(p+1)(q+1)(p+q+2)}2\right]^2
$$
states. A flavor has $12V$ site, color and Dirac modes. Measured from half filling, the two net flavor counts are $A+Z$ and $2A-Z$ for an ordinary nonstrange nucleus. Hence a sufficient count of data qubits is
$$
 n=3V\lceil\log_2 d_R\rceil+
 \left\lceil\log_2\left[
 {12V\choose6V+A+Z}{12V\choose6V+2A-Z}\right]\right\rceil.
$$
An easier upper bound replaces the last term by $24V$. Include any additional sea flavor with its own net number and binomial factor. For nonzero isospin use compatible total and third-component projections. Use the requested spin row and little-group channel for each isotope. The cutoff and gap test must be repeated as they may change substantially. The binomial factor alone need not increase with $A$.

This is an upper bound because one can work in an explicit, target-independent physical basis. Order the product states lexicographically and at each site take the joint kernel of the eight color generators (outgoing and incoming link actions plus color charge). Gram–Schmidt applied to the projected ordered states, dropping exact zeros, fixes a basis. Finite-representation intertwiners give the same construction. Include the desired symmetry projectors, organizing the four momentum sectors as a direct sum. Their combined dimension is bounded by the displayed product because translations are orthogonal projections in the same fixed-number space. Binary labels enumerate these basis vectors. This is a logical encoding of the physical Hilbert space, with no oracle mapping the prepared answer to a trivial bit string. Any unused labels can be assigned additional orthogonal Gauss-law singlets in the untruncated Hilbert space. Alternatively leave them as unused padding and preserve exact zeros there in the final state. The computational basis is fixed before any Hamiltonian diagonalization.

## Removing the electric cutoff with a checkable stopping rule

Use dimensionless $aH=H_E+W$ and call the gauge coupling $g$. The electric contribution is $(g^2/2)\sum_\ell C_2(\ell)$, where $C_2(p,q)=(p^2+pq+q^2)/3+p+q$. The remaining part is bounded. With plaquette term $(3-\mathrm{Re\,tr}\,U_\square)/g^2$, Wilson parameter one, mass $am$ and nearest-neighbor hopping matrices $(1\pm\gamma_i)/2$ up to a unitary Dirac factor, one valid norm bound is
$$
 B=V[18/g^2+24(|am|+3)+144].
$$
There are $3V$ plaquettes bounded by $6/g^2$. Each onsite mode costs at most $|am|+3$. For each link, direction of hopping and flavor the single-particle block has norm at most one and rank at most twelve at fixed link coordinates. A singular-value expansion bounds the second-quantized bilinear by twelve. Integrating the multiplication operator over link coordinates preserves the bound. Harmless additive constants are fixed as above.

Let $P$ be the link cutoff projector, commuting with all sector projectors. In one channel write the dimensionless Hamiltonian in blocks
$$
 \begin{pmatrix}K&C^\dagger\\ C&D\end{pmatrix},\quad
 K=P(aH)P,\quad \|C\|\le B,\quad
 D\ge dI,\quad d=g^2(R+1)^2/8-B.
$$
Outside the cutoff some link has $p+q\ge R+1$, which proves the last inequality. Compute the two lowest eigenvalues $\lambda,\lambda+\delta$ of the finite $K$, and its lowest vector $\phi$. Use outward bounds on $\lambda$ and a positive lower bound on $\delta$. For $d>\lambda$ define
$$
 \rho=\frac{B}{d-\lambda}\sqrt{1+(B/\delta)^2}.
$$
For the full lowest vector $(u,v)$, its energy $E\le\lambda$ implies $\|v\|\le B/(d-\lambda)$ from the second row. On $\phi^\perp$ in the first row, $K-E$ is bounded below by $\delta$, giving $\|(1-|\phi\rangle\langle\phi|)u\|\le B\|v\|/\delta$. Consequently the sine distance to $\phi$ is at most $\rho$. This proves isolation of the full ground state if $\rho<1$, since otherwise a linear combination of ground states orthogonal to $\phi$ could be chosen. This projective bound alone does not fix phases.

Double $R$ until every channel meets the error test. With a simple isolated full eigenvalue this terminates. At fixed finite lattice the electric operator has compact resolvent and bounded $W$ preserves that property. Finite link expansions are a form core, so the first two Ritz values converge by the variational principle and $d$ grows quadratically. A genuine remaining degeneracy calls for a finer channel or a subspace prescription. The finite diagonalizations and symmetry projections can be done offline by exact algebraic arithmetic for algebraic inputs, or certified interval eigensolvers with separation and residual tests. For example an approximate normalized finite eigenvector with Rayleigh value below a certified second eigenvalue has excited norm bounded by its residual divided by that separation. This uses classical storage and work exponential in the register size, with no claim of quantum advantage.

**Phase certificate.** For a unit vector $x$ define
$$
 F_j(x)=x\,\overline{\langle w_j|x\rangle}/|\langle w_j|x\rangle|.
$$
Thus $F_j(e^{i\theta}x)=F_j(x)$, even for independent phases on the four outputs of the eigensolver. Use $F_j$ on both exact and finite vectors. Let $x$ be the normalized computed Ritz approximation and let $\epsilon$ bound its optimally phased distance to $\phi$, including finite-solver and rounding error. We can align the exact state to $x$ with norm error at most $e=\sqrt2\rho+\epsilon$. The two overlaps then differ by at most $e$. Certify a lower bound $\beta$ on $|\langle w_j|x\rangle|$ by interval arithmetic. If $\beta>e$, the exact overlap is nonzero. Subtracting the two normalized complex numbers, adding and subtracting the second numerator divided by the first modulus, bounds their difference by $2e/\beta$. Hence a sufficient stopping rule in every channel is
$$
 d>\lambda,\quad \delta>0,\quad \beta>e,\quad e(1+2/\beta)<0.004.
$$
Increase $R$ and drive solver errors and interval widths to zero. The nonzero limiting overlap and isolated simple branch ensure termination. If the reference has zero overlap this specification cannot be certified. Momentum orthogonality and unit sum of squared packet weights give the maximum channel bound on the packet norm error. For a finite-cutoff target omit the truncation part of $e$.

## Logical gates and fidelity

Apply the fixed-reference map before assembling the packet. Allocate norm errors $0.004$ to the phase-certified truncation and finite eigensolver combined, $0.003$ to approximating the normalized packet vector in the physical basis and $0.003$ to gate angles. The first two are certified by the above tests and finite arithmetic. Take as elementary logical gates X, CNOT, Toffoli, controlled axis rotations and single-qubit phases on the binary angle grid $2\pi/2^b$, with
$$
 b=\left\lceil\log_2(16\pi n/0.003)\right\rceil.
$$
Equivalently each binary angle may use at most $b+1$ bit-angle gates. This specifies the logical precision, without assuming a particular error-correcting code.

Starting from zeros, at each binary prefix apply a conditional $R_y$ whose half-angle has cosine and sine proportional to the two child subtree norms. Give a zero-norm subtree an arbitrary continuation and represent exact one-sided branches by angles zero or $\pi$. Then put each leaf's phase on its label. A prefix match uses at most $2n$ X operations and $2n$ Toffoli or CNOT operations including uncomputation, with at most $n$ clean work bits. At most $2^{n+1}-1$ prefixes and leaves are processed. Thus sufficient resources are
$$
 2n+1\ \text{logical qubits},\qquad
 (4n+b+4)2^{n+1}\ \text{logical bit-angle and Boolean gates}.
$$
At each depth the controls act on disjoint subspaces. Rounding each conditional angle changes that entire level's operator by at most $2\pi/2^b$ on clean work registers, including the final diagonal phase level. The sum over $n+1$ levels is below $0.003$. Exact zero branches remain zero. There are no measurements or postselection. Success probability is one and the total norm error below $0.01$ gives squared fidelity at least $0.9999$.

## Scale of the bound

The revised calculation withdraws the previous numerical design cutoff, register size and angle precision for the untruncated target. A trivial-flux reference need not have an appreciable overlap. As the reviewer points out, writing $\mu=\langle w|H|w\rangle$ gives
$$
 |\langle w|\psi\rangle|^2|\mu-E|^2\le \|(H-\mu)w\|^2.
$$
This follows by projecting $(H-\mu)w$ onto $\psi$. An extensive energy excess and variance of order $V$ would already force the amplitude down to $O(V^{-1/2})$ or smaller. An aligned approximation of error $e$ can increase this overlap by at most $e$. Neither a constant lower bound nor any particular decay rate is used here.

For $1\le g^2\le2,\ |am|\le1$ take $B=258V$. Suppose the finite calculation certifies $\lambda\le B$ (a zero-electric-energy color-singlet trial vector suffices), $\delta\ge\delta_*>0$ and $|\langle w_j|x_j\rangle|\ge\beta>0$ in each sector. For a trial pair of lower bounds with $\beta\le1$, sufficient settings are
$$
 R=\left\lceil\sqrt{8\left[2B+\frac{3000}{\beta}B(1+B/\delta_*)\right]}\right\rceil,\qquad
 \epsilon\le\beta/3000 .
$$
Indeed $d-\lambda\ge R^2/8-2B$, hence $\rho\le\beta/3000$. Then
$e(1+2/\beta)\le(\sqrt2+1)(\beta+2)/3000<0.004$ and $e<\beta$. The trial values must pass the spectral and overlap tests at this very cutoff. If the bounds are unknown, use the adaptive test above. Equivalently one may halve both trial lower bounds while tightening all solver and certificate errors to $o(\beta)$ and reject inconclusive trials. Dovetail runs at increasing precision to avoid waiting for a proof of simplicity at a particular cutoff. Positive limiting gap and overlap imply eventual success since the finite overlaps converge in modulus. Zero limiting overlap defeats the phase prescription.

At fixed volume, spacing and gap bound, the displayed sufficient cutoff thus grows as $\beta^{-1/2}$ for small $\beta$. Since $d_R=\Theta(R^8)$ by summing the dimension polynomial over the triangle, the data register grows by $12V\log_2(1/\beta)+O(V)$ bits relative to a fixed reference scale. Even an exponentially small overlap can matter for the volume scaling. The gate bound still uses the resulting $n$ and $b$ above.

For a sensitivity calculation only, take $L=80$ fm, $a=0.10$ fm, $\delta_*=0.25a/198$ (a trial splitting of 0.25 MeV with conservative conversion), and vary $\beta=2^{-k}$. These are inputs to a cost function. None has been certified for the deuteron.

| $k$ | Bits to write $R$ | Data qubits (uncompressed flavor registers) | Angle bits |
|---:|---:|---:|---:|
|8|55|669696000000|54|
|64|83|1013760000000|54|
|512|307|3766272000000|56|
|4096|2099|25786368000000|59|

The verifier uses exact integer square-root and dimension arithmetic, bounds the angle-bit rounding and checks the error budget. For the distinct finite $R=2$ target, the data bound is $24576000000$ with no assertion of accuracy relative to the full links. The small-block and rounded-tree checks do not perform nuclear spectroscopy.
