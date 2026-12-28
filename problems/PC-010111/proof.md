# A quantitative obstruction for an exceptional isospectral current-algebra pair

The distinction between spectra and current correlators is known. The extra conclusion is a single normalized minimax lower bound allowing basis alignment.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9675#issuecomment-8111981258) identifies [Plamadeala, Mulligan and Nayak](https://arxiv.org/abs/1304.0772) for identical scaling dimensions and differing current correlators.

## Recovery criterion

I take recovery to require getting the actual low-energy correlation functions right, up to field-basis conventions. This differs from constructing *a* local model compatible with the input. I give the reconstruction even more data than in [PC-10111](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10111): the entire flat cylinder with its spatial regions and orientation, each state's momentum as well as energy, the vacuum, and the information that the theories are unitary lattice CFTs. There is still a worst-case relative error of at least $1/4$ in one finite, normalized tensor of three-point coefficients. This bound holds uniformly as the circumference tends to infinity and the energies used go to zero.

The isospectral theories are classical examples. See [Gaberdiel and Volpato](https://arxiv.org/abs/0903.4107) on the two central-charge-16 theories and [Dymarsky and Shapere](https://arxiv.org/abs/2009.01244) for the broader isospectrality issue. The contribution here is a quantitative, basis-independent low-energy obstruction with the geometry and state fixed, addressing the reconstruction question in [Cao et al.](https://arxiv.org/abs/2606.10004).

## Identical inputs

Take the two even unimodular positive lattices of rank 16
$$
\Lambda_A=E_8\oplus E_8,\qquad \Lambda_B=D_{16}^+.
$$
For either lattice use its chiral lattice theory times its complex conjugate on the right. This is a local nonchiral theory with integral spins. Its chiral character is $\Theta_\Lambda/\eta^{16}$ by summing the lattice momenta and 16 independent oscillator towers. The theta series are identical. Indeed evenness and Poisson summation give weight 8 modular forms for the full modular group with constant term one. Their difference would be a cusp form of weight 8, excluded by the valence formula. Thus every joint multiplicity $(h,\bar h)$ agrees. In units with velocity one, the energies above vacuum and momenta are $2\pi(h+\bar h)/L$ and $2\pi(h-\bar h)/L$. Match the unique vacua and choose any unitary identification of the remaining joint blocks. The energy-representation state vectors and the entire joint spectral input now coincide. This works simultaneously for all $L$. Both sectors can also be tensored with the very same decoupled semiclassical reference system in the same state, with its observables identified.

The $(1,0)$ space consists of 16 derivative currents and the norm-two lattice vertex operators. The vertex product of momenta $\alpha,\beta$ starts with the power $z^{\alpha\cdot\beta}$ and momentum $\alpha+\beta$. Thus the simple poles give the root brackets including the Cartan action, with the opposite-root bracket from the first derivative term. In $D_{16}^+$ the added spinor coset has minimum squared norm four. The resulting compact Lie algebras are
$$
\mathfrak a=\mathfrak e_8\oplus\mathfrak e_8,\qquad \mathfrak b=\mathfrak{so}(32).
$$
Both have dimension $d=496$. Use Hermitian currents with unit two-point metric. Stripping off a common $i$, the simple-pole coefficients $f_{abc}$ in this basis are real alternating tensors. Equivalently measure the matrix elements of current zero modes between weight-one states, or remove the known coordinate factor of the vacuum three-point function at separated points. The only remaining freedom among Hermitian orthonormal currents is orthogonal. Each tensor has squared Frobenius norm $60d$. In fact the invariant quadratic form $\sum_{bc} f_{abc} f_{a'bc}$ on a simple factor is a scalar. On its Cartan the trace over an orthonormal Cartan basis is the sum of squared root lengths. This gives $2(240)/8=60$ and $2(480)/16=60$ respectively, in the long-root-length-squared-two convention.

## Quantitative separation

Fix any orthogonal identification and let $P$ project onto one 248-dimensional ideal of $\mathfrak a$. Denote the adjoint matrices by $A_i,B_i$ for the same orthonormal inputs. Then
$$
\|f_A-f_B\|_F^2=\sum_i\|A_i-B_i\|_F^2
\ \ge\ \sum_i\|[B_i,P]\|_F^2 .
$$
Indeed $[A_i,P]=0$, and commutation with an orthogonal projection retains only the off-diagonal blocks, changing one sign. The right side is the quadratic Casimir form on $\operatorname{End}(\mathfrak b)$ under conjugation. Its kernel is the scalars by simplicity and complexification. Its gap there is at least 60 as follows.

As a representation this endomorphism space is contained in the fourth tensor power of the defining vector representation, since $\mathfrak b_{\mathbb C}=\bigwedge^2\mathbb C^{32}$. All weights are integral with even coordinate sum (four signed unit vectors). A nonzero dominant highest weight satisfies $\lambda_1\ge\cdots\ge\lambda_{15}\ge|\lambda_{16}|$. In these coordinates the positive Casimir eigenvalue is
$$
(\lambda,\lambda+2\rho)=\sum_{j=1}^{16}\lambda_j(\lambda_j+2(16-j)).
$$
This is the highest-weight formula obtained by commuting positive root operators past negative ones on a highest-weight vector. With $\lambda_1\ge2$ the first term already gives 64. With $\lambda_1=1$ parity forces $\lambda_2\ge1$, giving at least $31+29=60$. Thus
$$
\|f_A-f_B\|_F^2\ge 60\|P-I/2\|_F^2=60d/4.
$$
No choice of degenerate energy basis removes this discrepancy. Even allowing a complex unitary identification of the current *algebras* with tensor convention one output and two inputs, the same argument uses Hermitian projections and a unitary change of the summed adjoint basis.

Any single answer to the identical input is at distance at least $\sqrt{60d}/4$ from one of the two orthogonal orbits by the triangle inequality. Randomization gives the same lower bound for worst-case expected error, by averaging the two errors for each draw. Normalizing by the true tensor norm gives the claimed $1/4$. The test uses only the vacuum and energies $2\pi/L$ above it. It is an error for normalized local field data, independent of the dimensional falloff of bare correlators at arbitrarily large separation.

## Scope

Energy differences give the time factors of matrix elements once the fields are known. Here even the leading equal-geometry local multiplication rules cannot be recovered with arbitrarily good accuracy. In the promised two-model class a single additional invariant would suffice to distinguish the choices: the commutant of the current adjoint matrices has dimension two versus one. That datum requires operator information. The argument does not obstruct reconstructing selected wave packets, identifying a compatible geometry, or finding a theory which merely reproduces the spectrum. It excludes a universal inference of the actual local fields and their low-energy correlations from the stated input.
