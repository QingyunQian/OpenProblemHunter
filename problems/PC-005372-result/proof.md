# The no-flash atom controls the physical state space of dynamical vacuum subtraction

Exact parametrization for any fixed well-defined ordinary joint unitary evolution with the one-shot qubit readouts of the question. Includes trace-one inputs without positivity or Hermiticity.

On the ordinary record algebra one can only transfer weight from the all-zero atom to the other records. For positive preparations the entire transfer budget is the ordinary vacuum probability of no flash ever. If the ordinary no-flash projection is zero, even signed normal inputs must be observationally vacuum. A field-block transform identifies the invisible directions.

## Commuting observables on the initial surface

Index future readouts by a finite or countable set $`I`$ (a locally finite sprinkling is countable). Pull the excited projection of each qubit back by the ordinary unitary to the initial surface, giving $`P_i`$. These projections commute: pull any finite set back from a common later surface. Earlier recorded qubits no longer interact after their point, so further propagation leaves their readouts unchanged. This is the ordinary evolution with the fixed initial surface, without iterating a subtracted state after conditioning.

Let $`P`$ be the joint spectral measure on $`\mathcal X=\{0,1\}^I`$, $`o`$ the all-zero string, $`P_o=\mathrm{s}\!-\!\lim_F\prod_{i\in F}(1-P_i)`$ along any exhaustion, and $`D=\mathcal X\setminus\{o\}`$. Denote by $`m_A(B)=\mathrm{Tr}(A P(B))`$ the ordinary complex measure of a normal trace-class input. Put $`\nu=m_\Omega`$. In contrast to $`\nu`$, the unevolved subtraction reference produces precisely $`\delta_o`$ at readout. Thus the **subtracted** measure is

```math
\delta_o + m_\sigma-\nu .
```

This is forced on every cylinder by the affine evolution rule. Positivity and reality on cylinders imply positivity as a measure, since nonnegative continuous functions are uniformly approximable by nonnegative cylinder functions and trace-class inputs give finite variation.

## Parametrization without history inequalities

Use a faithful normal density $`\tau`$ on the separable joint sector and the scalar measure $`\mu=m_\tau`$ of maximal spectral type. Equivalently use a countable positive weighted sum of spectral measures of an orthonormal basis. A set is $`\mu`$-null exactly when its projection vanishes. Write $`p=\nu(\{o\})`$.

1. Choose any $`h\ge0`$ in $`L^1(D,\mu)`$ with $`b=\int_D h\,d\mu\le1`$.
2. Require $`b=0`$ if $`P_o=0`$. For an **ordinary positive input** require also $`b\le p`$.
3. Prescribe the ordinary diagonal measure

```math
m=\nu|_D+h\mu|_D+(p-b)\delta_o .
```

In the direct-integral representation of the commuting projections, choose a measurable unit vector $`u(x)`$ in each nonzero multiplicity fiber. For $`g=dm/d\mu`$ lift its positive and negative parts to the two vectors $`\sqrt{g_\pm(x)}u(x)`$. Subtract their rank-one projectors (using the unnormalized vectors). This gives one trace-one lift with measure $`m`$, positive when $`g\ge0`$.
4. Add any trace-class operator invisible to the record algebra, i.e. with zero spectral diagonal trace density. For the positive subclass retain only positive sums. One can instead obtain all positive lifts directly as sums $`\sum_k|\psi_k\rangle\langle\psi_k|`$ with $`\sum_k\|\psi_k(x)\|^2=g(x)`$ almost everywhere.

Necessity follows since the difference on $`D`$ is a nonnegative measure absolutely continuous with respect to $`\mu`$ and total mass fixes the only remaining atom. Sufficiency follows by substitution: the output is $`h\mu|_D+(1-b)\delta_o`$. This solves the whole normal input problem, including imaginary parts, off-diagonal coherences and unobserved multiplicities. In particular a nontrivial observable law for positive inputs exists exactly when $`p>0`$ and $`P(D)\ne0`$. For unrestricted trace-one operators replace $`p>0`$ by $`P_o\ne0`$.

## Implementation in field and qubit coordinates

For finite registers use the $`X`$ basis of coupling qubits, with signs $`s`$. The ordinary propagator is controlled, $`\sum_s U_s\otimes |s\rangle\langle s|`$, since the coupling contains only the commuting qubit $`X_i`$ operators. Here $`U_s`$ is the field time-ordered evolution with the corresponding signed sources. If $`\sigma_{st}`$ are the field blocks, set

```math
a_r(\sigma)=2^{-|I|}\sum_{s,t}\left(\prod_i (s_it_i)^{r_i}\right)
\mathrm{Tr}_{\rm field}(U_s\sigma_{st}U_t^\dagger).
```

This is precisely the ordinary diagonal $`m_\sigma(r)`$ by the change to the readout basis. Unread qubits can be included in the field factor, controlling only the finite measured register. Thus even for countably many readouts the invisible space is the kernel of this explicit linear transform on every finite register. The no-flash budget is the decreasing limit of $`a_0(\Omega)`$ along an exhaustion. For fresh ground qubits and field density $`\rho`$, the finite expression reduces to $`\mathrm{Tr}(K_r\rho K_r^\dagger)`$ with $`K_r=2^{-|I|}\sum_s(\prod_i s_i^{r_i})U_s`$. For a prescribed fresh-qubit restriction use these diagonals in the measure criterion. Arbitrary lifts above need not respect that additional preparation restriction.

## Examples and consequences

* For one fresh qubit with coupling $`\exp(-iF\otimes X)`$ the full positive field-only criterion is $`\langle\sin^2F\rangle_\rho\ge\langle\sin^2F\rangle_{\rm vac}`$. For a centered Gaussian vacuum quadrature of variance $`v`$ and coherent displacement of mean $`m`$, the subtracted flash probability is $`e^{-2v}\sin^2m`$. This supplies detectable nonvacuum preparations.
* In the general joint problem apply a phase unitary in the record algebra to a pure vacuum vector. If its ordinary measure has support on both phase sectors this gives a distinct positive preparation with the very same record law. Such invisible states should not be confused with observable flashes.
* For infinitely many readouts it suffices that ordinary vacuum conditional flash probabilities along some subsequence, given previous misses on that subsequence, have divergent sum. Then $`p=0`$ by the product rule, and no positive input yields any subtracted flash. If the ordinary no-flash effects converge strongly to zero the conclusion extends to all normal signed inputs. Neither inference requires independence. The distinction between a zero vacuum expectation and a zero projection matters.

## Context and sources

Piccione introduces the restricted positivity rule and illustrates a single-qubit redundancy. The construction here gives the quotient, all trace-class lifts, and an infinite-record obstruction. No previous Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5372) · [arXiv 2610.10980](https://arxiv.org/abs/2610.10980)
