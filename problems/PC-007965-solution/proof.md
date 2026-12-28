# Heating obstruction for a free massive Dirac vertex on a fixed circle

The calculation uses independent free modes of a quadratic vertex. It does not bound heating of the interacting massive Thirring vertex or exclude other relativistic regulators.

Choose a free massive Dirac field on a fixed circle. For this family **no scaling of the individual Dowker–Henson hits and no subsequent field coarse graining achieves all three requirements**. There are two versions of the obstruction. With a uniform bound on mean deposited energy the entire microscopic instrument becomes trivial on fixed time intervals. Even if energy is tested only on the limiting physical field, the measurement is trivial on that field.

## The regulator and the energy convention

Set $`\hbar=c=1`$. Each layer has $`N`$ sites at separation $`2a`$ on a circle of length $`L=2Na`$ with $`N`$ even. The next layer is offset by $`a`$. Two incoming fermion occupations meet at a vertex. Rotate them by the two-mode number-conserving lift of $`C_a=\exp(-ima\sigma_y)`$ and propagate the two outputs by $`+a,-a`$ in time $`a`$. This is a binary-link, four-state vertex. In incoming and outgoing mode order the lift acts by $`1,C_a,\det C_a`$ on the zero-, one- and two-occupation sectors. If ports are reordered include the fermionic exchange sign. Use an antiperiodic seam and the Fourier phases of the physical sites of each layer. The one-particle between-layer matrix is

```math
U_a(k)=e^{-ika\sigma_z}e^{-ima\sigma_y},
 \quad k=2\pi(j+1/2)/L,\quad -N/2\le j<N/2.
```

The conditional shifts simply relabel the two outgoing links, so the independent occupation hits commute with that relabeling. The description is in the fermion occupation basis, or equivalently a local two-link even gate in the ordered occupation chain with the usual fixed spin structure at the seam.

Define $`h_a(k)=(i/a)\log U_a(k)`$ using eigenphases in $`(-\pi,\pi)`$. Its eigenvalues are $`\pm E_a(k)`$ with

```math
E_a(k)=a^{-1}\arccos(\cos(ka)\cos(ma)).
```

For each fixed physical momentum $`h_a(k)\to k\sigma_z+m\sigma_y`$ by expansion. The convergence of free evolutions is uniform in bounded times on each finite Fourier subspace, hence strong on one-particle wave packets by density and unitarity. The unhit filled negative-band projections likewise converge on fixed modes to the Dirac sea. Wick's rule gives the free vacuum limit and the same convergence for finite particle-hole excitations. There is only one low-energy branch pair in the displayed Brillouin zone. The normal-ordered energy is the second quantization of $`h_a`$ **minus the filled-sea energy** $`-\sum_k E_a(k)`$, so the vacuum has zero energy and both particles and holes cost positive energy. Using the empty occupation string instead would miss the physical vacuum heating. The log is an energy on successive identified staggered slices. It need not be a nearest-neighbor generator between those slices.

## Exact heating at any fixed elapsed time

Write

```math
J_0=\operatorname{diag}(1,X)/\sqrt{1+X^2},\qquad
 J_1=\operatorname{diag}(X,1)/\sqrt{1+X^2}.
```

The nonselective channel on one link multiplies coherences by $`s=2X/(1+X^2)`$. Equivalently it is a mixture of the identity and conjugation by $`Z=(-1)^n`$ with flip probability $`p=(1-s)/2=(1-X)^2/[2(1+X^2)]`$. This equivalence is used only for the average channel. The observed records are always those of the $`J`$ instrument.

Let $`C_{ij}=\langle c_j^\dagger c_i\rangle`$ in the site and port basis. A layer of hits leaves diagonals alone and multiplies every off-diagonal by $`s^2`$, since the two endpoints are distinct binary links. No assumption of Gaussianity after the hits is involved. Initially

```math
C_0(k)=\tfrac12(1-h_a(k)/E_a(k)).
```

Each site-port occupation is $`1/2`$, since the coefficient of $`\sigma_z`$ in $`h_a/E_a`$ is $`\sin(ka)\cos(ma)/\sin(a E_a)`$, odd in $`k`$. Both $`C_0`$ and $`1/2`$ times the identity commute with $`U_a`$. Hence at layer $`n`$,

```math
C_n=s^{2n}C_0+(1-s^{2n})\,1/2,\qquad
 \mathbb E[H_a(n)]=(1-s^{2n})\sum_k E_a(k).
```

The second equation uses the normal-ordering constant only once. The covariance at left is that of the **averaged** state. Thus the equality is for mean deposited energy, without a claim that every record heats equally.

Take $`n=\lfloor T/a\rfloor`$ for any fixed $`T>0`$. A Riemann sum gives $`a^2\sum_k E_a(k)\to L\pi/8`$. Finite mean energy input over this interval therefore forces $`1-s^{2n}=O(a^2)`$, equivalently $`p=O(a^3)`$ since $`s=1-2p`$. The initial mean power has the same condition, by the one-step formula divided by $`a`$. In particular at $`1-X\sim c_0 a^{3/2}`$ the mean energy tends to $`L\pi c_0^2 T/8`$.

## Why the actual records cannot collapse the state

There are $`M=2Nn`$ hits on this strip. In the random-unitary representation a no-flip history has probability at least $`1-Mp=1-O(a)`$. This gives a channel bound uniform in the input including reference systems. For the actual normalized hit trajectory $`\psi_y`$ from any pure input and its free target $`\psi_f`$,

```math
\mathbb E_y[1-|\langle\psi_f,\psi_y\rangle|^2]\le Mp.
```

The left side depends only on the nonselective channel. Thus the trace distance tends to zero in probability, including for input sequences. Conditional mixtures from binning records obey the same expected infidelity bound. Even the maximum in time is controlled: along an actual record the expected increase of the infidelity in one layer is at most $`2Np`$ by the same argument conditional on the past. Adding the remaining layers times $`2Np`$ gives a nonnegative supermartingale, so the probability of ever exceeding $`\epsilon`$ is at most $`Mp/\epsilon`$. One can purify mixed inputs. A finite mean energy in arbitrarily rare ultraviolet excitations is compatible with this state convergence.

There is also a direct information estimate. At each link the two conditional outcome probabilities differ from $`1/2`$ by at most $`(1-X^2)/(2(1+X^2))`$. The relative entropy of the entire record with respect to independent fair coins is bounded by the sum of the one-link chi-squared bounds, at most $`M(1-X^2)^2/(1+X^2)^2=O(a)`$. Total variation therefore vanishes for all postprocessing of the observed field. No coarse-graining scale can amplify this into outcome information with nonvanishing probability.

## Taking the physical-field limit before testing energy

A possible weaker demand ignores energy which escapes to infinite lattice momentum before the observable is measured. Test the limiting field on each finite set of momenta. If along a subsequence $`s^{2n}\to r<1`$, its mean excitation energy on that set is

```math
(1-r)\sum_{k\ {\rm in\ set}}\sqrt{k^2+m^2}.
```

The supremum over sets is infinite. Thus finite physical mean energy still requires $`s^{2n}\to1`$, i.e. $`p=o(a)`$. This conclusion uses only the continuum dispersion for fixed momenta, independent of the high-momentum energy assignment.

In this wider range $`Mp`$ need not vanish. Instead let $`V`$ be the random one-particle product of the unitaries and independent site-port sign flips used to represent the averaged dynamics. Each sign matrix has mean $`sI`$, hence $`\mathbb E V=s^n U_{\rm free}`$ and

```math
\mathbb E\|(V^\dagger-U_{\rm free}^\dagger)f\|^2=2(1-s^n)\|f\|^2 .
```

The canonical anticommutation relations give $`\|c(f)\|=\|f\|`$. By telescoping products, the averaged Heisenberg channel converges in operator norm on every fixed finite-mode observable to free propagation. This holds uniformly over input states and over any finite choice of normalized one-particle test vectors.

For detail on the selective inference, start with any finite collection of particle and hole modes carrying an arbitrary pure superposition, with all other modes in their vacuum. Use their freely propagated modes at the output. Their full matrix algebra is finite dimensional and its basis consists of finite products of the creation and annihilation operators. The averaged reduction on those modes therefore converges in trace norm to the free pure state. Apply the same expected-infidelity argument to the **reduced** conditional states. Enlarging the collection includes any finite group of test modes. For uniformity in time for fixed modes, each product of degree $`q`$ of normalized creators or annihilators has one-layer averaged error $`O_q(p)`$: expand the telescoping product in differences. A term with one difference uses its mean $`(s-1)f`$, and terms with at least two use Cauchy–Schwarz on two factors and the bound two on the remaining differences. The preceding supermartingale argument now costs $`O_q(np)=o(1)`$.

To include measurement information about a finite input subspace, feed a maximally entangled state of it and a reference. The preceding finite-mode statement holds with that reference attached. Its free output is pure. A joint record extension of a state of infidelity $`\epsilon`$ to a pure target is within $`O(\sqrt\epsilon)`$ in trace norm of that target times the record marginal, by projecting onto the target and bounding the off-diagonal blocks by Cauchy–Schwarz. Conditioning the reference on any input ray, with success probability the reciprocal of the fixed subspace dimension, shows that record distributions become independent of that ray. Finite-mode finite-excitation vectors are dense in the physical Fock representation. Approximation in input trace norm, which a channel with its classical record cannot increase, extends the fixed-time conclusion to normal physical preparations. The conclusion here concerns the physical observables and records. It does not assert microscopic trace-norm convergence in the weaker energy convention.

## Causality and scope

At finite spacing the outgoing-link instruments are normalized and spacelike updates commute, so marginalizing later outcomes or varying the order of spacelike vertices leaves causal record probabilities unchanged. The obstruction comes from heating versus information, even with this causal structure. Causal postprocessing of records does not change it. Replacing the local hits themselves by smeared collective Kraus operators would be a different dynamics.

This answers the scaling question for the specified massive free vertex family and fixed physical circle. It uses a finite mean production requirement on the physical vacuum, already necessary for a finite-rate field model. It does not infer a theorem for every interacting Thirring regulator or for a criterion based only on a typical trajectory. The [check](check.py) verifies the channel identity and evolves a finite site-basis covariance without using the scalar recurrence, then compares three scalings.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
