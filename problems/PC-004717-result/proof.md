# Pulse parity and the counted lead response

Consider a class of unbiased mirror junctions with two distinguishable current channels in parallel. Fix a positive unit $`q` for rightward charge. In the first channel photoexcited electron-hole pairs are stored during the pulse and collected after it. In the second, illumination enables direct lead transfer conditional on a transient contact polarization. The channels can be distinguished either by lead tags or by time gating in the ideal separated-timescale limit below. Define $`Q_{\rm pop}` as the signed mean charge of the first counter and $`Q_{\rm pol}` of the second. Do not split an arbitrary measured current into two parts by fitting its carrier-envelope phase. The two mechanisms are part of the specified dynamics.

Every model below is covariant under interchange of mirror labels and leads together with $`E\mapsto-E`. At zero field the initial occupations and Hamiltonian have inversion symmetry. Thus both signed charges change sign under field reversal. This alone compares two experiments with different drives. It need not compare their retarded evolutions at opposite times.

## Sufficient symmetry tests

Use $`R f(t)=f(-t)` with centered pulses and $`A=-\int_{-\infty}^t E(s)\,ds` returning to zero. One sufficient population rule holds when the pair of collected populations, as a functional of $`A`, is unchanged by $`A\mapsto RA`. Inversion interchanges them under $`A\mapsto-A`, so odd $`A` gives zero charge. A concrete realization is irreversible weak injection without depletion at matched instantaneous rates $`r_\pm(A,E^2)` satisfying $`r_+(z,h)=r_-(-z,h)`, followed by equal collection. The same conclusion holds with a common even temporal weight. The history condition is an additional hypothesis. It does not follow from time reversal of a Hamiltonian, which exchanges initial and final boundary conditions.

For the contact rule suppose the current functional obeys $`j[RE](t)=j[E](-t)` as well as $`j[-E](t)=-j[E](t)`. Then odd $`E` gives an odd current and zero charge. An instantaneous odd constitutive response times any even-in-time, sign-insensitive gate satisfies the test. A time-translation-invariant causal kernel need not commute with $`R`.

## Odd vector potential, nonzero residual contribution

Use two independent localized interband transitions labelled $`\sigma=\pm1`, each initially in its lower level. In units $`\hbar=1` their length-gauge Hamiltonians are

```math
H_\sigma(E)=(1+\sigma E) Z+d E X,\qquad d=2/\sqrt3,
```

with Pauli matrices and upper level $`Z=+1`. The permanent dipole difference reverses on reflection. Indeed $`Z H_\sigma(E)Z=H_{-\sigma}(-E)`, so exchange of transitions accompanied by this choice of local parity implements inversion. Both see the **same** uniform electric field. Take the field-free ground state, the zero-temperature equilibrium limit.

Each excited state in the plus transition decays after the pulse by sending an electron to the right and refilling the hole from the left. Its mirror does the reverse. In the instantaneous-pulse versus slow-collection limit the counted jump in channel $`\sigma` is $`\sqrt{\Gamma}|g_\sigma\rangle\langle e_\sigma|` with signed increment $`\sigma q`. With complete subsequent decay the mean signed charge is exactly $`q(P_+-P_-)`. Here $`P_\sigma` are residual upper populations. This lead model conserves charge. There is no electrochemical bias and no transfer at equilibrium. One can equivalently keep the same small decay rate during the pulse and take $`\Gamma` times pulse duration to zero before waiting for full collection.

Use three consecutive constant fields $`+1,-1,+1` with lengths $`u,2u,u`, centered about zero, $`du=\pi/4`. The area is zero, the field even and $`A` odd. In the plus transition the two outside propagators are $`-i\,\mathbf n\cdot\boldsymbol\sigma` with $`\mathbf n=(1/2,0,\sqrt3/2)` since $`\sqrt{4+d^2}=2d`. The central propagator is $`iX`. The product up to phase is $`(\mathbf n\cdot\boldsymbol\sigma)X(\mathbf n\cdot\boldsymbol\sigma)` with transverse coefficient $`2n_x^2-1=-1/2`. In the minus transition the central pulse has angle $`\pi` in the Pauli exponential, hence gives $`-I`. The two outer factors together give $`-iX`. Consequently

```math
P_+=1/4,\qquad P_-=1,\qquad Q_{\rm pop}=-3q/4.
```

The asymmetry is in residual excited populations collected through mirror-related channels. This example uses polar transitions and directional collection. It makes no assertion about momentum-only transport in a translationally invariant bulk.

## Odd electric field, nonzero contact rectification

Use a neutral, relaxing contact dipole with two opposite orientations $`s=\pm1`, initially equiprobable. In dimensionless field units $`|E|\le1`, the transition rate from $`s` to $`-s` is $`\lambda(1-sE)/2`. These rates give

```math
\dot x=\lambda(E-x),\qquad x=E_{\rm prob}[s],\qquad x(-\infty)=0 .
```

This is a Markov population realization of a Debye polarization. The two orientations are degenerate in the dark, and inversion sends $`s` to $`-s`. For example independent light-assisted transfers in directions $`\pm` can occur at conditional rates $`r_0+\gamma E^2(1\pm s)/2`. The dark rates match. The polarization is a transient bound dipole and produces no remaining band carriers. Both directed transfer rates are nonnegative and their difference gives

```math
j_{\rm pol}=q\gamma E^2 x .
```

The gate is off outside the light pulse even while a polarization tail relaxes. The residual population counter receives nothing from this channel. An instantaneous dipole $`x=E` would give the odd-field cancellation.

Take $`E=1` on $`(-\tau,0)`, $`E=-1` on $`(0,\tau)` and zero elsewhere. This odd pulse has zero area. At its end $`x(\tau)=-(1-e^{-\lambda\tau})^2`. Integrating the differential equation over the illuminated interval where $`E^2=1` gives

```math
Q_{\rm pol}=q\gamma(1-e^{-\lambda\tau})^2/\lambda>0 .
```

A phase lag alone thus defeats that selection rule even with exact inversion of the contacts.

## Regular pulses and scope

Convolve either pulse with a smooth even nonnegative compactly supported approximate identity of integral one. This preserves area, parity, amplitude bound and the required vector-potential parity. The results persist for sufficiently small smoothing. The unitary change is bounded by the integrated Hamiltonian difference by Duhamel. For the dipole, convolution with the normalized causal exponential contracts the time $`L^1` norm and $`|x|\le1`, so the charge change is at most $`3q\gamma\|\delta E\|_1`. Finite weak collection during the first pulse changes its residual charge by a term tending to zero with $`\Gamma` times duration by the bounded finite-dimensional master equation. The zeros therefore require additional response assumptions in this model class. The examples are not material-specific fits.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
