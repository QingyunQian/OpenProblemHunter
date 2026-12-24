# An infrared-uniform second-order error bound for replacing measured flux correlations by well release

Symmetric two-level spin-boson Hamiltonian at zero temperature, fixed finite times, finite exponential ultraviolet cutoff. Covers a coupled ground state and prior release from an equilibrated well.

Use $`H=-\Delta X/2+H_B+\sqrt{\alpha} Z\phi(f)`$ with spectral weight $`|f(\omega)|^2=\omega e^{-\omega/\omega_c}`$. Put $`\tau=t_j-t_i`$, $`s=t_i-t_0`$, $`A=\omega_c^2`$, $`B_s=\omega_c+s A`$ and $`D_s=2\tau^2 A+4\tau B_s`$. Then $`|K_{ij}-P(\tau)|\le\alpha^2(D_s^2 e^{\alpha D_s}+D_0^2 e^{\alpha D_0})/2`$. Use $`s=0`$ on the right for a ground state.

## Two preparations, one observable

Take $`\hbar=1`$, $`H_B=d\Gamma(\omega)`$, $`\phi(f)=a(f)+a^\dagger(f)`$, and $`Z=Q`$ with $`X,Y,Z`$ Pauli matrices. In the state just before the first measurement the measured product has expectation of

```math
S(\tau)=\tfrac12\{Z,e^{iH\tau}Z e^{-iH\tau}\}.
```

Indeed summing the two projected branches with their signs gives this anticommutator. The same operator in the freshly released positive-well state gives $`P(\tau)`$ exactly. We must control changing the state, including system-bath correlations. Write $`g=\sqrt{\alpha}`$ and initially impose an infrared cutoff. All constants below use full integrals.

## Bounds on the state at the first measurement

For either preparation with normalized vector $`\psi`$, the needed estimate for any list of free rotations $`f_l=e^{i\omega t_l}f`$ is

```math
\|a(f_1)\cdots a(f_m)\psi\|\le(g B_s)^m.
```

For a coupled ground vector of energy $`E`$, use $`s=0`$. In distributional frequency variables its $`m`$-fold annihilation $`\psi_I`$ satisfies

```math
(H-E+\sum_{l\in I}\omega_l)\psi_I=-g\sum_{l\in I} f(\omega_l)Z\psi_{I\setminus l}.
```

This follows by commuting the annihilators through the eigenvalue equation. Inverting costs at most $`1/\sum\omega_l`$. Induction therefore gives norm at most $`\prod_l g|f(\omega_l)|/\omega_l`$, since the missing frequency factors sum to the denominator. Integrating against the free rotations gives $`B_0=\int |f|^2/\omega`$. The argument applies directly to a massless ground vector by first localizing annihilation frequencies away from zero. More explicitly, one can derive the recurrence weakly in each finite particle sector by testing against smooth finite-sector vectors. On compact frequency sets away from zero the higher annihilation kernels are locally square integrable by local number moments. These follow from energy moments since $`N_{\omega\ge\delta}\le H_B/\delta`$ as commuting multipliers. The ground vector is in all powers of $`H_B`$ by bootstrapping $`H_B\psi=(E+\Delta X/2-gZ\phi(f))\psi`$: a field maps $`D((1+H_B)^{r+1/2})`$ to $`D((1+H_B)^r)`$ for nonnegative half-integers $`r`$. For annihilation use weighted Cauchy-Schwarz with $`f/\sqrt{\omega}`$ and the remaining energy bounded by the incident energy. For creation, bound the output energy weight by the input weight times $`(1+\omega)^r`$ in the sector formula, take absolute values and use the ordinary creation norm bound with that weighted form factor. The exponential cutoff supplies all these norms. The integrable smeared estimates then remove the localization.

For the held well the initial coherent amplitude is $`-g f/\omega`$. Commuting through the evolution gives the same recurrence with $`H-E`$ replaced in the evolution equation by $`H`$ and the shift $`\sum\omega_l`$ retained. Duhamel and unitarity give

```math
\|\psi_I(s)\|\le \prod_{l\in I}g|f(\omega_l)|(1/\omega_l+s).
```

Indeed the derivative of this product is the sum of the lower bounds' majorants times the missing $`g|f|`$, and the value at zero is exact. This gives the stated $`B_s`$. The ideal held bath has an infrared-divergent coherent particle number. Its finite-time observables here are understood as cutoff limits, not as a normalizable bare Fock displacement. These limits exist by the expansion below applied over the whole finite time from release with both measurement insertions. In the initial coherent state all terms then reduce to convergent contractions and means with the same integrable majorants.

## Uniform comparison by normal ordering

In the free interaction picture set $`Q_u=Z\cos(\Delta u)-Y\sin(\Delta u)`$, $`V_u=Q_u\phi(f_u)`$. The Heisenberg expansion at order $`m`$ integrates $`i^m g^m`$ times nested commutators of $`V`$ with $`Q_\tau`$ over the ordered time simplex, the earliest interaction outermost. Apply the half anticommutator with $`Z`$. Each of the at most $`2^m`$ words has spin norm at most one after averaging the outer two terms. For $`p`$ free-field contractions and $`r=m-2p`$ remaining factors there are $`m!/(2^p p!r!)`$ pairings. Each contraction costs at most $`A=\|f\|^2`$, and the normal product costs at most $`(2g B_s)^r`$ by moving creators to the bra, using the vector estimates on both sides, and summing the choices of creators. Spin operators commute with these free fields.

Including $`\tau^m/m!`$, the majorant for this pair of indices is

```math
\frac{(2\alpha\tau^2 A)^p}{p!}\frac{(4\alpha\tau B_s)^r}{r!}.
```

For convergence of the actual unitary expansion, a length-$`m`$ word on the initial vector has squared norm bounded by the same Wick moment count for $`2m`$ fields before the simplex factors. This is at most $`C^{2m}(2m)^m`$ for a finite $`C`$ by choosing the paired positions and bounding pairings by $`(2m)^m`$. Thus the one-sided Dyson series converges in norm after division by $`m!`$, also for the vector multiplied by $`Z`$. The iterated Duhamel remainder with a unitary on the left has that same bound. One can first use regular finite-mode cutoffs and pass by the field estimates, or use Duhamel on the energy domains above. Separate branches over a finite total time obey the corresponding multinomial bound.

The constant term is $`\cos(\Delta\tau)I`$. For $`p+r=1`$ there are precisely two possibilities.

* One unpaired field. The commutator $`[Q_u,Q_\tau]`$ is proportional to $`X`$ and the outer anticommutator annihilates it identically.
* One contraction. The second commutator uses $`[Q_v\phi_v,X\phi_u]=Q_vX\{\phi_v,\phi_u\}`$ because $`Q_v`$ anticommutes with $`X`$. Since $`Q_vX`$ lies in the span of $`Y,Z`$, the measured contraction is scalar. Explicitly it contributes

```math
4\alpha\int_{0<v<u<\tau}\sin(\Delta(\tau-u))\sin(\Delta v)\operatorname{Re}\langle f_v,f_u\rangle\,dv\,du
```

for **every** premeasurement state.

All dependence on the earlier evolution is consequently bounded by the tail $`e^{\alpha D_s}-1-\alpha D_s`$ about this common expression. Add the fresh-state tail with $`s=0`$ and use $`e^x-1-x\le x^2 e^x/2`$ for $`x\ge0`$. This proves the bound without dropping cross-interval correlations or requiring separation beyond the bath time.

## Context and sources

The preparation issue arises in equilibrium versus release correlations, see 1211.1201. For context on the massless ground state see 1003.5923 and 2102.13373. My argument uses annihilation estimates and an operator cancellation in the measured observable. I found no prior answer on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2544) · [arXiv 1211.1201](https://arxiv.org/abs/1211.1201) · [arXiv 1003.5923](https://arxiv.org/abs/1003.5923) · [arXiv 2102.13373](https://arxiv.org/abs/2102.13373)
