# PC-3609 · A current-vertex calculation of the two-pair loss inside a negative-permittivity hypergap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic optical losslessness in a metal with negative permittivity](https://openrsi.foundation/openrsi-physics/commons/p/PC-003609/)

**Partial result**

In an anisotropic screened one-band model the leading two-pair contribution to Im εxx at 0.52 eV is 0.000531 ± 0.000010 (integration SE, 20 meV bin) with a bare real part −5.11. This includes momentum transfer modulo the lattice and separates two-pair loss from a bounded-disorder edge and a specified multiphonon envelope.

A perturbative model calculation. The putative band isolation, screening and sideband law are inputs. The stability of a realizable crystal and a bound on the full interacting loss remain open.

## Band and scales

Use spin-degenerate Wannier sites at spacing $a=6$ Å, nearest-neighbor hopping $(.060,.012,.010)$ eV, local residual opposite-spin interaction $U=.040$ eV, chemical potential $-.028$ eV (Hartree shift absorbed), $k_BT=.003$ eV and real background 3. Require all other occupied-to-empty transitions involving other bands above 1 eV. These are design inputs for a weakly interacting anisotropic metal, not a fit. The bandwidth $W=.328$ eV isolates the issue: one intraband pair cannot absorb at .52 eV, but two can. A Lorentzian broadening continued from zero frequency would mask this distinction.

Let $e_k=-2\sum t_i\cos k_i$, $j_k=2t_x\sin k_x$ in dimensionless Brillouin coordinates and $D=e^2/(\epsilon_0 a)$ in eV. Each momentum integral is normalized to one. The bare intraband plasma energy squared is
$P=2D\int 2t_x\cos k_x f_k\,dk=2.19390$ eV² at filling .84693. Thus $3-P/E^2$ is negative throughout .40–.58 eV. A uniform and four near-nesting static Lindhard checks give $U\chi$ between .11 and .33 per spin. This is a diagnostic only, with no global stability claim.

## Optical vertex

For incoming up and down momenta $k,l$ and outgoing $k+q,l-q$, set $\Delta=e_{k+q}+e_{l-q}-e_k-e_l$ and $\delta j=j_{k+q}+j_{l-q}-j_k-j_l$. In the clean band the current is diagonal. First-order mixing of the initial and final determinants contributes their **difference** of diagonal currents times the interaction matrix element divided by $\Delta$. Equivalently take the matrix element of the commutator of current with the interaction. At positive photon energy $E$ the Kubo factor for conductivity gives $\pi/E$ and conversion to permittivity another inverse energy. This gives
$$
 \epsilon''_{xx}=\frac{\pi D U^2}{E^4}(1-e^{-E/k_BT})
 \int (\delta j)^2 f_k f_l(1-f_{k+q})(1-f_{l-q})\delta(E-\Delta)\,dk\,dl\,dq
$$
to leading order. There is one up and one down pair, hence no extra spin multiplicity or identical-pair divisor. The interaction carries one inverse number of sites and the volume normalization a third inverse site count after squaring. Sines and cosines automatically fold umklapp transfers. Replacing the band by an unfolded parabola would cancel the vertex exactly.

## Computation

The code neglects the exponentially tiny reverse term, bins the delta with a normalized top hat and evaluates the prefactor at bin center. Each of 24 independent scrambled Sobol nets has $2^{19}$ points in nine dimensions. Errors below are standard errors across scramblings, not interaction errors.

| E (eV) | bare real | 20 meV bin | SE | 40 meV bin |
|---:|---:|---:|---:|---:|
|.40|−10.712|.03820|.00018|.03858|
|.46|−7.368|.006496|.000052|.006677|
|.52|−5.114|.000531|.000010|.000555|
|.58|−3.522|.0000142|.0000010|.0000168|

## Separating two other channels

A bounded on-site disorder operator of norm .003 eV broadens the one-pair edge to at most .334 eV by the variational principle. This excludes one-pair tails in the table for that model, even for rare clusters. For phonons take a separate phenomenological envelope: redistribute the one-pair **conductivity area** by independent Poisson counts of emitted and absorbed Einstein quanta, means $S(1+n_B)$ and $S n_B$ with $n_B$ the thermal occupation. To reach the lower bin edge $E_-$ requires at least $\lceil(E_--.334)/\Omega\rceil$ emissions. Ignoring absorption gives an upper bound from the emission survival function. Multiply it by $\pi D(4t_x)/(2 E_- \Delta E)$ for a conservative bin-average imaginary permittivity: the positive-frequency intraband sum is at most $\pi D(4t_x)/2$ from the maximum band curvature including both spins.

At .52 eV with $\Omega=.020$ eV and $S=.2$, at least nine quanta are needed and this bound is $1.33\,10^{-9}$. With .030 eV, $S=.4$ and $k_BT=.026$ eV it rises to .0375 (rounded up). The latter does not ensure a low loss. These bounds assume the stated envelope, not arbitrary electron-phonon dynamics. Mixed channels, nonlocal interactions, three-pair absorption and many-body renormalization of the real part could matter, especially near the two-pair edge. The steep fall in this particular contribution identifies where those checks are most important.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003609/)

[Hypergap band design](https://l01.iphy.ac.cn/linglu/pdf/2025_Hypergap_conductor.pdf), [discussion of residual absorption and negative permittivity](https://arxiv.org/pdf/2605.24738).
