# Conditional finite-array winding calculation and a photon-lifetime budget

Conditional theoretical partial result. No compatible realization of initialization, nonlocal couplings, site controls and phase-sensitive collection is established.

## Revision and scope

### Loss and phase access

With six independent photons of lifetime $\tau_{\rm ph}$ the no-loss probability is $e^{-6T/\tau_{\rm ph}}$. Thus for 95% survival $\tau_{\rm ph}\ge 6T/[-\log(.95)]$. At $U/(2\pi)=10^6$ Hz the two nominal values of $UT$ below, $1.4022\times10^6$ and 2000, give loop times of about 0.223 s and 318 microseconds. They require about 26.1 s and 37.2 ms, respectively. Against the 28 microsecond mean photon decay time reported by [Wang et al.](https://arxiv.org/pdf/2401.17022), these sufficient lifetimes are roughly $9.3\times10^5$ and $1.33\times10^3$ times longer. This compares one assumed interaction scale and loss budget, not a lower bound on all possible protocols.

A formal phase test would prepare a coherent two-arm control, condition the profile on its state and measure both control quadratures after erasing the path label. The contrast is the complex overlap including residual apparatus records. Separate populations do not recover it. Reconstructing an overlap product would require coherent pair preparations and phase-referenced measurements at successive angles, with a closed phase convention. No cost or visibility guarantee for those operations is included. Initialization and coherent collection could worsen the quoted survival budgets. Postselection cannot restore unseen differential phases.

We give a conditional finite-model construction to [PC-5276](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5276). It uses a two-dimensional spherical network of programmable circuit-QED resonators, with engineered complex hopping including non-nearest links. We assume access to the pinned state initially and specify the required loss and phase-coherence rates. This is an analog Hamiltonian design and finite calculation. The requirements are demanding. We do not infer that a particular existing chip can meet them.

## 1. Two pinned zeros in a finite array

Work in the number-conserving rotating frame with $N=6$ photons. Take sphere flux $d=2N=12$, two units above the Laughlin ground-state flux $2(N-1)$. Write $x=\cos\theta$. Define

$$ f_j(x,\phi)=\sqrt{\binom dj}\left(\tfrac{1+x}2\right)^{(d-j)/2}
 \left(\tfrac{1-x}2\right)^{j/2}e^{ij\phi},\quad j=0,\dots,d . $$

Sample $x$ by the 15-point Legendre–Lobatto rule on $[-1,1]$ with weights divided by two. Split each nonpolar ring weight equally among 25 equally spaced azimuths, using 37 on the equator. Each pole is one site. Denote the 339 resulting area fractions by $w_i$. The matrix $V_{ij}=\sqrt{(d+1)w_i}f_j(i)$ is an isometry by Fourier orthogonality and the beta integral. $P=VV^\dagger$ has monopole link phases and magnitude proportional to $\cos^d(\theta_{ij}/2)$. Use energy unit $U$, $\hbar=1$, band splitting $\Delta=1200$ and local pair repulsions

$$ K_i=\frac{2d+1}{(d+1)^2w_i},\qquad W=\sum_i K_i\binom{n_i}2. $$

These positive Kerr terms and all links are fixed. The base one-particle hopping matrix is $\Delta(I-P)$. The site controls below are **real scalar detunings**. Negative sidelobes of the moving profile are allowed. A single translating on-site delta on a coarse lattice is not assumed.

Put a stationary defect at the north pole and a moving defect on the equator at azimuth $\alpha$. The control run puts the stationary defect at the south pole. In either case let $E$ be diagonal, with entries $1/[(d+1)w_i]$ at the chosen pole, zero away from that pole and the equator, and on the equator

$$
 E_i=\frac{\sum_{m=-d}^d e^{im(\phi_i-\alpha)}}{37(d+1)w_i}.
$$

Writing $p$ for the sum of the two normalized coherent projectors (column vectors $\overline{f_j}$ evaluated at the desired defect points), Fourier interpolation gives $V^\dagger E V=p$ for **every** $\alpha$. The largest absolute entry is below 17.721. The actual hardware detuning is $E_i/(1-E_i/\Delta)$. Let $B=I-E/\Delta$. The one-particle matrix and full six-photon parent are

$$
 h=\Delta(B^{-1}-P),\qquad H_0=d\Gamma(h)+W ,
$$

where $d\Gamma$ means the sum of a one-body operator over photons. The rational correction is important. Since $V^\dagger B V=I-p/\Delta\le I$, conjugation by $B^{1/2}$ gives a positive operator and $\ker h=BV\ker p$ **at finite splitting**.

In band coordinates take the normalized bosonic polynomial

$$
 g_\alpha\ \propto\ \prod_{i<j}[ij]^2\prod_i[i\,a][i\,b(\alpha)],
$$

where brackets are spinor determinants, $a$ is the selected pole and $b$ the equatorial point. The physical zero vector is the normalization of $(BV)^{\otimes N}g_\alpha$. It lies in the one-particle kernel in each slot. Sitewise rescaling preserves all coincidence zeros. Conversely a zero vector must be in that kernel and must vanish when two photons coincide at any site. In the sampled band the pair contact is exactly the sphere contact: the equatorial and other azimuthal rules integrate modes through order $2d$, and the equal-index products left in $x$ have degree at most $2d$. Equivalently the pair polynomial is determined at more than $2d$ distinct points. Bosonic symmetry forces a double zero on each diagonal. Dividing out these factors and both single zeros exhausts degree $d$ in every coordinate. Hence the zero state is unique throughout the path.

## 2. A uniform gap estimate

In band Fock space let $a_j$ annihilate orbital $j$ and use

$$
 A_m=\sum_{i+j=m}\sqrt{\binom di\binom dj/\binom{2d}m}\,a_i a_j .
$$

The compressed model is $\sum_m A_m^\dagger A_m/2+d\Gamma(p)$. It is rotationally covariant. Its gap depends only on the two-hole separation, here $\pi/2$ for **both** experiments. [band.py](band.py) constructs the 18,564-dimensional sparse matrix. The computed first positive energy is 0.260853519, with ground residual below $10^{-13}$. This is a numerical spectral input. The following comparison transfers a conservative 0.26 to all angles on the full array without using a many-body truncation in the physical site basis.

Set $b=1-\|E\|_{\rm bound}/\Delta$, $a=1+\|E\|_{\rm bound}/\Delta$, using the uniform analytic Dirichlet-kernel bound in [budget.py](budget.py). For any vector write $y=Vu+z$ with $V^\dagger Bz=0$. Then

$$ y^\dagger BhBy=\Delta z^\dagger Bz+u^\dagger(I-p/\Delta)p u.$$

Meanwhile $y^\dagger[\Delta(I-P)+VpV^\dagger]y\le(\Delta+4)\|z\|^2+2u^\dagger p u$ since $\|p\|\le2$. Thus the first form dominates the second times $c_1=\min\{b/(1+4/\Delta),(1-2/\Delta)/2\}$. Apply the congruence $B^{\otimes N}$ to $H_0$. Other slots supply at least $b^{2N-2}$ and the diagonal contact term at least $b^{2N}$. The result dominates

$$ c\{d\Gamma[\Delta(I-P)+VpV^\dagger]+W\},\qquad
 c=\min(c_1 b^{2N-2},b^{2N}). $$

Split a state into its all-band component $u$ and remainder $z$. The inequality

$$
 \|W^{1/2}u\|^2\le(1+2\|W\|/\Delta)
 (\|W^{1/2}(u+z)\|^2+\Delta\|z\|^2/2)
$$

leaves half the out-of-band penalty in reserve. The compressed pin term is positive and block diagonal for this split. By the min-max principle and $\|B^{\otimes N}\|\le a^N$, the physical gap is at least

$$
 \frac{c}{a^{2N}}\min\left\{\Delta/2,\frac{0.26}{1+2\binom N2\max K_i/\Delta}\right\}
 \simeq 0.022406 .
$$

Uniqueness and compactness alone give strict positivity. Only the numerical size estimate relies on the band eigensolve.

## 3. Exact moving vector and statistical phase

On each nonpolar ring use azimuthal Fourier modes with generator $G$ of eigenvalue $m-N$. The 25-point rings use $m=-d,\ldots,d$, the equator $m=-d,\ldots,2d$. The poles use $m=0,d$. This choice covers all harmonics of the product of the moving Dirichlet profile and a band orbital. Thus exactly,

$$ e^{-i\alpha G}B_0 V=B_\alpha V\operatorname{diag}(e^{-i\alpha(j-N)}).$$

For $\mathcal G=d\Gamma(G)$ the normalized whole-array ground vector is consequently $\psi_\alpha=e^{-i\alpha\mathcal G}\psi_0$, in a periodic gauge. **The full interacting Hamiltonian need not rotate by conjugation.** It is the exactly known ground vector that rotates.

Each hole is separated from the other by $\pi\sqrt{6}/2\simeq3.85$ magnetic lengths along the surface. Squared overlap of their bare coherent orbitals is $2^{-12}$. At the initial angle both site occupations vanish. With reference uniform density $(N+1)w_i$ at this flux, a cap of angular radius 0.78 at the pole has deficit 0.515. The moving cap at 601 sampled angles gives 0.490 to 0.512 within rounding. The caps do not intersect. The cap test is a finite-size density diagnostic, separate from the exact polynomial zeros. The same construction permits joint motion: place two equatorial profiles a quarter-turn apart, sum their $E$ entries before the rational correction, and translate both by the same angle. The separation and projected gap are unchanged. Use twice the single-ring bound in the congruence estimate for that optional path.

Each Berry phase divided by $2\pi$ is $\langle\mathcal G\rangle$. To obtain it including finite-band dressing, put $R=V^\dagger B^2 V$, $A=BV R^{-1/2}$, and normalize $y=\exp[d\Gamma(\log R)/2]g_0$. Then use $\langle y|d\Gamma(A^\dagger G A)|y\rangle$. [verify.py](verify.py) checks the isometry, detuning interpolation, off-grid rotation, nonnegative spectrum of the one-body matrix at test angles and vanishing lifted one-body energy. The two expectations are $+3.2637056472$ and $-3.2637056472$. The same equator with the other hole inside versus outside therefore gives

$$
 \Delta\gamma=1.054822589\,\pi\pmod {2\pi}.
$$

The bare band result is $1.054822574\,\pi$. This is a fractional full winding, near the semion value $\pi$, not an exact thermodynamic quantization. A full winding measures twice an exchange phase modulo $2\pi$. Reversing the loop reverses the sign. The area, flux, photon number and moving profile are matched.

## 4. Timing and coherence

There are two protocols. For the strictly adiabatic limit use $H_0(\Omega t)$ as given. The energy of the instantaneous state vanishes exactly. For a finite-time implementation add **fixed** one-body hopping $\Omega G$ at design time. There is still only on-site time dependence. This second option implements exact transitionless following at uniform speed: substituting $\psi_{\Omega t}$ solves the Schrödinger equation. The total phase of that periodic vector vanishes over the cycle, so its dynamical phase must be accounted for. Simply reading the final moving state alone would miss the statistics.

For a direct interferometric measurement, compare the transitionless arm to a frozen-profile arm with identical hopping $\Omega G$, initialized in the same vector. In the frozen arm the first energy shift is $\Omega\bar G$, $\bar G=\langle\mathcal G\rangle$. Write $g$ for the gap lower estimate, $M=108\ge\|\mathcal G\|$, $\sigma=\|(\mathcal G-\bar G)\psi_0\|$. On the complementary space the frozen eigenvalue is separated from the complementary compression by at least $g-2\Omega M$. Schur complementation bounds the energy correction by $\Omega^2\sigma^2/(g-2\Omega M)$ and the excited spectral weight of the initial vector by $(\Omega\sigma/(g-2\Omega M))^2$. The same Weyl gap bound holds at every moving angle. The Ramsey overlap, frozen bra against moving ket after $T=2\pi/\Omega$, is consequently $e^{i2\pi\bar G}$ up to phase error $2\pi\Omega\sigma^2/(g-2\Omega M)$ and amplitude error at most twice the excited weight.

The bare generator deviation is 1.29103 in [the band run](pilot.txt). Differentiating the exact lifted vector, subtracting the bare mean phase and dividing by its minimum norm gives

$$
 \sigma\le [a^N(1.30)+Na^{N-1}\|E'\|/\Delta]/b^N<2.203.
$$

Here $\|E'\|\le d(d+1)/[(d+1)w_{\rm ring}]$ by summing absolute Fourier indices. Use $\Omega=g/5000$. [budget.txt](budget.txt) gives a full period about $1.4022\times10^6/U$, gap above $0.0214U$, per-loop phase error below 0.0064 rad and excited weight below $2.13\times10^{-7}$. The two-loop systematic phase uncertainty is below 0.013 rad. For independent uniform loss $\kappa$ per photon and extra interferometer visibility decay $\Gamma$, require $e^{-6\kappa T}\ge0.95$ and $e^{-\Gamma T}\ge0.98$. Sufficient rates are $\kappa/U\le6.09\times10^{-9}$ and $\Gamma/U\le1.44\times10^{-8}$. Number postselection removes loss events in this model. Additional differential calibration errors must be controlled, for example a residual Hamiltonian error $\eta$ incurs state error at most $T\eta$.

These are stringent sufficient numbers. For $U/2\pi=1$ MHz the conservative Ramsey loop is about 0.223 s. Where only geometric reconstruction is needed, the exact moving vector can instead be sampled interferometrically at neighboring angles and the phase of the ordered product of overlaps taken in the fine-mesh limit (use later bra against earlier ket). This cancels arbitrary phase choices at each point. At $UT=2000$ exact transport in the calibrated model requires only $\kappa/U\le4.27\times10^{-6}$ and $\Gamma/U\le1.01\times10^{-5}$ for the same two visibility factors. This fast version tracks the gapped parent by construction and does not use the slow reference-arm perturbation bound.

For completeness a conservative unassisted bound follows in the parallel gauge. The reduced inverse $S$ has norm at most $1/g$ and $\|S'\|\le3\|H_0'\|/g^2$ by differentiating the spectral inverse on the ground and complementary blocks. The parallel vector has first and second derivative norms at most $\sigma$ and $2M\sigma$. In the scaled equation $i\Omega\partial_\alpha\psi=H_0\psi$, adding the first correction $i\Omega S\psi'$ to the parallel vector and integrating its residual bounds the total error by

$$
 \Omega\left[(2\sigma+4\pi M\sigma)/g+
 6\pi\|H_0'\|\sigma/g^2\right],\qquad \|H_0'\|\le N\|E'\|/b^2.
$$

This is much slower (see [budget.txt](budget.txt)) and is a sufficient estimate only. The fixed rotation bias avoids relying on this loose adiabatic time.

## Background

Relevant work includes [the analog photon lattice](https://arxiv.org/abs/2401.17022), [cavity polariton pinning](https://arxiv.org/abs/1711.08059), [impurity interferometry](https://arxiv.org/abs/2511.09445), [thin-cylinder digital braiding](https://arxiv.org/abs/2303.04806), [static digital FCI states](https://arxiv.org/abs/2610.41017) and [single-hole sphere motion](https://arxiv.org/abs/2611.10687). We use an isometric spherical sampling idea also used in our separate [three-body design](https://github.com/OpenRSI-Foundation/physics-commons/issues/4384). Here the key ingredients are the finite-splitting detuning correction, an explicit band-to-array gap comparison, and the rotating two-arm measurement with a common static hopping bias.
