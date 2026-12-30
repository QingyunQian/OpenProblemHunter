# PC-13647 · Half-sum and increment alignments in a finite conditional turbulence ensemble

**Partial result.** A 48-cubed low-Reynolds-number experiment without an identifiable constant-flux range. No inertial-range conclusion.

I reran the 32-member experiment and added the missing half-sum in the same two-point frame, distinguishing energy fractions from angle distributions.

## Measurement

This is a conditional ensemble calculation. It uses one forced turbulent reference, initial-condition randomness only, and the spatial average in a periodic cube. Its scope is the finite moderate-resolution experiment. There is no limit in Reynolds number implicit in the figures below.

With $L=32$ perturbed members, define

$$
 U=L^{-1}\sum_s u_s,\quad C=L^{-1}\sum_s(u_s-U)(u_s-U)^T,\quad D=\mathrm{sym}\,\nabla U .
$$

Use the eigensystems $C=\sum_j\mu_j a_j a_j^T$, $D=\sum_i\lambda_i e_i e_i^T$ in **decreasing** order in each case. The unsigned angle is $\theta_{ji}=\arccos|a_j\cdot e_i|$. Compute

$$
 c_i=\sum_j\mu_j\cos^2\theta_{ji},\quad
 f_i=\frac{\langle c_i\rangle}{\langle\mathrm{tr} C\rangle},\quad
 T_i=-\langle \lambda_i c_i\rangle,\quad T=\sum_i T_i.
$$

The $f_i$ are energy shares and weight high-variance parts of the box more. The angle averages below are uniform in space. Isotropic axes would have $\langle\cos^2\theta\rangle=1/3$ and $\Pr(|\cos\theta|>0.9)=0.1$. The ratio $1-T/T_3$ measures the fraction of the *mean* most-compressive contribution lost to the other two directions. It retains the sign of the intermediate contribution. None of the $T_i$ is evaluated as the product of two spatial averages.

### Flow and scale registration

Solve the forced incompressible equations in a $2\pi$ cube with a Fourier Galerkin cutoff $0<|k|\le15$ on a $48^3$ grid,

$$
  \dot{\hat u}(k)=P_k\widehat{u\times\omega} -\nu |k|^2\hat u+\hat f,\quad
 P_k=I-kk^T/|k|^2,\quad \nu=0.0105 .
$$

Products on this grid are alias-free for the retained ball since $3(15)<48$. Use SSPRK3 with step 0.027 and project each stage. The reference forcing for $0<|k|\le2$ is $0.1\hat u_{\rm ref}/(2E_{\le2,\rm ref})$ and zero elsewhere. The same stored three stage forces go into every member. Thus the injection difference at equal point and time is zero in the **velocity equations**, eliminating direct uncertainty forcing. Individual energy inputs $f\cdot u$ can differ. This is the common-force protocol of Ge et al. with a modified low-mode cutoff.

Seed the reference with projected Gaussian noise weighted by $\exp(-k^2/9)$, normalizing kinetic energy to 0.46. Equilibrate for 840 steps. The final reference energy is about 0.584, and its dissipation at branching is 0.0998 compared with input 0.10. Add independent projected Gaussian perturbations on $12\le |k|\le15$ of rms speed 3.5% of the reference rms speed. Continue for 720 steps. The unperturbed trajectory enters the forcing protocol and scale matching only. It is not counted as a member.

Sample every 60 steps so that snapshot $s$ is at $t=1.62s$. The Gaussian kernel in [Vela-Martín, Eq. (3.2)](https://doi.org/10.1017/jfm.2025.10685) gives the scale equation

$$
 \sum_k |k|^2|\hat u_{\rm ref}|^2\exp[-|k|^2\ell^2/\pi^2]
  = \sum_k |k|^2|\hat U|^2 .
$$

There is a unique positive root when the right side is between zero and the unfiltered reference value. Define $k_*=\pi/\ell$ (the squared-amplitude e-folding wavenumber). Take the last seven snapshots, including an early control at which $k_*$ exceeds the cutoff. Spatial derivatives are spectral.

On these seven snapshots the reference has mean kinetic energy 0.5743, dissipation 0.09993 and $Re_\lambda=(2E/3)\sqrt{15/(\nu\epsilon)}\simeq45.8$ using averaged inputs. The nominal resolution $k_{\max}\eta\simeq0.88$ makes the smallest scales sensitive to truncation. The forward flux $-\sum_{|k|\le q}\operatorname{Re}[\hat u^*\cdot\widehat{u\times\omega}]$ of the reference is 0.0888, 0.0722, 0.0601, 0.0456, 0.0342 at $q=2,3,4,5,6$. The useful comparison is the passage of $k_*$ down into the unforced forward-transfer scales, especially $q$ near 3–5. The flux is falling, so the inertial interval is short and contaminated by viscosity. These results cannot establish an asymptotic constant-flux plateau.

## Alignment and cancellation

The leading covariance axis preferentially follows compression. Its mean angle to that direction is about $30^\circ$–$33^\circ$, far from a common eigenbasis. At $s=10$ the full matrix of mean angles in degrees, with covariance axes in rows and strain directions in columns, is

$$
 \begin{pmatrix}
 73.4&69.4&30.7\\
 59.2&45.6&67.7\\
 40.1&57.7&75.3
 \end{pmatrix}.
$$

The middle pair is weakly matched. The smallest covariance axis preferentially points towards extension. The following shares and rates are in **extension, intermediate, compression** order. The column $p$ is the fraction with $|a_1\cdot e_3|>0.9$.

| $s$ | $\ell$ | $k_*$ | $p$ | $f_1,f_2,f_3$ | $T_1,T_2,T_3$ | $T$ | lost fraction |
|---:|---:|---:|---:|---|---|---:|---:|
| 6 | .148 | 21.15 | .416 | .221, .194, .585 | −.0060, −.0008, .0204 | .0135 | .335 |
| 7 | .235 | 13.36 | .429 | .218, .202, .580 | −.0124, −.0020, .0424 | .0279 | .341 |
| 8 | .346 | 9.09 | .424 | .212, .223, .564 | −.0212, −.0043, .0753 | .0497 | .339 |
| 9 | .518 | 6.06 | .455 | .212, .245, .543 | −.0334, −.0075, .1145 | .0736 | .357 |
| 10 | .731 | 4.30 | .488 | .209, .260, .531 | −.0431, −.0100, .1461 | .0930 | .363 |
| 11 | .966 | 3.25 | .527 | .206, .274, .520 | −.0520, −.0124, .1749 | .1105 | .368 |
| 12 | 1.203 | 2.61 | .512 | .218, .280, .502 | −.0594, −.0155, .1824 | .1075 | .411 |

The intermediate component is a sink on average here even though $\lambda_2$ may change sign locally. The compressed fraction drops as the mean variance grows and the intermediate fraction increases. At $s=10$ the absolute $\langle c_i\rangle$ are $(0.0552,0.0689,0.1407)$, with mean $\cos^2\theta_{13}=0.713$. Keeping only points with $\mu_1-\mu_2>0.10\,\mathrm{tr}C$ and $\lambda_2-\lambda_3>0.10\|D\|_F$ gives 0.726. The preferential orientation is present even when the respective eigenvectors are well separated. Full per-snapshot weights and angle statistics are in [check.txt](check.txt).

## Is the stress a scalar multiple of the strain?

Define $A=C-\mathrm{tr}(C)I/3$ and $z=-A:D/(\|A\|_F\|D\|_F)$. A nonnegative scalar eddy viscosity for this stress would require $z=1$ wherever both tensors are nonzero. A preference for a compressive axis is a weaker statement. Even an arbitrary *signed* local scalar multiplier leaves a pointwise squared relative residual $1-z^2$ after optimal projection. [check.txt](check.txt) gives the cosine distributions and the root mean squared relative residual. The stress cosine is positive on average, with a broad distribution.

### Separating sample misalignment from physical misalignment

Since both tensors are estimated, direct angular errors can be inflated by sampling. Use four disjoint groups of members (identifier modulo four). Within each group compute $A_g$ from the unbiased sample covariance, using divisor $L/4-1$, and $D_g$ from the group mean. Conditional on the common trajectory these are independent *across groups*. Within-group independence is unnecessary. For distinct $a,b,c,d$,

$$
 \mathbb E[(A_a:A_b)(D_c:D_d)]=\|A_\infty\|_F^2\|D_\infty\|_F^2,\qquad
 \mathbb E[(A_a:D_c)(A_b:D_d)]=(A_\infty:D_\infty)^2.
$$

Here the subscript denotes an infinite perturbation ensemble at fixed resolution and reference. Spatially average both estimates, symmetrize over all assignments, and report one minus the ratio of the second to the first. Each product is unbiased for its target. The ratio need not be unbiased. Under exact parallelism the *difference* of the products has zero expectation. This comparison avoids counting the norm of sampling noise as physical decorrelation. In addition, estimate $T$ from cross pairs $-\langle A_a:D_b\rangle$ and mean enstrophy from $2\langle D_a:D_b\rangle$, $a\ne b$, using incompressibility and periodicity. The two disjoint half ensembles separately recompute angles and weights on every seventh grid point. Their spread diagnoses perturbation sampling, with no assumption of independence between neighboring spatial points or times.

| $s$ | mean $z$ | 10%, median, 90% | fraction $z>0.9$ | cross $k_*$ | cross $T$ | cross angular deficit |
|---:|---:|---|---:|---:|---:|---:|
| 9 | .560 | .128, .632, .891 | .087 | 5.83 | .0741 | .440 |
| 10 | .595 | .200, .663, .898 | .097 | 4.08 | .0939 | .396 |
| 11 | .619 | .204, .700, .920 | .136 | 3.04 | .1119 | .281 |
| 12 | .605 | .174, .688, .911 | .120 | 2.40 | .1095 | .250 |

For example at $s=10$ the raw mean cosine in the two half ensembles is only 0.533 and 0.511, compared with 0.595 for all members. So the finite-ensemble bias in the simple mean cosine is appreciable. The corresponding compressed shares, 0.531 and 0.522, are close to the full value. The cross estimates still show a substantial norm-weighted angular deficit. In particular, positive transfer over about 95% of space at this time is compatible with only 10% having almost parallel tensors. A locally scalar eddy viscosity misses systematic geometry in this ensemble. These estimates provide a sampling check, not a precision extrapolation of individual angle histograms.

## Pairwise checks and stress convention

For a direct check take $w=u_1-u_{\rm ref}$ with member 1 and resolve its squared norm in the strain axes of the reference. For a two-point comparison use the nearest positive grid lag to $\ell$, along each Cartesian axis in turn. If $h=\delta u_{\rm ref}/|\delta u_{\rm ref}|$ and $n$ is the separation direction, the symmetric relative deformation is proportional to $\mathrm{sym}(h n^T)$. Its stretching and compressing directions are proportional to $h+n$ and $h-n$, with the third direction given by their cross product. Project $\delta w$ onto these axes and average the three sets of energy fractions. Factors of two in defining the half-increments cancel from these ratios. This comparison uses three directions and one pair and is distinct from a spherical-shell average.

[Ge, Rolland and Vassilicos (2023), Fig. 10 and accompanying text](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CF8F386F2EF2EE088CFE6CBE6E2857EE/S0022112023009679a.pdf/production_of_uncertainty_in_threedimensional_navierstokes_turbulence.pdf) report approximate pair shares 0.23, 0.19, 0.58 for F1/F2 in the present stretching-to-compression order in their similarity regime. Their [two-point study, Sec. 5 and Figs. 11–12](https://arxiv.org/pdf/2507.07314) reports enhanced strong compression alignment relative to stretching, with a weaker separation for the increments than one might infer from a one-point production argument.

Here the local pair shares start at $(0.223,0.201,0.576)$ in snapshot 6, close to the reported similarity ratios. At snapshot 10 they are $(0.246,0.302,0.453)$ and by snapshot 12 they are $(0.265,0.327,0.409)$. The corresponding two-point triplets are $(0.326,0.326,0.348)$, $(0.345,0.257,0.398)$ and $(0.365,0.225,0.410)$. For the increment the compression advantage over extension is modest. The half-sum behaves differently. The ensemble weights continue to favor compression more strongly than the local pair as decorrelation progresses. A single difference vector has rank-one outer product and uses the reference strain, so its alignment need not agree with the principal axes of a conditional covariance in mean strain.

**Half-sum control.** At the same locations take $w_+=[w(x+r)+w(x)]/2$ and use the identical frame and energy weighting. In snapshots 6 through 12 the compressive shares are 0.4887, 0.5024, 0.4684, 0.4479, 0.4381, 0.4203 and 0.4056. At snapshot 6 the complete triplet is (0.2808, 0.2305, 0.4887). At 12 it is (0.3041, 0.2903, 0.4056). The compressive component is largest throughout, with a clearer preference at early lags than for the difference. At snapshot 12 its share is actually slightly smaller than the difference share. This distinguishes the two observables of Ge et al., Sec. 5.2, Fig. 11. Squared energy shares do not give a full angle distribution.

**Resolution.** The measured $k_{\max}\eta$ is 0.875. The mean forward flux falls from 0.0888 at 2 to 0.0456 at 5 for mean dissipation 0.09993. No constant-flux interval has been resolved. The alignment comparison is a low-Reynolds-number box diagnostic.

Use the natural stress $-C$ for the transfer decomposition. Adding a symmetric divergence-free tensor $G$ gives $\int G:D=\int \partial_j(G_{ij}U_i)=0$ by periodicity. This leaves the integrated work fixed while individual projected contributions can change. The measured angles and $c_i$ use the velocity covariance itself and are unchanged by such a rewrite of the mean equation. No assertion of pointwise alignment for all equivalent stresses follows.

## Reproducibility and scope

[statistics.json](statistics.json) stores numerical summaries, the three-axis mean angle and mean squared cosine matrices, absolute weights and their variances, pairwise controls, split estimates and the SHA-256 for every analyzed input snapshot. Each raw file consists of three contiguous real float32 arrays in component, x, y, z order, with z fastest. [ensemble.cpp](ensemble.cpp) produces them. [verify.py](verify.py) checks the column and row normalizations, transfer contraction in two bases, totals, signs and cancellation. Snapshot bytes may vary across compiler, CPU and FFT library builds, especially after nonlinear error growth. The data address this reference trajectory. Different forcing protocols, independent reference fields, a resolution study and higher Reynolds numbers are needed to establish universality.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013647/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14341#issuecomment-8211918093) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0bd43d964d856912361e917857587551fe965878/problems/fluid-dynamics/PC-013647-ensemble-strain) · [Sources and checks](README.md)
