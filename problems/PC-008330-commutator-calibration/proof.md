# When a local squared commutator resolves a connected spectral form factor

Qingyun Qian · PC-8330

## Answer and scope (`partial result`)

A finite-window diagnosis needs a calibrated response at the size of the **connected** signal. Submitted as a **partial result**, this note gives a sufficient criterion for arbitrary probe ranks, an exact local readout for a class of sectors using three squared commutators (one when a branch is known), an error budget for saddle contamination, and a uniform early-time obstruction without adequate resolution. **Exact scope:** the positive spectral criterion holds **only** when the eigenbasis weights are flat or Haar-like (or have discrepancies $\epsilon_w, \delta, \delta_2$ independently bounded at the $1/D$ scale); **no dynamical condition** on a local many-body Hamiltonian is proved to enforce these weight assumptions, and the explicit local-probe examples in Sections 2 and 5 operate in a **single-excitation sector with arbitrary long-range hopping**. In particular, the obstruction applies to the entire early curve even with the eigenbasis held fixed. An exponential fit alone does not decide the spectral test.

Take one invariant sector of dimension $D>1$, with probes preserving it, and the stationary state $I/D$ there. These are conditions of the positive tests, not assumptions about all stationary states. Use units $\hbar=1$, $U=e^{-itH}$ and $Z=\operatorname{Tr}U$. Fix a time window after the chosen transient and before the chosen saturation cutoff. Fix nonnegative normalized smoothing $\mathcal S$ on it, possibly including ensemble averaging. For definiteness measure

$$
K_c=(\mathcal S |Z|^2-B_{\rm sm})/D
$$

in each bin. Here $B_{\rm sm}$ is the prescribed smooth disconnected baseline, e.g. $|\mathbb E Z|^2$ at a time, or the smoothed squared transform of a fitted level density. Use the same unfolding, bins and subtraction for the reference and the measurement. Divide any absolute baseline uncertainty by $D$ in the final error budget. If the reference and alternatives are closer than that resolution, abstain.

## 1. A test for general local projections

Take $A=B=P$, any local projector of sector rank $r$. Let $P_t=U^* P U$, $R=P P_t P$ on its range, $q=\operatorname{Tr} R/r$ and $h=\operatorname{Tr}R^2/r$. Direct expansion gives

$$
z=\frac{D}{2r}C=q-h,\qquad
q=\frac1r\sum_{i,j}|P_{ij}|^2 e^{it(E_i-E_j)}. \tag{1}
$$

Entries here are in an energy basis. Thus two effects can prevent a gap census, the probe weights and the quartic return. They can be tested separately. Put
$\alpha=\sum_i|P_{ii}|^2/r$, $\beta=(1-\alpha)/(D(D-1))$. Define the off-diagonal discrepancy

$$
\epsilon_w=\sum_{i\ne j}
\left||P_{ij}|^2/r-\beta\right|
\left|\mathcal S e^{it(E_i-E_j)}\right|.
$$

Here use a fixed system and time smoothing. The simpler sum without the Fourier factor also suffices. One may group coincident gaps before taking absolute values. Assume $\beta>0$ and that the principal returns satisfy $\mathcal S h\le\epsilon_h$, e.g. by a bound on $\|R\|^2$. Then

$$
\widehat K_c=\frac{\mathcal S z-\alpha}{D\beta}+1-\frac{B_{\rm sm}}D,\qquad
|\widehat K_c-K_c|\le\frac{\epsilon_w+\epsilon_h+\epsilon_z}{D\beta}. \tag{2}
$$

Here $\epsilon_z$ allows error in the measured smoothed $z$. This follows by subtracting the constant diagonal weight and the uniform off-diagonal weight in (1). A known estimate of $\mathcal S h$ can be added to the numerator and only its uncertainty charged. For ensemble use apply per realization before averaging if the calibration varies. Diagonal or nearly conserved probes have vanishing or small gain. This test is useful only when one can bound the errors independently at the required scale. In particular a postulated exponential growth rate provides none of these bounds.

## 2. Exact branch recovery with three local probes

Let a local projector $P$ restrict to rank one, $|a\rangle\langle a|$, in the chosen sector. Take a local partition into three projections $P_1=P,P_2,P_3$ summing to the sector identity. It suffices for the partition relations to hold on this sector. For $A=P$, $B=P_i$ set

$$
v_i=D C_i(t)/2,\qquad q_i=\langle a|U P_i U^*|a\rangle .
$$

Then $\sum q_i=1$ and $v_i=q_i(1-q_i)$ by the variance identity for a rank-one projection. The single reading $v_1$ gives $q_1=(1\pm\sqrt{1-4v_1})/2$ on either known branch. The upper sign applies initially by continuity. For instance $q_1\ge1/2$ is guaranteed for $|t|$ times the width of the occupied spectrum at most $\pi/2$, by projection of the phase arc on its midpoint. On this branch commutator growth tracks decreasing return. On the lower branch growth tracks increasing return.

With three readings no branch assumption is needed when $q_2 q_3>0$. Indeed, writing $p_{ij}=(v_i+v_j-v_l)/2$ for the remaining $l$, one has $p_{ij}=q_i q_j$. Therefore

$$
q_1=\sqrt{p_{12}p_{13}/p_{23}}. \tag{3}
$$

If one of the complementary probabilities is zero, switch partitions or supply the branch. Use (3) **before** smoothing. Absolute errors at most $\epsilon$ in each $v_i$ give intervals of radius $3\epsilon/2$ about the measured $p_{ij}$, intersected with $[0,1]$. Bound (3) by opposite interval endpoints, intersect the result with $[0,1]$, and use upper endpoint one if the denominator can vanish. Empty intersections reject the calibration. On one branch with both true and fitted returns satisfying $|1-2q_1|\ge g>0$, the error is bounded by $\epsilon/g$.

An explicit local implementation is a spin chain in its single-excitation sector with $P=n_1$, $P_2=n_2$, $P_3=(1-n_1)(1-n_2)$. They use at most two adjacent sites. Any Hermitian matrix on this sector can be realized by number-preserving hopping and on-site energies, with arbitrary density interactions that vanish there. Long-range hopping is allowed in this example. The results for general rank need no single-excitation assumption.

## 3. Transfer to level correlations

Let $w_i=|\langle E_i|a\rangle|^2$. Equation (3) recovers
$q_1=|\sum_i w_i e^{-it E_i}|^2$. Two useful calibrations follow.

**Fixed system.** Using the standard identity relating the survival probability of a flat-weight (infinite-temperature) state to the spectral form factor (e.g., del Campo, Molina-Vilaplana, and Sonner, [arXiv:1702.04350](https://arxiv.org/abs/1702.04350); cf. Cotler, Hunter-Jones, Liu, and Yoshida, [arXiv:1706.05400](https://arxiv.org/abs/1706.05400), Sec. 3.1 for operator-averaged OTOCs and spectral form factors), for flat $w_i=1/D$,
$K_c=D\mathcal S q_1-B_{\rm sm}/D$ exactly. This works at arbitrary eigenvalues, **assuming** the eigenbasis weights are controlled independently at the $1/D$ scale (no local many-body dynamical condition is proved to enforce this). A flat first row of a unitary can always be completed to a basis, with the remaining rows generic (for example via arbitrary long-range hopping in the single-excitation sector above). If $\sum|w_i-1/D|\le\delta$, the squared-modulus error is at most $2\delta$ by the triangle inequality. Thus charge $D(2\delta+\epsilon_q)$ for an error $\epsilon_q$ in the recovered return. This conservative bound can be sharpened by smoothing the gap discrepancies as in Section 1.

**Random eigenvectors, without an assumption on the level law.** Suppose conditional on the eigenvalues that the second moments of the weights satisfy
$\mathbb E[w_iw_j\mid E]=(1+\mathbf1_{i=j})/[D(D+1)]$, or deviate by at most $\delta_2$ in summed absolute error. This is a row moment condition, much weaker than a full Haar distribution. A complex Haar row satisfies it by normalizing independent exponential intensities, giving the uniform simplex distribution. Summing its diagonal and off-diagonal terms yields

$$
\mathbb E[q_1\mid E]=\frac{D+|Z|^2}{D(D+1)}\ \ \text{within }\delta_2 .
$$

For smoothing including this average the estimate is $(D+1)\mathcal S q_1-1-B_{\rm sm}/D$, within $(D+1)(\delta_2+\epsilon_q)$. Finite averaging errors must be included. For $M$ independent draws of bin returns in $[0,1]$, add $\sqrt{\log(2/\xi)/(2M)}$ to $\epsilon_q$ for failure probability $\xi$ by Hoeffding. This conditional calibration does not assert that a single chaotic Hamiltonian has self-averaging returns.

For either test, compare the resulting intervals with a prespecified random-matrix tolerance band. An interval inside the band certifies agreement in the chosen bin, one disjoint certifies disagreement. Overlap alone is inconclusive. The target is the designated form-factor test, not every possible higher spectral statistic.

## 4. Saddles and observability

An unstable orbit can dominate a growth fit without representing typical gaps. For example, if the sampled stationary ensemble is $(1-f)\rho_0+f\rho_{\rm sad}$ with $\rho_0$ the calibrated state, the extra raw error relative to the calibrated curve is at most $4f$ for contraction probes. If an independent dynamical estimate bounds the saddle contribution by $c e^{2\lambda t}$, positivity gives the tighter error bound
$f\max\{C_0(t),\min(4,c e^{2\lambda t})\}$.
These follow by linearity and the operator norm bound on a commutator. Before fitting a spectral reference, propagate this error through the scaling of (1) or (3) and then through the spectral gain. For a discarded part of a semiclassical integral one needs an actual remainder bound, including interference if present. A small phase-space volume by itself is insufficient. If a saddle is intrinsic to the calibrated ensemble, its effects have to fit the return and weight estimates themselves. No subtraction of a guessed Lyapunov contribution is justified.

There is also a uniform obstruction that does not depend on semiclassics. Write $H,H'$ in the same eigenbasis. For any contraction probes and the same stationary trace state,

$$
\sup_{|t|\le T}|C_H(t)-C_{H'}(t)|\le16T\|H-H'\| .
$$

Duhamel bounds the unitary difference by $|t|\|H-H'\|$, conjugation costs a factor two, commutation another two, and the difference of squared norms a factor four. This holds simultaneously for all probes.

Take one spectrum of $D$ circular unitary ensemble (CUE) angles in $[0,2\pi)$, and another of $D$ independent uniform angles, as energies of static Hamiltonians in one sector. Sort each and assign them to the same eigenbasis. The smooth density is identical. At positive integer times the mean trace vanishes. The connected reference values are respectively $\min(t,D)/D$ and $1$. Nevertheless with probability tending to one the operator norm difference is $O(\sqrt{\log D/D})$. Thus even the whole collection of raw early-time curves is uniformly close on $T=o(\sqrt{D/\log D})$. No dimension-independent continuous test with a fixed positive raw noise margin can distinguish these alternatives uniformly on that scale. The construction can use the hopping sector above, or arbitrary fixed bases on larger sectors. It makes no claim restricting $H$ to bounded-range chains.

For details, the CUE density relative to uniform circle measures is the squared Vandermonde divided by $D!$. The projection kernel is $\sum_{k=0}^{D-1}e^{ik(x-y)}$. Its two-point density for ordered distinct indices is $D^2$ minus the squared kernel modulus, by orthogonality in the determinant expansion. Fourier integration gives the trace second moment $D-(D-t)_+$ at positive integer $t$. Independence gives $D$ for the comparison ensemble. For an interval $I$ the probability generating function of the CUE count is
$\det(I_D+(z-1)G_I)$, where $G_I$ is the Gram matrix of these $D$ exponentials integrated on $I$. This follows by integrating the two Vandermonde determinants row by row with weight $1+(z-1)1_I$. Since $0\le G_I\le I_D$, this is the law of a sum of independent Bernoulli variables with mean count $D|I|/(2\pi)$. Apply Hoeffding at the $D+1$ equally spaced grid endpoints to both empirical cumulative counts. With probability tending to one the maximum deviation is at most $\sqrt{2D\log D}$. Monotonicity adds at most one count between endpoints. Inverting the two cumulative distributions shows that paired ordered energies differ by $O(\sqrt{\log D/D})$, as used above.

## 5. A positive test with no exponential window needed

Use the flat local row realization in Section 3 with the CUE energies. For $1\le t\le D/2$ at integer times the raw squared commutator itself satisfies

$$
\mathbb E C_1(t)=\frac{2t}{D^3}-\frac{4t^2}{D^5}.
$$

Indeed it is $2(q_1-q_1^2)/D$, and the fourth moment of the CUE trace is $2t^2$ in this range. To see the latter, the square of the power sum $p_t$ is the power-sum symmetric function of cycle type $(t,t)$ in degree $2t$. In its Schur expansion the coefficients are the symmetric-group characters at that cycle type by the Frobenius formula. All partitions of $2t$ fit in $D$ rows, and Schur polynomials are orthonormal under the squared Vandermonde by the alternant formula. Character column orthogonality gives the squared norm equal to the centralizer size $2t^2$. Thus the post-transient averaged raw curve on this scale grows essentially linearly, and applying the readout before averaging gives exactly the spectral ramp. Bins of consecutive such times preserve the relations by averaging. The spectral diagnostic can work with a small algebraic signal and fail for a large exponential one.


## Context

The distinction between growth and spectral chaos is discussed in [the OTOC review](https://arxiv.org/abs/2209.07965), [saddle-dominated scrambling](https://arxiv.org/abs/1912.11063) and [model comparisons in spin networks](https://arxiv.org/abs/2607.02463). The exact relation between operator-averaged OTOCs and spectral form factors is established in Cotler, Hunter-Jones, Liu, and Yoshida ([arXiv:1706.05400](https://arxiv.org/abs/1706.05400)), and the identity equating the return/survival probability of a flat-weight state to the spectral form factor is standard (e.g., del Campo, Molina-Vilaplana, and Sonner, [arXiv:1702.04350](https://arxiv.org/abs/1702.04350)), as are the CUE trace moments. Scoped as a **partial result**, the new contributions here are the three-probe local branch recovery (Eq. (3)), the explicit error transfer across weight discrepancies and saddle contamination (Eq. (2) and Section 4), the uniform paired-spectrum impossibility bound ($O(\sqrt{\log D/D})$ in a fixed eigenbasis), and the nonexponential CUE raw-growth example in a single-excitation long-range hopping sector. No dynamical condition ensuring flat/Haar weights for generic local many-body Hamiltonians is proved, and it is not claimed that all systems can be assigned a spectral class from early-time curves.
