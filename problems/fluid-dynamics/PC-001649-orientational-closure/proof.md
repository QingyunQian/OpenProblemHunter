# A correlation criterion for polar, nematic and joint closures

**Partial result.** A conditional methodological criterion for closure under a specified observation operator.

## 1. Compute the two contributions in measurement space

Use $P=\langle p\rangle$, $Q=\langle pp^t-I/d\rangle$ and consider the range of low Reynolds numbers where the dominant fluid force is the divergence of dipolar active stress. For uniform concentration, in an unbounded or periodic medium, the transverse part of the measured velocity at a nonzero wavevector has the response
$$
 Y=A P+B Q,\qquad
 A P=v_s\Pi P,\quad B Q=\frac{i\zeta |k|}{\eta |k|^2+\Gamma}
             \Pi Q\hat k,\quad \Pi=I-\hat k\hat k^t. \tag{1}
$$
This follows by projecting the Stokes balance with viscosity $\eta$, drag $\Gamma$ and stress $\zeta Q$. The first term is the directed swimming contribution to a particle velocity. For a fluid tracer set $v_s=0$. If the measured particle velocity includes longitudinal motion, retain that part of $v_sP$ too. For variable concentration use the density-weighted stress and the actual weighting of the velocimetry. With walls replace the scalar Stokes response by the divergence followed by the incompressible Green operator with the specified boundary conditions. Apply the sampling operator to both terms, including optical depth, selected components and filters. A scalar drag approximation is optional and must be checked. The tests below work with these general operators.

Let $X=(P,Q)$ include all contributing depth components, $M=(A,B)$, $C=\mathbb E XX^*$ for centered modes. Then
$$
 C_Y=MCM^*=AC_{PP}A^*+BC_{QQ}B^*+AC_{PQ}B^*+BC_{QP}A^*. \tag{2}
$$
The cross terms are essential. For each concentration and confinement, fix an instrument-resolved band and require (2), with coefficients calibrated independently, to reproduce measured spectral power within uncertainty. For a spatial field in measurement dimension $m$, take half the trace integrated over a shell, including the $q^{m-1}$ Jacobian and the Fourier normalization, so $\int E(q)dq=\langle |Y|^2\rangle/2$. In a discrete band sum the actual modes. If (2) fails, neither moment assignment based on it is justified. Other stresses, nonlinear responses, noise biases or unresolved depth dependence require treatment first.

## 2. A regime test using orientation correlations

Specify the permissible retained information before the comparison, for example present moments and a fixed short past at resolved modes. Let $R$ denote that information for a polar-only or tensor-only closure, $O$ the omitted information, and $X_f=(R,O)$ the full history. For any output $Z$ define
$$
 D(Z|R)=C_{ZZ}-C_{ZR} C_{RR}^{+} C_{RZ}, \tag{3}
$$
where $+$ is the Moore–Penrose inverse. The residual is orthogonal to every linear function of $R$. Adding any other linear predictor difference therefore adds a positive semidefinite error covariance. In (1) with instantaneous information, the errors for a tensor-only and polar-only model are respectively
$$
 A(C_{PP}-C_{PQ}C_{QQ}^{+}C_{QP})A^*,\qquad
 B(C_{QQ}-C_{QP}C_{PP}^{+}C_{PQ})B^* .
$$
They are computed without fitting an energy exponent. A moment can be large but predictable from the other. In this case an effective single-moment response includes the slaved contribution. A strictly bare model setting one term to zero must instead check the covariance of that omitted term and the actual spectrum of the unadjusted response.

Use two dimensionless ratios in each band with nonzero power, writing $\operatorname{Tr}_q$ for a shell trace.

1. **Missing energy** is $\operatorname{Tr}_q D(Y_t|R)/\operatorname{Tr}_q C_{YY}$. For the best linear reconstruction this equals its fractional power deficit by orthogonality. It is also its relative mean-square field error.
2. **Missing dynamics** for $Z=Y_{t+h}$ and the retained orientation at $t+h$ is
$$
 \frac{\operatorname{Tr}_q[D(Z|R)-D(Z|X_f)]}{\operatorname{Tr}_q C_{ZZ}}. \tag{4}
$$
Use the lags needed for the intended dynamics. The numerator is nonnegative by nested projection. It is exactly the predictive power lost by discarding the other moment. All terms follow from equal- and unequal-time orientational correlations and the response. With fixed histories, a reduced linear prediction matching the full predictor exists exactly when (4) is zero. This is a comparison to the full model, whose own prediction accuracy must also be adequate.

Set tolerances by measurement error and the intended accuracy, and check independent records. A closure passes when the first ratio and all required second ratios are below tolerance, and its reconstructed spectrum passes the direct geometry-matched test. Only $Q$ passing identifies the nematic regime. Only $P$ passing requires polarization and permits a polar reduction. If both single-moment tests fail but the full model works, retain both. If both pass the spectra and dynamics do not discriminate. If one moment passes only statically, using it alone requires extra memory or stochastic forcing that captures the missing dynamics.

This is an optimality statement for the declared predictor class. A polar theory often uses $PP^t-I|P|^2/d$ to predict $Q$. Include that feature and its correlations in (3). More generally use conditional expectations in place of the linear projections. Orthogonality and the same ratios hold, with a tower of nested information sets. This allows tests of nonlinear slaving. An exact autonomous *transition law*, if required beyond second-order prediction, additionally requires conditional equality for every bounded test of the future retained state given the two histories, testable on a determining class. Predictive equivalence of first moments alone cannot establish that stronger claim.

The dynamical test matters even for a tracer. In a discrete linear example take one scalar of each moment with unit covariance matrix and transition
$$
 F=\begin{pmatrix}.5&0\\.6&.3\end{pmatrix},\qquad
 C_{\rm innovation}=I-FF^t>0 .
$$
For $Y=Q$ the instantaneous tensor deficit is zero. With present states as histories, omitting $P$ loses $0.6^2=0.36$ of unit variance at one step.

## 3. Illustrative spectra and the missing data test

The two ratios have no joint polarization and nematic data fit here. The concentration and confinement boundaries remain open. The examples below choose separate covariances to exhibit nonuniqueness. They do not account for the bulk spectra of [arXiv:2012.13680](https://arxiv.org/abs/2012.13680) or the measured gap dependence. That would require one measured covariance at each concentration and height, applying the wall operator of §1 to those same inputs, then testing the absolute spectral predictions and both ratios on held-out records.

For the benchmark bulk fluid set $\Gamma=0$ and write $C_s(k)$ for the variance per transverse component of $\Pi Q\hat k$. The three-dimensional shell spectrum of the nematic response is proportional to $k^2 C_s(k)/k^2=C_s(k)$. Thus a finite low-$k$ orientation structure factor and a $k^{-3}$ regime give the specified plateau and $k^{-3}$ branch. For example take $C_s=(1+k^2\xi^2)^{-3/2}$ over the measured range, with a microscopic cutoff beyond it. This is a prediction conditional on an orientation correlation to be checked, not a deduction of that correlation from the velocity. A direct polar contribution would require a transverse structure factor proportional to $C_s/k^2$ for the same spectrum. If the two contributions are uncorrelated and carry fractions $a$ and $1-a$ of this same power, the tensor and polar missing-energy fractions are exactly $a$ and $1-a$. The plateau and slope can therefore coexist with any of the three closure choices. These are admissible small-amplitude examples on a finite band. For bounded small $P,Q$ a positive directional density relative to uniform is $1+dP\cdot p+d(d+2)Q:pp^t/2$, with the required first two moments by spherical integration.

A camera sampling an optical section requires another calculation. For isotropic incompressible bulk velocity with covariance proportional to $\Pi C_s(k)/k^2$, two in-plane components and normalized optical weight $w(z)$ give
$$
 E_{\rm plane}(q)\ \propto\
 q\int_{\mathbb R}|\widehat w(k_z)|^2
 \left(1+\frac{k_z^2}{q^2+k_z^2}\right)
 \frac{C_s(\sqrt{q^2+k_z^2})}{q^2+k_z^2}\,dk_z. \tag{5}
$$
The trace of the in-plane projector gives the factor in parentheses. A thin ideal section has $\widehat w=1$. Substitution $k_z=q\tan\theta$ yields a finite plateau and a $q^{-3}$ branch for the example above. Selecting only the zero vertical mode instead gives $C_s(q)/q$, hence $-1,-4$ slopes. Changing a shell to an angular mean also changes powers and must be handled explicitly.

For comparison, the linked parallel-plate work reports planar ring slopes of $(+1,-2)$, then $(+1,-4)$, then $(-1,-4)$ in its respective ranges. A direct planar polar covariance proportional to $(1+q^2)^{-3/2}$ gives $q(1+q^2)^{-3/2}$ and the first pair. An uncorrelated polar covariance $e^{-q^2}$ plus a screened planar nematic contribution gives
$$
 E_{\rm plane}\propto q e^{-q^2}+\frac{q^3}{(1+q^2)^{7/2}},
$$
and the middle pair. A depth-coherent mode of the wet response gives the last pair. These examples use nondimensional wave numbers and the same two-dimensional ring convention. They illustrate testable candidate correlations. The reported slopes alone do not establish depth coherence or select a moment. A comparison to a specific record must use its actual depth covariance, or the wall Green operator in (2), rather than assuming a depth average. In particular (5) for a thin isotropic optical section and the last planar example make different predictions.

The proposed methodological boundary is a threshold on response-weighted independent orientational power and predictive information, indexed by concentration, confinement, band and measurement. A universal gap or concentration inferred only from the two spectral powers would contradict the equal-spectrum examples.
