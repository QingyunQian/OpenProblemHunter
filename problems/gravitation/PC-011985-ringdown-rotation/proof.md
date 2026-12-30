# PC-11985 · Where the dominant turns reverse in two fitted ringdown responses

**Partial result.** A description of the fitted responses in Eqs. (11) and (13) of London. The physical origin of the merger cancellation remains open.

London gave the complex calibration and noted local turns. Pacilio et al. discussed plotting wraps. This gives a branch-independent angular-velocity decomposition, a spin-dependent location and winding test and a separate catalog check. I add the full-domain direction criterion, an explicit spin grid and the opposite-sign control requested in review.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Observable and answer

I use the two complex, merger-calibrated response functions of [London, Eqs. (6), (11) and (13)](https://arxiv.org/pdf/1801.08208). The dominant mode is negative real and the amplitudes are referred back to its strain peak. Both subdominant modes can rotate even on a locally continued branch. They need not rotate in the same direction or be equally sharp for the same spins. There are also ordinary branch-cut jumps that have zero intrinsic angular size. The distinction can be made before plotting a phase.

Here is a location law for the entire pair of response functions. Its numerical predictions are at the accuracy of the inputs from numerical relativity. I give a separate check on a different extraction below.

## How the fitted merger inputs enter

Write $q=m_1/m_2\ge1$, $d=(q-1)/(q+1)$, $\eta=(1-d^2)/4$, and set
$$
a=\tfrac12[(1+d)\chi_1-(1-d)\chi_2],\qquad
s=\tfrac12[(1+d)\chi_1+(1-d)\chi_2].
$$
Both modes have even azimuthal number. Interchanging the bodies rotates the binary through $\pi$ and gives an azimuthal factor $+1$. Thus even an equal-mass equal-spin merger can excite these modes. There is an existing complex excitation against which the change due to asymmetry can interfere. A zero is **not** required on the symmetry plane, unlike the vanishing of odd-$m$ excitations for identical progenitors.

At the level of linear Kerr evolution, excitation of an isolated simple pole is a complex linear functional of the merger perturbation. For instance, writing the transformed perturbation in a channel as $N(\omega)/W(\omega)$, expansion at a simple zero of $W$ gives a residue $N(\omega_j)/W'(\omega_j)$. The numerator includes projections of initial data and any retained effective source. Diagonal angular overlap, the time shift back to the peak and azimuthal fixing multiply it by smooth factors wherever those operations are regular. Near a cancellation, a smooth nonvanishing factor adds a bounded term to the phase derivative. A close approach of the projected excitation to zero can generate a parametrically larger one. Different poles contributing to the *same spherical waveform* are separate here. In particular beating of $220$ with $320$ in $h_{32}(t)$ would be a time-domain effect, and cannot explain a phase rotation of the isolated $320$ coefficient in progenitor space.

The calibrated merger input makes the cancellation test quantitative. Use $[r,\theta]=r e^{i\theta}$ with radians. Strip off the real factor $\eta$ and put $P=A/\eta=C+sB$. The explicit terms are
$$
\begin{aligned}
C_{32}={}&[2.5707,4.1427]\eta+[9.4216,0.8076]\eta^2
 +[0.2104,4.9043]a^2+[0.4417,5.4544]ad+[0.9439,1.7614]d^2,\\
B_{32}={}&[0.5973,2.1816]\eta,\\
C_{44}={}&[1.3284,2.6831]d^2+[1.1619,0.4142]d^3
 +[42.3575,6.1418]\eta^4,\\
B_{44}={}&[1.2790,4.7226]a^2d+[1.2387,4.5616]a^3
 +[1.2909,2.8120]d^3.
\end{aligned}
$$
These are response coefficients in the ordered-mass parametrization. Individual monomials are not independently identified source multipoles. In particular, one should not analytically extend the odd powers of the ordered mass difference to a relabelled binary and infer broken exchange symmetry.

## Continuation, widths and locations

On any nonzero path with real parameter $x$, the continuation is fixed up to an additive constant by
$$
\dot\phi=\operatorname{Im}(\dot P/P)
=\frac{\operatorname{Re}P\,\operatorname{Im}\dot P-
\operatorname{Im}P\,\operatorname{Re}\dot P}{|P|^2}.
$$
There is no term for crossing the negative real axis. At a nonzero closest approach to zero the response velocity is orthogonal to the radius. If the speed is nonzero, the absolute angular rate there is the ratio of speed to miss distance. Near the closest approach, the linear approximation gives an arctangent, with orientation set by the signed area numerator above.

For fixed signed spins, $P(d)$ is a polynomial of degree at most four for $32$ and eight for $44$. For every complex root $u_j+i v_j$ counted with multiplicity, logarithmic differentiation gives the exact identity
$$
\frac{d\phi}{dd}=\sum_j\frac{v_j}{(d-u_j)^2+v_j^2}.
$$
A single nearby nonreal root produces a turn centered at $q=(1+u_j)/(1-u_j)$, with half-width $|v_j|$ in $d$ and sign $\operatorname{sgn}v_j$. Roots on opposite sides may compensate. For overlapping terms use the full sum. Exact interior extrema of the angular velocity satisfy
$$
\operatorname{Im}\left[(P''P-P'^2)\overline P^{\,2}\right]=0,\qquad P\ne0.
$$
Include endpoints when seeking the largest rate. This gives a real polynomial test for any spin pair. A real zero cannot be traversed by a uniquely defined phase. The derivative rule applies on each side separately. Smooth continuation of a simple root with either spin $b$ obeys $\partial_b t=-P_b(t)/P_d(t)$.

For a spin scan at fixed $d,a$ the result is simpler. Unless $B=0$, the complex center is $z=-C/B$. On the real $s$ axis the same formula gives a **single** Lorentzian with center $\Re z$ and signed width $\Im z$. Intersect the scan with
$$
|s+a|\le 1+d,\qquad |s-a|\le 1-d .
$$
A zero requires $\Im(C\bar B)=0$ and $s=\Re z$ in that interval. This condition in $a$ is at most quadratic for $32$, cubic for $44$. If $B=0$ only $C=0$ can give a node and the entire spin line is constant. At an interior node, the two-dimensional index in the oriented $(a,s)$ plane is the sign of $\Im[\overline{(C_a+s B_a)} B]$ when nonzero. This follows by linearizing the map on a sufficiently small loop. An ordinary plotting jump has no such winding.

## Numerical predictions

In each spin-pair scan use $0\le d\le7/9$, or $1\le q\le8$. The table gives $q$ at the largest $|d\phi/dd|$, its signed value, and the signed imaginary part of the nearest polynomial root. The scan uses 20,001 points, so tabulated precision describes the fit, not the accuracy of a physical mass estimate.

| $(\chi_1,\chi_2)$ | $q_{32}$ | rate | $v_{32}$ | $q_{44}$ | rate | $v_{44}$ |
|---|---:|---:|---:|---:|---:|---:|
| $(0,0)$ |2.242|−23.01|−.0443|1.868|14.89|.0638|
| $(-.4,-.4)$ |2.426|−25.62|−.0396|1.904|11.88|.0771|
| $(.4,.4)$ |2.021|−15.11|−.0684|1.835|18.29|.0530|
| $(-.8,-.8)$ |2.621|−23.12|−.0439|1.920|9.41|.0919|
| $(.8,.8)$ |1.502|−4.84|−.1880|1.852|37.57|.0266|
| $(.3,-.3)$ |2.750|−27.18|−.0376|1.876|17.11|.0561|
| $(-.3,.3)$ |2.120|−17.17|−.0594|1.871|14.20|.0662|

For zero spin the signed changes within $d_{\rm max}\pm.05$ are $-1.734$ and $+1.250$ radians respectively. Across the whole scan they are $-3.209$ and $+2.072$ radians. The nearest roots are $.38304-.04426i$ and $.30281+.06375i$. The verifier compares the full root sum to the Cartesian derivative at every point and integrates that derivative independently of unwrapping the principal argument. A $2\pi$ cut contribution would fail the latter check.

The zeros have a concrete interpretation in the projected merger response. In $32$ the two symmetric-mass terms have nearly opposite phases. Their ratio changes with $\eta$, while the $d^2$ term adds a positive imaginary component to the sum. In $44$ the nearly positive real $\eta^4$ term decreases as the mainly negative real $d^2$ term grows. The $d^3$ term adds a residual quadrature. Thus unequal masses tune through incomplete cancellations in opposite senses. The two spin responses are quite different. For equal spins $x$, $a=dx$, $s=x$. Then $32$ already changes at $d=0$ through $\eta x$. In $44$ all spin corrections start at order $d^3$ and include cubic and quartic dependences on $x$. This explains how a positive common spin can broaden the $32$ turn and sharpen the $44$ one.

The $44$ fit even admits interior zeros. At $d=.30$ one occurs at $(a,s)=(.297565,.901620)$, corresponding to spins $(.922450,.862935)$, of index $-1$. At $d=.35$ there is one at $(-.622500,-.559446)$, spins $(-.875516,.097006)$, of index $+1$. The verifier solves the polynomial condition at fixed $d$, checks the complex residual and independently follows the argument along a small loop. These are properties of the rounded fit, especially sensitive to the calibration at large spins. No exact GR zero is inferred from the loop test.

## Independent check on simulated mergers

I used [Pacilio et al.](https://arxiv.org/pdf/2408.05276), Secs. II–III and Table I, and the associated postmerger numerical extraction. Its $32$ fit constrains contamination from $22$ by angular mixing. Its $44$ fit includes the quadratic $220\times220$ term. It uses $e^{-i\omega t}$ and complex amplitudes with phase $-\varphi$. For the comparison I report the native relative angle $\varphi_{\ell m0}-(m/2)\varphi_{220}$, i.e. with the positive-frequency sign used here. A constant shift for the negative-real reference has no effect on turns. The tabulated quantities are at the extraction reference $20M$ after peak. Translation back to the peak multiplies a coefficient by a smooth complex exponential, and spherical projection introduces a smooth diagonal overlap. I retain the native data as a separate test of displacement, sign and rapidity, with no fitted phase offset. The numbers are not an absolute comparison between the two conventions.

From all 394 entries select both spin magnitudes below .001, leaving 43. The following local summaries are medians of ratios to $|220|$ and of principal relative angles in radians. The selected local ranges contain no crossing of the principal cut in those angles. See the full list for scatter including outlying fits.

| $q$ interval | count | ratio 320 | phase 320 | ratio 440 | phase 440 |
|---|---:|---:|---:|---:|---:|
|1.18–1.55|7|.0281|.910|.0338|−.683|
|1.80–2.01|4|.0091|.581|.0117|1.281|
|2.25–2.55|2|.0097|−1.505|.0212|1.863|
|2.97–3.04|2|.0201|−2.112|.0489|1.660|

For example, the $320$ phases near $q=2$ span $-.117$ to $.586$, and the individual $q=2.3162$ measurement is $-1.354$. The $440$ phases at $q=1.832$ and near $2$ are $.265$ and $.966$ to $2.017$. There is a sizable rotation across each dip even with a separate prescription for overtones and nonlinear contamination. The samples are sparse, with appreciable scatter at weak excitation. They support the ordering and opposite senses of the turns, not precise widths.

This is an analytic account of the observed rotations using numerical relativity to supply the merger response. It distinguishes real phase evolution from the removable wrap already discussed by Pacilio et al. It does not compute the merger perturbation from initial binary data without calibration. In particular, the fit cannot localize the cancellation to a unique spacetime region or identify an exact node in the true waveform.

## Direction over the spin plane

Here is a classification for **each** spin pair in the mathematical fit domain $[-1,1]^2$, with the mass range fixed as in the table. Define the dominant turn by maximizing absolute angular speed in $d$ (the location of the steepest turn need not be invariant under reparameterization). Write $P=R+iS$, $H=R^2+S^2$, $J=RS'-SR'$, all evaluated at the proposed spins.

1. If $H=0$ on the path, the phase is undefined there. Split at these points and do not continue a single phase through a zero.
2. Otherwise form the finite set $C$ of endpoints and real roots in the interval of $J'H-JH'$. For an identically vanishing polynomial the rate is constant and one endpoint suffices.
3. Let $U=\max_C J/H$ and $V=\min_C J/H$. The dominant turn is positive when $U+V>0$, negative when $U+V<0$, and tied or stationary at equality. This follows by differentiating and comparing the global extrema on the compact interval. The reversal set is therefore specified by the zero test and a finite extremal comparison, including changes between different maximizing roots. Equivalently a positive winner $x$ has $J(x)>0$ and $J(x)H(y)>-J(y)H(x)$ for all $y\in C$. This is a sign test with no division near a small nonzero amplitude. Exchange signs for a negative winner.

[The numerical map](spins.csv) evaluates both modes on an $81\times81$ spin grid with step .025, with a [coarse sign display](orient.txt) ordered by increasing first spin down the rows and second spin across columns. The minus sign indicates clockwise motion. The 320 fit has 6223 negative and 338 positive grid entries. The 440 fit has 1437 negative and 5124 positive entries. For example at $\chi_1=-.8$ the dominant 440 turn is positive at $\chi_2=.3$ and negative at $.4$. At $(-.8,.4)$ the latter peaks at $q=2.04624$ with rate $-371.21$ and a local change of $-3.1760$ rad over $d_{\rm peak}\pm.05$, versus $+1.2502$ rad at zero spins. For each nonreal root the integrated contribution is the difference of arctangents of $(d-u_j)/v_j$, which also fixes the sign for negative imaginary part.

The polynomial test defines the classification between grid sites. The floating-point table uses tolerances for nearly real roots, small imaginary parts and ties. It is not a certified boundary enclosure. Near a node the direction may be highly sensitive to the fit coefficients. Evaluating the mathematical formula beyond its calibrated simulations does not demonstrate a physical reversal there. No merger dynamics that predicts the destructive interference independently of the fitted monomials has been derived.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011985/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14229#issuecomment-8210518576) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/gravitation/PC-011985-ringdown-rotation) · [Sources and checks](README.md)
