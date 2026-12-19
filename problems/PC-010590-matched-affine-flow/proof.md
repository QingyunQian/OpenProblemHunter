# Matching the null slowness across recycling interfaces

**Partial result.** I derive a matched null-frequency series, distinguish a change of observers from a coordinate boost, and give a sufficient conditional moment test for dependent transitions. The de Sitter construction illustrates a reset of the reference congruence only.

For freely specified congruences, interior expansion alone leaves the wall contribution unspecified. Here is an exact criterion, including the case of continuous matching. It is kinematic and does not assign a distribution to bubble walls.

## One affine normalization

Use a future-directed affinely parallel tangent $k$ along the past-extended ray, parameter $\lambda$ increasing toward the observation event $o$. Put $\omega=-u\cdot k$ and $F=1/\omega$ for the future unit geodesic reference velocity field. Then
$$F'=k^\mu k^\nu\nabla_\mu u_\nu/\omega^2=H_{\parallel}.$$
Writing $k=\omega(u+n)$ gives the directional expansion along the spatial unit direction $n$ because $u$ is geodesic. In comoving flat or open FRW it is $\dot a/a$. In a smooth wall integrate this same derivative, including its sign. In a thin limit, identify both orthonormal frames by parallel transport through the wall. If the outgoing reference congruence is boosted by velocity $\mathbf v$ in the transported incoming frame, then
$$\frac{\omega_+}{\omega_-}=\gamma(1-\mathbf v\cdot\mathbf n),\qquad
J=F_+-F_-=F_-\big[(\gamma(1-\mathbf v\cdot\mathbf n))^{-1}-1\big].$$
This is a comparison of actual adjacent congruences. A coordinate boost acting on both vectors has $J=0$. A finite-thickness propagator must be included in the frame identification. Independently setting the photon frequency to unity on each side is invalid.

For any finite past cut $p$, assuming locally finite crossings, the full affine average is
$$\frac{\sum_{\rm phases}\int H_{\parallel}\,d\lambda+\sum J}{\lambda_o-\lambda_p}
=\frac{F_o-F_p}{\lambda_o-\lambda_p}.$$
For resolved walls replace $J$ by their integrals, including any partial crossing. A positive lower limit of this ratio implies finite length since $F_p>0$. For instance if phase expansion is bounded below by $h>0$ on an asymptotic fraction at least $f>0$ of the affine length and adverse integrated wall contributions per unit total length have limsup below $fh$, the criterion holds. For a continuous single congruence and zero-width walls with no net impulse it suffices to have the phase lower bound; in ordinary expanding FRW with positive vacuum floor, nonnegative other density and nonpositive spatial curvature the Friedmann equation supplies it. If no bound is known, positivity by itself is weaker.

## Direct length test

For a phase of forward growth $r_i=a_{\rm late}/a_{\rm early}$ and late slowness $f_i$, the null geodesic equation gives $\omega a=\mathrm{const.}$. Its affine length is $f_i I_i$ with $I_i=\int a(t)/a_{\rm late}\,dt$ in that phase. Number phases into the past. If $D_i=\omega_+/\omega_-$ across the wall between phase $i+1$ and phase $i$, then $f_{i+1}=D_i f_i/r_i$. Hence the total is the positive series
$$f_1\sum_{i\ge1} I_i\prod_{j<i}(D_j/r_j)$$
plus any wall lengths. The same rule works with a resolved wall's endpoint frequency ratio. This tests the affine length itself; failure of the sufficient BGV bound alone never proves completeness.

## Kinematic test in a single vacuum, without bubble nucleation

With fixed $r>1$, equal de Sitter rate $H$ and $D_i=r$, the length per phase is $f_1(1-1/r)/H$, and every wall cancels the preceding increase of $F$ in the full forward sum. This involves a finite relative rapidity $\log r$ opposing the photon. No singular choice of affine parameter is involved.

For a geometric realization take a complete null ray in global de Sitter and equal affine segments. A flat expanding slicing can be chosen separately on each segment with any assigned positive starting $F$. In the de Sitter embedding use a future null vector $N$ to set the patch scale proportional to $-N\cdot X>0$. A null geodesic is $X=X_0+\lambda K$ with $K$ constant null and $K\cdot X_0=0$. Thus $F=H(-N\cdot X)/(-N\cdot K)$ in that slicing (differentiate $t=H^{-1}\log a$). At the segment start one can choose any future unit timelike tangent $u$ by taking $N$ proportional to $u-HX$. Indeed $N^2=0$, $-N\cdot X=1/H$ and the tangent projection $N-H^2(N\cdot X)X$ equals $u$. The comoving velocity is this projection divided by $H(-N\cdot X)$. Its boost fixes any positive $F$. Reset from $f_1$ to $f_1/r$ at each interface. This realizes the formula with a continuous photon in a positive-vacuum geometry.

One can instead leave short wall intervals and interpolate the timelike velocity smoothly along the ray, matching the neighboring fields near the ends. This prescription along a null curve extends locally to a geodesic observer field: take a hypersurface containing the ray transverse to the prescribed timelike vectors, extend the data smoothly on it and shoot timelike geodesics. The inverse function theorem gives a tube about the ray, shrinking its radius if needed. The integrated wall contribution is exactly the endpoint difference. This illustrates that even continuous matching allows adverse **resolved** intervals, while a mere change of coordinates does not.

The example tests the logical implication from interior expansion and matching. It is not a proposed instanton or a claim of nonzero probability for these boosts in a particular landscape. To conclude for a particular nucleation and wall law one must bound the matched boosts or evaluate the positive series. Almost-sure finite length in a more restrictive model is fully compatible with the criterion.

## Comparison with a physical crossing calculation

In [Vilenkin and Zhang, Sec. IV](https://arxiv.org/pdf/1403.1599) the geometric estimates including Eq. (32) give a bounded normalized cycle contribution in their model. The remaining sum is bounded using products of their $\alpha$ factors. With independent, identically distributed multipliers of mean below one, the geometric expectation in Eq. (38) gives the finite mean length bound of Eq. (39). Finite mean for a positive length implies finiteness almost surely.

Here $D_i/r_i$ transports the late-end slowness into the previous phase. To compare conventions, group phases into cycles with starting slowness $f_{a_j}$. The local length in cycle $j$ divided by $f_{a_j}$ is a sum of $I_i$ times the within-cycle prefix products, with any resolved wall lengths added in the same normalization. The multiplier to the next cycle is $\prod_{i=a_j}^{a_{j+1}-1}D_i/r_i$. Changing the local normalization to $c_j f_{a_j}$ multiplies the transfer by $c_{j+1}/c_j$ and divides the normalized cycle length by $c_j$. Thus the product series has the same structure. It would be unjustified to identify an individual $D_i$ with a cone-matching factor in their calculation.

For example let $B_j$ be normalized cycle lengths and $U_j>0$ the transfers in a fixed convention, $j\ge1$. Given the information $\mathcal F_{j-1}$ before the cycle, suppose $E[B_j^s|\mathcal F_{j-1}]\le M$ and $E[U_j^s|\mathcal F_{j-1}]\le b<1$ for $0<s\le1$. The $s$ power of the sum of normalized length contributions is bounded by the sum of their $s$ powers. Iterated conditioning, first on the cycle with $B_j$, bounds its expectation by $\sum_j M b^{j-1}=M/(1-b)$. No independence of successive walls or of $B_j,U_j$ is necessary. Merely requiring each transfer to be strictly below one fails as an abstract test. For $B_j=1,U_j=j/(j+1)$ the length series is harmonic.

Neither the harmonic example nor the congruence resets supply a physical bubble wall with these multipliers. A junction calculation or a law of crossing data is needed to apply this criterion to recycling.
